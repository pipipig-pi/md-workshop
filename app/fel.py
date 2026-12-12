"""Calculate and archive workbench free-energy landscapes with GROMACS SHAM."""

from contextlib import nullcontext
from dataclasses import asdict, dataclass
from html import escape
from itertools import count
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from complex_analysis import ComplexAnalysis
from fel_data import FelInput, SCOPES, curve_names, imported_data
from fel_style import PlotStyle
from trajectory_analysis import TrajectoryAnalysis, read_ndx
from workflow import Settings, Workflow, analysis_settings, find_engine, project_lock, read_project, write_json


TITLE = "自由能景观（FEL）"
REFERENCE_TEMPERATURE = 298.15
GRID_FILES = ("output.xvg", "gibbs.xpm", "gibbs.txt", "prob.xpm", "bindex.ndx", "shamlog.log")
PLOTS = ("gibbs_2d.png", "gibbs_3d.png")
REPORT = "fel.html"


@dataclass(frozen=True)
class FelParameters:
    temperature: float
    nx: int
    ny: int
    levels: int

    @classmethod
    def parse(cls, temperature, nx, ny, levels):
        try:
            temperature, nx, ny, levels = float(temperature), int(nx), int(ny), int(levels)
        except (TypeError, ValueError) as error:
            raise ValueError("请填写温度（K）、两个方向的网格数和能级数。") from error
        if not math.isfinite(temperature) or temperature <= 0:
            raise ValueError("温度须为正数。")
        if not all(2 <= n <= 256 for n in (nx, ny, levels)):
            raise ValueError("网格数和能级数须在 2 至 256 之间。")
        return cls(temperature, nx, ny, levels)

    def arguments(self):
        args = ["sham", "-f", "output.xvg", "-ls", "gibbs.xpm"]
        if self.temperature != REFERENCE_TEMPERATURE:
            args += ["-tsham", f"{self.temperature:.12g}"]
        if (self.nx, self.ny) != (32, 32):
            args += ["-ngrid", str(self.nx), str(self.ny), "1"]
        if self.levels != 25:
            args += ["-nlevels", str(self.levels)]
        return args


def trajectory_input(workflow, work, source):
    kind = ComplexAnalysis if workflow.settings.has_ligand else TrajectoryAnalysis
    scope = source.scope
    config = analysis_settings(source.project, workflow.data)
    config.update(selection=[], trajectory_window=workflow.data.get("trajectory_window", {}))
    analysis = kind(workflow, work, config)
    if not analysis.tpr.is_file() or analysis.source is None:
        raise ValueError("项目缺少生产 TPR 或配套的全体系轨迹。")
    edits = workflow.data.get("command_edits", {}).get("analysis", {})
    workflow.data = {**workflow.data, "command_edits": {"analysis": {
        key: edits[key] for key in ("correct", "align", "filter") if key in edits}}}
    workflow.analysis_commands = {}
    workflow.command_phase = "analysis"
    chain_requested = scope in {"a", "b", "c", "ab"}
    analysis.prepare_index(chain_requested)
    if analysis.issues:
        raise ValueError(next(iter(analysis.issues.values())))
    analysis.prepare_trajectory()
    analysis.filter_trajectory()
    workflow.command_phase = "fel"
    rmsd, rg = curve_names(workflow.settings.has_ligand, scope)
    analysis.structure(rmsd)
    analysis.structure(rg)
    return FelInput("pair", (work / f"{rmsd}.xvg", work / f"{rg}.xvg"), ("ns", "ps"))


def xpm_grid(path):
    text = path.read_text(encoding="utf-8")
    header = re.search(r'^"(\d+)\s+(\d+)\s+(\d+)\s+(\d+)"', text, re.M)
    if not header:
        raise ValueError("SHAM 输出没有有效的 XPM 网格头。")
    nx, ny, colors, stride = map(int, header.groups())
    if not (2 <= nx <= 256 and 2 <= ny <= 256 and colors > 0 and stride > 0):
        raise ValueError("SHAM 的 XPM 网格尺寸或颜色定义无效。")
    quoted = re.findall(r'^"([^"]*)"([^\n]*)$', text[header.end():], re.M)
    color_map = {}
    for key, comment in quoted[:colors]:
        value = re.search(r'/\*\s*"([^"]+)"', comment)
        if not value:
            raise ValueError("SHAM 网格色标缺少自由能数值。")
        color_map[key[:stride]] = float(value[1])
    axes = [[float(value) for axis in re.findall(r"/\*\s*" + label + r"-axis:\s*(.*?)\*/", text, re.S)
             for value in axis.split()] for label in ("x", "y")]
    encoded = [value for value, _ in quoted[colors:]]
    if len(encoded) != ny or any(len(row) != nx * stride for row in encoded):
        raise ValueError("SHAM 网格数据行数与 XPM 表头不一致。")
    if any(len(axis) not in {size, size+1} or not all(map(math.isfinite, axis))
           or any(a >= b for a, b in zip(axis, axis[1:])) for axis, size in zip(axes, (nx, ny))):
        raise ValueError("SHAM 网格坐标与 XPM 尺寸不一致。")
    # GROMACS stores the row at the largest y first.
    rows = [[color_map[row[i:i+stride]] for i in range(0, len(row), stride)] for row in reversed(encoded)]
    if any(not math.isfinite(value) for row in rows for value in row):
        raise ValueError("SHAM 网格包含无法绘制的自由能。")
    return nx, ny, *axes, rows


def grid_sites(axis, size):
    # Match xpm2txt.py's five decimal places if the coordinates remain distinct.
    sites = [float(f"{v:.5f}") for v in axis[:size]]
    return sites if len(set(sites)) == size else axis[:size]


def write_grid(path, x, y, energy):
    with path.open("w", encoding="ascii", newline="\n") as stream:
        for yi, row in zip(y, energy):
            for xi, value in zip(x, row):
                coords = [f"{v:.5f}" if float(f"{v:.5f}") == v else f"{v:.15g}" for v in (xi, yi)]
                stream.write(f"{coords[0]}\t{coords[1]}\t{value:.5f}\n")


def sampling_grid(path, nx, ny, frames):
    counts = [[0] * nx for _ in range(ny)]
    seen = set()
    for name, members in read_ndx(path, None).items():
        i, j = divmod(int(name), ny)
        if not 0 <= i < nx or seen.intersection(members) or len(set(members)) != len(members):
            raise ValueError("SHAM 的采样格或帧编号重复或超出范围。")
        counts[j][i] = len(members)
        seen.update(members)
    if seen != set(range(1, frames+1)):
        raise ValueError("SHAM 的采样记录与实际输入帧数不一致。")
    return counts


def write_report(folder, result):
    titles = ("二维自由能景观", "三维自由能景观")
    figures = "\n".join(f'<figure><figcaption>{caption}</figcaption><img src="{path}" alt="{caption}"></figure>'
                        for path, caption in zip(PLOTS, titles))
    names = (*GRID_FILES, *PLOTS, "source-rmsd.xvg", "source-rg.xvg", "source-combined.xvg", "fel.json", "fel.log")
    links = " · ".join(f'<a href="{name}" download>{name}</a>' for name in names if (folder / name).is_file())
    sources = "<br>".join(escape(name) for name in result.get("input_files", ()))
    start, end = result["time_ps"]
    missed = result.get("unmatched", [])
    unmatched = f" · 未匹配 RMSD {missed[0]:,}，RG {missed[1]:,}" if len(missed) == 2 else ""
    style = result["plots"]
    caption = escape(result.get("scope", "") or "自选数据")
    html = f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{TITLE}</title><style>
body{{font:16px system-ui,sans-serif;color:#142d3d;background:#edf3f5;margin:0}}
main{{max-width:1500px;margin:auto;padding:24px}}.plots{{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,500px),1fr));gap:16px}}
figure{{margin:0;background:#fff;border:1px solid #cbdde5;padding:12px}}img{{width:100%;display:block}}
a{{color:#08636b}}p{{overflow-wrap:anywhere}}footer{{margin:22px 0;line-height:2}}</style>
<main><h1>{TITLE}</h1><p>{escape(result["name"])} · {caption} · GROMACS SHAM</p>
<p>{result["frames"]:,} 帧 · {start:g}–{end:g} ps · output.xvg 时间单位 {result["time_unit"]}{unmatched}</p>
<p>{result["temperature"]:g} K · {result["nx"]} × {result["ny"]} 网格 · {result["levels"]} 个能级</p>
<p>{sources}</p><div class="plots">{figures}</div>
<p>颜色表示相对自由能（kJ/mol）。两图按参考脚本绘制 SHAM 网格，包含 SHAM 为未采样格写入的值。
插值仅用于显示，三次插值可能超出原网格数值范围。可用 bindex.ndx 核对有轨迹帧落入的格点。</p>
<p>2D {style["dpi2"]} DPI · 3D {style["dpi3"]} DPI · 俯仰角 {style["elevation"]:g}° · 方位角 {style["azimuth"]:g}°</p>
<footer>{links}</footer></main></html>"""
    (folder / REPORT).write_text(html, encoding="utf-8")


def output_directory(parent):
    parent = Path(parent).expanduser().resolve()
    parent.mkdir(parents=True, exist_ok=True)
    for number in count(1):
        folder = parent / ("10-fel" if number == 1 else f"10-fel-{number}")
        try:
            folder.mkdir()
            return folder
        except FileExistsError:
            continue


def render_grid(folder, style, runtime, result, *, reuse_table=False):
    nx, ny, x, y, energy = xpm_grid(folder / "gibbs.xpm")
    if (nx, ny) != (result["nx"], result["ny"]):
        raise ValueError("实际 SHAM 网格尺寸与记录不一致。")
    style.validate_grid_size(nx, ny)
    xs, ys = grid_sites(x, nx), grid_sites(y, ny)
    if not reuse_table or not (folder / "gibbs.txt").is_file():
        write_grid(folder / "gibbs.txt", xs, ys, energy)
    result["plots"] = asdict(style)
    result["plot_packages"] = runtime.versions
    result["plot_python"] = str(runtime.python)
    with tempfile.TemporaryDirectory(prefix=".plots-", dir=folder) as temp:
        temp = Path(temp)
        plot_input = temp / "plot-data.json"
        write_json(plot_input, {"x": x, "y": y, "x_sites": xs, "y_sites": ys, "energy": energy, "style": result["plots"]})
        command = runtime.command([str(Path(__file__).with_name("fel_plots.py")), str(plot_input)])
        with (folder / "fel.log").open("a", encoding="utf-8") as log:
            log.write("$ " + subprocess.list2cmdline(command) + "\n")
            process = subprocess.run(command, cwd=temp, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                     timeout=300, creationflags=subprocess.CREATE_NO_WINDOW)
        if process.returncode or not all((temp / name).is_file() for name in PLOTS):
            raise RuntimeError("绘图失败，详见 fel.log。")
        for name in PLOTS:
            shutil.copyfile(temp / name, folder / name)


def run_fel(destination, gmx, source, parameters, style, runtime, emit, *, redraw=None):
    result = {"state": "error", "stage": "准备绘图环境"}
    folder = output_directory(destination)
    try:
        if redraw:
            origin = Path(redraw)
            result.update(json.loads((origin / "fel.json").read_text(encoding="utf-8")))
            result.update(state="error", stage="读取已保存的 SHAM 网格", redrawn_from=str(origin))
            result.pop("error", None)
            for name in (*GRID_FILES, "source-rg.xvg", "source-rmsd.xvg", "source-combined.xvg"):
                if (origin / name).is_file():
                    shutil.copyfile(origin / name, folder / name)
        else:
            result["stage"] = "准备 RMSD 和 RG"
            prepared_source = source
            result.update(asdict(parameters), input_files=[], source=source.source, scope=SCOPES.get(source.scope, ""))
            lock = project_lock(source.project) if source.source == "trajectory" else nullcontext()
            with lock:
                project_data = read_project(source.project) if source.project else {}
                settings = project_data.get("settings", {"name": TITLE, "gmx": gmx})
                engine = find_engine(settings["gmx"])
                result["name"] = project_data.get("settings", {}).get("name", TITLE)
                result["gromacs"] = engine
                workflow = Workflow(source.project or folder, emit)
                workflow.settings = Settings(**{**settings, "gmx": engine})
                workflow.data = project_data
                workflow.command_log = folder / "fel.log"
                workflow.command_stage = folder
                workflow.command_phase = "fel"
                # Existing trajectory tools expect same-drive relative paths.
                work_root = source.project if source.source == "trajectory" else folder
                with tempfile.TemporaryDirectory(prefix=".fel-", dir=work_root) as temp:
                    work = Path(temp)
                    if source.source == "trajectory":
                        emit("substep", (result["stage"], f"从生产轨迹计算 {result['scope']} 的两条曲线。"))
                        prepared_source = trajectory_input(workflow, work, source)
                    series = imported_data(prepared_source)
                    result["input_counts"] = series.input_counts
                    result["unmatched"] = series.unmatched
                    emit("substep", ("时间配对", series.summary))
                    series.validate(source.allow_unmatched)
                    result.update(frames=len(series.rows), time_ps=series.times_ps, time_unit=series.unit)
                    if source.source == "trajectory":
                        result["input_files"] = [str(source.project), *(file.name for file in prepared_source.files)]
                    else:
                        result["input_files"] = [str(file) for file in prepared_source.files]
                    archives = ("source-combined.xvg",) if prepared_source.source == "combined" else (
                        "source-rmsd.xvg", "source-rg.xvg")
                    for filename, path in zip(archives, prepared_source.files):
                        shutil.copyfile(path, folder / filename)
                    series.save(folder / "output.xvg")
            emit("step", 36)
            result["stage"] = "计算 SHAM 自由能网格"
            emit("substep", (result["stage"], f"使用 {result['frames']:,} 帧。"))
            args = parameters.arguments()
            result["sham_arguments"] = args
            workflow.command(folder, *args)
            counts = sampling_grid(folder / "bindex.ndx", parameters.nx, parameters.ny, result["frames"])
            result["sampled_bins"] = sum(value > 0 for row in counts for value in row)
        emit("step", 67)
        result["stage"] = "绘制 2D 和 3D 景观"
        emit("substep", (result["stage"], "按选定的插值、色图和视角生成两张 PNG。"))
        render_grid(folder, style, runtime, result, reuse_table=bool(redraw))
        result["stage"] = "保存自由能报告"
        write_report(folder, result)
        result["state"] = "complete"
        result.pop("stage")
        emit("step", 100)
    except (OSError, RuntimeError, ValueError, KeyError, subprocess.SubprocessError) as error:
        result["error"] = str(error)
        emit("log", f'{result["stage"]}失败 · {error}')
        with (folder / "fel.log").open("a", encoding="utf-8") as log:
            log.write(f'{result["stage"]}失败 · {error}\n')
    write_json(folder / "fel.json", result)
    return folder, result

