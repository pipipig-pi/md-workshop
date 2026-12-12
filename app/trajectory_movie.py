"""Export visualization files from a completed production trajectory."""

import json
import math
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from itertools import count
from pathlib import Path

from complex_analysis import ComplexAnalysis
from mmpbsa_inputs import frame_times, recorded_folder
from molecular_tools import PYMOL_PYTHON, TOOLS
from receptor_ions import STRUCTURAL_ION_GROUP
from trajectory_analysis import TrajectoryAnalysis, read_ndx
from workflow import Settings, Workflow, find_engine, project_lock, read_project, write_json


FFMPEG = TOOLS / "ffmpeg" / "ffmpeg.exe"
FRAME_TIME = re.compile(r"\bt\s*=\s*([-+\d.eE]+)")


@dataclass(frozen=True)
class ExportSettings:
    begin: float | None
    end: float | None
    interval: float
    seconds: float
    pdb: bool
    mp4: bool

    @classmethod
    def parse(cls, begin, end, interval, seconds, pdb, mp4):
        if not (pdb or mp4):
            raise ValueError("请至少选择一种导出格式。")
        try:
            start = float(begin) if begin not in (None, "") else None
            stop = float(end) if end not in (None, "") else None
            interval = float(interval)
            seconds = float(seconds) if mp4 else 30.0
        except (ValueError, TypeError) as error:
            raise ValueError("请填写有效的时间、抽帧间隔和视频时长。") from error
        if not all(math.isfinite(value) for value in (start, stop, interval, seconds) if value is not None):
            raise ValueError("时间和间隔须为有限数值。")
        if start is not None and stop is not None and start > stop:
            raise ValueError("起始时间须小于或等于结束时间。")
        if interval <= 0 or seconds <= 0:
            raise ValueError("抽帧间隔和视频时长须大于 0。")
        return cls(start, stop, interval, seconds, pdb, mp4)


def next_directory(root):
    for number in count(1):
        folder = root / ("9-animation" if number == 1 else f"9-animation-{number}")
        try:
            folder.mkdir()
        except FileExistsError:
            continue
        return folder


def record_frames(pdb, expected_atoms):
    times = []
    frame_time = None
    count_atoms = 0
    in_frame = False
    with pdb.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            if line.startswith("TITLE") and (match := FRAME_TIME.search(line)):
                frame_time = float(match[1])
            elif line.startswith("MODEL"):
                in_frame = True
            elif in_frame and line.startswith(("ATOM  ", "HETATM")):
                count_atoms += 1
            elif in_frame and line.startswith("ENDMDL"):
                if count_atoms != expected_atoms or frame_time is None or not math.isfinite(frame_time):
                    raise ValueError("导出的 PDB 帧缺少有效时间或原子数与选组不一致。")
                times.append(frame_time)
                frame_time, count_atoms, in_frame = None, 0, False
    if not times or in_frame or any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError("导出的 PDB 没有完整且顺序正确的轨迹帧。")
    return times


def prepare_movie_frames(workflow, work, request, result):
    kind = ComplexAnalysis if workflow.settings.has_ligand else TrajectoryAnalysis
    analysis = kind(workflow, work, {"selection": []})
    if not analysis.tpr.is_file() or not analysis.tpr.stat().st_size:
        raise ValueError("生产阶段缺少可用的 md.tpr。")
    if analysis.source is None:
        raise ValueError("生产阶段缺少包含全体系坐标的 XTC 或 TRR。")
    result.update(source_tpr=analysis.tpr.name, source_trajectory=analysis.source.name)

    times = frame_times(workflow, analysis.relative(analysis.source), analysis.relative(analysis.tpr), work=work)
    begin = times[0] if request.begin is None else request.begin
    end = times[-1] if request.end is None else request.end
    available = [time for time in times if begin - 1e-6 <= time <= end + 1e-6]
    if not available:
        raise ValueError(f"指定时间范围内没有已保存的轨迹帧（有效范围 {times[0]:g}–{times[-1]:g} ps）。")
    interval = analysis.sample_period(request.interval)
    whole_trajectory = available[0] == times[0] and available[-1] == times[-1]
    if whole_trajectory and len(available) > 1 and interval > times[-1] - times[0]:
        interval = analysis.sample_period(0)
    result["stage"] = "准备动画轨迹"
    analysis.prepare_index(False)
    analysis.prepare_trajectory()
    result["stage"] = "抽取构象帧"
    group = "SOLU" if workflow.settings.has_ligand else "Protein"
    groups = read_ndx(analysis.analysis_index, {group, "MOL", STRUCTURAL_ION_GROUP})
    atoms = groups.get(group, ())
    if not atoms or len(atoms) > 99999:
        raise ValueError("导出组选区为空或超过多帧 PDB 的 99,999 原子上限。")
    path = work / "snapshots.pdb"
    analysis.command("trjconv", "-s", analysis.relative(analysis.analysis_tpr), "-n", analysis.analysis_index.name,
                     "-f", analysis.trajectory_file, "-o", path.name, "-b", f"{available[0]:.12g}",
                     "-e", f"{available[-1]:.12g}", "-dt", f"{interval:.12g}", stdin=f"{group}\n",
                     step=("抽取构象帧", "按时间范围和保存间隔生成多帧 PDB。"))
    frames = record_frames(path, len(atoms))
    positions = {atom: i for i, atom in enumerate(atoms, 1)}
    roles = {label: [positions[atom] for atom in groups.get(name, ())]
             for label, name in (("ligand", "MOL"), ("ions", STRUCTURAL_ION_GROUP))}
    result.update(group=group, atom_count=len(atoms), frame_times_ps=frames, frames=len(frames),
                  interval_requested_ps=request.interval, interval_selected_ps=interval,
                  ligand_atoms=len(roles["ligand"]), structural_ions=len(roles["ions"]))
    return path, roles


def movie_command(args, work, log_path, emit, *, frame_count=0):
    with log_path.open("a", encoding="utf-8") as log:
        log.write("$ " + subprocess.list2cmdline(map(str, args)) + "\n")
        log.flush()
        with subprocess.Popen(args, cwd=work, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, encoding="utf-8", errors="replace",
                              creationflags=subprocess.CREATE_NO_WINDOW) as process:
            for line in process.stdout:
                log.write(line)
                if frame_count and line.startswith("FRAME "):
                    emit("step", 10 + 80 * int(line.split()[1]) // frame_count)
            if process.wait():
                raise RuntimeError(f"{Path(args[0]).name} 返回错误码 {process.returncode}。请查看 animation.log。")


def publish_file(source, destination):
    temporary = destination.with_suffix(destination.suffix + ".tmp")
    try:
        shutil.copyfile(source, temporary)
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)


def encode_movie(work, path, roles, request, result, directory, emit):
    result["stage"] = "检查视频帧和工具"
    if result["frames"] < 2:
        raise ValueError("MP4 至少需要两帧，请扩大时间范围或缩短抽帧间隔。")
    if not PYMOL_PYTHON.is_file():
        raise ValueError("找不到内置 PyMOL。")
    if not FFMPEG.is_file():
        raise ValueError("找不到内置 FFmpeg。")
    roles_file = work / "roles.json"
    roles_file.write_text(json.dumps(roles), encoding="ascii")
    log_path = directory / "animation.log"
    result["stage"] = "PyMOL 渲染"
    emit("substep", ("渲染动画帧", "PyMOL 使用固定视角渲染抽取的构象。"))
    movie_command([str(PYMOL_PYTHON), "-B", "-X", "utf8", str(Path(__file__).with_name("render_trajectory_movie.py")),
                   path.name, roles_file.name, str(result["frames"])],
                  work, log_path, emit, frame_count=result["frames"])
    if len(list(work.glob("frame-*.png"))) != result["frames"]:
        raise RuntimeError("PyMOL 输出的图像数与 PDB 帧数不一致。")
    result["stage"] = "FFmpeg 编码"
    emit("substep", ("编码 MP4", "FFmpeg 正在生成 H.264 视频。"))
    fps = result["frames"] / request.seconds
    rates = ["-r", "24"] if fps < 24 else []
    movie_command([str(FFMPEG), "-nostdin", "-hide_banner", "-loglevel", "error", "-framerate", f"{fps:.10g}",
                   "-i", "frame-%06d.png", *rates, "-c:v", "libx264", "-pix_fmt", "yuv420p",
                   "-movflags", "+faststart", "encoded.mp4"], work, log_path, emit)
    video = work / "encoded.mp4"
    if not video.is_file() or not video.stat().st_size:
        raise RuntimeError("FFmpeg 没有输出有效的 MP4。")
    result["stage"] = "保存 MP4"
    publish_file(video, directory / "animation.mp4")
    result["outputs"]["mp4"] = "animation.mp4"
    result["video_seconds"] = request.seconds


def export_animation(root, request, emit):
    root = Path(root).resolve()
    with project_lock(root):
        data = read_project(root)
        production = data["phases"].get("md", {})
        if not production.get("done"):
            raise ValueError("请先完成生产模拟。")
        recorded_folder(root, production)
        directory = next_directory(root)
        workflow = Workflow(root, emit)
        workflow.data = data
        workflow.command_phase = "animation"
        workflow.command_log = directory / "animation.log"
        result = {"state": "error", "stage": "读取生产轨迹", "outputs": {}}
        try:
            settings = data["settings"]
            workflow.settings = Settings(**{**settings, "gmx": find_engine(settings["gmx"])})
            # Keep GROMACS paths relative to files on the project drive.
            with tempfile.TemporaryDirectory(prefix=".animation-", dir=root) as temporary:
                work = Path(temporary)
                emit("substep", ("读取生产轨迹", "读取配套坐标、时间和原子索引。"))
                path, roles = prepare_movie_frames(workflow, work, request, result)
                if request.pdb:
                    result["stage"] = "保存多帧 PDB"
                    name = "complex-snapshots.pdb" if workflow.settings.has_ligand else "protein-snapshots.pdb"
                    publish_file(path, directory / name)
                    result["outputs"]["pdb"] = name
                if request.mp4:
                    result["stage"] = "生成 MP4"
                    encode_movie(work, path, roles, request, result, directory, emit)
            result["state"] = "complete"
            result.pop("stage")
            emit("step", 100)
        except (OSError, RuntimeError, ValueError, KeyError) as error:
            result.update(state="partial" if result["outputs"] else "error", error=str(error))
            emit("log", f'{result["stage"]}失败 · {error}')
        write_json(directory / "animation.json", result)
        return directory, result
