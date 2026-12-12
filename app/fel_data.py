"""XVG input and time pairing for FEL."""

from bisect import bisect_left
from dataclasses import dataclass
from decimal import Decimal, DecimalException
from pathlib import Path
import re

from mmpbsa_inputs import recorded_folder
from pdb_input import pdb_chain_preview
from trajectory_analysis import COMPLEX_SCOPES
from workflow import Settings, input_directory, read_project


UNITS = {"ps": Decimal(1), "ns": Decimal(1000)}
TIME_TOLERANCE_PS = Decimal("0.01")
XAXIS = re.compile(r'@\s*xaxis\s+label\s+"([^"]*)"', re.I)
TIME_UNIT = re.compile(r"\b(ps|ns)\b", re.I)
ANALYSIS_DIRECTORY = re.compile(r"7-analysis(?:-[1-9]\d*)?")
SCOPES = {
    "protein": "全蛋白", **{scope: caption for scope, (caption, _) in COMPLEX_SCOPES.items() if scope != "protein"},
}


@dataclass(frozen=True)
class FelInput:
    source: str
    files: tuple[Path, ...] = ()
    units: tuple[str, ...] = ()
    project: Path | None = None
    scope: str = ""
    allow_unmatched: bool = False


@dataclass(frozen=True)
class Series:
    unit: str
    rows: tuple


@dataclass(frozen=True)
class PreparedData:
    unit: str
    rows: tuple
    input_counts: tuple[int, ...]

    @property
    def times_ps(self):
        return tuple(float(self.rows[i][0] * UNITS[self.unit]) for i in (0, -1))

    @property
    def unmatched(self):
        return tuple(count - len(self.rows) for count in self.input_counts)

    @property
    def summary(self):
        if not self.rows:
            return "没有可配对的时间点。请检查各文件的时间单位和采样范围。"
        start, end = self.times_ps
        description = f"{len(self.rows):,} 帧 · {start:g}–{end:g} ps · 输出时间单位 {self.unit}"
        if len(self.input_counts) == 2:
            a, b = self.unmatched
            description += f" · 未匹配 RMSD {a:,}，RG {b:,}"
        return description

    def validate(self, allow_unmatched):
        if len(self.rows) < 2:
            raise ValueError("有效共同帧不足两帧。请检查时间单位、采样间隔和时间范围。")
        if any(self.unmatched) and not allow_unmatched:
            raise ValueError(f"{self.summary}。请核对文件，或明确选择「有未匹配帧时仅使用共同帧」。")
        if any(len({row[column] for row in self.rows}) < 2 for column in (1, 2)):
            raise ValueError("RMSD 或 RG 在共同帧中保持不变，无法生成二维自由能网格。")

    def save(self, path):
        with path.open("w", encoding="ascii", newline="\n") as stream:
            for row in self.rows:
                stream.write("\t".join(format(value, "f") for value in row) + "\n")


def read_series(path, override, kind):
    unit, rows = None, []
    expected = {"rmsd": {2}, "rg": {2, 5}, "combined": {3}}[kind]
    with path.open(encoding="utf-8-sig", errors="replace") as stream:
        for line_number, raw in enumerate(stream, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("@"):
                if (label := XAXIS.search(line)) and (match := TIME_UNIT.search(label[1])):
                    unit = match[0].lower()
                continue
            if line.startswith("&"):
                raise ValueError(f"{path.name} 含多个 XVG 数据集，请先选出所需的一组。")
            fields = line.split()
            if len(fields) not in expected:
                counts = " 或 ".join(map(str, sorted(expected)))
                raise ValueError(f"{path.name} 第 {line_number} 行应为 {counts} 列。")
            try:
                row = tuple(Decimal(field) for field in fields[:3 if kind == "combined" else 2])
                if not all(value.is_finite() and abs(value) <= Decimal("1E12") for value in row):
                    raise ValueError
                if any(value < 0 for value in row[1:]):
                    raise ValueError
            except (DecimalException, ValueError) as error:
                raise ValueError(f"{path.name} 第 {line_number} 行包含无效时间或距离。") from error
            if rows and row[0] <= rows[-1][0]:
                raise ValueError(f"{path.name} 的时间须严格递增，第 {line_number} 行重复或乱序。")
            rows.append(row)
    chosen = unit if override == "auto" else override
    if chosen not in UNITS:
        raise ValueError(f"{path.name} 缺少可识别的时间单位，请选择 ps 或 ns。")
    if unit and override != "auto" and override != unit:
        raise ValueError(f"{path.name} 表头时间单位为 {unit}，与选择的 {override} 不符。")
    if not rows:
        raise ValueError(f"{path.name} 没有可用数值。")
    return Series(chosen, tuple(rows))


def quarter_gap(times, index):
    intervals = [times[j+1] - times[j] for j in (index-1, index) if 0 <= j < len(times)-1]
    return min(intervals) / 4 if intervals else TIME_TOLERANCE_PS


def pair_series(rmsd, rg):
    left = [row[0] * UNITS[rmsd.unit] for row in rmsd.rows]
    right = [row[0] * UNITS[rg.unit] for row in rg.rows]
    pairs = []
    previous = -1
    for index, time in enumerate(left):
        position = bisect_left(right, time, lo=previous+1)
        for candidate in sorted((j for j in (position-1, position) if previous < j < len(right)),
                                key=lambda j: abs(time - right[j])):
            limit = min(TIME_TOLERANCE_PS, quarter_gap(left, index), quarter_gap(right, candidate))
            if abs(time-right[candidate]) <= limit:
                pairs.append((*rmsd.rows[index], rg.rows[candidate][1]))
                previous = candidate
                break
    return PreparedData(rmsd.unit, tuple(pairs), (len(left), len(right)))


def imported_data(source):
    if source.source == "combined":
        combined = read_series(source.files[0], source.units[0], "combined")
        return PreparedData(combined.unit, combined.rows, (len(combined.rows),))
    rmsd = read_series(source.files[0], source.units[0], "rmsd")
    rg = read_series(source.files[1], source.units[1], "rg")
    return pair_series(rmsd, rg)


def curve_names(has_ligand, scope):
    return f"rmsd_{scope}", ("gyrate" if scope == "protein" and not has_ligand else f"gyrate_{scope}")


def project_sources(project):
    data = read_project(project)
    settings = Settings(**data["settings"])
    md = data["phases"].get("md", {})
    active = data["phases"].get("analysis", {})
    runs = []
    if active.get("done"):
        try:
            runs.append(recorded_folder(project, active))
        except ValueError:
            pass
    historical = sorted((path for path in project.iterdir() if path.is_dir() and ANALYSIS_DIRECTORY.fullmatch(path.name)),
                        key=lambda path: int(path.name.split("-")[2]) if len(path.name.split("-")) == 3 else 1,
                        reverse=True)
    runs.extend(path for path in historical if path not in runs)
    candidates = {}
    scope_order = ("protein", "a", "b", "c", "ab", "ligand", "complex") if settings.has_ligand else ("protein", "a", "b")
    for run in runs:
        for scope in scope_order:
            paths = tuple(run / (stem + ".xvg") for stem in curve_names(settings.has_ligand, scope))
            if all(path.is_file() for path in paths):
                candidates[f"{run.name} · {SCOPES[scope]}"] = FelInput(
                    "project", paths, ("auto", "auto"), project, scope,
                )

    calculate = {}
    if md.get("done"):
        try:
            production = recorded_folder(project, md)
        except ValueError:
            return candidates, calculate
        if (production / "md.tpr").is_file() and any((production / name).is_file() for name in ("md.xtc", "md.trr")):
            inputs = input_directory(project, data)
            chain_count = len(data.get("chain_map") or pdb_chain_preview(inputs / "protein.pdb"))
            scopes = ["protein"]
            scope_groups = {"a": "Protein_chain_A", "b": "Protein_chain_B", "c": "Protein_chain_C", "ab": "Protein_AB"}
            chains = data["phases"].get("analysis", {}).get("chains", {})
            for scope, minimum in (("a", 1 if settings.has_ligand else 2), ("b", 2), ("c", 3), ("ab", 2)):
                if scope in scope_order and (scope_groups[scope] in chains or scope in chains or chain_count >= minimum):
                    scopes.append(scope)
            if settings.has_ligand:
                scopes.extend(("ligand", "complex"))
            for scope in scopes:
                calculate[SCOPES[scope]] = FelInput("trajectory", project=project, scope=scope)
    return candidates, calculate

