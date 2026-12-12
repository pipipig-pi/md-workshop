"""Resolve the coordinates, topology and index used by a Windows MM/PBSA run."""

from dataclasses import dataclass
from itertools import count
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
from types import SimpleNamespace
import json

from command_parameters import windows_arguments
from ligand_workflow import simulation_index
from mdp import read_mdp
from molecular_tools import TOOLS
from run_commands import read_commands
from trajectory_analysis import (CHAIN_GROUPS, LEGACY_CHAIN_GROUPS, append_ndx, index_groups, protein_atoms, read_ndx)
from workflow import analysis_settings, find_engine, read_project


BUNDLED_GIT = TOOLS / "git"
BUNDLED_BASH = BUNDLED_GIT / "usr" / "bin" / "bash.exe"
BASH_RUNTIME_FILES = ("bash.exe", "sh.exe", "awk.exe", "cygpath.exe", "grep.exe", "wc.exe", "rm.exe", "msys-2.0.dll")
BUNDLED_APBS = TOOLS / "apbs" / "bin" / "apbs.exe"
BUNDLED_APBS_LABEL = "内置 APBS 3.4.0（32 位）"
APBS_DLLS = (
    "python39.dll", "vcruntime140.dll", "libamd.dll", "libcamd.dll", "libccolamd.dll",
    "libcholmod.dll", "libcolamd.dll", "libgcc_s_dw2-1.dll", "libgfortran-5.dll",
    "liblapack.dll", "libquadmath-0.dll", "libumfpack.dll", "libwinpthread-1.dll", "openblas.dll",
)
RUN_DIRECTORY = re.compile(r"8-mmpbsa(?:-([2-9]|[1-9]\d+))?\Z")
PHASE_DIRECTORY = re.compile(r"7-analysis(?:-\d+)?\Z")
GROUP_SELECTION = re.compile(r"Selected\s+\d+:\s*'([^']+)'")
TOOL_WRAPPER = """#!/usr/bin/env bash
set -e
gmx_dir=$(cygpath -u "${WB_GMX%/*}")
apbs_dir=$(cygpath -u "${WB_APBS%/*}")
export PATH="$gmx_dir:$apbs_dir:$PATH"
program=$1
shift
case "$program" in
  gmx) exec "$WB_GMX" "$@" ;;
  apbs) exec "$WB_APBS" "$@" ;;
esac
exit 2
"""
FLOAT = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"


class InputMismatchError(ValueError):
    pass


@dataclass(frozen=True)
class InputSet:
    trajectory: Path
    tpr: Path
    index: Path | None
    source: str
    protein_only: bool = False

    def files(self):
        return (self.trajectory, self.tpr, *((self.index,) if self.index else ()))


@dataclass(frozen=True)
class Tools:
    bash: Path
    gmx: Path
    apbs: Path
    bash_source: str

    @classmethod
    def resolve(cls, engine, bash=None, apbs=None):
        def executable(value, name, defaults):
            if value:
                path = Path(value).expanduser()
                paths = (path / name, path / "bin" / name) if path.is_dir() else (path,)
            else:
                paths = defaults
            for candidate in paths:
                if candidate.is_file() and candidate.suffix.lower() == ".exe":
                    return candidate.resolve()
            raise ValueError(f"找不到 {name}。请选择工具的 Windows 可执行文件。")

        bash, bash_source = resolve_bash(bash)
        if apbs:
            apbs = executable(apbs, "apbs.exe", ())
        else:
            for filename in (BUNDLED_APBS.name, *APBS_DLLS):
                if not (BUNDLED_APBS.parent / filename).is_file():
                    raise ValueError(f"内置 APBS 缺少 {filename}。请恢复 tools\\apbs 或选择其他 APBS。")
            apbs = BUNDLED_APBS.resolve()
        return cls(bash, Path(find_engine(engine)), apbs, bash_source)


def bash_runtime(bash):
    root = bash.parent.parent
    return bash.parent if root.name.casefold() == "usr" else root / "usr" / "bin"


def resolve_bash(requested=None):
    if requested:
        path = Path(requested).expanduser()
        bash = path / "bin" / "bash.exe" if path.is_dir() else path
        if bash.name.casefold() != "bash.exe" or not bash.is_file():
            raise ValueError("找不到所选 bash.exe。请选择 Git for Windows 的 bin/bash.exe。")
        runtime = bash_runtime(bash)
        missing = [name for name in BASH_RUNTIME_FILES if not (runtime / name).is_file()]
        if missing:
            raise ValueError(f"所选 Git Bash 缺少 {', '.join(missing)}。请选择完整的 Git for Windows。")
        return bash.resolve(), "手动选择"

    files = tuple(f"usr/bin/{name}" for name in BASH_RUNTIME_FILES)
    missing = [name for name in files if not (BUNDLED_GIT / name).is_file()]
    if not missing:
        return BUNDLED_BASH.resolve(), "内置"

    roots = [Path(os.environ[key]) / "Git" for key in ("ProgramW6432", "ProgramFiles", "ProgramFiles(x86)")
             if os.environ.get(key)]
    if local := os.environ.get("LOCALAPPDATA"):
        roots.append(Path(local) / "Programs" / "Git")
    for root in roots:
        bash = root / "bin" / "bash.exe"
        if bash.is_file() and all((root / name).is_file() for name in files):
            return bash.resolve(), "系统安装"
    raise ValueError(f"内置 Git Bash 缺少 {', '.join(missing)}。请恢复 tools\\git 或选择完整的 Git for Windows。")


class ToolRun:
    def __init__(self, tools, work, log=None, emit=None):
        self.tools, self.work, self.log, self.emit = tools, work, log, emit
        self.env = {key: value for key, value in os.environ.items()
                    if key not in {"BASH_ENV", "ENV"} and not key.startswith("BASH_FUNC_")}
        self.env["PATH"] = os.pathsep.join((str(bash_runtime(tools.bash)), self.env.get("PATH", os.defpath)))
        self.env.update(WB_GMX=tools.gmx.as_posix(), WB_APBS=tools.apbs.as_posix(),
                        LC_ALL="C", MSYS2_ARG_CONV_EXCL="*", OMP_NUM_THREADS="1")
        (work / "run-tool.bash").write_text(TOOL_WRAPPER, encoding="ascii", newline="\n")

    def call(self, *args, stdin=None, env=None, label=None, success=(0,)):
        command = [str(self.tools.bash), "--noprofile", "--norc", *map(str, args)]
        line = subprocess.list2cmdline(command)
        if self.emit:
            self.emit("log", f"$ {line}")
        capture = []
        with subprocess.Popen(command, cwd=self.work, env={**self.env, **(env or {})},
                              stdin=subprocess.PIPE if stdin is not None else subprocess.DEVNULL,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8", errors="replace",
                              creationflags=subprocess.CREATE_NO_WINDOW) as process:
            if stdin is not None:
                process.stdin.write(stdin)
                process.stdin.close()
            for line_out in process.stdout:
                capture.append(line_out)
                if self.log:
                    self.log.write(line_out)
                if self.emit and (frame := re.match(r"\s*>> Frame\s+(\d+)/(\d+):.*Estimated Time", line_out)):
                    self.emit("log", line_out.strip())
                    self.emit("step", round(100 * int(frame[1]) / int(frame[2])))
            status = process.wait()
        if self.log:
            self.log.write(f"\n[退出状态 {status}] {line}\n")
            self.log.flush()
        output = "".join(capture)
        if status not in success or "!!! ERROR !!!" in output:
            lines = [line for line in output.splitlines() if line.strip()]
            raise ValueError(f"{label or args[0]}失败（退出状态 {status}）。\n" + "\n".join(lines[-10:]))
        return output

    def command(self, work, *args, stdin=None, **kwargs):
        return self.call("run-tool.bash", "gmx", *args, stdin=stdin, label=f"GROMACS {args[0]}")

    def versions(self):
        bash = re.search(r"^GNU bash, version .+", self.call("--version", label="Git Bash"), re.M)
        awk = re.search(r"^GNU Awk .+", self.call("-c", "awk --version", label="GNU AWK"), re.M)
        gmx = self.command(self.work, "--version")
        # APBS 3.4.0 on Windows reports a version banner with status 13.
        apbs = self.call("run-tool.bash", "apbs", "--version", label="Windows APBS", success=(0, 13))
        gm = re.search(r"GROMACS version:\s*(.+)", gmx)
        pb = re.search(r"Version APBS\s+(\S+)", apbs, re.I)
        if not all((bash, awk, gm, pb)):
            raise ValueError("无法验证 Git Bash、GNU AWK、Windows GROMACS 或 Windows APBS 的版本。")
        return {"Git Bash": bash[0].strip(), "GNU AWK": awk[0].strip(), "GROMACS": gm[1].strip(), "APBS": pb[1]}


def latest_run(root):
    paths = [(int(match[1] or 1), path) for path in root.iterdir()
             if path.is_dir() and (match := RUN_DIRECTORY.fullmatch(path.name))]
    return max(paths, default=(0, None))[1]


def allocate_run(root):
    for number in count(1):
        path = root / ("8-mmpbsa" if number == 1 else f"8-mmpbsa-{number}")
        try:
            path.mkdir()
        except FileExistsError:
            continue
        return path


def recorded_folder(root, entry):
    value = entry.get("folder", "")
    if not value or Path(value).name != value:
        raise ValueError("项目记录的阶段目录无效。")
    folder = root / value
    if not folder.is_dir():
        raise ValueError(f"项目缺少阶段目录 {value}。")
    return folder


def legacy_records(root):
    log = root / "workflow.log"
    if not log.is_file():
        return []
    records, entry = [], None
    with log.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            if line.startswith("$ "):
                entry = None
                if re.search(r"\b(?:make_ndx|trjconv|convert-tpr|mdrun)\s", line):
                    entry = {"command": line[2:].strip(), "groups": []}
                    records.append(entry)
            elif entry and line.startswith("Working dir:"):
                entry["directory"] = line.partition(":")[2].strip()
            elif entry and (match := GROUP_SELECTION.search(line)):
                entry["groups"].append(match[1])
    return records


def stage_records(folder, history):
    records = read_commands(folder / "commands.jsonl")
    if not records:
        # Legacy logs carry the tool-reported working directory and output group.
        records = [record for record in history if Path(record.get("directory", "")).name == folder.name]
    for record in records:
        try:
            args = windows_arguments(record["command"])
            options = {arg: args[i + 1] for i, arg in enumerate(args[:-1])
                       if arg in {"-s", "-f", "-n", "-o", "-x", "-deffnm"}}
            groups = record.get("groups") or record.get("stdin", "").split()
            if len(args) >= 2:
                yield args[1], {key: (folder / value).resolve() for key, value in options.items()}, groups
        except ValueError:
            continue


def discover(root):
    root = root.resolve()
    data = read_project(root)
    phases = data.get("phases", {})
    if not phases.get("md", {}).get("done"):
        raise ValueError("完成生产模拟后可运行 MM/PBSA。")
    md = recorded_folder(root, phases["md"])
    history = legacy_records(root)
    tpr, xtc = md / "md.tpr", md / "md.xtc"
    if not tpr.is_file():
        raise ValueError(f"生产目录缺少 {tpr.name}。")
    if not xtc.is_file():
        raise ValueError(f"{md.name} 缺少生产轨迹 md.xtc。")
    mdp = read_mdp(md / "mdout.mdp") or read_mdp(md / "md.mdp") or {}
    if mdp.get("compressed-x-grps", "").strip().casefold() not in {"", "system"}:
        raise ValueError(f"{md.name}/md.xtc 只保存了部分原子，MM/PBSA 需要全体系生产轨迹。")

    folders = {path for path in root.iterdir() if path.is_dir() and PHASE_DIRECTORY.fullmatch(path.name)}
    entry = phases.get("analysis", {})
    current = root / entry["folder"] if entry.get("folder") and Path(entry["folder"]).name == entry["folder"] else None
    if current and current.is_dir():
        folders.add(current)
    fallback_index = None
    for folder in sorted(folders, key=lambda path: (path != current, -path.stat().st_mtime_ns)):
        records = list(stage_records(folder, history))
        index = next((args["-o"] for tool, args, _ in reversed(records)
                      if tool == "make_ndx" and args.get("-f") == tpr and args.get("-o")
                      and args["-o"].suffix.lower() == ".ndx" and args["-o"].is_file()
                      and args["-o"].parent == folder and args["-o"].name != "default-index.ndx"), None)
        if index is not None:
            fallback_index = index
            break
    raw = InputSet(xtc, tpr, fallback_index, f"{md.name} · md.xtc · 使用已有索引")
    regenerate = InputSet(xtc, tpr, None, f"{md.name} · md.xtc · 重建索引")
    return data, [raw, regenerate] if fallback_index else [regenerate]


def file_signature(path):
    info = path.stat()
    return info.st_size, info.st_mtime_ns


def stage_file(source, target):
    try:
        os.link(source, target)
    except OSError:
        shutil.copyfile(source, target)


def frame_times(run, trajectory, tpr, *, work=None):
    work = run.work if work is None else work
    clock = work / "clock.ndx"
    clock.write_text("[ Clock ]\n1\n", encoding="ascii")
    run.command(work, "traj", "-f", trajectory, "-s", tpr, "-n", clock.name,
                "-ox", "clock.xvg", "-xvg", "none", "-tu", "ps", stdin="Clock\n")
    output = work / "clock.xvg"
    times = tuple(float(line.split()[0]) for line in output.read_text(encoding="ascii").splitlines()
                  if line.strip() and not line.startswith(("#", "@")))
    if not times or any(not math.isfinite(t) for t in times) or any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError("轨迹缺少坐标时间戳或时间戳重复、逆序。")
    return times


def sampling(times, begin, end, interval):
    try:
        begin = times[0] if begin in (None, "") else float(begin)
        end = times[-1] if end in (None, "") else float(end)
        interval = float(interval)
    except (TypeError, ValueError) as error:
        raise ValueError("请填写有效的起点、终点和采样间隔（ps）。") from error
    if not all(map(math.isfinite, (begin, end, interval))) or interval <= 0 or begin > end:
        raise ValueError("采样间隔须为正数，起点须小于或等于终点。")
    if begin < times[0] or end > times[-1]:
        raise ValueError(f"时间窗口超出轨迹范围 {times[0]:g}–{times[-1]:g} ps。")
    window = [t for t in times if begin <= t <= end]
    if not window:
        raise ValueError("时间窗口内没有已保存的轨迹帧。")
    first = window[0]
    sampled = [t for t in window if abs(t - first - round((t - first) / interval) * interval)
               <= max(1e-5, interval * 1e-6)]
    return begin, end, interval, sampled


class IndexWorkflow:
    def __init__(self, run):
        self.run = run
        self.settings = SimpleNamespace(gmx=str(run.tools.gmx))
        self.command_phase = "analysis"

    def command(self, *args, **kwargs):
        return self.run.command(*args, **kwargs)


@dataclass(frozen=True)
class Inspection:
    files: InputSet
    versions: dict
    signatures: tuple
    atoms: int
    times: tuple
    groups: dict
    ions: dict

    def default_groups(self):
        if "MOL" in self.groups:
            return ("Protein",), ("MOL",)
        def chain(scope, old):
            return tuple(name for name in (CHAIN_GROUPS[scope], old) if name in self.groups)[:1]
        return chain("a", "PROA"), chain("b", "PROB")

    def selections(self, receptor, partner, assignments):
        used_ions = set(assignments) - self.ions.keys()
        if used_ions or any(side not in {"receptor", "partner", "omit"} for side in assignments.values()):
            raise ValueError("结构离子选择与当前 TPR 不一致。")
        selections = []
        for groups, side in ((receptor, "receptor"), (partner, "partner")):
            if unknown := set(groups) - self.groups.keys():
                raise ValueError(f"索引缺少分组 {', '.join(sorted(unknown))}。")
            atoms = set().union(*(self.groups[name] for name in groups))
            atoms.update(number for number, owner in assignments.items() if owner == side)
            if not atoms:
                raise ValueError("请分别选择非空的受体和结合伙伴。")
            selections.append(atoms)
        if overlap := selections[0] & selections[1]:
            example = ", ".join(str(i) for i in sorted(overlap)[:5])
            raise ValueError(f"受体与结合伙伴重叠 {len(overlap):,} 个原子（例如 {example}）。")
        return tuple(map(sorted, selections))


def inspect_input(root, data, files, run):
    before = tuple(file_signature(path) for path in files.files())
    versions = run.versions()
    work = run.work
    trajectory = files.trajectory.as_posix()
    if not trajectory.isascii():
        # Retain a short local name for Windows builds with ANSI path handling.
        trajectory = "input" + files.trajectory.suffix.lower()
        stage_file(files.trajectory, work / trajectory)
    stage_file(files.tpr, work / "input.tpr")
    check = run.command(work, "check", "-f", trajectory)
    count_match = re.search(r"# Atoms\s+(\d+)", check)
    if not count_match:
        raise ValueError("无法核对轨迹的原子数。")
    atoms = int(count_match[1])
    path = work / "base.ndx"
    run.command(work, "make_ndx", "-f", "input.tpr", "-o", path.name, stdin="q\n")
    base = read_ndx(path, {"System", "Protein", "Water", "Ion"})
    if len(base.get("System", ())) != atoms:
        raise InputMismatchError(f"轨迹有 {atoms:,} 个原子，与 TPR 的 System 组不配套。")
    times = frame_times(run, trajectory, "input.tpr")
    protein = set(base.get("Protein", ()))
    config = analysis_settings(root, data)["index"]
    mode = data["settings"]["mode"]
    components = {}
    ions = {}
    ligand = set()
    if mode in {"ligand", "ligand_ions"}:
        setup = recorded_folder(root, data["phases"]["setup"])
        components = json.loads((setup / "components.json").read_text(encoding="utf-8"))
        ions = {item["atom"]: item["name"] for item in components.get("structural_ions", ())}
        first = components["protein_count"] + len(ions) + 1
        ligand = set(range(first, first + components["ligand_count"]))
        if protein != set(range(1, components["protein_count"] + 1)) or (set(ions) | ligand) & protein:
            raise ValueError("受体、配体或结构离子的编号与生产 TPR 不一致。")

    if files.index:
        groups = read_ndx(files.index, None)
        if groups.get("System") != base["System"]:
            raise InputMismatchError("索引的 System 原子顺序与 TPR 不一致。")
        if any(number < 1 or number > atoms for group in groups.values() for number in group):
            raise InputMismatchError("索引含有超出轨迹及 TPR 范围的原子编号。")
        if "Protein" not in groups or set(groups["Protein"]) != protein:
            raise InputMismatchError("索引的 Protein 原子编号与 TPR 不一致。")
        if ligand and set(groups.get("MOL", ())) != ligand:
            raise InputMismatchError("索引的 MOL 原子编号与生产配体不一致。")
        if ions and set(groups.get("STRUCT_IONS", ())) != ions.keys():
            raise InputMismatchError("索引的结构离子原子编号与生产 TPR 不一致。")
    elif ligand:
        groups, _ = simulation_index(IndexWorkflow(run), work, work / "input.tpr",
                                     work / "generated.ndx", **components)
    else:
        groups = read_ndx(path, None)
        if protein:
            records = protein_atoms(str(run.tools.gmx), work / "input.tpr", protein)
            try:
                groups.update(index_groups(config, records, protein))
            except ValueError:
                if config.get("mode") in {"manual", "import"}:
                    raise

    # Accept both generations of chain names, preferring the current name when
    # the same group is present under both names.
    for old, name in LEGACY_CHAIN_GROUPS.items():
        if old in groups and name not in groups:
            groups[name] = groups.pop(old)
    allowed = protein | ligand
    usable = {}
    for name, numbers in groups.items():
        selected = frozenset(numbers)
        if selected and selected <= allowed and not name.startswith("STRUCT_") and name != "System":
            usable[name] = selected
    if before != tuple(file_signature(path) for path in files.files()):
        raise ValueError("检查期间项目输入发生变化，请重新读取。")
    return Inspection(files, versions, before, atoms, times, usable, ions)
