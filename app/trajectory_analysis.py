from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass

from custom_analysis import TITLE as CUSTOM_ANALYSIS_TITLE, custom_arguments, saved_custom
import csv
import math
import os
from pathlib import Path
import re
import subprocess

from command_parameters import SELECTION_INPUT_FLAGS
from mdp import Timing
from analysis_guide import CHAIN_DISTANCE_TITLE, CUSTOM_DISTANCE_TITLE, dssp_label
from report import write_report


@dataclass(frozen=True)
class Option:
    title: str
    description: str
    chain: bool = False
    default: bool = True


OPTIONS = {
    "rmsd_protein": Option("全蛋白 RMSD", "以能量最小化结构为参考，用全蛋白原子拟合并计算构象偏离。"),
    "rmsd_a": Option("A 链 RMSD", "用 A 链的全部原子拟合并计算相对于能量最小化结构的偏离。", True),
    "rmsd_b": Option("B 链 RMSD", "用 B 链的全部原子拟合并计算相对于能量最小化结构的偏离。", True),
    "rmsf_protein": Option("全蛋白 RMSF", "逐残基统计全蛋白原子的位置波动，导出结果含链和残基编号。"),
    "rmsf_a": Option("A 链 RMSF", "用 A 链原子计算逐残基位置波动。", True),
    "rmsf_b": Option("B 链 RMSF", "用 B 链原子计算逐残基位置波动。", True),
    "gyrate": Option("全蛋白回旋半径（RG）", "从全蛋白的质量分布查看整体紧凑程度。"),
    "gyrate_a": Option("A 链回旋半径（RG）", "查看 A 链的紧凑程度。", True),
    "gyrate_b": Option("B 链回旋半径（RG）", "查看 B 链的紧凑程度。", True),
    "hbond_ab": Option("A/B 链间氢键", "按距离和角度统计两条链之间的氢键数。", True),
    "dssp": Option("DSSP 二级结构", "识别每帧的螺旋、折叠等二级结构，并导出分类计数。"),
    "sasa": Option("全蛋白溶剂可及表面积", "计算整个蛋白暴露于溶剂的总面积。"),
    "sasa_a": Option("蛋白A链溶剂可及表面积", "从完整蛋白表面提取 A 链暴露面积，计入链间遮挡。", True),
    "sasa_b": Option("蛋白B链溶剂可及表面积", "从完整蛋白表面提取 B 链暴露面积，计入链间遮挡。", True),
    "sasa_hydrophobic": Option("计算疏水SASA", "计算完整蛋白表面上疏水残基的暴露面积。", default=False),
    "sasa_hydrophilic_a": Option("蛋白A链亲水SASA", "计算完整蛋白表面上 A 链亲水残基的暴露面积。", True, False),
    "sasa_hydrophilic_b": Option("蛋白B链亲水SASA", "计算完整蛋白表面上 B 链亲水残基的暴露面积。", True, False),
    "potential": Option("势能", "查看体系势能随时间的变化。"),
    "volume": Option("体积", "查看模拟盒体积随时间的变化。"),
    "kinetic": Option("动能", "查看粒子热运动对应的动能。"),
    "temperature": Option("温度", "查看体系温度围绕目标值的波动。"),
    "pressure": Option("压力", "查看体系压力随时间的变化。"),
    "total_energy": Option("总能量", "查看势能与动能之和。"),
    "ramachandran": Option("拉氏图", "用主链 φ 与 ψ 二面角的散点分布观察残基构象。"),
    "distance_ab": Option(CHAIN_DISTANCE_TITLE, "计算 A、B 两条链的质量加权中心之间的距离。", True),
    "rmsd": Option("骨架 RMSD", "将蛋白骨架对齐到生产初始结构，计算骨架原子的偏离。"),
    "rmsf": Option("Cα RMSF", "用每个残基的 Cα 原子计算位置波动。"),
    "hbond": Option("蛋白内部氢键", "统计全蛋白内部的氢键数，包括可能的链间氢键。"),
    "hbond_solvent": Option("蛋白质–溶剂氢键", "统计全蛋白与水分子之间的氢键数随时间的变化。", default=False),
}
DEFAULT_OPTIONS = tuple(key for key, item in OPTIONS.items() if item.default and not item.chain)
CHAIN_OPTIONS = tuple(key for key, item in OPTIONS.items() if item.default and item.chain)
CHAIN_GROUPS = {"a": "Protein_chain_A", "b": "Protein_chain_B"}
COMPLEX_CHAIN_GROUPS = {**CHAIN_GROUPS, "c": "Protein_chain_C"}
PROTEIN_AB_GROUP = "Protein_AB"
LEGACY_CHAIN_GROUPS = {
    "PROA": CHAIN_GROUPS["a"], "PROB": CHAIN_GROUPS["b"],
    "PROC": COMPLEX_CHAIN_GROUPS["c"], "AB": PROTEIN_AB_GROUP,
}
COMPLEX_SCOPES = {
    **{key: (f"{key.upper()} 链", group) for key, group in COMPLEX_CHAIN_GROUPS.items()},
    "ab": ("AB 复合体", PROTEIN_AB_GROUP), "protein": ("全蛋白", "Protein"),
    "ligand": ("配体", "MOL"), "complex": ("完整复合体", "SOLU"),
}
COMPLEX_METRICS = {
    "rmsd": ("RMSD", "以受体骨架对齐到生产起始结构，计算所选原子组的构象偏离。"),
    "rmsf": ("RMSF", "统计位置波动，蛋白按残基，配体按重原子。"),
    "gyrate": ("回旋半径（RG）", "查看所选原子组的紧凑程度。"),
    "sasa": ("SASA", "从完整复合体表面提取所选原子组的溶剂暴露面积。"),
}
COMPLEX_TARGETS = {f"{metric}_{scope}": (metric, scope)
                   for metric in COMPLEX_METRICS for scope in COMPLEX_SCOPES}
COMPLEX_OPTION_GROUPS = {title: tuple(key for key, (kind, _) in COMPLEX_TARGETS.items() if kind == metric)
                         for metric, (title, _) in COMPLEX_METRICS.items()}
COMPLEX_OPTIONS = {
    key: Option(f"{COMPLEX_SCOPES[scope][0]} {COMPLEX_METRICS[metric][0]}", COMPLEX_METRICS[metric][1], True,
                metric == "rmsd")
    for key, (metric, scope) in COMPLEX_TARGETS.items()
}
COMPLEX_OPTIONS.update({key: OPTIONS[key] for key in
                        ("hbond_ab", "hbond", "hbond_solvent", "dssp", "ramachandran", "sasa_hydrophobic",
                         "sasa_hydrophilic_a", "sasa_hydrophilic_b", "potential", "volume", "kinetic",
                         "temperature", "pressure", "total_energy", "distance_ab")})
COMPLEX_OPTIONS.update({
    "rmsf_ligand": Option("配体重原子 RMSF", "逐个统计当前配体选区内的重原子。", True, False),
    "rmsf_complex": Option("完整复合体 RMSF", "按拓扑残基统计蛋白、配体及结构离子的位置波动。", True, False),
    "rmsf_complex_ligand": Option("全配体重原子 RMSF", "逐个统计整个配体的重原子。", True, False),
    "sasa_hydrophilic_c": Option("蛋白C链亲水SASA", "查看 C 链亲水残基在完整复合体中的暴露面积。", True, False),
    "hbond_ligand": Option("蛋白-配体氢键", "统计受体与配体之间的氢键数。", True),
})
COMPLEX_OPTION_GROUPS["RMSF"] += ("rmsf_complex_ligand",)
for _chain in "abc":
    COMPLEX_OPTIONS[f"distance_{_chain}_ligand"] = Option(
        f"{_chain.upper()} 链到配体的距离", "计算该链与配体之间的最小重原子距离。", True, False)


def complex_option_applies(key, chain_count):
    if not chain_count:
        return True
    if key in {"hbond_ab", "distance_ab"}:
        return chain_count >= 2
    if key in COMPLEX_TARGETS:
        return chain_count >= {"b": 2, "ab": 2, "c": 3}.get(COMPLEX_TARGETS[key][1], 1)
    if key in {"sasa_hydrophilic_b", "distance_b_ligand"}:
        return chain_count >= 2
    if key in {"sasa_hydrophilic_c", "distance_c_ligand"}:
        return chain_count >= 3
    return True


ENERGY_TERMS = {
    "potential": ("Potential", "势能 (kJ/mol)"),
    "volume": ("Volume", "体积 (nm³)"),
    "kinetic": ("Kinetic-En", "动能 (kJ/mol)"),
    "temperature": ("Temperature", "温度 (K)"),
    "pressure": ("Pressure", "压力 (bar)"),
    "total_energy": ("Total-Energy", "总能量 (kJ/mol)"),
}
HYDROPHOBIC = "ALA VAL LEU ILE PHE TRP MET PRO"
HYDROPHILIC = "ARG ASN ASP CYS GLU GLN GLY HIS LYS SER THR TYR"
TIME_PS = "时间 (ps)"
RESIDUES = "残基编号"
RMSF_SCOPE_VERSION = 1
BLOCK = re.compile(r"molblock \(\d+\):")
BLOCK_TYPE = re.compile(r'moltype\s*=\s*(\d+)\s+"([^"]+)"')
TYPE = re.compile(r"moltype \((\d+)\):")
ATOM = re.compile(r"atom\[\s*\d+\].*?\bresind=\s*(\d+)")
RESIDUE = re.compile(r'residue\[\s*(\d+)\].*?name="([^"]+)".*?\bnr=\s*(-?\d+).*?\bic=\s*[\x27"]([^\x27"]*)')
LEGEND = re.compile(r'@\s+s(\d+)\s+legend\s+"([^"]+)"')


def read_ndx(path, names, *, atom_map=None):
    groups, current = {}, None
    with path.open(encoding="utf-8-sig") as stream:
        for raw in stream:
            line = raw.partition(";")[0].strip()
            if line.startswith("[") and line.endswith("]"):
                name = line[1:-1].strip()
                current = groups.setdefault(name, []) if names is None or name in names else None
            elif line and current is not None:
                atoms = map(int, line.split())
                current.extend(atoms if atom_map is None else (atom_map[number] for number in atoms if number in atom_map))
    return groups


def normalize_analysis_input(tool, stdin, *, ligand):
    """Update saved workbench group names without changing selection logic."""
    if not stdin or tool not in {*SELECTION_INPUT_FLAGS, "rms", "rmsf", "trjconv", "convert-tpr"}:
        return stdin
    aliases = {}
    if ligand:
        aliases = {**LEGACY_CHAIN_GROUPS, **{f"Analysis_{old}": f"Analysis_{new}"
                                            for old, new in LEGACY_CHAIN_GROUPS.items()}}
    names = {"Protein", "System", "Backbone", "C-alpha", "Water", "MOL", "MOL_Heavy",
             "SOLU", "SOLV", "STRUCT_IONS", PROTEIN_AB_GROUP, *COMPLEX_CHAIN_GROUPS.values()}
    names.update(f"Analysis_{name}" for name in (*COMPLEX_CHAIN_GROUPS.values(), PROTEIN_AB_GROUP, "MOL", "MOL_Heavy"))
    # Do not translate residue names or the output labels in compound selections.
    group_reference = re.compile(r'\bgroup[ \t]+(?:"([^"]+)"|([\w-]+))|"[^"]*"')

    def replace_reference(match):
        old = match[1] or match[2]
        if old in aliases:
            return f'group "{aliases[old]}"'
        return match[0]

    lines = []
    for line in stdin.splitlines(keepends=True):
        selection = line.strip()
        name = aliases.get(selection, selection)
        if tool in SELECTION_INPUT_FLAGS:
            if simple := re.fullmatch(r'group[ \t]+(?:"([^"]+)"|([\w-]+))', selection):
                name = simple[1] or simple[2]
                name = aliases.get(name, name)
            if name not in names:
                name = group_reference.sub(replace_reference, selection)
        lines.append(line.replace(selection, name, 1) if selection != name else line)
    return "".join(lines)


def append_ndx(path, groups):
    with path.open("a", encoding="ascii") as stream:
        for name, atoms in groups.items():
            stream.write(f"\n[ {name} ]\n")
            ordered = sorted(atoms)
            for start in range(0, len(ordered), 15):
                stream.write(" ".join(map(str, ordered[start:start + 15])) + "\n")


@dataclass(frozen=True)
class ProteinAtom:
    molecule: int
    chain: str
    residue_index: int
    number: int
    insertion: str
    name: str
    molecule_type: str

    @property
    def residue(self):
        return self.molecule, self.residue_index


def protein_atoms(engine, tpr, protein):
    """Stream the TPR topology without reading its coordinate or velocity arrays."""
    blocks, atom_residues, residue_tables = [], {}, {}
    block_type, molecule_type = None, None
    with subprocess.Popen([engine, "dump", "-s", str(tpr)], cwd=tpr.parent, stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL, text=True, errors="replace",
                          creationflags=subprocess.CREATE_NO_WINDOW) as process:
        try:
            for raw in process.stdout:
                line = raw.strip()
                if line.startswith("x ("):
                    break
                if BLOCK.fullmatch(line):
                    block_type, molecule_type = None, None
                elif match := BLOCK_TYPE.fullmatch(line):
                    block_type = int(match[1]), match[2]
                elif block_type and line.startswith("#molecules") and "=" in line:
                    blocks.append((*block_type, int(line.split("=", 1)[1])))
                    block_type = None
                elif match := TYPE.fullmatch(line):
                    molecule_type = int(match[1])
                    atom_residues[molecule_type] = []
                    residue_tables[molecule_type] = {}
                elif molecule_type is not None:
                    if match := ATOM.match(line):
                        atom_residues[molecule_type].append(int(match[1]))
                    elif match := RESIDUE.match(line):
                        residue_tables[molecule_type][int(match[1])] = (int(match[3]), match[4].strip(), match[2])
        finally:
            process.stdout.close()
            if process.poll() is None:
                process.terminate()
    if not blocks or any(not atom_residues.get(kind) for kind, _, _ in blocks):
        raise ValueError("无法从生产 TPR 读取分子和残基编号。")
    protein = sorted(protein)
    starts, next_atom, next_molecule = [], 1, 1
    for kind, name, count in blocks:
        size = len(atom_residues[kind])
        starts.append((next_atom, next_atom + size * count, next_molecule, kind, name, size))
        next_atom += size * count
        next_molecule += count
    boundaries = [entry[0] for entry in starts]
    type_counts = Counter()
    for _, name, count in blocks:
        type_counts[name] += count
    records = {}
    for number in protein:
        start, stop, first_molecule, kind, name, size = starts[bisect_right(boundaries, number) - 1]
        if number < start or number >= stop:
            raise ValueError("蛋白索引超出生产 TPR 的原子范围。")
        instance, local_atom = divmod(number - start, size)
        molecule = first_molecule + instance
        residue_index = atom_residues[kind][local_atom]
        residue_number, insertion, residue_name = residue_tables[kind][residue_index]
        label = name.removeprefix("Protein_chain_") or name
        if type_counts[name] > 1:
            label = f"{label}#{molecule}"
        records[number] = ProteinAtom(molecule, label, residue_index, residue_number, insertion, residue_name, name)
    return records


def number_range(value, *, atoms=False):
    text = value.strip()
    match = re.fullmatch(rf"({'[0-9]+' if atoms else '-?[0-9]+'})(?:\s*[-–—]\s*({'[0-9]+' if atoms else '-?[0-9]+'}))?", text)
    if not match:
        raise ValueError("范围请填写为 1–379 或一个编号。")
    lo, hi = int(match[1]), int(match[2] or match[1])
    if lo > hi or (atoms and lo < 1):
        raise ValueError("范围起点必须小于或等于终点，原子编号从 1 开始。")
    return lo, hi


def manual_bounds(values):
    kind = values.get("kind")
    if kind == "count":
        try:
            lo, count = int(values.get("chain", "")), int(values.get("range", ""))
        except ValueError as error:
            raise ValueError("请输入起始原子号和原子数。") from error
        if lo < 1 or count < 1:
            raise ValueError("起始原子号和原子数须大于零。")
        return lo, lo + count - 1
    return number_range(values.get("range", ""), atoms=kind == "atom")


def manual_group(values, records, protein):
    lo, hi = manual_bounds(values)
    if values.get("kind") in {"atom", "count"}:
        group = {number for number in protein if lo <= number <= hi}
        if len(group) != hi - lo + 1:
            raise ValueError(f"原子范围 {lo}–{hi} 超出蛋白原子编号或包含非蛋白原子。")
        return group
    chain = values.get("chain", "").strip()
    if not chain:
        raise ValueError("请输入拓扑链名或分子编号。")
    matches = {number: atom for number, atom in records.items()
               if chain.casefold() in {atom.chain.casefold(), atom.molecule_type.casefold(), str(atom.molecule)}}
    molecules = {atom.molecule for atom in matches.values()}
    if len(molecules) != 1:
        raise ValueError(f"拓扑链或分子「{chain}」不存在或对应多个分子，请使用明确的链标签或分子编号。")
    return {number for number, atom in matches.items() if lo <= atom.number <= hi}


def index_groups(config, records, protein):
    mode = config.get("mode", "auto")
    if mode == "import":
        groups = read_ndx(Path(config.get("path", "")), set(CHAIN_GROUPS.values()))
        a, b = (set(groups.get(name, ())) for name in CHAIN_GROUPS.values())
    elif mode == "manual":
        a = manual_group(config.get("a", {}), records, protein)
        b = manual_group(config.get("b", {}), records, protein)
    else:
        a, b = ({number for number, atom in records.items()
                 if atom.molecule_type == name and atom.chain == letter}
                for letter, name in zip(("A", "B"), CHAIN_GROUPS.values()))
        if not a or not b:
            raise ValueError("生产拓扑未能唯一识别 A、B 两条链。可在分析页指定链或导入配套索引。")
    if not a or not b or a & b or (a | b) - protein:
        raise ValueError("A、B 组必须非空、互不重叠，且所有原子都属于生产体系的 Protein 组。")
    return {CHAIN_GROUPS["a"]: a, CHAIN_GROUPS["b"]: b, PROTEIN_AB_GROUP: a | b}


def summarize_groups(groups, records):
    summary = {}
    for name in CHAIN_GROUPS.values():
        subset = {records[atom] for atom in groups[name]}
        numbers = {atom.number for atom in subset}
        summary[name] = {"atoms": len(groups[name]), "residues": len({atom.residue for atom in subset}),
                         "first": min(numbers), "last": max(numbers)}
    return summary


def xvg(path):
    labels, rows = {}, []
    with path.open(encoding="utf-8", errors="replace") as stream:
        for raw in stream:
            line = raw.strip()
            if match := LEGEND.match(line):
                labels[match[2]] = int(match[1]) + 1
            elif line and line[0] not in "#@&":
                rows.append(line.split())
    if not rows:
        raise ValueError(f"{path.name} 没有可用数据。")
    return labels, rows


def sasa_selection_input(surface, outputs):
    # An empty -output queues that prompt, so -surface must also be queued first.
    flags = ("-surface", "-output") if outputs else ("-surface",)
    return flags, "\n".join([surface, *outputs]) + "\n"


class TrajectoryAnalysis:
    options = OPTIONS
    always_index = False

    def __init__(self, workflow, work, config):
        self.workflow = workflow
        self.work = work
        self.config = config
        self.results, self.files, self.issues = {}, {}, {}
        self.groups, self.records = {}, {}
        self.chains = {}
        self.index_note = ""
        self.production = workflow.folder("md")
        self.tpr = self.production / "md.tpr"
        self.analysis_tpr = self.tpr
        self.parameters = workflow.stage_parameters(self.production, "md")
        self.timing = Timing.from_mdp(self.parameters)
        self.source = self.trajectory_source()
        self.edr = self.production / "md.edr"
        self.index = config.get("index", {})
        self.index_path = work / "index.ndx"
        self.analysis_index = self.index_path
        self.protein_atoms_in_order = ()
        self.selected = selection_for(config, self.options)
        self.trajectory_file = "continuous.xtc"
        self.trajectory_window = config.get("trajectory_window", {})
        self.extra_command = saved_custom(workflow.data)

    def relative(self, path):
        return os.path.relpath(path, self.work)

    def command(self, *args, **kwargs):
        tool = args[0]
        if tool == "make_ndx":
            key = "index"
        elif tool in {"sasa", "dssp"}:
            key = tool
        else:
            flag = {"hbond": "-num", "distance": "-oall"}.get(tool, "-o")
            output = Path(args[args.index(flag) + 1]).stem
            key = {"whole": "correct", "centered": "correct", "continuous": "align",
                   "selected": "filter"}.get(output, output)
        return self.workflow.command(self.work, *args, key=key, **kwargs)

    def custom_command(self, key):
        return getattr(self.workflow, "analysis_commands", {}).get(key, {})

    def actual_group(self, key, default, *, stdin=None):
        request = (self.custom_command(key).get("stdin", "") if stdin is None else stdin).strip()
        if not request or request == default:
            return default
        groups = read_ndx(self.analysis_index, None)
        if request.isdigit() and int(request) < len(groups):
            request = tuple(groups)[int(request)]
        if request not in groups:
            raise ValueError(f"无法用索引核对 RMSF 分组 {request}。请填写完整分组名称。")
        return request

    def issue(self, title, error):
        lines = str(error).splitlines()
        note = " ".join(lines[:4])
        self.issues[title] = note
        self.workflow.emit("log", f"{title} · {note}")

    def trajectory_source(self):
        xtc = self.production / "md.xtc"
        trr = self.production / "md.trr"
        if (self.parameters.get("compressed-x-grps", "").strip().casefold() in {"", "system"}
                and int(self.parameters.get("nstxout-compressed", 0)) > 0 and xtc.is_file()):
            return xtc
        if int(self.parameters.get("nstxout", 0)) > 0 and trr.is_file():
            return trr
        return None

    def prepare_index(self, chain_requested):
        self.command("make_ndx", "-f", self.relative(self.tpr), "-o", self.index_path.name, stdin="q\n",
                     step=("分析索引", "按生产 TPR 的原子编号读取分组，供轨迹分析使用。"))
        ordered = read_ndx(self.index_path, {"Protein"}).get("Protein", ())
        protein = set(ordered)
        if not protein or len(protein) != len(ordered):
            raise ValueError("生产 TPR 的 Protein 组须包含非重复的蛋白原子。")
        if self.custom_command("index"):
            canonical = self.work / "default-index.ndx"
            self.workflow.command(self.work, "make_ndx", "-f", self.relative(self.tpr), "-o", canonical.name, stdin="q\n",
                                  step=("核对原始 Protein 组", "从生产 TPR 读取轨迹处理使用的默认蛋白原子顺序。"))
            default_protein = read_ndx(canonical, {"Protein"}).get("Protein")
            canonical.unlink()
            if ordered != default_protein:
                raise ValueError("准备分析索引改变了 Protein 组的成员或顺序。请恢复这一步的默认设置。")
        self.protein_atoms_in_order = ordered
        if chain_requested or "rmsf_protein" in self.selected:
            self.records = protein_atoms(self.workflow.settings.gmx, self.tpr, protein)
        if chain_requested:
            try:
                groups = index_groups(self.index, self.records, protein)
                append_ndx(self.index_path, groups)
                self.chains = summarize_groups(groups, self.records)
                self.groups = groups
            except (OSError, ValueError, KeyError) as error:
                self.issue("分链索引", error)
        self.files["index.ndx"] = "分析索引（生产 TPR 原子编号）"

    def prepare_trajectory(self):
        from run_commands import protein_trajectory_steps

        if not self.source:
            raise ValueError("生产阶段缺少包含全体系坐标的 XTC 或 TRR。")
        if not self.protein_atoms_in_order:
            raise ValueError("缺少生产阶段的 Protein 索引。请核对准备分析索引的设置。")
        for step in protein_trajectory_steps(self.relative(self.tpr), self.relative(self.source)):
            self.command(*step.arguments, stdin=step.stdin, step=(step.title, step.description))
        (self.work / "centered.xtc").unlink()
        self.analysis_tpr = self.protein_topology()
        self.analysis_index = self.work / "protein-index.ndx"
        atom_map = {original: new for new, original in enumerate(self.protein_atoms_in_order, 1)}
        groups = read_ndx(self.index_path, None, atom_map=atom_map)
        groups["System"] = list(atom_map.values())
        groups["Protein"] = groups["System"]
        append_ndx(self.analysis_index, {name: atoms for name, atoms in groups.items() if atoms})
        self.records = {atom_map[number]: atom for number, atom in self.records.items()}
        self.files[self.analysis_index.name] = "仅蛋白轨迹的分析索引"

    def protein_topology(self, *, reference=False):
        from run_commands import protein_topology_step

        source = self.workflow.folder("em") / "em.tpr" if reference else self.tpr
        step = protein_topology_step(self.relative(source), reference=reference)
        output = self.work / step.arguments[-1]
        if not output.is_file():
            self.command(*step.arguments, stdin=step.stdin, step=(step.title, step.description))
        if not output.is_file() or output.stat().st_size == 0:
            raise ValueError(f"缺少仅蛋白拓扑 {output.name}。")
        return output

    def run(self):
        solvent_hbond = "hbond_solvent" in self.selected
        structural = [key for key in self.selected if key not in ENERGY_TERMS and key != "hbond_solvent"]
        chain_requested = any(self.options[key].chain for key in structural)
        if self.always_index or structural or solvent_hbond or self.extra_command:
            try:
                self.prepare_index(chain_requested)
            except (OSError, RuntimeError, ValueError, KeyError) as error:
                self.issue("分链索引" if chain_requested else "拓扑索引", error)
        if self.extra_command or any((self.groups or not self.options[key].chain)
                                     and (key != "rmsf_protein" or self.records) for key in structural):
            try:
                self.prepare_trajectory()
                self.filter_trajectory()
            except (OSError, RuntimeError, ValueError, KeyError) as error:
                self.issue("轨迹准备", error)
        if self.extra_command:
            if "轨迹准备" in self.issues:
                self.issue(CUSTOM_ANALYSIS_TITLE, self.issues["轨迹准备"])
            else:
                try:
                    self.run_custom_analysis()
                except (OSError, RuntimeError, ValueError, KeyError) as error:
                    self.issue(CUSTOM_ANALYSIS_TITLE, error)
        for key in self.selected:
            if key in ENERGY_TERMS:
                self.attempt(key, self.energy)
            elif key == "hbond_solvent":
                self.attempt(key, self.solvent_hbond)
            elif self.options[key].chain and not self.groups:
                self.issue(self.options[key].title, self.issues.get("分链索引", "需要有效的 A、B 链分组。"))
            elif "轨迹准备" in self.issues:
                self.issue(self.options[key].title, self.issues["轨迹准备"])
            elif key == "rmsf_protein" and not self.records:
                self.issue(self.options[key].title, self.issues.get(
                    "拓扑索引", self.issues.get("分链索引", "需要生产拓扑的残基编号。")))
            elif not key.startswith("sasa"):
                self.attempt(key, self.structure)
        sasa = [key for key in structural if key.startswith("sasa") and self.options[key].title not in self.issues]
        if sasa:
            try:
                self.sasa(sasa)
            except (OSError, RuntimeError, ValueError, KeyError, IndexError) as error:
                for key in sasa:
                    if key not in self.results:
                        self.issue(self.options[key].title, error)
        self.workflow.emit("substep", ("生成分析报告", "保存曲线、数据表和本地 HTML 报告。"))
        selected_names = [self.options[key].title for key in self.selected]
        if self.extra_command:
            selected_names.append(CUSTOM_ANALYSIS_TITLE)
        write_report(self.work / "report.html", self.workflow.settings.name, self.results,
                     files=self.files, issues=self.issues, selected=selected_names,
                     ligand=self.workflow.settings.has_ligand, index_note=self.index_note,
                     trajectory_window=self.trajectory_window if structural or solvent_hbond or self.extra_command else None,
                     custom_commands=getattr(self.workflow, "analysis_commands", {}))
        return {"chains": self.chains, "issues": self.issues, "results": len(self.results),
                "outputs": sum(key not in {self.index_path.name, self.analysis_index.name} for key in self.files)}

    def run_custom_analysis(self):
        import subprocess

        directory = self.work / "custom"
        inputs = {"{tpr}": self.analysis_tpr.resolve(), "{trajectory}": (self.work / self.trajectory_file).resolve(),
                  "{index}": self.analysis_index.resolve()}
        for value in inputs.values():
            if not value.is_file():
                raise ValueError(f"自定义分析缺少 {value.name}。")
        arguments = custom_arguments(self.workflow.settings.gmx, self.extra_command["command"],
                                     {key: os.path.relpath(value, directory) for key, value in inputs.items()})
        directory.mkdir()
        stdin = self.extra_command.get("stdin", "")
        self.workflow.analysis_commands[CUSTOM_ANALYSIS_TITLE] = {
            "command": subprocess.list2cmdline(["gmx", *arguments]), "stdin": stdin,
        }
        self.workflow.command(directory, *arguments, stdin=stdin,
                              step=(CUSTOM_ANALYSIS_TITLE, "读取配套结构、索引和分析轨迹。"))
        for output in sorted(directory.iterdir()):
            if output.is_file():
                self.files[output.relative_to(self.work).as_posix()] = output.name

    def filter_trajectory(self):
        from run_commands import filter_arguments

        edits = self.workflow.data.get("command_edits", {}).get("analysis", {})
        if not self.trajectory_window and not edits.get("filter"):
            return
        arguments = filter_arguments(self.relative(self.analysis_tpr), self.trajectory_window)
        try:
            self.command(*arguments, stdin="System\n",
                         step=("截取分析轨迹", "按设置的时间范围和采样间隔保留结构轨迹帧。"))
        except RuntimeError as error:
            raise ValueError("轨迹截取失败，请检查时间范围与生产轨迹的帧间隔。\n" + str(error)) from error
        selected = self.work / "selected.xtc"
        if not selected.is_file() or selected.stat().st_size == 0:
            raise ValueError("截取范围内没有可用轨迹帧，请检查时间范围与采样间隔。")
        self.trajectory_file = selected.name

    def attempt(self, key, execute):
        try:
            execute(key)
        except (OSError, RuntimeError, ValueError, KeyError, IndexError) as error:
            self.issue(self.options[key].title, error)

    def metric(self, key, xlabel, ylabel, rows, *, title=None, scatter=False, extra=(), raw=None):
        points, table = [], []
        for x, y, *columns in rows:
            xv, yv = float(x), float(y)
            if math.isfinite(xv) and math.isfinite(yv):
                points.append((xv, yv))
                table.append((x, y, *columns))
        if not points:
            raise ValueError("没有可绘制的有效数值。")
        with (self.work / f"{key}.csv").open("w", newline="", encoding="utf-8-sig") as stream:
            writer = csv.writer(stream)
            writer.writerow((xlabel, ylabel, *extra))
            writer.writerows(table)
        label = title or self.options[key].title
        edits = getattr(self.workflow, "analysis_commands", {})
        command_key = "sasa" if key.startswith("sasa") else "dssp" if key.startswith("dssp") else key
        uses_processed_trajectory = key not in ENERGY_TERMS and key != "hbond_solvent"
        if command_key in edits or uses_processed_trajectory and {"correct", "align", "filter"}.intersection(edits):
            label += " · 自定义参数"
        self.results[key] = {"title": label, "x": xlabel, "y": ylabel,
                             "points": points, "scatter": scatter, "raw": raw or f"{key}.xvg"}

    def chain_distance(self, indexed, chain_a, chain_b):
        key = "distance_ab"
        selection = f'com of group "{chain_a}" plus com of group "{chain_b}"\n'
        self.command("distance", *indexed, "-oall", f"{key}.xvg", stdin=selection)
        actual = self.custom_command(key).get("stdin", selection)
        custom_selection = " ".join((actual or "").split()) != " ".join(selection.split())
        self.simple_metric(key, TIME_PS, "距离 (nm)" if custom_selection else f"{CHAIN_DISTANCE_TITLE} (nm)",
                           title=CUSTOM_DISTANCE_TITLE if custom_selection else None)

    def simple_metric(self, key, xlabel, ylabel, *, title=None):
        path = self.work / f"{key}.xvg"
        rows = xvg(path)[1]
        if key.startswith("rmsd") and " -what " in self.custom_command(key).get("command", ""):
            title = f"{self.options[key].title} · {self.xvg_label(path, 'title', '自定义测量')}"
            ylabel = self.xvg_label(path, "yaxis label", "数值")
        self.metric(key, xlabel, ylabel, (row[:2] for row in rows), title=title)

    @staticmethod
    def xvg_label(path, field, default):
        with path.open(encoding="utf-8", errors="replace") as stream:
            for line in stream:
                if line.strip() and not line.startswith(("@", "#")):
                    break
                if label := re.match(r'@\s+' + re.escape(field) + r'\s+"([^"]+)"', line):
                    return label[1]
        return default

    def energy(self, key):
        if not self.edr.is_file():
            raise ValueError("生产阶段缺少能量文件 md.edr。")
        term, unit = ENERGY_TERMS[key]
        if self.command("energy", "-f", self.relative(self.edr), "-o", f"{key}.xvg",
                        stdin=f"{term}\n0\n", step=(f"提取{self.options[key].title}", self.options[key].description)) is False:
            raise ValueError(f"能量文件没有记录 {term}。")
        selection = self.custom_command(key).get("stdin", "").strip().splitlines()
        if selection and selection[0] != term:
            label = self.xvg_label(self.work / f"{key}.xvg", "yaxis label", "数值")
            self.simple_metric(key, TIME_PS, label, title=f"能量文件 · {selection[0]}")
        else:
            self.simple_metric(key, TIME_PS, unit)

    def solvent_hbond(self, key):
        from run_commands import solvent_hbond_step

        if not self.source:
            raise ValueError("生产阶段缺少包含全体系坐标的含水 XTC 或 TRR，无法统计蛋白质–溶剂氢键。")
        if not self.index_path.is_file():
            raise ValueError("缺少与生产 TPR 配套的分析索引。")
        groups = read_ndx(self.index_path, {"Protein", "Water"})
        if not groups.get("Protein") or not groups.get("Water"):
            raise ValueError("生产 TPR 的分析索引需要非空的 Protein 和 Water 组。")
        step = solvent_hbond_step(self.relative(self.tpr), self.relative(self.source), self.trajectory_window)
        self.command(*step.arguments, stdin=step.stdin, step=(step.title, step.description))
        self.simple_metric(key, TIME_PS, "氢键数")
        index = f"{key}.ndx"
        if (self.work / index).is_file():
            self.files[index] = f"{step.title}索引"

    def structure(self, key):
        chain = key.rsplit("_", 1)[-1]
        group = CHAIN_GROUPS.get(chain, "Protein")
        trajectory = ["-s", self.relative(self.analysis_tpr), "-f", self.trajectory_file]
        indexed = [*trajectory, "-n", self.analysis_index.name] if OPTIONS[key].chain else trajectory
        output = f"{key}.xvg"
        if key.startswith("rmsd"):
            reference, xlabel = trajectory[1], TIME_PS
            if key == "rmsd":
                group = "Backbone"
            else:
                reference = self.relative(self.protein_topology(reference=True))
                xlabel = "时间 (ns)"
            self.command("rms", "-s", reference, *indexed[2:], "-o", output,
                         "-tu", "ns" if key != "rmsd" else "ps", stdin=f"{group}\n{group}\n")
            self.simple_metric(key, xlabel, "RMSD (nm)")
        elif key.startswith("rmsf"):
            self.command("rmsf", *indexed, "-res", "-o", output, stdin=f"{'C-alpha' if key == 'rmsf' else group}\n")
            if key == "rmsf_protein":
                self.full_rmsf(key)
            else:
                self.simple_metric(key, RESIDUES, "RMSF (nm)")
        elif key.startswith("gyrate"):
            self.command("gyrate", *indexed, "-o", output, stdin=f"{group}\n")
            self.simple_metric(key, TIME_PS, "Rg (nm)")
        elif key.startswith("hbond"):
            left, right = tuple(CHAIN_GROUPS.values()) if key == "hbond_ab" else (group, group)
            index_name = f"{key}.ndx"
            self.command("hbond", *indexed, "-num", output, "-o", index_name, stdin=f"{left}\n{right}\n")
            self.simple_metric(key, TIME_PS, "氢键数")
            if (self.work / index_name).is_file():
                self.files[index_name] = f"{OPTIONS[key].title}索引"
        elif key == "distance_ab":
            self.chain_distance(indexed, CHAIN_GROUPS["a"], CHAIN_GROUPS["b"])
        elif key == "dssp":
            self.dssp(trajectory)
        elif key == "ramachandran":
            self.command("rama", *trajectory, "-o", output, "-dt", str(self.sample_period(max(100, self.timing.duration / 200))))
            self.metric(key, "φ (°)", "ψ (°)", (row[:3] for row in xvg(self.work / output)[1]),
                        scatter=True, extra=("残基",))

    def sample_period(self, target):
        interval_key = "nstxout-compressed" if self.source.suffix == ".xtc" else "nstxout"
        frame_ps = int(self.parameters[interval_key]) * self.timing.dt
        return max(1, math.ceil(target / frame_ps - 1e-10)) * frame_ps

    def full_rmsf(self, key):
        group = self.actual_group(key, "Protein")
        selected = read_ndx(self.analysis_index, {group}).get(group, ()) if group != "Protein" else self.records
        if any(number not in self.records for number in selected):
            raise ValueError("逐残基 RMSF 的分组包含蛋白之外的原子。")
        residues = {self.records[number].residue: self.records[number] for number in selected}
        rows = xvg(self.work / f"{key}.xvg")[1]
        if len(residues) != len(rows):
            raise ValueError("RMSF 输出残基数与生产拓扑不一致。")
        table = ((ordinal, row[1], atom.chain, f"{atom.number}{atom.insertion}", atom.name)
                 for ordinal, (atom, row) in enumerate(zip(residues.values(), rows), 1))
        self.metric(key, "拓扑残基序号", "RMSF (nm)", table, extra=("链或分子", "原始残基号", "残基名称"))

    def dssp(self, trajectory):
        self.command("dssp", *trajectory, "-o", "dssp.dat", "-num", "dssp-counts.xvg", stdin="Protein\n")
        self.files["dssp.dat"] = "二级结构逐帧逐残基记录"
        self.files["dssp-counts.xvg"] = "DSSP 二级结构分类计数"
        labels, rows = xvg(self.work / "dssp-counts.xvg")
        for name, col in labels.items():
            token = re.sub(r"[^a-zA-Z0-9]+", "_", name).strip("_")
            if token:
                self.metric(f"dssp_{col}_{token}", TIME_PS, "残基数",
                            ((row[0], row[col]) for row in rows), title=f"DSSP · {dssp_label(name)}", raw="dssp-counts.xvg")

    def sasa(self, keys):
        trajectory = ["-s", self.relative(self.analysis_tpr), "-f", self.trajectory_file]
        if any(OPTIONS[key].chain for key in keys):
            trajectory += ["-n", self.analysis_index.name]
        selectors = {
            "sasa_a": 'group "Protein_chain_A"',
            "sasa_b": 'group "Protein_chain_B"',
            "sasa_hydrophobic": f'group "Protein" and resname {HYDROPHOBIC}',
            "sasa_hydrophilic_a": f'group "Protein_chain_A" and resname {HYDROPHILIC}',
            "sasa_hydrophilic_b": f'group "Protein_chain_B" and resname {HYDROPHILIC}',
        }
        requested = [f'"{key}" {selectors[key]}' for key in keys if key != "sasa"]
        output = "sasa-series.xvg"
        flags, stdin = sasa_selection_input("Protein", requested)
        self.command("sasa", *trajectory, "-o", output, *flags, stdin=stdin)
        labels, rows = xvg(self.work / output)
        for key in keys:
            col = labels.get("Total", 1) if key == "sasa" else labels[key]
            # Keep a named two-column XVG for each option as well as the original GROMACS output.
            points = [(row[0], row[col]) for row in rows]
            with (self.work / f"{key}.xvg").open("w", encoding="utf-8") as stream:
                stream.write(f'@ xaxis label "Time (ps)"\n@ yaxis label "SASA (nm^2)"\n')
                stream.writelines(f"{x} {y}\n" for x, y in points)
            self.metric(key, TIME_PS, "SASA (nm²)", points)
        self.files[output] = "完整蛋白 SASA 原始输出"


def manual_ligand_range(index):
    return index.get("mode") == "manual" and bool(index.get("ligand", {}).get("range", "").strip())


def selection_for(config, options=OPTIONS, *, command_edits=None):
    selections = config.get("selection")
    if selections is None:
        selections = (DEFAULT_OPTIONS if options is OPTIONS
                      else [key for key, option in options.items() if option.default])
    if options is COMPLEX_OPTIONS and "rmsf_complex" in selections and not config.get("rmsf_scope_version"):
        edits = command_edits or {}
        separate = manual_ligand_range(config.get("index", {})) or any(
            edits.get(key) for key in ("rmsf_ligand", "rmsf_complex_ligand"))
        selections = (*selections, "rmsf_complex_ligand" if separate else "rmsf_ligand")
    return tuple(key for key in options if key in selections)

