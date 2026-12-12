import ctypes
import math
import shutil
import subprocess
import tempfile
import threading
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from molecular_tools import TOOLS
from receptor_ions import ATOM_RECORDS
from structure_import import residue_order


BACKBONE = ("N", "CA", "C", "O")
SIDECHAINS = {
    "ALA": "CB", "ARG": "CB CG CD NE CZ NH1 NH2", "ASN": "CB CG OD1 ND2",
    "ASP": "CB CG OD1 OD2", "CYS": "CB SG", "GLN": "CB CG CD OE1 NE2",
    "GLU": "CB CG CD OE1 OE2", "GLY": "", "HIS": "CB CG ND1 CD2 CE1 NE2",
    "ILE": "CB CG1 CG2 CD1", "LEU": "CB CG CD1 CD2", "LYS": "CB CG CD CE NZ",
    "MET": "CB CG SD CE", "PHE": "CB CG CD1 CD2 CE1 CE2 CZ", "PRO": "CB CG CD",
    "SER": "CB OG", "THR": "CB OG1 CG2", "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH", "VAL": "CB CG1 CG2",
}
SPDBV_DIR = TOOLS / "spdbv"
REPAIR_SCRIPT = """please do
$enabled = 1;
$disabled = 0;
set gReconstructSidechain = $enabled;
set gShowConnectAlert = $disabled;
set gShowHETATMAlert = $disabled;
open pdb from usrstuff "protein.pdb";
$layer = get active_layer;
save $layer in usrstuff as "protein_repaired.pdb";
$status = open file "repair_finished.txt" in usrstuff for writing;
print on $status "finished";
close file $status;
thank you
"""


def residue_key(line):
    return line[21], line[22:27].strip(), line[17:20].strip()


def atom_name(line):
    return line[12:16].strip()


def residues(pdb):
    groups = defaultdict(list)
    for line in pdb.splitlines():
        if line.startswith(ATOM_RECORDS):
            if len(line) < 54 or not line[22:26].strip().lstrip("-").isdigit():
                raise ValueError("PDB 含有无法核对的残基编号或坐标。")
            groups[residue_key(line)].append(line)
    return groups


@dataclass(frozen=True)
class StructureIssue:
    kind: str
    residue: tuple[str, str, str]
    atoms: tuple[str, ...] = ()

    def description(self):
        chain, number, name = self.residue
        location = f"{chain} 链 {name} {number}".strip()
        if self.kind == "residue":
            region, source = self.atoms
            return f"{location} · {region}整残基缺失（{source}）"
        if self.kind == "unknown":
            return f"{chain} 链 · 整残基缺失无法确认。若结构经过 PyMOL 等软件另存，可导入原始 PDB 复查。"
        if self.kind == "unsupported":
            return f"{location} · 非标准残基，需人工核对"
        description = {"sidechain": "缺侧链重原子", "backbone": "缺主链重原子", "ambiguous": "需人工核对"}[self.kind]
        return f"{location} · {description} {'、'.join(self.atoms)}"


def inspect_protein(pdb, chain_gaps):
    issues = []
    for (chain, number, name), records in residues(pdb).items():
        key = (chain, number, name)
        if name not in SIDECHAINS:
            issues.append(StructureIssue("unsupported", key))
            continue
        expected = (*BACKBONE, *SIDECHAINS[name].split())
        present = {atom_name(line) for line in records}
        missing = tuple(atom for atom in expected if atom not in present)
        if not missing:
            continue
        ambiguous = any(line[16].strip() for line in records) or len(present) != len(records)
        if ambiguous:
            issues.append(StructureIssue("ambiguous", key, missing))
        else:
            for kind, atoms in (("backbone", BACKBONE), ("sidechain", SIDECHAINS[name].split())):
                if absent := tuple(atom for atom in atoms if atom in missing):
                    issues.append(StructureIssue(kind, key, absent))
    for chain, gaps in chain_gaps.items():
        if gaps is None:
            issues.append(StructureIssue("unknown", (chain, "", "")))
        else:
            for number, name, region, source in gaps:
                issues.append(StructureIssue("residue", (chain, number, name), (region, source)))
    return issues


def residue_gap_lines(issues):
    block = []

    def adjacent(left, right):
        a = residue_order(left.residue[1])
        b = residue_order(right.residue[1])
        if not (a and b):
            return False
        return ((b[0] == a[0] + 1 and not b[1]) or
                (b[0] == a[0] and bool(b[1]) and ord(b[1]) == (ord(a[1]) if a[1] else ord("A") - 1) + 1))

    def describe(entries):
        first, last = entries[0], entries[-1]
        if first is last:
            return first.description()
        chain, begin, _ = first.residue
        end = last.residue[1]
        region, source = first.atoms
        names = "、".join(issue.residue[2] for issue in entries)
        return f"{chain} 链 {begin}–{end} · {region}整残基缺失（{source}，{len(entries)} 个）· {names}"

    for issue in issues:
        if issue.kind != "residue":
            continue
        if block and (block[-1].residue[0] != issue.residue[0] or block[-1].atoms != issue.atoms
                      or not adjacent(block[-1], issue)):
            yield describe(block)
            block = []
        block.append(issue)
    if block:
        yield describe(block)



def terminal_gap_details(protein, issues):
    """Describe the observed coordinates adjoining gaps recorded by REMARK 465."""
    terminal_gaps = [issue for issue in issues
                     if issue.kind == "residue" and issue.atoms in {("N 端", "REMARK 465"), ("C 端", "REMARK 465")}]
    if not terminal_gaps:
        return

    first, last, terminated = {}, {}, set()
    key = None
    for line in protein.splitlines():
        if line.startswith(ATOM_RECORDS):
            key = residue_key(line)
            first.setdefault(key[0], key)
            last[key[0]] = key
        elif line.startswith("TER") and key is not None:
            terminated.add(key)
            key = None

    for issue in terminal_gaps:
        chain, number, name = issue.residue
        region, source = issue.atoms
        observed = (last if region == "C 端" else first).get(chain)
        if observed is None:
            continue
        _, observed_number, observed_name = observed
        observed_label = f"{observed_name.title()}{observed_number}"
        label = f"{name.title()}{number}"
        if name == "LEU":
            label += "（亮氨酸）"
        if region == "C 端":
            end = "，随后是链终止标记 TER" if observed in terminated else ""
            coordinate_note = f"该链实际坐标只到 {observed_label}{end}。"
        else:
            coordinate_note = f"该链实际坐标从 {observed_label} 开始。"
        yield f"{chain} 链 {region}的 {label} 记录于 {source}。{coordinate_note}{name.title()}{number} 的主链和侧链均无坐标。"


def coordinates(line):
    point = tuple(float(line[start:start + 8]) for start in (30, 38, 46))
    if not all(math.isfinite(value) for value in point):
        raise ValueError("修复结果含有无效坐标。")
    return point


def merge_repair(protein, candidate, targets):
    if sum(line.startswith("MODEL") for line in candidate.splitlines()) > 1:
        raise ValueError("SPDBV 修复结果包含多个模型。")
    original = residues(protein)
    repaired = residues(candidate)
    additions = {}
    for target in targets:
        key = target.residue
        expected = set(target.atoms) | set(BACKBONE)
        records = [line for line in repaired.get(key, ()) if atom_name(line) in expected]
        atoms = {atom_name(line): line for line in records}
        if len(atoms) != len(records) or set(atoms) != expected or any(line[16].strip() for line in records):
            raise ValueError(f"SPDBV 结果无法匹配完整的修复坐标。{target.description()}")
        backbone = {atom_name(line): line for line in original[key] if atom_name(line) in BACKBONE}
        if any(math.dist(coordinates(backbone[name]), coordinates(atoms[name])) > 0.02 for name in BACKBONE):
            raise ValueError(f"SPDBV 结果的主链坐标与输入不一致。{target.description()}")
        additions[key] = [atoms[name] for name in target.atoms]
        for line in additions[key]:
            coordinates(line)

    records = []
    last = None
    for line in protein.splitlines():
        key = residue_key(line) if line.startswith(ATOM_RECORDS) else None
        if last is not None and key != last:
            records.extend(additions.pop(last, ()))
        records.append(line)
        last = key
    if last is not None:
        records.extend(additions.pop(last, ()))
    if additions:
        raise ValueError("修复结果引用了当前输入中找不到的残基。")
    serial = 0
    for index, line in enumerate(records):
        if line.startswith(ATOM_RECORDS):
            serial += 1
            if serial > 99999:
                raise ValueError("补齐后的原子数超出 PDB 格式上限。")
            records[index] = f"{line[:6]}{serial:5d}{line[11:]}"
    return "\n".join([*records, ""])


def spdbv_temp_root():
    root = tempfile.gettempdir()
    if root.isascii():
        return root
    short_path = ctypes.windll.kernel32.GetShortPathNameW
    length = short_path(root, None, 0)
    if length:
        buffer = ctypes.create_unicode_buffer(length)
        if short_path(root, buffer, length) and buffer.value.isascii():
            return buffer.value
    raise ValueError("SPDBV 需要可写的英文临时路径。请将 Windows 的 TEMP 改为不含中文的目录后重启工作台。")


class RepairSession:
    def __init__(self, protein):
        for name in ("spdbv.exe", "libcurl.dll", "_stuff_/Rotolib.aa"):
            if not (SPDBV_DIR / name).is_file():
                raise ValueError(f"内置 SPDBV 缺少 {name}。请检查工作台的 tools/spdbv 目录。")
        self.temporary = tempfile.TemporaryDirectory(prefix="gmx-spdbv-", dir=spdbv_temp_root(), ignore_cleanup_errors=True)
        root = Path(self.temporary.name)
        try:
            app = root / "spdbv"
            shutil.copytree(SPDBV_DIR, app)
            (app / "temp").mkdir(exist_ok=True)
            work = app / "usrstuff"
            work.mkdir(exist_ok=True)
            self.input = work / "protein.pdb"
            self.input.write_text(protein, encoding="ascii")
            self.script = app / "repair_spdbv.txt"
            self.script.write_text(REPAIR_SCRIPT, encoding="ascii")
            self.output = work / "protein_repaired.pdb"
            self.finished = work / "repair_finished.txt"
            self.process = subprocess.Popen([str(app / "spdbv.exe")], cwd=app)
        except (OSError, ValueError):
            self.temporary.cleanup()
            raise

    def cleanup(self):
        if self.process.poll() is None:
            threading.Thread(target=self._cleanup_after_exit, daemon=True).start()
        else:
            self.temporary.cleanup()

    def _cleanup_after_exit(self):
        self.process.wait()
        self.temporary.cleanup()
