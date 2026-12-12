import json
import os
import string
import subprocess
import tempfile
from pathlib import Path

from receptor_ions import ion_candidate


APP_DIR = Path(__file__).resolve().parent
ROOT = APP_DIR.parent
TOOLS = ROOT / "tools"
PYMOL_PYTHON = TOOLS / "pymol" / "python.exe"
SOBTOP_DIR = TOOLS / "sobtop"
BUNDLED_GROMACS = TOOLS / "gromacs" / "bin" / "gmx.exe"
GROMACS_DEFAULT = Path(r"D:\GROMACS_MD\MDsoftware\gromacs\bin\gmx.exe")
OPEN_BABEL_DIR = TOOLS / "openbabel"
OPEN_BABEL_EXE = OPEN_BABEL_DIR / "obabel.exe"


def find_obabel():
    for path in (OPEN_BABEL_EXE, OPEN_BABEL_DIR / "plugin_charges.obf", OPEN_BABEL_DIR / "data" / "atomtyp.txt"):
        if not path.is_file():
            raise ValueError(f"内置 Open Babel 缺少文件：{path}")
    return str(OPEN_BABEL_EXE)


def obabel_environment():
    return {**os.environ, "BABEL_LIBDIR": str(OPEN_BABEL_DIR),
            "BABEL_DATADIR": str(OPEN_BABEL_DIR / "data")}


def inspect_cif(path):
    path = Path(path).resolve()
    if not path.is_file() or path.suffix.lower() not in {".cif", ".mmcif"}:
        raise ValueError("请选择有效的 AF3 CIF 文件。")
    if not PYMOL_PYTHON.is_file():
        raise ValueError("工作台工具目录缺少 PyMOL。")
    result = subprocess.run([str(PYMOL_PYTHON), "-B", str(APP_DIR / "cif_worker.py"), str(path)],
                            capture_output=True, text=True, encoding="utf-8", errors="replace",
                            creationflags=subprocess.CREATE_NO_WINDOW, timeout=60)
    try:
        data = json.loads(result.stdout.strip().splitlines()[-1])
    except (ValueError, IndexError) as error:
        raise ValueError("PyMOL 无法读取 CIF。" + result.stderr.strip()[-500:]) from error
    if result.returncode or "error" in data:
        raise ValueError(data.get("error", "PyMOL 无法读取 CIF。"))
    if not data["chains"]:
        raise ValueError("CIF 中没有识别到蛋白链。")
    data["ions"] = [ion_candidate(**item) for item in data.get("ions", [])]
    return data


def export_protein(chains, *, ligand_system=False, require_two=False):
    minimum = 2 if require_two else 1
    if ligand_system and not minimum <= len(chains) <= 3:
        raise ValueError(f"请选择 {minimum}–3 条蛋白链。")
    if not chains:
        raise ValueError("请至少选择一条蛋白链。")
    choices = string.ascii_uppercase + string.ascii_lowercase + string.digits
    if len(chains) > len(choices):
        raise ValueError("所选链数超出 PDB 可表示的范围。")
    reserved = {chain["name"] for chain in chains if chain["name"] in choices and len(chain["name"]) == 1}
    unused = iter(letter for letter in choices if letter not in reserved)
    mapping, records, used = [], [], set()
    for position, chain in enumerate(chains):
        name = chain["name"]
        if ligand_system:
            label = choices[position]
        else:
            label = name if len(name) == 1 and name in choices and name not in used else next(unused, None)
        if label is None:
            raise ValueError("无法为所选链分配互异的 PDB 链名。")
        used.add(label)
        atoms = [line for line in chain["pdb"].splitlines() if line.startswith(("ATOM  ", "HETATM"))]
        if len(atoms) != chain["atoms"]:
            raise ValueError(f"CIF 链 {name} 的导出原子数不一致。")
        for line in atoms:
            serial = len(records) + 1 - position
            if serial > 99999:
                raise ValueError("所选原子数超过 PDB 格式上限。")
            records.append(f"{line[:6]}{serial:5d}{line[11:21]}{label}{line[22:]}")
        records.append("TER")
        mapping.append({"source": name, "segment": chain["segment"], "pdb": label})
    return "\n".join([*records, "END", ""]), mapping


def pdb_atom_count(pdb):
    return sum(line.startswith(("ATOM  ", "HETATM")) for line in pdb.splitlines())


def complex_pdb(protein, ligand):
    protein_chains = {line[21] for line in protein.splitlines() if line.startswith(("ATOM  ", "HETATM"))}
    ligand_chains = {line[21] for line in ligand.splitlines() if line.startswith(("ATOM  ", "HETATM"))}
    if not protein_chains or len(ligand_chains) != 1:
        raise ValueError("复合物导出需要蛋白和一组配体原子。")
    chain = next(iter(ligand_chains))
    if chain == " " or chain in protein_chains:
        chain = next((key for key in string.ascii_uppercase + string.ascii_lowercase + string.digits
                      if key not in protein_chains), None)
        if chain is None:
            raise ValueError("PDB 中没有可分配给配体的链标识。")
    records, connections, serial = [], [], 0
    for source, is_ligand in ((protein, False), (ligand, True)):
        mapping, conect = {}, []
        for line in source.splitlines():
            if line.startswith(("ATOM  ", "HETATM")):
                old = line[6:11]
                serial += 1
                if serial > 99999 or old in mapping:
                    raise ValueError("原子编号重复或超出 PDB 格式上限。")
                mapping[old] = f"{serial:5d}"
                name = "HETATM" if is_ligand else line[:6]
                records.append(name + mapping[old] + line[11:21] + (chain if is_ligand else line[21]) + line[22:])
            elif line.startswith("TER") and records and records[-1] != "TER":
                records.append("TER")
            elif line.startswith("CONECT"):
                conect.append(line)
        if records and records[-1] != "TER":
            records.append("TER")
        for line in conect:
            atoms = [line[start:start + 5] for start in range(6, len(line), 5) if line[start:start + 5].strip()]
            try:
                connections.append("CONECT" + "".join(mapping[atom.rjust(5)] for atom in atoms))
            except KeyError as error:
                raise ValueError("原 PDB 的连接记录引用了未导出的原子。") from error
    return "\n".join([*records, *connections, "END", ""])


def write_pdb_export(path, pdb):
    temporary = None
    try:
        with tempfile.NamedTemporaryFile("w", encoding="ascii", dir=path.parent, delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(pdb)
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def open_pymol(path):
    # Run the bundled module directly so the launcher cannot reset the working directory.
    executable = TOOLS / "pymol" / "pythonw.exe"
    if not executable.is_file():
        raise ValueError("工作台工具目录缺少 PyMOL。")
    source = Path(path).resolve()
    if not source.is_file():
        raise ValueError("请先选择要查看的结构文件。")
    subprocess.Popen([str(executable), "-I", "-B", "-m", "pymol", "./" + source.name], cwd=source.parent)
