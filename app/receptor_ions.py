from collections import defaultdict
import math

from pdb_input import STANDARD_RESIDUES, WATER_RESIDUES, protein_pdb


ION_MODE = "ligand_ions"
LIGAND_MODES = {"ligand", ION_MODE}
# Single-atom templates supplied by AMBER14SB_parmbsc1 with its TIP3P setup.
ION_CHARGES = {"CA": 2, "CL": -1, "NA": 1, "MG": 2, "K": 1, "RB": 1, "CS": 1, "LI": 1, "ZN": 2}
ION_ALIASES = {"CAL": "CA", "CLA": "CL", "SOD": "NA", "POT": "K"}
STRUCTURAL_ION_GROUP = "STRUCT_IONS"
ATOM_RECORDS = ("ATOM  ", "HETATM")
ION_CHAIN = "X"


def ion_candidate(name, chain, residue, pdb, *, element="", segment="", linked=False):
    atoms = [line for line in pdb.splitlines() if line.startswith(ATOM_RECORDS)]
    line = atoms[0] if len(atoms) == 1 else ""
    label = name.strip().upper().rstrip("+-0123456789")
    kind = ION_ALIASES.get(label, label)
    symbol = (element or line[76:78]).strip().upper() or kind
    charge = ION_CHARGES.get(kind) if symbol == kind and line else None
    reason = ""
    if charge is None:
        reason = "缺少匹配的单原子离子参数"
    elif linked:
        reason = "有成键记录，需要配套的成键参数"
    else:
        declared = line[78:80].strip()
        if declared and declared != f"{abs(charge)}{'+' if charge > 0 else '-'}":
            reason = "原文件电荷与力场离子模板不符"
    return {"name": name, "chain": chain, "residue": residue, "segment": segment,
            "element": symbol.title(), "type": kind, "charge_e": charge, "atom_record": line, "issue": reason}


def ion_identity(ion):
    return ion["name"], ion["chain"], ion["residue"], ion["segment"]


def ion_label(ion):
    location = " ".join(filter(None, (ion["chain"], ion["residue"]))) or "未标记"
    suffix = ion["issue"] or f"{ion['charge_e']:+d} e"
    return f"{ion['element']} · 链/残基 {location} · {ion['name']} · {suffix}"


def read_ion_receptor(path):
    lines = path.read_text(encoding="ascii", errors="replace").splitlines()
    if sum(line.startswith("MODEL ") for line in lines) > 1:
        raise ValueError("请选择单模型的含离子受体 PDB。")
    protein, sites, bonds, links = [], defaultdict(list), set(), set()
    for line in lines:
        if line.startswith(ATOM_RECORDS):
            name = line[17:20].strip()
            if name in STANDARD_RESIDUES:
                protein.append(line)
            elif name not in WATER_RESIDUES:
                sites[line[17:27]].append(line)
        elif line.startswith("TER"):
            protein.append(line)
        elif line.startswith("CONECT"):
            serials = {line[i:i + 5].strip() for i in range(6, len(line), 5)} - {""}
            if len(serials) > 1:
                bonds.update(serials)
        elif line.startswith("LINK  "):
            links.update((line[17:27], line[47:57]))
    ions = []
    for site, atoms in sites.items():
        name = site[:3].strip()
        if len(atoms) != 1:
            raise ValueError(f"受体 PDB 的 {name} {site[4:].strip()} 含多个原子或替代位置。"
                             "受体 PDB 应包含蛋白和单原子离子，配体请单独输入。")
        ions.append(ion_candidate(name, site[4:5].strip(), site[5:].strip(), atoms[0],
                                  linked=site in links or atoms[0][6:11].strip() in bonds))
    return protein_pdb(protein), ions


def selected_receptor_ions(candidates, selected=None):
    available = {ion_identity(ion): ion for ion in candidates}
    if selected is not None:
        try:
            candidates = [available[ion_identity(ion)] for ion in selected]
        except KeyError as error:
            raise ValueError("受体 PDB 中的离子与已选记录不同，请重新选择。") from error
    if not candidates:
        raise ValueError("请选择至少一个要保留的结构离子。")
    if len({ion_identity(ion) for ion in candidates}) != len(candidates):
        raise ValueError("结构离子记录重复，请核对链标识和残基号。")
    for ion in candidates:
        if ion["issue"]:
            raise ValueError(f"结构离子 {ion_label(ion)}。")
    return candidates


def receptor_with_ions(protein, ions):
    lines, serial = [], 0
    for line in protein.splitlines():
        if line.startswith(ATOM_RECORDS):
            serial += 1
            lines.append(f"{line[:6]}{serial:5d}{line[11:]}")
        elif line.startswith("TER"):
            lines.append("TER")
    if lines[-1] != "TER":
        lines.append("TER")
    if len(ions) > 9999 or serial + len(ions) > 99999:
        raise ValueError("受体原子数或结构离子数超过 PDB 编号范围。")
    for number, ion in enumerate(ions, 1):
        line, kind = ion["atom_record"], ion["type"]
        try:
            coordinates = [float(line[start:start + 8]) for start in (30, 38, 46)]
        except ValueError as error:
            raise ValueError(f"结构离子 {ion_label(ion)} 的坐标无效。") from error
        if not all(map(math.isfinite, coordinates)):
            raise ValueError(f"结构离子 {ion_label(ion)} 的坐标无效。")
        lines.extend((f"HETATM{serial + number:5d} {kind:>4} {kind:>3} {ION_CHAIN}{number:4d} "
                      f"{line[27:76]:49}{kind:>2}", "TER"))
    return "\n".join([*lines, "END", ""])
