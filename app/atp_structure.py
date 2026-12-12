"""Prepare ATP in the input PDB pose using explicit phosphate chemistry."""

import math


# Heavy atom names follow the PDB Chemical Component Dictionary (ATP).
ATP_SINGLE_BONDS = (
    ("PA", "O5'"), ("PA", "O1A"), ("PA", "O3A"), ("O3A", "PB"),
    ("PB", "O1B"), ("PB", "O3B"), ("O3B", "PG"), ("PG", "O1G"), ("PG", "O2G"),
    ("O5'", "C5'"), ("C5'", "C4'"), ("C4'", "O4'"), ("O4'", "C1'"),
    ("C4'", "C3'"), ("C3'", "O3'"), ("C3'", "C2'"), ("C2'", "O2'"),
    ("C2'", "C1'"), ("C1'", "N9"), ("N9", "C4"), ("N9", "C8"),
    ("C4", "N3"), ("C2", "N1"), ("C6", "N6"), ("C6", "C5"), ("C5", "N7"),
)
ATP_DOUBLE_BONDS = (
    ("PA", "O2A"), ("PB", "O2B"), ("PG", "O3G"), ("C4", "C5"),
    ("C2", "N3"), ("C6", "N1"), ("C8", "N7"),
)
ATP_HEAVY_NAMES = {name for bond in ATP_SINGLE_BONDS + ATP_DOUBLE_BONDS for name in bond}
ATP_NEGATIVE_OXYGENS = ("O1A", "O1B", "O1G", "O2G")
PHOSPHATE_TERMINI = (("PA", {"O1A", "O2A"}), ("PB", {"O1B", "O2B"}), ("PG", {"O1G", "O2G", "O3G"}))
ATP3_MOL2_REQUIRED = "无法从 ATP PDB 确定 ATP³⁻ 的质子化位点。请提供明确键级和形式电荷的 −3 e ATP .mol2 文件。"


def atp3_bonding(coordinates, hydrogens, charge_marks):
    # ChEBI:57299 has one anionic oxygen per phosphate and one terminal phosphate OH.
    negative = {name for name, charge in charge_marks.items() if charge == "1-"}
    if len(negative) != 3 or len(charge_marks) != 3 or any(
            len(negative & oxygens) != 1 for _, oxygens in PHOSPHATE_TERMINI):
        raise ValueError(ATP3_MOL2_REQUIRED)

    gamma_neutral = PHOSPHATE_TERMINI[-1][1] - negative
    protonated = {name for _, oxygens in PHOSPHATE_TERMINI for name in oxygens
                  if any(math.dist(coordinates[name], point) <= 1.2 for point in hydrogens)}
    if not protonated and "O3G" in gamma_neutral:
        # Use the CCD-aligned P=O3G convention when the PDB omits the phosphate H.
        protonated = gamma_neutral - {"O3G"}
    if len(protonated) != 1 or not protonated <= gamma_neutral:
        raise ValueError(ATP3_MOL2_REQUIRED)

    double_bonds = {(left, right) for left, right in ATP_DOUBLE_BONDS if left not in {"PA", "PB", "PG"}}
    for phosphorus, oxygens in PHOSPHATE_TERMINI:
        double_bonds.add((phosphorus, next(iter(oxygens - negative - protonated))))
    return sorted(negative), double_bonds


def write_atp_structure(path, pdb_atoms, charge):
    atoms, charge_marks, hydrogens = {}, {}, []
    for line in pdb_atoms:
        name = line[12:16].strip().replace("*", "'")
        element = line[76:78].strip().upper() or name.lstrip("0123456789")[:1]
        xyz = tuple(float(line[start:start + 8]) for start in (30, 38, 46))
        if charge == -3 and (mark := line[78:80].strip()):
            charge_marks[name] = mark
        if element in {"H", "D"}:
            if charge == -3:
                hydrogens.append(xyz)
            continue
        if name not in ATP_HEAVY_NAMES or element != name[0] or name in atoms:
            raise ValueError(f"ATP 原子 {name} 无法唯一对应。请使用标准 ATP 原子名或提供对应净电荷的 ATP .mol2 文件。")
        atoms[name] = xyz
    if missing := ATP_HEAVY_NAMES - atoms.keys():
        raise ValueError(f"ATP 缺少重原子 {', '.join(sorted(missing))}。请提供完整 ATP 结构。")

    if charge == -3:
        negative, double_bonds = atp3_bonding(atoms, hydrogens, charge_marks)
    elif charge == -4:
        # ChEBI:30616 has no triphosphate OH groups.
        negative, double_bonds = ATP_NEGATIVE_OXYGENS, set(ATP_DOUBLE_BONDS)
    else:
        raise ValueError("ATP PDB 支持 −3 e 和 −4 e。请提供与目标净电荷匹配的 ATP .mol2 文件。")

    ids = {name: index for index, name in enumerate(atoms, 1)}
    bonds = ATP_SINGLE_BONDS + ATP_DOUBLE_BONDS
    rows = [f"ATP({-charge}-)", "  GROMACS Workbench", "",
            f"{len(atoms):3d}{len(bonds):3d}  0  0  0  0            999 V2000"]
    for name, xyz in atoms.items():
        coordinates = "".join(f"{value:10.4f}" for value in xyz)
        rows.append(f"{coordinates} {name[0]:<3} 0  0  0  0  0  0  0  0  0  0  0  0")
    for left, right in bonds:
        order = 2 if (left, right) in double_bonds else 1
        rows.append(f"{ids[left]:3d}{ids[right]:3d}{order:3d}  0  0  0  0")
    rows.extend([f"M  CHG{len(negative):3d}" + "".join(f"{ids[name]:4d}  -1" for name in negative), "M  END", ""])
    path.write_text("\n".join(rows), encoding="ascii")
