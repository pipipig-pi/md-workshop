"""Inspect the components of a single-model PDB before selecting the simulation system."""

import re
from collections import Counter, defaultdict
from pathlib import Path

from pdb_input import STANDARD_RESIDUES, WATER_RESIDUES, pdb_chain_residues
from receptor_ions import ATOM_RECORDS, ION_MODE, ion_candidate


NUCLEIC_RESIDUES = {"A", "C", "G", "I", "U", "DA", "DC", "DG", "DI", "DT", "DU"}
MODIFIED_RESIDUES = {"MSE", "SEC", "PYL", "SEP", "TPO", "PTR"}


def structure_version(path):
    stat = Path(path).stat()
    return stat.st_size, stat.st_mtime_ns


def residue_order(number):
    match = re.fullmatch(r"(-?\d+)([A-Za-z]?)", number)
    return (int(match[1]), match[2].upper()) if match else None


def pdb_sequence_gaps(atoms, remarks, sequence):
    observed = dict.fromkeys((line[22:27].strip(), line[17:20].strip()) for line in atoms)
    by_id = {number: name for number, name in observed}
    if len(by_id) != len(observed):
        return None
    if remarks:
        # REMARK 465 residue IDs are author IDs, including insertion codes.
        positions = [residue_order(number) for number in by_id]
        ordered = all(positions) and positions == sorted(positions)
        if any(number in by_id and by_id[number] != name for number, name in remarks):
            return None
        records = []
        for number, name in sorted(set(remarks), key=lambda item: residue_order(item[0])):
            if number in by_id:
                continue
            position = residue_order(number)
            location = ("N 端" if position < positions[0] else "C 端" if position > positions[-1] else "链内"
                        ) if ordered else "位置待核实"
            records.append((number, name, location, "REMARK 465"))
        if records:
            return records
    if not sequence or not set(sequence) <= STANDARD_RESIDUES:
        return None

    # Earliest and latest exact subsequence matches bound every valid mapping.
    # Agreement proves uniqueness without assuming author residue numbers are contiguous.
    names = list(by_id.values())
    forward, backward = [], []
    cursor = iter(enumerate(sequence, 1))
    for name in names:
        candidate = next((index for index, residue in cursor if residue == name), None)
        if candidate is None:
            return None
        forward.append(candidate)
    cursor = iter(zip(range(len(sequence), 0, -1), reversed(sequence)))
    for name in reversed(names):
        backward.append(next(index for index, residue in cursor if residue == name))
    if forward != backward[::-1]:
        return None
    present = set(forward)
    return [(str(index), name, "N 端" if index < forward[0] else "C 端" if index > forward[-1] else "链内",
             "SEQRES 序列对照（序列位置，疑似缺失）")
            for index, name in enumerate(sequence, 1) if index not in present]


def inspect_complex_pdb(path):
    path = Path(path)
    if path.suffix.casefold() != ".pdb":
        raise ValueError("请选择 .pdb 文件。")
    lines = path.read_text(encoding="ascii", errors="replace").splitlines()
    if sum(line.startswith("MODEL ") for line in lines) > 1:
        raise ValueError("请选择单模型 PDB。")
    chains, sites, remarks = [], defaultdict(list), defaultdict(list)
    conect, links, serials, other = [], [], set(), set()
    sequences = defaultdict(list)
    previous_chain = None
    for line in lines:
        if line.startswith(ATOM_RECORDS):
            if len(line) < 54 or not line[22:26].strip().lstrip("-").isdigit():
                raise ValueError("PDB 含有无效的原子坐标记录或残基编号。")
            serial = line[6:11].strip()
            if not serial or serial in serials:
                raise ValueError("PDB 原子编号缺失或重复。")
            serials.add(serial)
            name, chain, number = line[17:20].strip(), line[21].strip(), line[22:27].strip()
            if name in STANDARD_RESIDUES:
                if previous_chain != chain:
                    chains.append((chain, []))
                chains[-1][1].append(line)
                previous_chain = chain
            elif name not in WATER_RESIDUES:
                if name in NUCLEIC_RESIDUES or name in MODIFIED_RESIDUES or line.startswith("ATOM  "):
                    other.add(name)
                sites[name, chain, number].append(line)
        elif line.startswith("TER"):
            previous_chain = None
        elif line.startswith("CONECT"):
            conect.append(tuple(line[i:i + 5].strip() for i in range(6, len(line), 5) if line[i:i + 5].strip()))
        elif line.startswith("LINK  "):
            links.append(tuple((line[i:i + 3].strip(), line[i + 4:i + 5].strip(), line[i + 5:i + 10].strip())
                               for i in (17, 47)))
        elif line.startswith("SEQRES"):
            sequences[line[11:12].strip()].extend(line[19:70].split())
        elif line.startswith("REMARK 465"):
            name, chain = line[15:18].strip(), line[19:20].strip()
            number = line[21:27].strip()
            if name in STANDARD_RESIDUES and residue_order(number):
                remarks[chain].append((number, name))
    if not chains:
        raise ValueError("PDB 中没有识别到蛋白链。")

    groups = []
    labels = defaultdict(int)
    segments = Counter(chain for chain, _ in chains)
    for chain, atoms in chains:
        labels[chain] += 1
        name = chain or "未标记"
        if labels[chain] > 1:
            name += f"#{labels[chain]}"
        pdb = "\n".join([*atoms, "TER", "END", ""])
        residues = next(iter(pdb_chain_residues(pdb).values()))
        groups.append({"name": name, "segment": "", "pdb": pdb, "atoms": len(atoms),
                       "residues": len(residues), "first": atoms[0][22:27].strip(), "last": atoms[-1][22:27].strip(),
                       "sequence_gaps": pdb_sequence_gaps(atoms, remarks[chain], sequences[chain])
                       if segments[chain] == 1 else None})
    protein_serials = {line[6:11].strip() for _, atoms in chains for line in atoms}
    external_bonds = set()
    by_serial = defaultdict(list)
    for row in conect:
        if not row:
            continue
        by_serial[row[0]].append(row)
        for target in row[1:]:
            if (row[0] in protein_serials) != (target in protein_serials):
                external_bonds.update((row[0], target))
    linked_sites = {site for pair in links for site in pair}
    unsupported_residues = frozenset(other)
    ligands, ions = [], []
    for (name, chain, number), atoms in sites.items():
        if name in unsupported_residues:
            continue
        numbers = {line[6:11].strip() for line in atoms}
        linked = bool(numbers & external_bonds) or (name, chain, number) in linked_sites
        if len(atoms) == 1:
            candidate = ion_candidate(name, chain, number, atoms[0], linked=linked)
            ions.append(candidate)
            continue
        heavy = sum((line[76:78].strip() or line[12:16].strip().lstrip("0123456789")[:1]).upper() not in {"H", "D"}
                    for line in atoms)
        if linked or heavy < 2 or any(line[16].strip() for line in atoms):
            other.add(name)
            continue
        bonds = []
        for line in atoms:
            for row in by_serial[line[6:11].strip()]:
                local = [number.rjust(5) for number in row if number in numbers]
                if len(local) > 1:
                    bonds.append("CONECT" + "".join(local))
        ligands.append({"name": name, "chain": chain, "residue": number, "atoms": len(atoms),
                        "pdb": "\n".join([*atoms, *bonds, "END", ""])})
    return {"chains": groups, "ligands": ligands, "ions": ions, "other": sorted(other)}


def structural_ion_candidate(ion):
    return not ion["issue"] and ion["type"] not in {"NA", "CL"}


def recommended_system(content):
    chains, ligands = content["chains"], content["ligands"]
    ions = any(map(structural_ion_candidate, content["ions"]))
    if not ligands:
        return None if ions else "protein"
    if not 1 <= len(chains) <= 3 or content.get("other"):
        return None
    if ions:
        return ION_MODE if len(chains) >= 2 else None
    return "ligand"
