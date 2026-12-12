from collections import Counter


STANDARD_RESIDUES = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
WATER_RESIDUES = {"HOH", "WAT", "SOL", "TIP", "TIP3"}


def validate_protein(source):
    return protein_pdb(source.read_text(encoding="ascii", errors="replace").splitlines())


def protein_pdb(lines):
    residues = {line[17:20].strip() for line in lines if line.startswith(("ATOM  ", "HETATM"))}
    if not residues & STANDARD_RESIDUES:
        raise ValueError("PDB 文件中没有识别到标准蛋白残基。")
    extra = residues - STANDARD_RESIDUES - WATER_RESIDUES
    if extra or sum(line.startswith("MODEL ") for line in lines) > 1:
        detail = "、".join(sorted(extra)) or "多个模型"
        raise ValueError(f"PDB 含有 {detail}。请选择单模型纯蛋白。")
    return "\n".join(
        line for line in lines
        if (line.startswith(("ATOM  ", "HETATM")) and line[17:20].strip() in STANDARD_RESIDUES)
        or line.startswith("TER")
    ) + "\nEND\n"


def pdb_chain_preview(path):
    if path.suffix.casefold() != ".pdb":
        return {}
    try:
        protein = validate_protein(path)
    except (OSError, ValueError):
        return {}
    return pdb_chain_residues(protein)


def pdb_chain_residues(protein):
    lines = protein.splitlines()
    chains, counts = {}, Counter()
    previous = None
    for line in lines:
        if line.startswith("TER"):
            previous = None
        elif line.startswith(("ATOM  ", "HETATM")):
            if len(line) < 54 or not line[22:26].strip().lstrip("-").isdigit():
                return {}
            chain = line[21].strip() or "未标记"
            if chain != previous:
                counts[chain] += 1
                label = chain if counts[chain] == 1 else f"{chain}#{counts[chain]}"
                chains[label] = set()
                previous = chain
            chains[label].add((int(line[22:26]), line[26].strip()))
    return chains


def ligand_receptor(protein, *, require_two=False):
    chains, names = [], []
    previous = None
    for line in protein.splitlines():
        if line.startswith("TER"):
            previous = None
        elif line.startswith(("ATOM  ", "HETATM")):
            chain = line[21]
            if chain != previous:
                chains.append([])
                names.append(chain.strip() or "未标记")
                previous = chain
            chains[-1].append(line)
    minimum = 2 if require_two else 1
    if not minimum <= len(chains) <= 3:
        raise ValueError(f"请选择同一受体 PDB 中的 {minimum}–3 条蛋白链。")
    normalized, mapping = [], []
    for label, name, atoms in zip("ABC", names, chains):
        normalized.extend(line[:21] + label + line[22:] for line in atoms)
        normalized.append("TER")
        mapping.append({"source": name, "pdb": label})
    return "\n".join([*normalized, "END", ""]), mapping
