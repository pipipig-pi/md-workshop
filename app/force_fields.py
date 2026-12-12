import re


# GROMACS supplies equilibrated coordinate boxes for these point counts.
SOLVENT_COORDINATES = {
    "tip3p": "spc216.gro", "spc": "spc216.gro", "spce": "spc216.gro",
    "tip4p": "tip4p.gro", "tip4pew": "tip4p.gro",
}


def water_model_menu(directory):
    try:
        rows = (directory / "watermodels.dat").read_text(encoding="utf-8-sig", errors="replace").splitlines()
    except OSError:
        return ()
    return tuple(words[0] for row in rows if (words := row.split()) and not words[0].startswith(("#", ";")))


def available_water_models(top, identifier):
    directory = top / f"{identifier}.ff"
    return tuple(dict.fromkeys(
        model for model in water_model_menu(directory)
        if model in SOLVENT_COORDINATES and (directory / f"{model}.itp").is_file()
        and (top / SOLVENT_COORDINATES[model]).is_file()
    ))


def force_field_label(identifier):
    return "AMBER14SB_parmbsc1" if identifier.casefold() == "amber14sb_parmbsc1" else identifier.upper()


def amber_defaults_match(row):
    if len(row) < 5 or row[:3] != ["1", "2", "yes"]:
        return False
    try:
        return abs(float(row[3]) - 0.5) <= 1e-6 and abs(float(row[4]) - 0.833333) < 1e-4
    except ValueError:
        return False


def topology_defaults(path):
    """Read the active defaults from an installed force field or a preprocessed topology."""
    macros = set()
    enabled = [True]
    in_defaults = False
    with path.open(encoding="utf-8-sig", errors="replace") as stream:
        for raw in stream:
            line = raw.partition(";")[0].strip()
            if not line:
                continue
            if line.startswith("#"):
                parts = line[1:].split()
                if not parts:
                    continue
                op, *args = parts
                if op in {"ifdef", "ifndef"} and args:
                    condition = (args[0] in macros) == (op == "ifdef")
                    enabled.append(enabled[-1] and condition)
                elif op == "else" and len(enabled) > 1:
                    enabled[-1] = enabled[-2] and not enabled[-1]
                elif op == "endif" and len(enabled) > 1:
                    enabled.pop()
                elif enabled[-1] and args:
                    if op == "define":
                        macros.add(args[0])
                    elif op == "undef":
                        macros.discard(args[0])
                continue
            if not enabled[-1]:
                continue
            if line.startswith("["):
                if in_defaults:
                    break
                in_defaults = line.strip("[] ").lower() == "defaults"
            elif in_defaults:
                return line.split()
    return []


def amber_force_fields(top):
    if top is None or not top.is_dir():
        return ()
    choices = []
    for field in sorted(top.glob("*.ff"), key=lambda path: path.name.casefold()):
        identifier = field.stem
        if not field.is_dir() or not re.fullmatch(r"[A-Za-z0-9_-]+", identifier):
            continue
        definition = field / "forcefield.itp"
        if not all((field / name).is_file() for name in ("forcefield.itp", "aminoacids.rtp")):
            continue
        try:
            text = definition.read_text(encoding="utf-8-sig", errors="replace")
            is_amber = identifier.casefold().startswith("amber") or re.search(r"(?m)^\s*#\s*define\s+_FF_AMBER\b", text)
            if is_amber and available_water_models(top, identifier) and amber_defaults_match(topology_defaults(definition)):
                choices.append(identifier)
        except OSError:
            continue
    return tuple(choices)


def require_amber_force_field(top, identifier, water):
    if identifier not in amber_force_fields(top):
        raise ValueError(f"所选 GROMACS 引擎缺少可与 GAFF 配体搭配的 AMBER 力场 {identifier}。")
    if water not in available_water_models(top, identifier):
        raise ValueError(f"所选 AMBER 力场 {identifier} 缺少 {water} 的水拓扑或配套坐标。")
