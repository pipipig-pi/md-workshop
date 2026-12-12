import json
import math
import os
import re
import shutil
import subprocess
from collections import Counter
from decimal import Decimal
from pathlib import Path

from atp_structure import write_atp_structure
from force_fields import amber_defaults_match
from ligand_parameters import (ARCHIVED_ROUTES, ATP_CHARGE, ATP_REFERENCE, ATP_SOURCE, ROUTES,
                               amber_command, default_multiwfn, parameter_options)
from molecular_tools import OPEN_BABEL_EXE, SOBTOP_DIR, find_obabel, obabel_environment
from receptor_ions import ATOM_RECORDS, STRUCTURAL_ION_GROUP
from trajectory_analysis import (COMPLEX_CHAIN_GROUPS, PROTEIN_AB_GROUP, append_ndx, manual_bounds,
                                 manual_group, protein_atoms, read_ndx)


def run_tool(workflow, directory, executable, *arguments, stdin=None, env=None, timeout=180, label=None, key=None, prefix=()):
    label = label or Path(executable).name
    tool = Path(label).stem.casefold()
    arguments, stdin = workflow.edit_command(key, tool, arguments, stdin)
    command = [str(executable), *prefix, *arguments]
    workflow.record_command(directory, command, stdin, tool, label)
    log_line = "$ " + subprocess.list2cmdline(command)
    workflow.emit("log", log_line)
    with (workflow.directory / "workflow.log").open("a", encoding="utf-8") as log:
        log.write(log_line + "\n")
        try:
            result = subprocess.run(command, cwd=directory, input=stdin, text=True, encoding="utf-8",
                                    errors="replace", stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    creationflags=subprocess.CREATE_NO_WINDOW, timeout=timeout, env=env)
        except subprocess.TimeoutExpired as error:
            output = error.stdout or b""
            log.write(output.decode("utf-8", errors="replace") if isinstance(output, bytes) else output)
            raise ValueError(f"{label} 超时。请查看运行日志。") from error
        log.write(result.stdout + "\n")
    if result.returncode:
        lines = result.stdout.splitlines()
        diagnostic = [line.strip() for line in lines
                      if "Unrecognized atomic name" in line or line.lstrip().startswith("forrtl: severe")]
        detail = "\n".join(diagnostic[:4] or lines[-8:])
        raise ValueError(f"{label} 失败。\n{detail}")
    return result.stdout


def sobtop_mol2(source, destination, atoms, *, chg=False):
    charges = [Decimal(0) if chg else Decimal(atom[8]) for atom in atoms]
    total = sum(charges)
    correction = Decimal(round(total)) - total
    if correction:
        rounding_limit = charge_rounding_limit(charges)
        if abs(correction) > rounding_limit:
            raise ValueError(f"配体净电荷不符。预期值 {round(total):+d} e，Open Babel MOL2 检测值 {total:+f} e，"
                             "差异超过舍入范围。")
        charges = distribute_rounding(charges, correction)
    write_mol2_charges(source, destination, charges if chg or correction else None, sobtop=True)
    return correction


def charge_rounding_limit(charges):
    return sum(Decimal(10) ** charge.as_tuple().exponent for charge in charges) / 2


def distribute_rounding(charges, difference):
    shift = (difference / len(charges)).quantize(Decimal("0.00000001"))
    normalized = [charge + shift for charge in charges]
    normalized[-1] += difference - len(charges) * shift
    return normalized


def write_mol2_charges(source, destination, charges, *, sobtop=False):
    replacement = iter(charges) if charges is not None else None
    lines = []
    section = b""
    for line in source.read_bytes().splitlines(keepends=True):
        marker = line.strip()
        if marker.startswith(b"@<TRIPOS>"):
            section = marker
        elif replacement is not None and section == b"@<TRIPOS>ATOM" and marker:
            field = list(re.finditer(rb"\S+", line))[8]
            charge = format(next(replacement), "f").encode("ascii")
            line = line[:field.start()] + charge + line[field.end():]
        if not sobtop or section != b"@<TRIPOS>UNITY_ATOM_ATTR":
            lines.append(line)
    destination.write_bytes(b"".join(lines))


def mol2_formal_charges(path):
    text = path.read_text(encoding="utf-8", errors="replace")
    metadata = re.search(r"(?ms)^@<TRIPOS>UNITY_ATOM_ATTR[^\n]*\n(.*?)(?=^@<TRIPOS>|\Z)", text)
    if not metadata:
        return {}
    charges = {}
    rows = iter(line.split() for line in metadata[1].splitlines() if line.strip())
    for header in rows:
        atom, count = map(int, header)
        for _ in range(count):
            key, *values = next(rows, [])
            if key == "charge":
                charges[atom] = int(values[0])
    return charges


def mol2_formal_charge(path):
    charges = mol2_formal_charges(path)
    return sum(charges.values()) if charges else None


def mol2_atoms(path, *, require_connected=False):
    text = path.read_text(encoding="utf-8", errors="replace")
    sections = re.split(r"(?m)^@<TRIPOS>([^\r\n]+)\s*$", text)
    names = sections[1::2]
    if names.count("MOLECULE") != 1 or names.count("ATOM") != 1:
        raise ValueError("MOL2 文件必须包含一份配体。")
    content = dict(zip(names, sections[2::2]))
    atoms = [line.split() for line in content["ATOM"].splitlines() if line.strip()]
    if not atoms or any(len(atom) < 6 for atom in atoms):
        raise ValueError("MOL2 缺少有效的原子记录。")
    if require_connected:
        neighbors = {int(atom[0]): set() for atom in atoms}
        for line in content.get("BOND", "").splitlines():
            if line.strip():
                _, a, b, *_ = line.split()
                neighbors[int(a)].add(int(b))
                neighbors[int(b)].add(int(a))
        visited, todo = set(), [next(iter(neighbors))]
        while todo:
            current = todo.pop()
            if current not in visited:
                visited.add(current)
                todo.extend(neighbors[current] - visited)
        if len(visited) != len(atoms):
            raise ValueError("配体存在断开的分子片段，请核对 MOL2 的键型和连接关系。")
    return atoms


def pdb_ligand(path):
    lines = [line for line in path.read_text(encoding="ascii", errors="replace").splitlines()
             if line.startswith(("ATOM  ", "HETATM"))]
    if not lines or len({line[17:27] for line in lines}) != 1:
        raise ValueError("配体 PDB 须包含一份小分子。")
    return lines


def pdb_formal_charge(lines):
    charges = [line[78:80].strip() for line in lines]
    values = [int(charge[1] + charge[0]) for charge in charges if re.fullmatch(r"\d[+-]", charge)]
    return sum(values) if values else None


def is_atp_ligand(text, suffix):
    if suffix == ".pdb":
        return any(line.startswith(("ATOM  ", "HETATM")) and line[17:20].strip().upper() == "ATP"
                   for line in text.splitlines())
    blocks = re.split(r"(?m)^@<TRIPOS>([^\r\n]+)\s*$", text)
    sections = dict(zip(blocks[1::2], blocks[2::2]))
    title = sections.get("MOLECULE", "").strip().splitlines()
    names = title[:1] + [row.split()[1] for row in sections.get("SUBSTRUCTURE", "").splitlines()
                         if len(row.split()) >= 2]
    return any(re.fullmatch(r"ATP(?:1|\^?[34][-−]|\([34][-−]\)|[³⁴]⁻)?", name.strip(), re.IGNORECASE)
               for name in names)


def verify_net_charge(detected, expected, source, *, tolerance=0):
    if not math.isfinite(detected) or abs(detected - expected) > tolerance:
        raise ValueError(f"配体净电荷不符。填写值 {expected:+d} e，{source}检测值 {detected:+.4f} e。"
                         "请核对配体的质子化状态、键级和形式电荷。")


def heavy_mol2(atoms):
    return [(atom[5].split(".")[0].upper(), tuple(float(value) for value in atom[2:5]))
            for atom in atoms if atom[5].split(".")[0].upper() not in {"H", "D"}]


def heavy_pdb(lines):
    elements = [line[76:78].strip().upper() or re.sub(r"[^A-Z]", "", line[12:16].upper())[:1] for line in lines]
    return [(element, tuple(float(line[start:start + 8]) for start in (30, 38, 46)))
            for element, line in zip(elements, lines) if element not in {"H", "D"}]


def compare_heavy_atoms(source, converted, *, tolerance=0.002):
    if len(source) < 2 or Counter(a[0] for a in source) != Counter(a[0] for a in converted):
        raise ValueError("配体转换前后的重原子数或元素不一致。")
    remaining = list(converted)
    for element, xyz in source:
        match = next((i for i, (other, point) in enumerate(remaining)
                      if other == element and math.dist(xyz, point) <= tolerance), None)
        if match is None:
            raise ValueError("配体转换后的重原子坐标发生变化。请检查原始配体文件。")
        remaining.pop(match)


def itp_sections(path):
    data, section = {}, ""
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        entry = line.split(";", 1)[0].strip()
        if match := re.fullmatch(r"\[\s*(\w+)\s*\]", entry):
            section = match[1].lower()
            data.setdefault(section, [])
        elif entry and not entry.startswith("#"):
            data.setdefault(section, []).append(entry.split())
    return data


def gro_parts(path):
    lines = path.read_text(encoding="ascii", errors="replace").splitlines()
    if len(lines) < 3 or int(lines[1]) != len(lines) - 3:
        raise ValueError(f"{path.name} 的 GRO 原子记录数不一致。")
    return lines[2:-1], lines[-1]


def gro_position(line):
    values = tuple(float(value) for value in re.findall(r"[+-]?\d+\.\d+", line[20:])[:3])
    if len(values) != 3:
        raise ValueError("配体 GRO 原子记录缺少完整的 X、Y、Z 坐标。")
    return values


def checked_mol2(path, heavy, expected):
    atoms = mol2_atoms(path, require_connected=True)
    compare_heavy_atoms(heavy, heavy_mol2(atoms))
    if any(len(atom) < 9 for atom in atoms):
        raise ValueError("Open Babel 输出缺少配体部分电荷。")
    charge = math.fsum(float(atom[8]) for atom in atoms)
    if not math.isfinite(charge):
        raise ValueError(f"配体净电荷 {charge:.4f} e 未接近整数，请核对质子化状态与键型。")
    declared = mol2_formal_charge(path)
    target = expected if expected is not None else declared if declared is not None else round(charge)
    verify_net_charge(charge, target, "Open Babel MOL2 逐原子电荷", tolerance=0.02)
    if declared is not None:
        verify_net_charge(declared, target, "Open Babel MOL2 形式电荷")
    return atoms, charge


def reuse_prepared_mol2(previous, source, destination, heavy, expected):
    if previous is None:
        return None
    prior_ligand = previous / "ligand"
    prior_input = prior_ligand / source.name
    if not prior_input.is_file() or prior_input.read_bytes() != source.read_bytes():
        return None
    candidate = prior_ligand / "lig-obabel.mol2"
    if not candidate.is_file():
        return None
    try:
        data = checked_mol2(candidate, heavy, expected)
    except (ValueError, KeyError):
        return None
    shutil.copyfile(candidate, destination)
    intermediate = prior_ligand / "lig_noh.mol2"
    if intermediate.is_file():
        shutil.copyfile(intermediate, destination.parent / intermediate.name)
    return data


def prepare_ligand(workflow, work, inputs, previous=None, options=None):
    config = parameter_options(options)
    source = next(iter(inputs.glob("ligand.*")), None)
    if source is None:
        raise ValueError("项目缺少配体结构。")
    directory = work / "ligand"
    directory.mkdir()
    if source.suffix == ".mol2":
        heavy = heavy_mol2(mol2_atoms(source))
        declared = mol2_formal_charge(source)
        source_label = "输入 MOL2 形式电荷"
    else:
        pdb_atoms = pdb_ligand(source)
        heavy = heavy_pdb(pdb_atoms)
        declared = pdb_formal_charge(pdb_atoms)
        source_label = "输入 PDB 电荷列"
        if (inputs / "original.cif").is_file():
            source_label = "AF3 导出 PDB 电荷列"
    local = directory / source.name
    shutil.copyfile(source, local)
    route = config["route"]
    target = config.get("charge")
    atp = route in ROUTES and is_atp_ligand(source.read_text(encoding="utf-8", errors="replace"), source.suffix)
    try:
        if route in ROUTES:
            molecule, seeds = prepare_charged_ligand(
                workflow, directory, local, heavy, target, atp=atp, atp4_template=config.get("atp4_template", False))
            if route == "openbabel":
                seed = directory / "lig-gasteiger-input.mol2"
                write_mol2_charges(molecule, seed, seeds)
                charge = prepare_openbabel_ligand(workflow, directory, local, previous, heavy, target, seed=seed)
            else:
                charge = prepare_am1bcc(workflow, directory, molecule, heavy, config)
        elif route == "legacy":
            charge = prepare_openbabel_ligand(workflow, directory, local, previous, heavy, declared)
        elif route == "peoe":
            charge = prepare_peoe(workflow, directory, local, heavy, declared, config)
        elif config["kind"] == "atp":
            charge = prepare_atp(workflow, directory, local, heavy, config, inputs / "ligand-parameters")
        else:
            charge = import_ligand_topology(workflow, directory, heavy, declared, config, inputs / "ligand-parameters")
    except ValueError as error:
        with (workflow.directory / "workflow.log").open("a", encoding="utf-8") as log:
            log.write(f"配体建系停止 · {error}\n")
        raise
    label = ROUTES.get(route) or ARCHIVED_ROUTES[route]
    source_info = {**config, "method": label, "charge_e": charge, "input_charge_e": declared,
                   "input_charge_source": source_label}
    if route in ROUTES:
        source_info["prepared_formal_charge_e"] = sum(seeds)
    if config.get("kind") == "atp":
        source_info.update(reference=ATP_REFERENCE, source=ATP_SOURCE)
    (directory / "parameters.json").write_text(json.dumps(source_info, ensure_ascii=False, indent=2), encoding="utf-8")
    recorded = f"{declared:+d} e" if declared is not None else "未声明"
    selected = f" · 计算目标 {target:+d} e" if target is not None else ""
    note = f"配体参数 · {label} · {source_label} {recorded}{selected} · 最终 ITP 净电荷 {charge:+.4f} e"
    workflow.emit("log", note)
    with (workflow.directory / "workflow.log").open("a", encoding="utf-8") as log:
        log.write(note + "\n")
    return directory


def prepare_openbabel_ligand(workflow, directory, local, previous, heavy, expected, *, seed=None):
    prepared = directory / "lig-obabel.mol2"
    environment = obabel_environment()
    edits = getattr(workflow, "data", {}).get("command_edits", {}).get("setup", {})
    reuse = seed is None and not {"obabel-legacy-remove", "obabel-legacy-charge"}.intersection(edits)
    reused = reuse_prepared_mol2(previous, local, prepared, heavy, expected) if reuse else None
    if seed is not None:
        workflow.emit("substep", ("计算 Gasteiger 电荷", "以计算结构的原子形式电荷为初值，重新计算部分电荷。"))
        run_tool(workflow, directory, find_obabel(), seed.name, "-O", prepared.name, "--partialcharge", "gasteiger",
                 env=environment, key="obabel-charge")
        atoms, charge = checked_mol2(prepared, heavy, expected)
    elif reused is not None:
        atoms, charge = reused
        note = f"沿用上次与原输入匹配的配体 MOL2，已核对键连通、重原子坐标和净电荷 {charge:.4f} e。"
        workflow.emit("log", note)
        with (workflow.directory / "workflow.log").open("a", encoding="utf-8") as log:
            log.write(note + "\n")
    else:
        obabel = find_obabel()
        workflow.emit("substep", ("配体加氢与电荷", "核对配体连接关系，补氢并计算 Gasteiger 电荷。"))
        run_tool(workflow, directory, obabel, local.name, "-O", "lig_noh.mol2", "-d", env=environment, key="obabel-legacy-remove")
        run_tool(workflow, directory, obabel, "lig_noh.mol2", "-O", "lig-obabel.mol2", "-h",
                 "--partialcharge", "gasteiger", env=environment, key="obabel-legacy-charge")
        atoms, charge = checked_mol2(prepared, heavy, expected)
    compatible = directory / "lig.mol2"
    correction = sobtop_mol2(prepared, compatible, atoms)
    if correction:
        note = f"配体电荷舍入校正 · {charge:.8f} e → {round(charge):+d} e，合计调整 {correction:+f} e。原始 MOL2 已归档。"
        workflow.emit("log", note)
        with (workflow.directory / "workflow.log").open("a", encoding="utf-8") as log:
            log.write(note + "\n")
        atoms = mol2_atoms(compatible)
        charge = round(charge)
    sobtop(workflow, directory, environment)
    return check_sobtop_result(directory, atoms, round(charge) if expected is None else expected)


def sobtop(workflow, directory, environment, *, chg=False):
    program = SOBTOP_DIR / "sobtop.exe"
    if not program.is_file():
        raise ValueError("工作台工具目录缺少 Sobtop。")
    for path in SOBTOP_DIR.iterdir():
        if path.is_file() and path.suffix.lower() in {".exe", ".dll", ".dat", ".def", ".ini"}:
            shutil.copyfile(path, directory / path.name)
    config = directory / "sobtop.ini"
    if config.is_file():
        content = config.read_text(encoding="utf-8")
        content = re.sub(r'(?m)^(\s*OpenBabel_cmd\s*=\s*)"[^"\n]*"',
                         lambda match: f'{match[1]}"{OPEN_BABEL_EXE}"', content)
        if chg:
            content = re.sub(r"(?m)^(\s*ichggeom\s*=\s*)\d+", r"\g<1>0", content)
        config.write_text(content, encoding="utf-8")
    charge_menu = "7\n10\nlig.chg\n0\n" if chg else ""
    workflow.emit("substep", ("生成配体拓扑", "Sobtop 使用 Multiwfn 的 PEOE 电荷。" if chg else "Sobtop 沿用 MOL2 电荷。"))
    run_tool(workflow, directory, directory / program.name, "lig.mol2",
             stdin=f"2\n\n{charge_menu}1\n2\n4\n\n\n0\n", env=environment, key="sobtop-peoe" if chg else "sobtop")


def check_sobtop_result(directory, atoms, charge):
    for name in ("lig.gro", "lig.itp", "lig.top"):
        if not (directory / name).is_file():
            raise ValueError(f"Sobtop 未生成 {name}。请核对配体参数化日志。")
    topology = itp_sections(directory / "lig.itp")
    itp_atoms = topology.get("atoms", [])
    coordinates, _ = gro_parts(directory / "lig.gro")
    if len(atoms) != len(itp_atoms) or len(atoms) != len(coordinates):
        raise ValueError("配体 MOL2、GRO 与 ITP 原子数不一致。")
    detected = math.fsum(float(row[6]) for row in itp_atoms)
    verify_net_charge(detected, charge, "Sobtop 最终 ITP 逐原子电荷", tolerance=1e-6)
    if any(abs(float(row[6]) - float(atom[8])) > 0.0002 or row[4] != line[10:15].strip()
           or math.dist([float(item) / 10 for item in atom[2:5]], [float(line[i:i + 8]) for i in (20, 28, 36)]) > 0.001
           for row, atom, line in zip(itp_atoms, atoms, coordinates)):
        raise ValueError("Sobtop 的原子顺序、坐标或电荷与输入 MOL2 不一致。")
    return detected


def prepare_hydrogenated(workflow, directory, local, heavy, environment, *, rebuild=False):
    obabel = find_obabel()
    source = directory / "lig-h.mol2"
    if rebuild:
        intermediate = directory / "lig-noh.mol2"
        run_tool(workflow, directory, obabel, local.name, "-O", intermediate.name, "-d", env=environment, key="obabel-remove-h")
        local = intermediate
    run_tool(workflow, directory, obabel, local.name, "-O", source.name, "-h", env=environment, key="obabel-hydrogen")
    atoms = mol2_atoms(source, require_connected=True)
    compare_heavy_atoms(heavy, heavy_mol2(atoms))
    return source, atoms


def prepare_charged_ligand(workflow, directory, local, heavy, target, *, atp=False, atp4_template=False):
    workflow.emit("substep", ("准备配体计算结构", f"核对键级和质子化状态，计算目标净电荷 {target:+d} e。"))
    if atp and local.suffix.lower() == ".pdb":
        if target == ATP_CHARGE and not atp4_template:
            raise ValueError("请在工作台确认使用内置 ATP⁴⁻ 模板，或提供对应 −4 e 的 ATP .mol2 文件。")
        atp_input = directory / f"atp{-target}.mol"
        write_atp_structure(atp_input, pdb_ligand(local), target)
        local = atp_input
    molecule, atoms = prepare_hydrogenated(workflow, directory, local, heavy, obabel_environment())
    formal = mol2_formal_charges(molecule)
    detected = sum(formal.values())
    if detected != target:
        raise ValueError(f"配体净电荷不符。填写 {target:+d} e，补氢后检测为 {detected:+d} e。"
                         f"请提供对应 {target:+d} e 的 .mol2 文件，并明确标注质子化位点、键级和形式电荷。")
    if atp and target in (-3, ATP_CHARGE):
        expected = Counter({"C": 10, "H": 16 + target, "N": 5, "O": 13, "P": 3})
        elements = Counter(atom[5].split(".")[0].upper() for atom in atoms)
        if elements != expected:
            raise ValueError(f"ATP 填写 {target:+d} e 时，补氢后应含 31 个重原子和 {expected['H']} 个氢。"
                             f"实际检测到 {len(atoms)} 个原子。请核对对应净电荷的 ATP .mol2 文件。")
    return molecule, [formal.get(int(atom[0]), 0) for atom in atoms]


def checked_peoe_charges(path, atoms):
    if not path.is_file():
        raise ValueError("Multiwfn 未输出 PEOE 电荷文件 lig-h.chg。请查看运行日志。")
    rows = [line.split() for line in path.read_text(encoding="ascii").splitlines() if line.strip()]
    if len(rows) != len(atoms) or any(len(row) != 5 for row in rows):
        raise ValueError("Multiwfn .chg 的格式或原子数与 MOL2 不一致。")
    for row, atom in zip(rows, atoms):
        element = atom[5].split(".")[0].upper()
        distance = math.dist(tuple(map(float, row[1:4])), tuple(map(float, atom[2:5])))
        if row[0].upper() != element or not distance <= 0.002:
            raise ValueError("Multiwfn .chg 的元素、坐标或原子顺序与 MOL2 不一致。")
    charges = [float(row[4]) for row in rows]
    if any(not math.isfinite(value) for value in charges) or abs(math.fsum(charges)) > 0.0001:
        raise ValueError("Multiwfn 的 PEOE 电荷总和与中性配体不一致。请核对配体的质子化状态。")
    return rows, charges


def prepare_peoe(workflow, directory, local, heavy, expected, config):
    if expected not in (None, 0) or (local.suffix == ".mol2" and mol2_formal_charge(local) not in (None, 0)):
        raise ValueError("此 PEOE 选项用于中性配体。请为带电配体选择匹配参数或 GAFF2 + AM1-BCC。")
    selected = config["multiwfn"] or default_multiwfn()
    if not selected or not Path(selected).is_file():
        raise ValueError("找不到 Multiwfn.exe。请在拓扑设置中选择本机的 Multiwfn 程序。")
    program = Path(selected).resolve()
    settings = program.with_name("settings.ini")
    if settings.is_file():
        shutil.copyfile(settings, directory / settings.name)
    environment = obabel_environment()
    environment["PATH"] = str(program.parent) + os.pathsep + environment["PATH"]
    workflow.emit("substep", ("计算 PEOE 电荷", "用 Multiwfn 读取已加氢的 MOL2 并导出逐原子电荷。"))
    source, atoms = prepare_hydrogenated(workflow, directory, local, heavy, environment, rebuild=True)
    if mol2_formal_charge(source) not in (None, 0):
        raise ValueError("补氢后的配体带有净电荷。请核对质子化状态，或使用 GAFF2 + AM1-BCC。")
    run_tool(workflow, directory, program, source.name, stdin="7\n19\ny\n0\nq\n", env=environment, key="multiwfn")
    rows, charges = checked_peoe_charges(source.with_suffix(".chg"), atoms)
    charges[-1] = -math.fsum(charges[:-1])
    (directory / "lig.chg").write_text("".join(f"{' '.join(row[:4])} {charge:.10f}\n"
                                               for row, charge in zip(rows, charges)), encoding="ascii")
    sobtop_mol2(source, directory / "lig.mol2", atoms, chg=True)
    sobtop(workflow, directory, environment, chg=True)
    check_sobtop_result(directory, [atom[:8] + [str(charge)] for atom, charge in zip(atoms, charges)], 0)
    return 0


def run_amber(workflow, directory, config, program, *arguments):
    executable, prefix, environment = amber_command(config["amber_prefix"], directory, program)
    return run_tool(workflow, directory, executable, *arguments, prefix=prefix, env=environment, timeout=1200,
                    label=program, key="parmed" if program == "python" else program)


AMBER_DEFAULTS = "1 2 yes 0.5 0.8333"
SECTION_HEADER = re.compile(r"^\s*\[\s*(\w+)\s*\]")


def standalone_topology(source, directory):
    sections = itp_sections(source)
    if (defaults := sections.get("defaults")) and not amber_defaults_match(defaults[0]):
        raise ValueError("配体拓扑的 [ defaults ] 与工作台的 AMBER 力场不兼容。")
    if len(sections.get("moleculetype", [])) != 1 or not sections.get("atoms"):
        raise ValueError("拓扑必须包含一份配体的 [ moleculetype ] 和 [ atoms ]。")
    section = ""
    content = []
    for line in source.read_text(encoding="utf-8-sig").splitlines():
        if re.match(r"\s*#\s*include\b", line):
            raise ValueError("请导入展开外部引用后的一份自包含配体 ITP 或 TOP。")
        if match := SECTION_HEADER.match(line):
            section = match[1].lower()
        if section not in {"defaults", "system", "molecules"}:
            content.append(line)
    (directory / "lig.itp").write_text("\n".join(content) + "\n", encoding="utf-8")
    molecule = sections["moleculetype"][0][0]
    (directory / "lig.top").write_text(f'[ defaults ]\n{AMBER_DEFAULTS}\n\n#include "lig.itp"\n\n'
                                       f'[ system ]\n{molecule}\n\n[ molecules ]\n{molecule} 1\n', encoding="utf-8")


ELEMENT_MASSES = {"B": 10.81, "C": 12.01, "N": 14.01, "O": 16.0, "F": 19.0, "SI": 28.09, "P": 30.97,
                  "S": 32.06, "CL": 35.45, "SE": 78.97, "BR": 79.90, "I": 126.90}


def verify_ligand_topology(directory, heavy, expected, *, tolerance=0.002):
    sections = itp_sections(directory / "lig.itp")
    atoms = sections["atoms"]
    coordinates, _ = gro_parts(directory / "lig.gro")
    if len(coordinates) != len(atoms):
        raise ValueError("配体 GRO 与 ITP 原子数不一致。")
    masses = {row[0]: float(row[-5]) for row in sections.get("atomtypes", []) if len(row) >= 6}
    converted = []
    for i, (row, line) in enumerate(zip(atoms, coordinates), 1):
        if len(row) < 7 or int(row[0]) != i or row[4][:5] != line[10:15].strip():
            raise ValueError("配体 GRO 与 ITP 的原子顺序或名称不一致。")
        mass = float(row[7]) if len(row) > 7 else masses.get(row[1])
        if mass is None or mass <= 0:
            raise ValueError(f"配体原子 {row[4]} 缺少可用于核对的质量。")
        if mass < 2.2:
            continue
        element = min(ELEMENT_MASSES, key=lambda name: abs(ELEMENT_MASSES[name] - mass))
        if abs(ELEMENT_MASSES[element] - mass) > 0.6:
            raise ValueError(f"配体原子 {row[4]} 的元素无法按 ITP 质量核对。")
        converted.append((element, tuple(value * 10 for value in gro_position(line))))
    compare_heavy_atoms(heavy, converted, tolerance=0.012)
    charge = math.fsum(float(row[6]) for row in atoms)
    verify_net_charge(charge, expected, "最终 ITP 逐原子电荷", tolerance=tolerance)
    return charge


def convert_amber(workflow, directory, heavy, config, script):
    (directory / "leap.in").write_text(script + "\ncheck LIG\nsaveamberparm LIG lig.prmtop lig.inpcrd\nquit\n",
                                        encoding="ascii")
    run_amber(workflow, directory, config, "tleap", "-f", "leap.in")
    if not all((directory / name).is_file() for name in ("lig.prmtop", "lig.inpcrd")):
        raise ValueError("tleap 未生成配套的 PRMTOP 和 INPCRD。请查看运行日志中的缺失参数或原子名称。")
    convert = ("import argparse\nimport parmed\nprint('ParmEd', parmed.__version__)\n"
               "parser = argparse.ArgumentParser()\n"
               "parser.add_argument('--precision', type=int, choices=range(3, 10), default=5)\n"
               "args = parser.parse_args()\n"
               "ligand = parmed.load_file('lig.prmtop', xyz='lig.inpcrd')\n"
               "ligand.save('amber-output.top', format='gromacs', overwrite=True)\n"
               "ligand.save('lig.gro', format='gro', precision=args.precision, overwrite=True)\n")
    (directory / "convert.py").write_text(convert, encoding="ascii")
    run_amber(workflow, directory, config, "python", "convert.py", "--precision", "5")
    standalone_topology(directory / "amber-output.top", directory)
    tolerance = 1e-6 if config.get("route") == "am1bcc" else 0.002
    return verify_ligand_topology(directory, heavy, config["charge"], tolerance=tolerance)


def prepare_am1bcc(workflow, directory, molecule, heavy, config):
    charge = config["charge"]
    workflow.emit("substep", ("GAFF2 + AM1-BCC", "分配 GAFF2 原子类型与 AM1-BCC 电荷，再检查缺失成键参数。"))
    run_amber(workflow, directory, config, "antechamber", "-i", molecule.name, "-fi", "mol2", "-o", "lig-bcc.mol2",
              "-fo", "mol2", "-at", "gaff2", "-c", "bcc", "-nc", str(charge), "-rn", "LIG", "-s", "2")
    checked = normalize_am1bcc(workflow, directory, charge)
    run_amber(workflow, directory, config, "parmchk2", "-i", checked, "-f", "mol2", "-o", "lig.frcmod", "-s", "2")
    if "ATTN" in (directory / "lig.frcmod").read_text(encoding="ascii", errors="replace").upper():
        raise ValueError("parmchk2 标记了需要人工核查的参数。请查看 lig.frcmod。")
    return convert_amber(workflow, directory, heavy, config,
                         f"source leaprc.gaff2\nLIG = loadmol2 {checked}\nloadamberparams lig.frcmod")


def normalize_am1bcc(workflow, directory, target):
    source = directory / "lig-bcc.mol2"
    atoms = mol2_atoms(source, require_connected=True)
    if any(len(atom) < 9 for atom in atoms):
        raise ValueError("AM1-BCC 的 MOL2 缺少原子部分电荷。")
    charges = [Decimal(atom[8]) for atom in atoms]
    if any(not value.is_finite() for value in charges):
        raise ValueError("AM1-BCC 的 MOL2 含无效电荷。")
    total = sum(charges)
    difference = target - total
    if not difference:
        return source.name
    limit = charge_rounding_limit(charges)
    from_sqm = False
    if abs(difference) > limit:
        from_sqm = am1bcc_sqm_roundoff(directory / "sqm.out", len(charges), target, total, limit)
    if abs(difference) > limit and not from_sqm:
        raise ValueError(f"配体净电荷不符。填写值 {target:+d} e，AM1-BCC MOL2 检测值 {total:+f} e，差异超过舍入范围。")
    target_file = directory / "lig-bcc-checked.mol2"
    write_mol2_charges(source, target_file, distribute_rounding(charges, difference))
    source_label = "SQM 逐原子电荷和 MOL2" if from_sqm else "MOL2"
    note = f"AM1-BCC 电荷舍入校正（{source_label}）· {total:+f} e → {target:+d} e。已归档原始 MOL2。"
    workflow.emit("log", note)
    with (workflow.directory / "workflow.log").open("a", encoding="utf-8") as log:
        log.write(note + "\n")
    return target_file.name


def am1bcc_sqm_roundoff(path, atom_count, target, bcc_total, mol2_limit):
    if not path.is_file():
        return False
    text = path.read_text(encoding="ascii", errors="replace")
    number = r"[+-]?\d+\.\d+"
    sections = re.findall(rf"(?m)^[ \t]*Atom[ \t]+Element[ \t]+Mulliken Charge[ \t]*\n"
                          rf"((?:[ \t]*\d+[ \t]+[A-Za-z]+[ \t]+{number}[ \t]*\n)+)"
                          rf"\s*Total Mulliken Charge\s*=\s*({number})", text)
    if not sections:
        return False
    rows, exact_total = sections[-1]
    charges = [Decimal(row.split()[2]) for row in rows.splitlines()]
    if len(charges) != atom_count or Decimal(exact_total) != target:
        return False
    printed_total = sum(charges)
    # Bond charge corrections conserve the sum. The intermediate pre/post BCC AC files round to six decimals.
    ac_limit = atom_count * Decimal("0.000001")
    return (abs(printed_total - target) <= charge_rounding_limit(charges)
            and abs(bcc_total - printed_total) <= mol2_limit + ac_limit)


def prepare_atp(workflow, directory, local, heavy, config, archived):
    if local.suffix != ".pdb":
        raise ValueError("Meagher ATP⁴⁻ 预设需要 AF3 导出的 ATP 或保留原子名的配体 PDB。")
    lines = pdb_ligand(local)
    elements = Counter(element for element, _ in heavy)
    if lines[0][17:20].strip() != "ATP" or elements != {"C": 10, "N": 5, "O": 13, "P": 3}:
        raise ValueError("选定配体与 Meagher ATP⁴⁻ 预设不匹配。请核对 ATP 的 31 个重原子。")
    if pdb_formal_charge(lines) not in (None, -4):
        raise ValueError("输入 ATP 声明的净电荷不是 −4 e，请核对质子化状态。")
    for name in ("atp.prepi", "atp.frcmod"):
        shutil.copyfile(archived / name, directory / name)
    template_names = {}
    for line in (directory / "atp.prepi").read_text(encoding="ascii", errors="replace").splitlines():
        row = line.split()
        if len(row) >= 11 and row[0].isdigit() and row[2] != "DU":
            template_names[row[1].replace("*", "'")] = row[1]
    mapped, names = [], set()
    for line in lines:
        if line[76:78].strip().upper() in {"H", "D"}:
            continue
        atom = line[12:16].strip().replace("*", "'")
        if atom not in template_names or atom in names:
            raise ValueError(f"ATP 原子 {atom} 无法唯一匹配 PREP。请按模板核对 PDB 原子名。")
        names.add(atom)
        mapped.append(line[:12] + f"{template_names[atom]:>4}" + line[16:])
    (directory / "atp-named.pdb").write_text("\n".join([*mapped, "TER", "END", ""]), encoding="ascii")
    workflow.emit("substep", ("应用 Meagher ATP⁴⁻ 参数", "按 ATP 原子名匹配已发表的电荷和成键参数。"))
    return convert_amber(workflow, directory, heavy, config,
                         "source leaprc.protein.ff14SB\nloadamberprep atp.prepi\nloadamberparams atp.frcmod\nLIG = loadpdb atp-named.pdb")


def import_ligand_topology(workflow, directory, heavy, expected, config, archived):
    if expected is not None and expected != config["charge"]:
        raise ValueError("导入的辅因子净电荷与原始配体声明不符。")
    workflow.emit("substep", ("导入辅因子参数", "核对配套 GRO、拓扑和原 AF3/PDB 配体坐标。"))
    standalone_topology(archived / "source.itp", directory)
    shutil.copyfile(archived / "source.gro", directory / "lig.gro")
    return verify_ligand_topology(directory, heavy, config["charge"])


def merge_complex(work, ligand, *, structural_ions=()):
    receptor, box = gro_parts(work / "rep_gmx.gro")
    small, _ = gro_parts(ligand / "lig.gro")
    ligand_type = itp_sections(ligand / "lig.itp")["moleculetype"][0][0]
    protein_top = (work / "topol.top").read_text(encoding="utf-8")
    molecules = itp_sections(work / "topol.top").get("molecules", [])
    chain_count = len(molecules) - len(structural_ions)
    minimum = 2 if structural_ions else 1
    if not minimum <= chain_count <= 3 or any(row[1] != "1" or row[0] == ligand_type for row in molecules):
        raise ValueError(f"受体拓扑应包含 {minimum}–3 条独立蛋白链，并为每个所选结构离子保留独立条目。")
    protein_count = len(receptor) - len(structural_ions)
    components = {"ligand_type": ligand_type, "protein_count": protein_count, "ligand_count": len(small)}
    if structural_ions:
        if any(not row[0].startswith("Protein_chain_") for row in molecules[:chain_count]):
            raise ValueError("受体拓扑中的蛋白链和结构离子顺序无效。")
        originals = [line for line in (work / "receptor.pdb").read_text(encoding="ascii").splitlines()
                     if line.startswith(ATOM_RECORDS)][-len(structural_ions):]
        selected = []
        for number, ion, definition, coordinate, original in zip(
                range(protein_count + 1, len(receptor) + 1), structural_ions, molecules[chain_count:],
                receptor[protein_count:], originals, strict=True):
            kind = definition[0]
            if not re.fullmatch(r"Ion_chain_[A-Za-z0-9]+", kind):
                raise ValueError(f"结构离子 {ion['name']} 缺少独立分子拓扑。")
            ion_atoms = itp_sections(work / f"topol_{kind}.itp").get("atoms", [])
            original_xyz = tuple(float(original[start:start + 8]) / 10 for start in (30, 38, 46))
            if (len(ion_atoms) != 1 or ion_atoms[0][3] != ion["type"] or float(ion_atoms[0][6]) != ion["charge_e"]
                    or coordinate[5:10].strip() != ion["type"] or math.dist(original_xyz, gro_position(coordinate)) > 0.001):
                raise ValueError(f"结构离子 {ion['name']} 的拓扑电荷、类型或坐标与所选记录不一致。")
            selected.append({**ion, "atom": number, "molecule_type": kind})
        components["structural_ions"] = selected
    top, count = re.subn(r'(?m)^(#include\s+"[^"]*forcefield\.itp"[^\n]*)$',
                         r'\1\n\n#include "lig.itp"', protein_top, count=1)
    if count != 1:
        raise ValueError("蛋白拓扑缺少力场引用。")
    for name in ("lig.gro", "lig.itp", "lig.top"):
        shutil.copyfile(ligand / name, work / name)
    small = [line[:20] + "".join(f"{value:8.3f}" for value in gro_position(line)) for line in small]
    atoms = [f"{line[:15]}{serial % 100000:5d}{line[20:]}"
             for serial, line in enumerate(receptor + small, 1)]
    (work / "merge_gmx.gro").write_text("\n".join(["Protein-ligand complex", str(len(atoms)), *atoms, box, ""]),
                                        encoding="ascii")
    (work / "merge_topol.top").write_text(top.rstrip() + f"\n{ligand_type:<20} 1\n", encoding="utf-8")
    return components


def check_retained_ions(boxed, solvated, structural_ions):
    before, _ = gro_parts(boxed)
    after, _ = gro_parts(solvated)
    for ion in structural_ions:
        index = ion["atom"] - 1
        if (index >= len(after) or after[index][5:15] != before[index][5:15]
                or math.dist(gro_position(before[index]), gro_position(after[index])) > 0.001):
            raise ValueError(f"溶剂化和加盐后，结构离子 {ion['name']} 的原子编号或坐标不一致。")


def simulation_index(workflow, work, tpr, path, ligand_type, protein_count, ligand_count, structural_ions=()):
    relative = os.path.relpath(tpr, work)
    workflow.command(work, "make_ndx", "-f", str(relative), "-o", path.name, stdin="q\n", key="index",
                     step=("分析索引" if workflow.command_phase == "analysis" else "建立分链及配体索引",
                           "从实际拓扑识别蛋白链、配体、水和离子。"))
    base = read_ndx(path, {"System", "Protein", "MOL", "Water", "Ion", "Water_and_ions"})
    systems = {key: set(numbers) for key, numbers in base.items()}
    protein = systems.get("Protein", set())
    ions = {ion["atom"] for ion in structural_ions}
    ligand_first = protein_count + len(structural_ions) + 1
    ligand = set(range(ligand_first, ligand_first + ligand_count))
    solute = protein | ligand | ions
    water = systems.get("Water", set())
    all_ions = (systems.get("Ion", set()) | systems.get("Water_and_ions", set())) - water
    solvent = (water | all_ions) - ions
    system = systems.get("System", set())
    if (protein != set(range(1, protein_count + 1)) or solute & solvent or solute | solvent != system
            or systems.get("MOL", ligand) != ligand or ions != set(range(protein_count + 1, ligand_first))
            or not ions <= all_ions):
        raise ValueError("蛋白、配体、水和离子索引与复合体拓扑不一致。")
    atoms = protein_atoms(workflow.settings.gmx, tpr, sorted(solute))
    if any(atoms[number].molecule_type != ligand_type for number in ligand):
        raise ValueError("配体原子编号与实际 TPR 分子类型不一致。")
    if any(atoms[ion["atom"]].molecule_type != ion["molecule_type"] or atoms[ion["atom"]].name != ion["type"]
           for ion in structural_ions):
        raise ValueError("结构离子的原子编号、名称或分子类型与实际 TPR 不一致。")
    chains = {key: {number for number in protein if atoms[number].chain == key.upper()}
              for key in COMPLEX_CHAIN_GROUPS}
    if (not chains["a"] or (ions or chains["c"]) and not chains["b"]
            or set().union(*chains.values()) != protein):
        raise ValueError("TPR 中未能完整识别受体蛋白链。")
    groups = {**{COMPLEX_CHAIN_GROUPS[key]: numbers for key, numbers in chains.items() if numbers},
              "Protein": protein, "MOL": ligand, "SOLU": solute, "SOLV": solvent}
    if chains["b"]:
        groups[PROTEIN_AB_GROUP] = chains["a"] | chains["b"]
    if ions:
        groups[STRUCTURAL_ION_GROUP] = ions
    append_ndx(path, {key: values for key, values in groups.items() if key not in systems})
    return groups, atoms


def group_summary(groups, atoms):
    summary = {}
    for name, numbers in groups.items():
        entries = [atoms[number] for number in numbers if number in atoms]
        residues = {atom.residue for atom in entries}
        summary[name] = {"atoms": len(numbers), "residues": len(residues), "first": min(numbers),
                         "last": max(numbers), "atom_range": True}
        if entries:
            summary[name].update(residue_first=min(atom.number for atom in entries),
                                 residue_last=max(atom.number for atom in entries))
    return summary


ANALYSIS_GROUPS = {**COMPLEX_CHAIN_GROUPS, "ligand": "MOL"}


def validate_manual_ranges(index):
    intervals = []
    for scope in ANALYSIS_GROUPS:
        values = index.get(scope, {})
        if not values.get("range", "").strip():
            continue
        kind = values.get("kind")
        if kind not in {"atom", "count", "residue"} or scope == "ligand" and kind == "residue":
            raise ValueError("请选择有效的分组方式。配体按原子范围或起始号和原子数填写。")
        if kind == "residue" and not values.get("chain", "").strip():
            raise ValueError("链内残基范围需要填写拓扑链名或分子编号。")
        lo, hi = manual_bounds(values)
        if kind != "residue":
            intervals.append((lo, hi))
    intervals.sort()
    if any(next_lo <= end for (_, end), (next_lo, _) in zip(intervals, intervals[1:])):
        raise ValueError("手动分析组的原子范围互相重叠。")


def manual_complex_groups(index, groups, records):
    validate_manual_ranges(index)
    used, molecules, result = set(), set(), {}
    for scope, group in ANALYSIS_GROUPS.items():
        if group not in groups:
            continue
        values = index.get(scope, {})
        allowed = groups["MOL" if scope == "ligand" else "Protein"]
        try:
            current = manual_group(values, records, allowed) if values.get("range", "").strip() else groups[group]
        except ValueError as error:
            if scope == "ligand":
                raise ValueError("手动配体组含有超出实际配体范围的原子。") from error
            raise
        if not current or used & current:
            raise ValueError("各链与配体的手动分析组选中原子须非空且互不重叠。")
        molecule = {records[number].molecule for number in current}
        if len(molecule) != 1 or molecules & molecule:
            raise ValueError("各分析组须对应不同的单条蛋白链或单个配体分子。")
        molecules.update(molecule)
        result[group] = current
        used.update(current)
    if ANALYSIS_GROUPS["b"] in result:
        result[PROTEIN_AB_GROUP] = result[ANALYSIS_GROUPS["a"]] | result[ANALYSIS_GROUPS["b"]]
    return result
