import json
import math
import subprocess
from dataclasses import dataclass
from pathlib import Path

from box_geometry import box_arguments
from force_fields import SOLVENT_COORDINATES
from custom_analysis import KEY as CUSTOM_ANALYSIS_KEY, TITLE as CUSTOM_ANALYSIS_TITLE

from mdp import em_output_name, mdp_output_name
from trajectory_analysis import CHAIN_GROUPS, COMPLEX_SCOPES, HYDROPHILIC, HYDROPHOBIC, OPTIONS, sasa_selection_input


ANALYSIS_FIELDS = {
    "begin": ("分析起点 (ps)", "-b", "只保留时间达到此值的结构轨迹帧。"),
    "end": ("分析终点 (ps)", "-e", "只保留时间不超过此值的结构轨迹帧。"),
    "stride": ("分析采样间隔 (ps)", "-dt", "从已有帧中抽取。采样间隔应与保存轨迹时的时间间隔匹配，程序不会生成新帧。"),
}
EDITABLE_FIELDS = {
    "padding": ("建盒边距 (nm)", "-d", "设置溶质与模拟盒边界之间留出的距离。"),
    "salt": ("额外 NaCl (mol/L)", "-conc", "设置额外加盐量。中和电荷所需离子仍按项目的加离子流程处理。"),
    "threads": ("CPU 线程数", "-ntomp", "设置 GROMACS 为每个 MPI 进程使用的 OpenMP 线程数。"),
    "force_field": ("蛋白力场", "-ff", "使用工作台支持的蛋白力场。"),
    "water": ("水模型", "-water", "使用工作台支持的水模型。"),
    **ANALYSIS_FIELDS,
}


def analysis_window(values):
    result = {}
    for key, (label, _, _) in ANALYSIS_FIELDS.items():
        raw = values.get(key, "")
        if raw == "":
            continue
        try:
            value = float(raw)
        except (TypeError, ValueError):
            raise ValueError(f"{label}必须是数字。") from None
        if not math.isfinite(value) or value < 0 or (key == "stride" and value == 0):
            raise ValueError(f"{label}必须是有限{'正数' if key == 'stride' else '非负数'}。")
        result[key] = value
    if "begin" in result and "end" in result and result["begin"] >= result["end"]:
        raise ValueError("分析终点必须大于起点。")
    return result


def analysis_arguments(values):
    return [part for key, value in analysis_window(values).items()
            for part in (ANALYSIS_FIELDS[key][1], str(value))]


def mdrun_arguments(name, device, threads, has_ligand, *, mdp_template=""):
    args = ["mdrun", "-deffnm", name, "-v", "-ntmpi", "1", "-ntomp", str(threads), "-cpt", "1"]
    if mdp_template == "em_cg":
        return [*args, "-nb", device, "-pme", "cpu", "-bonded", "cpu", "-update", "cpu"]
    if device != "auto":
        args.extend(["-nb", device])
    if device == "cpu" or has_ligand and name in {"em", "em_steep"}:
        args.extend(["-pme", "cpu"])
    elif device == "gpu" and has_ligand:
        args.extend(["-pme", "gpu", "-bonded", "gpu", "-update", "gpu", "-pin", "on"])
    return args


def ion_arguments(topology, salt, has_ligand):
    return ["genion", "-s", "ions.tpr", "-o", "system.gro", "-p", topology,
            "-pname", "NA", "-nname", "CL", "-neutral", "-conc", str(salt),
            *(("-seed", "42") if has_ligand else ())]


def filter_arguments(tpr, options):
    return ["trjconv", "-s", tpr, "-f", "continuous.xtc", "-o", "selected.xtc",
            *analysis_arguments(options)]


def record_command(work, directory, command, stdin, tool, title="", *, environment=None):
    record = {"command": subprocess.list2cmdline(command), "directory": str(directory),
              "stdin": stdin or "", "tool": tool, "title": title}
    if environment:
        record["environment"] = environment
    with (work / "commands.jsonl").open("a", encoding="utf-8") as stream:
        stream.write(json.dumps(record, ensure_ascii=False) + "\n")


def read_commands(path):
    if not path.is_file():
        return []
    with path.open(encoding="utf-8", errors="replace") as stream:
        records = []
        for line in stream:
            try:
                record = json.loads(line)
            except ValueError:
                continue
            if isinstance(record, dict) and isinstance(record.get("command"), str):
                records.append(record)
        return records


def phase_locked(directory, data, phase):
    entry = data.get("phases", {}).get(phase, {})
    if entry.get("done"):
        return True
    folder = entry.get("folder")
    return bool(folder and phase in {"nvt", "npt", "md"}
                and any((Path(directory) / folder / f"{phase}{suffix}.cpt").is_file()
                        for suffix in ("", "_prev")))


def threads_locked(directory, data):
    phases = data.get("phases", {})
    stages = ("em", "nvt", "npt", "md")
    return all(phases.get(phase, {}).get("done") for phase in stages) or any(
        not phases.get(phase, {}).get("done") and phase_locked(directory, data, phase)
        for phase in stages[1:]
    )


@dataclass(frozen=True)
class Step:
    key: str
    title: str
    tool: str
    description: str
    arguments: tuple = ()
    fields: tuple = ()
    stdin: str = ""
    mdp_template: str = ""


TOOL_HELP = {
    "pdb2gmx": "根据蛋白结构和力场生成拓扑与坐标。拓扑记录原子类型、键和相互作用参数。",
    "editconf": "把输入坐标置于模拟盒中，写出带盒子尺寸的结构。",
    "solvate": "用水填充模拟盒，并更新拓扑中的水分子数。",
    "genion": "用指定离子替换部分水分子，写出坐标并更新拓扑。",
    "grompp": "检查坐标、拓扑及 MDP 参数并生成二进制 TPR。可用「编辑 MDP」修改适用阶段的参数。",
    "mdrun": "读取 TPR 并运行能量最小化或时间积分。动力学阶段会写出轨迹、能量和检查点。",
    "trjconv": "读取轨迹和参考结构，按所选参数处理周期边界、对齐或抽帧，再写出新轨迹。",
    "make_ndx": "生成原子分组索引，后续命令可用这些组指定分析范围。",
    "rms": "把构象与参考结构比较，输出随时间变化的均方根偏差。",
    "rmsf": "统计原子或残基围绕平均位置的波动。",
    "gyrate": "计算回旋半径，观察分子质量分布的紧凑程度。",
    "sasa": "计算大小近似于水分子的探针可以接触的表面面积。",
    "hbond": "根据距离与角度条件统计氢键。",
    "distance": "计算选定目标之间的距离，例如两条链的质心距离。",
    "pairdist": "计算两组原子之间的距离，例如找到离配体最近的原子。",
    "energy": "从能量文件提取能量、温度或压力等时间序列。",
    "rama": "计算蛋白主链的 φ 和 ψ 二面角。",
    "dssp": "根据每帧构象判定螺旋、折叠等蛋白二级结构。",
    "obabel": "转换小分子格式，按所选路线处理氢原子和电荷。",
    "sobtop": "根据小分子结构和原子类型生成 GROMACS 配体拓扑。",
    "antechamber": "计算配体电荷并分配 GAFF2 原子类型。",
    "parmchk2": "检查并生成配体缺少的力场参数。",
    "tleap": "加载配体和力场参数，生成 Amber 拓扑与坐标。",
    "python": "用 ParmEd 把 Amber 配体拓扑与坐标转换成 GROMACS 文件。",
    "multiwfn": "按归档项目规定的方法计算配体电荷。",
}


def metric_tool(key, energy_terms):
    if key in energy_terms:
        return "energy"
    prefix = key.split("_", 1)[0]
    if prefix == "distance" and key.endswith("_ligand"):
        return "pairdist"
    return {"rmsd": "rms", "ramachandran": "rama"}.get(prefix, prefix)


def setup_steps(settings, mode, route, topology, ligand_charge=None):
    if mode == "prepared":
        return [Step("reuse", "复用已有体系", "", "复制现有的坐标、拓扑及依赖文件，沿用已有溶剂和离子。")]
    ligand = mode != "protein"
    has_ions = mode == "ligand_ions"
    receptor = "receptor.pdb" if has_ions else "protein.pdb"
    output = "rep_gmx.gro" if ligand else "processed.gro"
    pdb_args = ["pdb2gmx", "-f", receptor, "-o", output, "-p", "topol.top" if ligand else topology, "-ignh"]
    if ligand:
        pdb_args.extend(("-chainsep", "id_or_ter" if has_ions else "id", "-merge", "no"))
    water_menu = ligand and settings["water"] == "tip4pew"
    pdb_args.extend(("-ff", settings["force_field"], "-water", "select" if water_menu else settings["water"]))
    receptor_step = Step("receptor", "生成蛋白及结构离子拓扑" if has_ions else "生成蛋白拓扑",
                         "pdb2gmx", TOOL_HELP["pdb2gmx"] + (
                             " 工作台按当前力场的水模型菜单传入 TIP4P-Ew。" if water_menu else ""),
                         tuple(pdb_args), () if ligand else ("force_field", "water"))
    steps = [receptor_step] if not ligand or has_ions else []
    if ligand:
        if not route:
            steps.append(Step("choose-route", "选择配体参数化路线", "", "选定配体拓扑生成方式后显示适用工具。"))
        steps.extend(ligand_steps(route, ligand_charge, settings.get("cofactor_kind")))
        if not has_ions:
            steps.append(receptor_step)
        steps.append(Step("merge", "合并受体与配体", "", "按项目记录的组分顺序合并坐标和拓扑。"))
    coordinates = "merge_gmx.gro" if ligand else output
    steps.extend([
        Step("box", "建立模拟盒", "editconf", TOOL_HELP["editconf"],
             tuple(box_arguments(coordinates, settings["padding"], settings.get("box_shape", "cubic"))), ("padding",),
             "System\n" if settings.get("box_shape") == "rectangular" else ""),
        *([Step("box-reference", "计算立方盒参考体积", "editconf", "使用同一溶质和边距计算立方盒基准。",
                tuple(box_arguments(coordinates, settings["padding"], output="cubic-reference.gro")))]
          if settings.get("box_shape", "cubic") != "cubic" else []),
        Step("water", "溶剂化", "solvate", TOOL_HELP["solvate"],
             ("solvate", "-cp", "box.gro", "-cs", SOLVENT_COORDINATES[settings["water"]], "-o", "water.gro", "-p", topology)),
        Step("ions-input", "准备加离子输入", "grompp", TOOL_HELP["grompp"],
             ("grompp", "-f", "ions.mdp", "-c", "water.gro", "-p", topology, "-o", "ions.tpr")),
        Step("ions", "添加离子", "genion", TOOL_HELP["genion"],
             tuple(ion_arguments(topology, settings["salt"], ligand)), ("salt",), "SOL\n"),
    ])
    return steps


def ligand_steps(route, charge, cofactor_kind=None):
    steps = []
    source = "〈配体输入或 ATP 模板〉"

    def add(key, title, tool, *arguments, stdin=""):
        steps.append(Step(key, title, tool, TOOL_HELP[tool], (tool, *arguments), stdin=stdin))

    if route in {"openbabel", "am1bcc", "peoe"}:
        if route == "peoe":
            add("obabel-remove-h", "Open Babel · 去氢", "obabel", source, "-O", "lig-noh.mol2", "-d")
            source = "lig-noh.mol2"
        add("obabel-hydrogen", "Open Babel · 加氢", "obabel", source, "-O", "lig-h.mol2", "-h")
    if route == "openbabel":
        add("obabel-charge", "Open Babel · 计算电荷", "obabel", "lig-gasteiger-input.mol2", "-O", "lig-obabel.mol2",
            "--partialcharge", "gasteiger")
    elif route == "legacy":
        add("obabel-legacy-remove", "Open Babel · 去氢", "obabel", source, "-O", "lig_noh.mol2", "-d")
        add("obabel-legacy-charge", "Open Babel · 加氢及电荷", "obabel", "lig_noh.mol2", "-O", "lig-obabel.mol2",
            "-h", "--partialcharge", "gasteiger")
    elif route == "peoe":
        add("multiwfn", "Multiwfn · 计算 PEOE 电荷", "multiwfn", "lig-h.mol2", stdin="7\n19\ny\n0\nq\n")
    if route in {"openbabel", "legacy", "peoe"}:
        menu = "7\n10\nlig.chg\n0\n" if route == "peoe" else ""
        add("sobtop-peoe" if menu else "sobtop", "Sobtop · 生成拓扑", "sobtop", "lig.mol2",
            stdin=f"2\n\n{menu}1\n2\n4\n\n\n0\n")
    if route == "am1bcc":
        add("antechamber", "AmberTools · AM1-BCC", "antechamber", "-i", "lig-h.mol2", "-fi", "mol2",
            "-o", "lig-bcc.mol2", "-fo", "mol2", "-at", "gaff2", "-c", "bcc", "-nc",
            str(charge) if charge is not None else "〈目标净电荷〉", "-rn", "LIG", "-s", "2")
        add("parmchk2", "AmberTools · 检查配体参数", "parmchk2", "-i", "lig-bcc-checked.mol2", "-f", "mol2",
            "-o", "lig.frcmod", "-s", "2")
    if route == "am1bcc" or route == "cofactor" and cofactor_kind == "atp":
        add("tleap", "AmberTools · 建立配体拓扑", "tleap", "-f", "leap.in")
        add("parmed", "ParmEd · 生成 GROMACS 拓扑", "python", "convert.py", "--precision", "5")
    return steps


def minimization_stages(template, ligand):
    if template == "em_cg":
        first = "em" if ligand else "em_steep"
        return ((first, "em_steep", "最速下降预最小化"),
                (em_output_name(template, ligand), "em_cg", "共轭梯度最小化"))
    return (("em", "em_steep", "最速下降最小化"),)


def minimization_input(name, coordinates, topology):
    args = ["grompp", "-f", f"{name}.mdp", "-c", coordinates, "-r", coordinates,
            "-p", topology, "-o", f"{name}.tpr"]
    if name != "em":
        args.extend(("-po", mdp_output_name(name)))
    return args


def simulation_steps(phase, settings, ligand, em, *, rebuild_index=False):
    steps = []
    final_em = em_output_name(em, ligand)
    if phase == "em":
        coordinates = "〈加离子后坐标〉"
        for name, template, label in minimization_stages(em, ligand):
            arguments = minimization_input(name, coordinates, "〈体系拓扑〉")
            steps.append(Step(f"{name}-input", f"准备{label}输入", "grompp", TOOL_HELP["grompp"], tuple(arguments)))
            description = ("按项目设备设置分配短程非键计算。PME、键合计算、坐标更新和约束由 CPU 执行。"
                           f"输出供 NVT 使用的 {name}.gro。"
                           if template == "em_cg" else TOOL_HELP["mdrun"])
            arguments = mdrun_arguments(name, settings["device"], settings["threads"], ligand, mdp_template=template)
            steps.append(Step(name, label, "mdrun", description, tuple(arguments), ("threads",), mdp_template=template))
            coordinates = f"{name}.gro"
        if ligand:
            steps.append(Step("index", "建立模拟分组索引", "make_ndx", TOOL_HELP["make_ndx"],
                              ("make_ndx", "-f", f"{final_em}.tpr", "-o", "index.ndx"), stdin="q\n"))
        return steps

    if ligand and rebuild_index:
        steps.append(Step("index", "补建模拟分组索引", "make_ndx", TOOL_HELP["make_ndx"],
                          ("make_ndx", "-f", f"〈能量最小化目录〉/{final_em}.tpr", "-o", "index.ndx"), stdin="q\n"))
    coordinates = f"〈能量最小化目录〉/{final_em}.gro" if phase == "nvt" else "〈上一步坐标〉"
    reference = coordinates if phase == "nvt" else "〈位置限制参考坐标〉"
    arguments = ["grompp", "-f", f"{phase}.mdp", "-c", coordinates, "-r", reference,
                 "-p", "〈体系拓扑〉", "-o", f"{phase}.tpr"]
    if phase in {"npt", "md"}:
        arguments.extend(("-t", "〈上一阶段检查点〉"))
    if ligand:
        arguments.extend(("-n", "〈模拟索引〉"))
    steps.append(Step(f"{phase}-input", f"准备 {phase} 输入", "grompp", TOOL_HELP["grompp"], tuple(arguments)))
    steps.append(Step(phase, "执行当前阶段", "mdrun", TOOL_HELP["mdrun"],
                      tuple(mdrun_arguments(phase, settings["device"], settings["threads"], ligand)), ("threads",)))
    return steps


def protein_trajectory_steps(tpr, source):
    return [
        Step("correct", "校正周期边界并居中", "trjconv", "按分子处理周期边界，以 Protein 居中并输出全体系。",
             ("trjconv", "-s", tpr, "-f", source, "-o", "centered.xtc", "-pbc", "mol", "-center"),
             stdin="Protein\nSystem\n"),
        Step("align", "蛋白拟合", "trjconv", "将 Protein 拟合到生产 TPR 的坐标，去除整体旋转和平移并输出仅蛋白轨迹。",
             ("trjconv", "-s", tpr, "-f", "centered.xtc", "-o", "continuous.xtc", "-fit", "rot+trans"),
             stdin="Protein\nProtein\n"),
    ]


def protein_topology_step(tpr, *, reference=False):
    name = "protein-em" if reference else "protein-md"
    title = "提取仅蛋白最小化参考" if reference else "提取仅蛋白 TPR"
    return Step(name, title, "convert-tpr", "使用生产索引中的 Protein 原子顺序，生成与仅蛋白轨迹配套的 TPR。",
                ("convert-tpr", "-s", tpr, "-n", "index.ndx", "-o", f"{name}.tpr"), stdin="Protein\n")


def solvent_hbond_step(tpr, trajectory, window):
    key = "hbond_solvent"
    option = OPTIONS[key]
    return Step(key, option.title, "hbond",
                option.description + " 用全体系生产轨迹和周期边界计算，起止时间沿用项目分析设置。"
                "交互输入第一行选择蛋白，第二行选择水。",
                ("hbond", "-s", tpr, "-f", trajectory, "-n", "index.ndx", "-num", f"{key}.xvg",
                 "-o", f"{key}.ndx", "-pbc", *analysis_arguments(window)),
                fields=tuple(ANALYSIS_FIELDS), stdin="Protein\nWater\n")


def trajectory_steps(ligand, options, selected, energy_terms, window, index_mode="auto", *, filter_edited=False, custom_enabled=False):
    steps = []
    structural = [key for key in selected if key in options and key not in energy_terms and key != "hbond_solvent"]
    if ligand or structural or "hbond_solvent" in selected or custom_enabled:
        steps.append(Step("index", "分析索引", "make_ndx",
                          TOOL_HELP["make_ndx"] + " 交互输入 q 保存生产 TPR 的默认分组。"
                          "工作台随后按拓扑和分析设置补充分链及其他分析分组。",
                          ("make_ndx", "-f", "〈生产阶段 TPR〉", "-o", "index.ndx"), stdin="q\n"))
    production_tpr = "〈生产阶段 TPR〉"
    analysis_tpr = production_tpr if ligand else "protein-md.tpr"
    if structural or custom_enabled:
        if ligand:
            steps.extend([
                Step("correct", "校正周期边界", "trjconv", TOOL_HELP["trjconv"],
                     ("trjconv", "-s", production_tpr, "-n", "index.ndx", "-f", "〈生产轨迹〉", "-o", "centered.xtc",
                      "-pbc", "nojump", "-center", "-ur", "compact"), stdin="Protein\nSystem\n"),
                Step("align", "对齐受体骨架", "trjconv", TOOL_HELP["trjconv"],
                     ("trjconv", "-s", production_tpr, "-n", "index.ndx", "-f", "centered.xtc", "-o", "continuous.xtc",
                      "-fit", "rot+trans", "-pbc", "none"), stdin="Backbone\nSystem\n"),
            ])
        else:
            steps.extend(protein_trajectory_steps(production_tpr, "〈生产轨迹〉"))
            steps.append(protein_topology_step(production_tpr))
        steps.append(Step("filter", "截取分析轨迹", "trjconv",
                          "设置时间范围、采样间隔或自定义参数后执行这一步。"
                          "设置后，结构轨迹指标使用裁剪或抽样后的帧，能量仍从生产能量文件读取。",
                          tuple(filter_arguments(analysis_tpr, window)), tuple(ANALYSIS_FIELDS), "System\n"))
    steps.append(Step(CUSTOM_ANALYSIS_KEY, CUSTOM_ANALYSIS_TITLE, "",
                      "在轨迹准备和截取后执行一条可选的 GROMACS 分析命令。"))
    if not ligand and any(key.startswith("rmsd_") for key in structural):
        steps.append(protein_topology_step("〈能量最小化阶段 TPR〉", reference=True))
    trajectory = ("-s", analysis_tpr, "-f", "selected.xtc" if window or filter_edited else "continuous.xtc")
    groups = {scope: name for scope, (_, name) in COMPLEX_SCOPES.items()} if ligand else CHAIN_GROUPS
    if ligand and index_mode == "manual":
        groups.update({scope: "Analysis_" + groups[scope] for scope in ("a", "b", "c", "ab", "ligand")})
    sasa_keys = [key for key in structural if key.startswith("sasa")]
    sasa_args, sasa_stdin = sasa_preview(sasa_keys, options, ligand, groups, trajectory) if sasa_keys else ((), "")
    metric_order = {"rms": 0, "rmsf": 1, "gyrate": 2, "hbond": 3}
    for key in sorted(selected, key=lambda key: metric_order.get(metric_tool(key, energy_terms), 4)):
        if key not in options:
            continue
        if key == "hbond_solvent":
            steps.append(solvent_hbond_step(production_tpr, "〈全体系生产轨迹〉", window))
            continue
        tool = metric_tool(key, energy_terms)
        description = options[key].description
        if tool == "energy":
            args, stdin = (tool, "-f", "〈生产能量文件〉", "-o", f"{key}.xvg"), energy_terms[key][0] + "\n0\n"
        elif tool == "sasa":
            if key != sasa_keys[0]:
                continue
            key = "sasa"
            args, stdin = sasa_args, sasa_stdin
            description += " 交互输入第一行为计算表面，后续每行对应一个输出选区。"
        else:
            indexed = (*trajectory, "-n", "index.ndx" if ligand else "protein-index.ndx") if key not in {"dssp", "ramachandran"} and (
                ligand or options[key].chain) else trajectory
            args, stdin = metric_preview(key, tool, ligand, groups, trajectory, indexed)
            if tool == "rms":
                description += " 交互输入第一行用于结构拟合，第二行用于计算 RMSD。"
            elif tool in {"hbond", "pairdist"}:
                description += " 交互输入第一行为参考选区，第二行为目标选区。"
        title = "计算所选 SASA" if tool == "sasa" else options[key].title
        steps.append(Step(key, title, tool, description, args, stdin=stdin))
    steps.append(Step("report", "生成分析报告", "", "用计算结果生成 HTML 报告、曲线和数据文件。"))
    return steps


def metric_preview(key, tool, ligand, groups, trajectory, indexed):
    scope = key.split("_")[1] if "_" in key else ""
    group = groups.get(scope, "Protein")
    output = f"{key}.xvg"
    stdin = ""
    args = (tool, *indexed, "-o", output)
    if tool == "rms":
        if ligand:
            args = (tool, *indexed, "-fit", "rot+trans", "-tu", "ns", "-o", output)
            stdin = f"Backbone\n{group}\n"
        elif key == "rmsd":
            args = (*args, "-tu", "ps")
            stdin = "Backbone\nBackbone\n"
        else:
            args = (tool, "-s", "protein-em.tpr", *indexed[2:], "-o", output, "-tu", "ns")
            stdin = f"{group}\n{group}\n"
    elif tool == "rmsf":
        if ligand:
            if scope == "ligand" or key == "rmsf_complex_ligand":
                if key == "rmsf_complex_ligand":
                    group = "MOL"
                args = (tool, *indexed, "-nofit", "-o", output)
                stdin = f"{group}_Heavy\n"
            else:
                args = (tool, *indexed, "-nofit", "-res", "-o", output)
                stdin = f"{group}\n"
        else:
            args = (tool, *indexed, "-res", "-o", output)
            stdin = "C-alpha\n" if key == "rmsf" else f"{group}\n"
    elif tool == "gyrate":
        stdin = f"{group}\n"
    elif tool == "hbond":
        left, right = {"hbond_ab": (groups["a"], groups["b"]),
                       "hbond_ligand": ("Protein", groups.get("ligand", "MOL"))}.get(key, ("Protein", "Protein"))
        args = (tool, *indexed, "-num", output, "-o", f"{key}.ndx")
        stdin = f"{left}\n{right}\n"
    elif tool == "distance":
        left, right = groups["a"], groups["b"]
        args = (tool, *indexed, "-oall", output)
        stdin = f'com of group "{left}" plus com of group "{right}"\n'
    elif tool == "pairdist":
        partner = groups["ligand"]
        args = (*args, "-type", "min")
        stdin = f'group "{group}" and mass > 2.2\ngroup "{partner}" and mass > 2.2\n'
    elif tool == "dssp":
        args = (tool, *trajectory, "-o", "dssp.dat", "-num", "dssp-counts.xvg")
        stdin = "Protein\n"
    elif tool == "rama":
        args = (*args, "-dt", "〈按生产轨迹计算的采样间隔〉")
    return args, stdin


def sasa_preview(keys, options, ligand, groups, trajectory):
    total_key = "sasa_complex" if ligand else "sasa"
    surface = "SOLU" if ligand else "Protein"
    outputs = []
    for key in keys:
        if key == total_key:
            continue
        scope = key.rsplit("_", 1)[-1]
        selector = f'group "{groups.get(scope, "Protein")}"'
        if key == "sasa_hydrophobic":
            selector += f" and resname {HYDROPHOBIC}"
        elif key.startswith("sasa_hydrophilic_"):
            selector += f" and resname {HYDROPHILIC}"
        outputs.append(f'"{key}" {selector}')
    index = ("-n", "index.ndx" if ligand else "protein-index.ndx") if ligand or any(options[key].chain for key in keys) else ()
    flags, stdin = sasa_selection_input(surface, outputs)
    return ("sasa", *trajectory, *index, "-o", "sasa-series.xvg", *flags), stdin
