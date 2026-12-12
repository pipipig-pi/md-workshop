import ctypes
import math
import re
import subprocess
from functools import lru_cache


FLAGS = re.compile(r"--?[A-Za-z][\w-]*\Z")
NON_GROMACS = {"obabel", "sobtop", "antechamber", "parmchk2", "tleap", "python", "multiwfn"}
EXTERNAL_TYPES = {
    "obabel": {"-O": "file", "-i": "file", "-o": "file", "-d": "bool", "-h": "bool", "-p": "real",
               "--partialcharge": "file", "--errorlevel": "int", "--aromatic": "bool", "--canonical": "bool",
               "--addpolarh": "bool", "--addnonpolarh": "bool", "--title": "string"},
    "antechamber": {**dict.fromkeys(("-i", "-fi", "-o", "-fo", "-at", "-c", "-nc", "-rn"), "file"),
                    **dict.fromkeys(("-s", "-m", "-j"), "int"),
                    **dict.fromkeys(("-dr", "-ek", "-df", "-pf", "-pl"), "string")},
    "parmchk2": {"-i": "file", "-f": "file", "-o": "file", "-s": "file", "-a": "string"},
    "tleap": {"-f": "file", "-I": "file", "-s": "bool"},
    "python": {"--precision": "int"},
}

# These options define the outputs or units consumed by the following workflow step.
MANAGED_FLAGS = {
    "pdb2gmx": {"-merge", "-chainsep"},
    "editconf": {"-bt", "-princ", "-noprinc"},
    "grompp": {"-maxwarn"},
    "mdrun": {"-deffnm", "-append", "-noappend", "-nsteps", "-maxh", "-cpnum", "-nocpnum", "-multidir",
              "-rerun", "-noconfout", "-no-confout", "-ntmpi", "-v", "-nov"},
    "genion": {"-pname", "-nname", "-pq", "-nq"},
    "trjconv": {"-exec", "-trunc", "-split", "-sep", "-nosep", "-nzero", "-tu"},
    "convert-tpr": {"-extend", "-until", "-nsteps", "-generate_velocities", "-nogenerate_velocities",
                    "-velocity_temp", "-velocity_seed"},
    "rms": {"-tu"}, "rmsf": {"-res", "-nores"},
}
REPORT_COMMANDS = {"trjconv", "rms", "rmsf", "gyrate", "sasa", "hbond", "distance", "pairdist", "energy", "rama", "dssp"}
SELECTION_INPUT_FLAGS = {
    "gyrate": ("-sel",), "dssp": ("-sel",), "distance": ("-select",),
    "hbond": ("-r", "-t"), "pairdist": ("-ref", "-sel"), "sasa": ("-surface", "-output"),
}
SASA_OUTPUT_NAME = re.compile(r'(?:^|;)\s*"([^"]+)"\s+\S')
PDB2GMX_PROMPTS = {"-inter", "-ss", "-ter", "-lys", "-arg", "-asp", "-glu", "-gln", "-his"}


def windows_arguments(text):
    if any(character in text for character in "\x00\n\r"):
        raise ValueError("请编辑一条命令。交互输入请填写在单独的文本框中。")
    if sum(len(match[0]) % 2 for match in re.finditer(r'\\*"', text)) % 2:
        raise ValueError("命令中的双引号未闭合。")
    # Decode the same quoting rules that subprocess.list2cmdline uses to render the preview.
    parse = ctypes.windll.shell32.CommandLineToArgvW
    parse.argtypes = (ctypes.c_wchar_p, ctypes.POINTER(ctypes.c_int))
    parse.restype = ctypes.POINTER(ctypes.c_wchar_p)
    count = ctypes.c_int()
    pointer = parse("placeholder " + text, ctypes.byref(count))
    if not pointer:
        raise ValueError("无法读取命令参数。请检查引号。")
    try:
        return list(pointer[1:count.value])
    finally:
        release = ctypes.windll.kernel32.LocalFree
        release.argtypes = (ctypes.c_void_p,)
        release.restype = ctypes.c_void_p
        release(pointer)


def arguments_by_flag(arguments):
    positional, options = [], {}
    current = positional
    for argument in arguments:
        flag, equals, value = argument.partition("=")
        if FLAGS.fullmatch(flag):
            if flag in options:
                raise ValueError(f"参数 {flag} 重复。")
            current = options[flag] = [value] if equals else []
        else:
            current.append(argument)
    return positional, options


def validate_mdrun_device(device, arguments, *, mdp_template=""):
    conjugate_gradient = mdp_template == "em_cg"
    if not conjugate_gradient and device != "cpu":
        return
    _, options = arguments_by_flag(arguments)
    gpu_flags = [flag for flag in ("-pme", "-pmefft", "-bonded", "-update") if options.get(flag) == ["gpu"]]
    if conjugate_gradient and gpu_flags:
        raise ValueError(f"共轭梯度阶段的 {'、'.join(gpu_flags)} 须使用 CPU。")
    if device == "cpu":
        if options.get("-nb") == ["gpu"]:
            gpu_flags.insert(0, "-nb")
        if gpu_flags:
            raise ValueError(f"计算设备选为 CPU 时，{'、'.join(gpu_flags)} 须使用 CPU。")


@lru_cache(maxsize=128)
def gromacs_options(engine, tool):
    result = subprocess.run([engine, tool, "-h", "-quiet"], capture_output=True, text=True,
                            errors="replace", timeout=10, creationflags=subprocess.CREATE_NO_WINDOW)
    if result.returncode:
        raise ValueError(f"无法读取所选 GROMACS 的 {tool} 参数说明。")
    options = {}
    entry = None
    for line in (result.stdout + "\n" + result.stderr).splitlines():
        match = re.match(r"^\s+(-(?:\[no\])?[\w-]+)\s*(?:\[?<([^>]+)>\]?)?\s*(.*)$", line)
        if match:
            flag, kind, rest = match.groups()
            if "[no]" in flag:
                flag = flag.replace("[no]", "")
                options["-no" + flag[1:]] = ("bool", "")
            kind = kind or "bool"
            if kind.startswith("."):
                kind = "file"
            options[flag] = (kind, rest)
            entry = flag
        elif entry and line.startswith("    ") and line.strip():
            kind, description = options[entry]
            options[entry] = (kind, description + " " + line.strip())
        else:
            entry = None
    if not options:
        raise ValueError(f"所选 GROMACS 未返回 {tool} 的可识别参数。")
    return options


def validate_value(flag, values, definition):
    kind, description = definition
    expected = 0 if kind == "bool" else 3 if kind == "vector" and len(values) != 1 else 1
    if len(values) != expected:
        raise ValueError(f"参数 {flag} 需要 {expected} 个值。")
    if kind in {"int", "real", "time", "vector"}:
        try:
            numbers = [int(value) if kind == "int" else float(value) for value in values]
            if not all(math.isfinite(value) for value in numbers):
                raise ValueError
        except (ValueError, OverflowError):
            raise ValueError(f"参数 {flag} 的值必须是有限{'整数' if kind == 'int' else '数值'}。") from None
    if kind == "enum" and values:
        choices = description.split(":", 1)[1] if ":" in description else ""
        candidates = {value.strip().rstrip(".") for value in choices.split(",")}
        if len(candidates) > 1 and all(re.fullmatch(r"[\w+.-]+", value) for value in candidates):
            if values[0] not in candidates:
                raise ValueError(f"参数 {flag} 的可选值为 {'、'.join(sorted(candidates))}。")


TRAJECTORY_PREPARATION = {"correct": "校正周期边界", "align": "拟合轨迹", "filter": "截取分析轨迹",
                          "protein-md": "提取仅蛋白 TPR", "protein-em": "提取仅蛋白最小化参考"}


def validate_trajectory_output(key, stdin, *, ligand):
    if key not in TRAJECTORY_PREPARATION:
        return
    group = "Protein" if key in {"protein-md", "protein-em"} or key == "align" and not ligand else "System"
    allowed = {"Protein", "1"} if group == "Protein" else {"System", "0"}
    if key in {"protein-md", "protein-em"}:
        allowed = {"Protein"}
    lines = (stdin or "").strip().splitlines()
    if not lines or lines[-1].strip() not in allowed:
        raise ValueError(f"{TRAJECTORY_PREPARATION[key]}须输出 {group} 组。请恢复该步骤的默认设置或修正最后一行选组。")


def validate_input(tool, key, baseline, edited, options, *, ligand=False):
    if "\x00" in edited:
        raise ValueError("交互输入含有无效字符。")
    if tool == "pdb2gmx":
        choices = bool(PDB2GMX_PROMPTS.intersection(options))
        if choices and (not edited.strip() or any(not line.strip().isdigit() for line in edited.splitlines())):
            raise ValueError("已启用 pdb2gmx 交互选项。请按提示顺序逐行填写选择编号。")
        if not choices and edited:
            raise ValueError("请先添加 pdb2gmx 交互选项，例如 -his 或 -ter。")
    elif tool in {"sobtop", "multiwfn"}:
        if not edited.split() or any(not re.fullmatch(r"[-+.\w]+", value, re.ASCII) for value in edited.split()):
            raise ValueError("请在交互输入中填写菜单选项，文件由工作台提供。")
        if tool == "sobtop" and (edited.split()[-1] != "0" or ("lig.chg" in baseline) != ("lig.chg" in edited)):
            raise ValueError("Sobtop 交互输入须保留电荷文件设置，并用 0 退出。")
        if tool == "multiwfn" and edited.split()[-1] not in {"q", "0", "-1"}:
            raise ValueError("Multiwfn 交互输入须包含退出选项。")
    elif tool == "make_ndx":
        if not edited.splitlines() or edited.splitlines()[-1].strip() != "q":
            raise ValueError("索引交互输入须以 q 保存并退出。")
    elif tool == "energy":
        lines = edited.strip().splitlines()
        if (len(lines) != 2 or len(lines[0].split()) != 1 or lines[0].strip() == "0" or lines[1].strip() != "0"):
            raise ValueError("第一行填写一个能量项名称或编号，第二行填写 0。")
    elif tool in SELECTION_INPUT_FLAGS:
        flags = SELECTION_INPUT_FLAGS[tool]
        default_lines = baseline.splitlines()
        lines = edited.splitlines()
        if tool == "sasa":
            expected_flags = flags if len(default_lines) > 1 else flags[:1]
            if tuple(flag for flag in options if flag in flags) != expected_flags or any(options[flag] for flag in expected_flags):
                raise ValueError("请保留工作台提供的 SASA 选区参数，并在「交互输入」中逐行填写计算表面和输出选区。")
        elif any(flag in options for flag in flags):
            raise ValueError(f"请在「交互输入」中填写选区表达式。命令中不能同时使用 {'、'.join(flags)}。")
        count = len(default_lines) if tool == "sasa" else len(flags)
        if len(lines) != count or any(not line.strip() for line in lines):
            raise ValueError(f"请在「交互输入」中逐行填写 {count} 个选区表达式。")
        if tool == "sasa":
            if [SASA_OUTPUT_NAME.findall(line) for line in lines[1:]] != [
                    SASA_OUTPUT_NAME.findall(line) for line in default_lines[1:]]:
                raise ValueError("请保留本次勾选的 SASA 输出名称和顺序，可修改对应的选区表达式。")
    elif tool == "trjconv":
        label = TRAJECTORY_PREPARATION.get(key, "此 trjconv 步骤")
        if "-center" in options and "-nocenter" in options:
            raise ValueError(f"{label}同时设置了 -center 和 -nocenter。请核对该步骤的参数或恢复默认。")
        count = 1 + int("-center" in options) + int(options.get("-fit", ["none"]) != ["none"])
        groups = edited.strip().splitlines()
        if len(groups) != count or any(not group.strip() for group in groups):
            raise ValueError(f"{label}需要 {count} 行分组选择。请修正选组或恢复该步骤的默认设置。")
        validate_trajectory_output(key, edited, ligand=ligand)
    elif tool == "convert-tpr" and key in {"protein-md", "protein-em"}:
        if len(edited.strip().splitlines()) != 1:
            raise ValueError("请在交互输入中填写一行 Protein。")
        validate_trajectory_output(key, edited, ligand=ligand)
    elif baseline and len(edited.strip().splitlines()) != len(baseline.strip().splitlines()):
        raise ValueError("请提供与命令提示数量相同的交互输入。")
    elif not baseline and edited:
        raise ValueError("当前命令没有交互输入。")


def parse_edit(engine, tool, key, baseline, edited, stdin, modified_stdin, shared=(), *, ligand=False):
    base_pos, defaults = arguments_by_flag(baseline)
    positions, actual = arguments_by_flag(edited)
    if positions != base_pos:
        raise ValueError("请保留工作台提供的输入文件和命令入口。")
    changes = {flag: actual.get(flag) for flag in dict.fromkeys([*defaults, *actual])
               if actual.get(flag) != defaults.get(flag)}
    if tool in SELECTION_INPUT_FLAGS:
        validate_input(tool, key, stdin, modified_stdin, actual, ligand=ligand)
    if not changes and modified_stdin == stdin:
        return {}
    schema = ({flag: (kind, "") for flag, kind in EXTERNAL_TYPES.get(tool, {}).items()}
              if tool in NON_GROMACS else gromacs_options(engine, tool))
    protected = MANAGED_FLAGS.get(tool, set())
    if tool in REPORT_COMMANDS:
        protected = protected | {"-xvg", "-tu", "-w"}
    if ligand and tool == "pdb2gmx":
        protected = protected | {"-ff", "-water"}
    for flag, values in changes.items():
        if flag not in schema:
            raise ValueError(f"当前 {tool} 不支持编辑参数 {flag}。")
        if schema[flag][0] == "file" or flag in protected:
            raise ValueError(f"{flag} 由工作台管理，以保证文件衔接或结果读取。")
        if values is None:
            if flag in shared:
                raise ValueError(f"请保留 {flag} 并为它填写一个值。")
        else:
            validate_value(flag, values, schema[flag])
        opposite = "-" + flag[3:] if flag.startswith("-no") else "-no" + flag[1:]
        if opposite in actual and schema.get(opposite, (None,))[0] == "bool":
            raise ValueError(f"{flag} 与 {opposite} 不能同时使用。")
    if {"-b", "-e"} <= actual.keys() and float(actual["-b"][0]) >= float(actual["-e"][0]):
        raise ValueError("轨迹终点必须大于起点。")
    if tool == "python" and (value := changes.get("--precision")) is not None and not 3 <= int(value[0]) <= 9:
        raise ValueError("ParmEd 坐标精度应为 3 至 9 位。")
    if tool == "mdrun" and "-cpt" in changes and (changes["-cpt"] is None or float(changes["-cpt"][0]) <= 0):
        raise ValueError("请保留正数检查点保存间隔。")
    if tool == "mdrun" and "-nt" in actual and int(actual["-nt"][0]) not in (0, int(actual["-ntomp"][0])):
        raise ValueError("计算使用一个 MPI 进程，-nt 必须等于 -ntomp 或为 0。")
    if (tool not in SELECTION_INPUT_FLAGS and (modified_stdin != stdin or tool == "pdb2gmx"
            or tool == "trjconv" and changes.keys() & {"-center", "-nocenter", "-fit"})):
        validate_input(tool, key, stdin, modified_stdin, actual, ligand=ligand)
    result = {"options": changes} if changes else {}
    if modified_stdin != stdin:
        result["stdin"] = modified_stdin
    return result


def migrate_selection_input(tool, stdin, saved_input, changes):
    legacy = [" ".join(changes.pop(flag, None) or ()) for flag in SELECTION_INPUT_FLAGS[tool]]
    if saved_input is not None:
        # Older pairdist edits could supply -ref in options and only the target on stdin.
        if tool != "pairdist" or len(saved_input.splitlines()) != 1:
            return saved_input
        legacy[1] = saved_input.strip()
    if not any(legacy):
        return stdin
    defaults = stdin.splitlines()
    if tool == "sasa":
        surface, outputs = legacy
        lines = [surface or defaults[0]]
        lines.extend(re.split(r';\s*(?="[^"]+"\s)', outputs) if outputs else defaults[1:])
    else:
        lines = [expression or default for expression, default in zip(legacy, defaults, strict=True)]
    return "\n".join(lines) + "\n"


def apply_edit(arguments, stdin, edit, *, tool=None):
    if not edit:
        return arguments, stdin
    changes = dict(edit.get("options", {}))
    saved_input = edit.get("stdin")
    if tool in SELECTION_INPUT_FLAGS:
        stdin = migrate_selection_input(tool, stdin, saved_input, changes)
    elif saved_input is not None:
        stdin = saved_input
    result = []
    i = 0
    while i < len(arguments):
        flag = arguments[i].partition("=")[0]
        if flag not in changes:
            result.append(arguments[i])
            i += 1
            continue
        values = changes.pop(flag)
        i += 1
        while i < len(arguments) and not FLAGS.fullmatch(arguments[i].partition("=")[0]):
            i += 1
        if values is not None:
            result.extend((flag, *values))
    for flag, values in changes.items():
        if values is not None:
            result.extend((flag, *values))
    return result, stdin
