"""Configuration and command validation for the optional analysis step."""

from pathlib import PureWindowsPath

from command_parameters import arguments_by_flag, gromacs_options, validate_value, windows_arguments


KEY = "custom-analysis"
TITLE = "自定义分析命令"
PLACEHOLDERS = {"{tpr}": "分析 TPR", "{trajectory}": "当前分析轨迹", "{index}": "配套索引"}
INVALID_FILENAME = ':<>/\\|*?"{}'
TOOLS = {
    "trjconv", "rms", "rmsf", "gyrate", "gyrate-legacy", "sasa", "hbond", "hbond-legacy",
    "distance", "pairdist", "mindist", "rama", "dssp", "select", "angle", "covar",
    "anaeig", "cluster", "rdf", "sorient", "density", "msd", "check", "dump",
}


def saved_custom(data):
    return data.get("command_edits", {}).get("analysis", {}).get(KEY, {})


def custom_arguments(engine, command, inputs=None):
    executable, *tokens = windows_arguments(command)
    if executable.casefold() not in {"gmx", "gmx.exe", "gmx_mpi", "gmx_mpi.exe"} or not tokens:
        raise ValueError("请输入一条以 gmx 开头的分析命令。交互选组请填写在下方。")
    tool, *tokens = tokens
    if tool not in TOOLS:
        raise ValueError(f"自定义分析暂不支持 gmx {tool}。")
    positional, options = arguments_by_flag(tokens)
    if positional or "-exec" in options:
        raise ValueError("请使用 GROMACS 选项填写分析参数。")
    definitions = gromacs_options(engine, tool)
    arguments = [tool]
    for flag, values in options.items():
        definition = definitions.get(flag)
        if definition is None:
            raise ValueError(f"gmx {tool} 没有参数 {flag}。")
        validate_value(flag, values, definition)
        if definition[0] == "file":
            value = values[0]
            allowed = {"-s": "{tpr}", "-f": "{trajectory}", "-n": "{index}"}
            if allowed.get(flag) == value:
                values = [inputs[value] if inputs is not None else value]
            elif (not value or any(c in INVALID_FILENAME or ord(c) < 32 for c in value)
                  or value.endswith((".", " ")) or PureWindowsPath(value).is_reserved()):
                raise ValueError(f"{flag} 请使用单独的文件名，或填写适用的分析文件占位符。")
        arguments.extend((flag, *values))
    return arguments
