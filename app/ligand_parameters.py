import os
import shutil
from pathlib import Path

from molecular_tools import TOOLS


ROUTES = {
    "openbabel": "Open Babel＋Sobtop",
    "am1bcc": "AmberTools + ParmEd",
}
ARCHIVED_ROUTES = {"legacy": ROUTES["openbabel"], "peoe": "历史项目 · Multiwfn PEOE + Sobtop",
                   "cofactor": "历史项目 · 常见辅因子"}
COFACTOR_TYPES = {"atp": "ATP⁴⁻ · Meagher 参数", "import": "导入配套 GROMACS 拓扑和坐标"}
ROUTE_ADVICE = {
    "openbabel": ("Open Babel 用 Gasteiger 经验方法估算逐原子电荷，Sobtop 生成拓扑。适合快速预跑。"
                  "两款软件均内置于工作台，无需配置外部环境。"),
    "am1bcc": ("AmberTools 用 AM1-BCC 计算部分电荷并分配 GAFF2 参数，ParmEd 生成拓扑。"
               "Windows 下默认使用外部 WSL Linux 环境，需另行安装和配置。"
               "半经验量化计算在该环境中执行，适合对部分电荷精度要求较高的模拟。"),
}
ATP_SOURCE = "https://personalpages.manchester.ac.uk/staff/Richard.Bryce/amber/cof/"
ATP_REFERENCE = "Meagher, Redman & Carlson (2003), doi:10.1002/jcc.10262"
ATP_CHARGE = -4
ATP_CHARGE_HINT = ("ATP PDB 填写 −3 e 时按 ATP³⁻ 准备结构。填写 −4 e 时可确认使用内置 ATP⁴⁻ 模板。"
                   "两种方式均沿用原始重原子坐标并重新计算部分电荷。")
CHARGE_MATCH_HINT = ("请仔细核对配体净电荷。若填写值与补氢后计算结构的形式电荷不一致，工作台会停止建系。"
                     "请提供与目标净电荷匹配、明确标注质子化位点、键级和形式电荷的 .mol2 文件。")
MULTIWFN_DEFAULT = Path(r"D:\GROMACS_MD\MDsoftware\21-Protein-Ligand\99_Utilities\Multiwfn\Multiwfn.exe")


def default_multiwfn():
    for program in (TOOLS / "multiwfn" / "Multiwfn.exe", MULTIWFN_DEFAULT):
        if program.is_file():
            return str(program)
    return shutil.which("Multiwfn.exe") or ""


def configured_amber_prefix():
    path = TOOLS / "amber-environment.txt"
    return path.read_text(encoding="utf-8-sig").strip() if path.is_file() else ""


def parameter_options(options):
    if not options or options.get("route") == "legacy":
        return {"route": "legacy"}
    route = options.get("route")
    if route not in ROUTES and route not in ARCHIVED_ROUTES:
        raise ValueError("请选择小分子拓扑生成方式。")
    config = {"route": route}
    if route == "cofactor":
        kind = options.get("kind", "atp")
        if kind not in COFACTOR_TYPES:
            raise ValueError("请选择有效的辅因子参数类型。")
        config["kind"] = kind
        config["charge"] = -4 if kind == "atp" else integer_charge(options.get("charge"))
    elif route in ROUTES:
        config["charge"] = integer_charge(options.get("charge"))
        if config["charge"] == ATP_CHARGE and options.get("atp4_template") is True:
            config["atp4_template"] = True
    else:
        config.update(charge=0, multiwfn=options.get("multiwfn", "").strip())
    if route == "am1bcc" or config.get("kind") == "atp":
        config["amber_prefix"] = options.get("amber_prefix", "").strip()
    return config


def integer_charge(value):
    try:
        charge = int(str(value).strip().replace("−", "-"))
    except (TypeError, ValueError) as error:
        raise ValueError("请填写配体的整数净电荷，例如 0、-1 或 +1。") from error
    return charge


def amber_command(prefix, directory, program):
    if prefix.startswith("/"):
        wsl = shutil.which("wsl.exe")
        if not wsl:
            raise ValueError("找不到 WSL。请安装 AmberTools/ParmEd，或配置 Windows 下可用的环境目录。")
        prefix = prefix.rstrip("/")
        path = f"{prefix}/bin:/usr/local/bin:/usr/bin:/bin"
        command = ("--cd", str(directory), "--exec", "/usr/bin/env", f"AMBERHOME={prefix}", f"PATH={path}",
                   f"{prefix}/bin/{program}")
        return wsl, command, os.environ.copy()
    env = os.environ.copy()
    if prefix:
        root = Path(prefix).expanduser()
        if not root.is_dir():
            raise ValueError("AmberTools 环境目录不存在。请填写已安装的 Windows 或 WSL 环境路径。")
        env["AMBERHOME"] = str(root.resolve())
        env["PATH"] = os.pathsep.join(str(root / part) for part in ("", "bin", "Scripts", "Library/bin")) + os.pathsep + env["PATH"]
    tool = shutil.which(program, path=env.get("PATH"))
    if not tool:
        raise ValueError(f"找不到 {program}。请在拓扑设置中填写带 AmberTools 和 ParmEd 的环境目录。")
    return tool, (), env
