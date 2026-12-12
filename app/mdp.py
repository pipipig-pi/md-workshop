import math
import re
from dataclasses import dataclass
from pathlib import Path


TEMPLATES = {
    "ions": "加离子",
    "em_steep": "能量最小化 · 最速下降法",
    "em_cg": "能量最小化 · 共轭梯度法",
    "nvt": "NVT 平衡",
    "npt": "NPT 平衡",
    "md": "生产模拟",
}
EM_TEMPLATES = ("em_steep", "em_cg")
TEMPLATE_DIR = Path(__file__).resolve().parent / "mdp_templates"
ASSIGNMENT = re.compile(r"^\s*([\w-]+)\s*=\s*([^;]*?)(?:\s*;\s*(.*))?\s*$")


def default_em_mdp(mode, *, tutorial=False):
    return "em_steep" if mode == "prepared" or tutorial else "em_cg"


def em_output_name(template, ligand):
    return "em_cg" if ligand and template == "em_cg" else "em"


def mdp_output_name(stage):
    return f"{stage}.mdout.mdp" if stage in {"em_steep", "em_cg"} else "mdout.mdp"


def filename(template):
    if template not in TEMPLATES:
        raise ValueError("未知的 MDP 模板。")
    return f"ref.{template}.mdp"


def normalize(key):
    return key.lower().replace("_", "-")


def parse_mdp(content, *, validate=False):
    values = {}
    for number, line in enumerate(content.splitlines(), 1):
        if not line.split(";", 1)[0].strip():
            continue
        match = ASSIGNMENT.fullmatch(line)
        if match is None:
            if validate:
                raise ValueError(f"第 {number} 行应使用 参数名 = 值 的格式。")
            continue
        key = normalize(match[1])
        if validate and key in values:
            raise ValueError(f"第 {number} 行重复定义了 {key}。")
        values[key] = match[2].strip()
    return values


def read_mdp(path):
    return parse_mdp(read_text(path)) if path and path.is_file() else {}


def read_text(path):
    return path.read_text(encoding="utf-8-sig")


def template_text(template, *, ligand=False):
    folder = TEMPLATE_DIR / "ligand" if ligand else TEMPLATE_DIR
    content = read_text(folder / filename(template))
    if ligand and template in {"nvt", "npt", "md"}:
        options = {"tc-grps": "SOLU SOLV", "comm-grps": "System"}
        if template == "md":
            options["nsteps"] = 500000
        content = set_mdp_options(content, options, keep_comments=False)
    return content


def write_mdp(path, content):
    temporary = path.with_suffix(".mdp.tmp")
    temporary.write_text(content.rstrip("\r\n") + "\n", encoding="utf-8")
    temporary.replace(path)


def set_mdp_options(content, options, *, keep_comments=True):
    pending = {normalize(key): str(value) for key, value in options.items()}
    lines = []
    for line in content.splitlines():
        match = ASSIGNMENT.fullmatch(line)
        key = normalize(match[1]) if match else None
        if key in pending:
            value = pending.pop(key)
            comment = f"  ; {match[3]}" if keep_comments and match[3] is not None else ""
            line = f"{match[1]} = {value}{comment}"
        lines.append(line)
    lines.extend(f"{key} = {value}" for key, value in pending.items())
    return "\n".join(lines) + "\n"


def upgrade_legacy_cg_mdp(content, *, ligand=False):
    """Apply the current CG defaults to recognizable copies of the old template."""
    values = parse_mdp(content)
    if ligand:
        # Match the former template comment so an explicit choice in a new MDP is preserved.
        legacy_comments = (
            "; 使用最速下降的末态继续最小化。关闭蛋白位置限制，保留含氢键长约束。",
            "; 在位置限制下对初始结构进行进一步优化，收敛速度更快",
        )
        if values.get("define") or values.get("constraints", "").casefold() != "h-bonds":
            return content
        legacy_comment = next((comment for comment in legacy_comments if comment in content), None)
        if legacy_comment is None:
            return content
        current_comment = "; 使用最速下降的末态继续最小化。此阶段使用柔性水，不启用位置限制和键长约束。"
        content = content.replace(legacy_comment, current_comment, 1)
    elif "define" in values or "constraints" in values:
        return content
    return set_mdp_options(content, {"define": "-DFLEXIBLE", "constraints": "none"}, keep_comments=False)


def with_include(content, directory):
    option = f"-I../{directory}"
    lines = content.splitlines()
    for index, line in enumerate(lines):
        match = ASSIGNMENT.fullmatch(line)
        if match and normalize(match[1]) == "include":
            if option not in match[2].split():
                value = " ".join(filter(None, (option, match[2].strip())))
                comment = f"  ; {match[3]}" if match[3] is not None else ""
                lines[index] = f"{match[1]} = {value}{comment}"
            return "\n".join(lines)
    return content.rstrip("\r\n") + f"\ninclude = {option}\n"


@dataclass(frozen=True)
class Timing:
    dt: float
    steps: int
    initial_step: int
    initial_time: float

    @classmethod
    def from_mdp(cls, values):
        dt = float(values.get("dt", "0.001"))
        steps = int(values.get("nsteps", "0"))
        initial_step = int(values.get("init-step", "0"))
        initial_time = float(values.get("tinit", "0"))
        if not math.isfinite(dt) or dt <= 0 or not math.isfinite(initial_time) or steps < -1:
            raise ValueError("请检查 dt、nsteps 和 tinit 的数值。")
        return cls(dt, steps, initial_step, initial_time)

    @property
    def duration(self):
        return self.dt * self.steps

    @property
    def end_time(self):
        return self.initial_time + self.dt * (self.initial_step + self.steps)


def validate_mdp(template, content):
    values = parse_mdp(content, validate=True)
    if not values:
        raise ValueError("请输入 MDP 参数。")
    if template in EM_TEMPLATES:
        algorithm = template.removeprefix("em_")
        if values.get("integrator", "").casefold() != algorithm:
            raise ValueError(f"{filename(template)} 的 integrator 应为 {algorithm}。可在另一份最小化模板中修改对应算法参数。")
    if template in {"nvt", "npt", "md"}:
        Timing.from_mdp(values)
    return values
