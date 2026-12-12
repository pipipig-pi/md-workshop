import math
from dataclasses import dataclass

from mdp import Timing


FORCE_FIELDS = {
    "CHARMM36M": "charmm36m", "CHARMM36": "charmm36", "CHARMM27": "charmm27",
    "AMBER99SB-ILDN": "amber99sb-ildn", "AMBER99SB": "amber99sb", "OPLS-AA/L": "oplsaa",
    "AMBER14SB_parmbsc1": "amber14sb_parmbsc1",
}
WATER_MODELS = {"TIP3P": "tip3p", "SPC/E": "spce", "SPC": "spc"}
LIGAND_WATER_MODELS = {**WATER_MODELS, "TIP4P": "tip4p", "TIP4P-Ew": "tip4pew"}
MDP_STAGES = {"temperature": "nvt", "em_steps": "em", "nvt_ps": "nvt", "npt_ps": "npt", "md_ns": "md", "save_ps": "md"}


@dataclass(frozen=True)
class Advice:
    description: str
    preflight: str = ""
    production: str = ""
    unit: str = ""


ADVICE = {
    "force_field": Advice("力场定义键合与非键相互作用。按体系和文献选择，预跑时沿用正式力场。"),
    "water": Advice("水模型定义水的几何结构和相互作用参数。SPC/E 在计算命令中的标识是 spce。"),
    "box_shape": Advice("选择用于溶剂化的模拟盒。主轴对齐长方体先对齐溶质主轴，再按三个方向分别加边距。"),
    "padding": Advice("设置建立模拟盒时的边距。增大边距通常会增加水分子数和耗时。", "1.0", "1.0", "nm"),
    "salt": Advice("额外添加的 NaCl 浓度。0 mol/L 时仍加反离子中和体系净电荷。"),
    "temperature": Advice("NVT 的目标温度，单位 K。多个控温组可分别设置，NPT 和生产阶段的温度在各自 MDP 中。", "300", "300", "K"),
    "em_steps": Advice("最小化步数上限。最大力达到 MDP 中的 emtol 后可提前停止。", "10000", "10000", "步"),
    "nvt_ps": Advice("在固定体积下调节温度。100 ps 是起点，查看温度曲线后可延长。", "100", "100", "ps"),
    "npt_ps": Advice("调节压力并允许盒体积变化。根据平均压力、密度和体积的曲线判断是否延长。", "100", "100", "ps"),
    "md_ns": Advice("生产模拟采样时间。预跑建议 1–10 ns，正式时长按研究目标和收敛情况调整。", "1", "100", "ns"),
    "save_ps": Advice("保存相邻坐标帧的间隔。间隔越短，轨迹越大，分析读写开销也越高。", "100", "30", "ps"),
    "device": Advice("自动模式使用可用的计算设备。CUDA 无法使用时会切换到 CPU。预跑时使用正式计算设备，测速更有参考价值。"),
    "threads": Advice("每个 GROMACS 进程的 OpenMP 线程数。本机 RTX 5080 的对照短测中，8 与 12 线程并列。", "8", "8", "线程"),
}
LIGAND_ADVICE = {
    "force_field": Advice("请选择所选 GROMACS 引擎已安装的 AMBER 蛋白力场。"),
    "water": Advice("下拉框显示所选 AMBER 力场支持的水模型。"),
    "temperature": Advice("NVT 的两个控温组为 SOLU 和 SOLV。各阶段的温度可编辑对应 MDP。", "310", "310", "K"),
    "em_steps": Advice("当前最小化模板的步数上限。启用共轭梯度时，最速下降和共轭梯度的步数在各自的 MDP 中设置。", "5000", "5000", "步"),
    "nvt_ps": Advice("在固定体积下使溶质和溶剂分别达到目标温度。", "200", "200", "ps"),
    "npt_ps": Advice("允许盒体积变化，使体系在目标压力下达到合适的密度。", "500", "500", "ps"),
    "save_ps": Advice("生产 XTC 的保存间隔，默认每 20 ps 保存一帧。", "20", "20", "ps"),
}


def mdp_changes(field, text, parameters):
    if field == "temperature":
        group_count = len(parameters.get("ref-t", "").split()) or len(parameters.get("tc-grps", "").split()) or 1
        temperatures = [float(token) for token in text.replace("/", " ").split()]
        if len(temperatures) == 1:
            temperatures *= group_count
        if len(temperatures) != group_count or any(not math.isfinite(t) or t <= 0 for t in temperatures):
            raise ValueError(f"请输入正温度值。当前 NVT 有 {group_count} 个控温组。")
        changes = {"ref-t": " ".join(f"{value:g}" for value in temperatures)}
        if len(set(temperatures)) == 1 and parameters.get("gen-vel", "").casefold() in {"yes", "true"}:
            changes["gen-temp"] = f"{temperatures[0]:g}"
        return changes
    if field == "em_steps":
        steps = int(text)
        if steps < 0:
            raise ValueError("请输入非负整数步数。")
        return {"nsteps": steps}
    number = float(text)
    if not math.isfinite(number) or number < 0:
        raise ValueError("请输入大于或等于零的时间。")
    steps = round(number * (1000 if field == "md_ns" else 1) / Timing.from_mdp(parameters).dt)
    if number and not steps:
        raise ValueError("时间小于半个积分步长。")
    if field == "save_ps":
        key = "nstxout" if int(parameters.get("nstxout", 0)) and not int(parameters.get("nstxout-compressed", 0)) else "nstxout-compressed"
        return {key: steps}
    return {"nsteps": steps}
