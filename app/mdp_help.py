"""Offline Chinese explanations for the MDP editor."""

import re

from mdp import ASSIGNMENT, normalize


PARAMETERS = {
    "title": ("计算标题", "给模拟起一个便于辨认的名字，便于查看输出和区分阶段。标题只用于标识。"),
    "define": ("拓扑预处理宏", "宏像拓扑文件里的开关。写入 -DPOSRES 会定义 POSRES，只有拓扑里受这个宏控制的位置限制才会启用。"),
    "integrator": ("运行算法", "这个选项决定程序是沿时间推进原子的运动，还是移动原子来降低势能。能量最小化的步数没有物理时长。"),
    "emtol": ("能量最小化的最大力阈值", "程序检查所有原子中最大的受力。小于阈值时可提前结束。阈值越低，收敛要求越严格，也可能需要更多步骤。"),
    "emstep": ("最小化步长参数", "以 nm 为单位，控制算法尝试移动坐标的尺度。以最速下降法为例，程序会根据试探移动后的势能调整步长。"),
    "nsteps": ("运行步数上限", "动力学阶段的计划时长等于步数乘以 dt。最小化阶段也受 emtol 控制，达到收敛目标即可提前结束。"),
    "dt": ("积分步长", "每做一次积分，模拟时钟就前进一步。步长越大，同样步数覆盖的模拟时间越长，但快速振动更难算准。计划时长等于 dt 乘以 nsteps。"),
    "cutoff-scheme": ("近邻列表方案", "每个原子只需逐一计算一定范围内的短程作用。程序用近邻列表减少反复查找，并留出缓冲以应对原子移动。"),
    "ns-type": ("旧版邻居搜索方式", "旧版用它指定怎样搜索附近原子。现代 GROMACS 的 Verlet 方案不靠这个选项选择算法。"),
    "nstlist": ("邻居列表更新间隔", "邻居列表记录每个原子附近可能相互作用的对象。更新间隔用步数表示。Verlet 方案中 GROMACS 可能在运行时调优。"),
    "rlist": ("邻居列表半径", "决定多远范围内的原子可以进入近邻列表。列表可包含比实际相互作用截断稍远的原子，自动缓冲设置也可能改变实际半径。"),
    "coulombtype": ("静电算法", "决定怎样计算带电原子之间的作用。采用 PME 时，近处直接计算，长程贡献借助网格计算。"),
    "rcoulomb": ("实空间静电截断", "用 PME 时，这是直接计算静电项的距离范围，较远的贡献仍由 PME 网格处理。"),
    "fourierspacing": ("PME 网格目标间距", "决定用于计算长程静电的网格有多密。间距越小，网格通常越细，计算量也更大。"),
    "pme-order": ("PME 插值阶数", "计算长程静电时，程序把原子的电荷分配到邻近网格点。此参数控制分配公式的阶数，关系到准确度和成本。"),
    "vdwtype": ("范德华作用算法", "决定如何计算非键合原子间的范德华作用。内置模板用截断方案，距离上限由 rvdw 控制。"),
    "vdw-modifier": ("范德华截断修饰", "原子对跨越截断距离时，直接关闭相互作用会产生突变。修饰方法控制截断附近怎样处理势能或力。"),
    "rvdw-switch": ("范德华切换起点", "采用 Force-switch 等切换方式时，从这个距离开始平滑处理，到 rvdw 处完成切换。"),
    "rvdw": ("范德华截断距离", "在 Cut-off 方案中，超过这个距离的范德华作用不再逐对计算。若使用 Force-switch，切换在这里结束。"),
    "dispcorr": ("长程色散修正", "范德华截断省略了远处的色散作用。程序可用平均近似补偿被省略的贡献，具体取决于取值。"),
    "pbc": ("周期性边界条件", "可以把模拟盒想象成用相同盒子铺满空间。粒子穿过一个周期方向的边界时，对应位置从另一侧进入。"),
    "constraints": ("键长约束", "把指定的键长保持在目标值附近，省去对这些快速伸缩振动的直接计算。常见选择是约束所有涉及氢原子的键。"),
    "constraint-algorithm": ("键长约束求解算法", "积分先预测原子的新位置，再用约束算法修正位置，让被约束的键回到规定长度。"),
    "lincs-order": ("LINCS 展开阶数", "LINCS 要同时处理相互连接的键。增加展开阶数通常能改善近似精度，也会增加计算量。"),
    "lincs-iter": ("LINCS 迭代次数", "调整键长后，键的方向仍可能发生转动。这个参数规定程序反复修正相关误差的次数。"),
    "continuation": ("起始约束处理", "用于指定这一阶段是否接续已有状态，影响起始时约束的处理。读取哪个检查点由运行命令另行指定。"),
    "tcoupl": ("温度耦合算法", "恒温算法通过调节原子运动来控制温度的统计分布。目标温度由 ref-t 指定，耦合时间尺度由 tau-t 指定。"),
    "tc-grps": ("控温分组", "可把体系拆成若干组分别控温，例如溶质和溶剂。每个组按相同顺序对应一个 ref-t 和一个 tau-t。"),
    "ref-t": ("目标温度", "恒温器让温度围绕目标值变化。若有多个控温组，温度值按 tc-grps 的顺序逐个对应。"),
    "tau-t": ("控温时间常数", "描述温度调节的时间尺度。数值较小时通常调得更快。多组数值按 tc-grps 的顺序对应。"),
    "pcoupl": ("压力耦合算法", "程序可通过调整盒子大小来调节压力和密度。开启后配合 ref-p、tau-p 和 pcoupltype 使用。"),
    "pcoupltype": ("模拟盒缩放方式", "决定改变压力时盒子各方向如何缩放。各向同性使用统一比例，适用于不需要对不同方向分别控压的设置。"),
    "ref-p": ("目标压力", "规定压力耦合的参考值。瞬时压力可以波动。各向同性设置通常只使用一个目标值。"),
    "tau-p": ("控压时间常数", "与压力耦合的时间尺度有关。具体作用取决于所选控压算法。"),
    "compressibility": ("等温压缩率", "描述温度一定时，压力变化会让材料的体积改变多少。压力耦合算法使用它调整模拟盒。"),
    "refcoord-scaling": ("位置限制参考坐标的缩放", "控压时盒子大小可能改变。这个选项决定原子被限制位置的参考坐标怎样随盒子缩放。"),
    "gen-vel": ("生成初速度", "决定 grompp 是否为起始结构重新生成速度。生成速度时，gen-temp 决定采样温度，gen-seed 决定随机序列。"),
    "gen-temp": ("初速度采样温度", "温度越高，初速度分布通常越宽。这个参数用于生成初速度，运行期间的目标温度由 ref-t 指定。"),
    "gen-seed": ("初速度随机种子", "种子决定生成初速度时使用的随机数序列。只有启用 gen-vel 时才使用。"),
    "comm-mode": ("质心运动移除方式", "用于消除模拟体系的整体漂移。移除哪种运动由此设置，针对哪些组由 comm-grps 指定。"),
    "comm-grps": ("质心运动移除分组", "可以按整个体系或指定原子组移除整体漂移。分组方式也决定哪些原子一起计算质心运动。"),
    "nstcomm": ("质心运动移除间隔", "每隔指定的步数处理一次体系或选定组的整体漂移，具体方式由 comm-mode 决定。"),
    "nstcalcenergy": ("能量计算间隔", "表示隔多少步计算一次用于记录或统计的能量。nstenergy 单独控制写入能量文件的频率。"),
    "nstenergy": ("能量文件写入间隔", "每隔设定的步数，把能量、温度和压力等结果写入 EDR 文件。间隔越小，输出通常越密。"),
    "nstlog": ("日志写入间隔", "控制运行日志记录数据的频率。间隔越小，日志中的时间点越密。"),
    "nstxout": ("全精度坐标输出间隔", "控制在 TRR 轨迹里保存坐标的频率。需要更小的文件时，可查看单独的压缩坐标输出选项。"),
    "nstvout": ("全精度速度输出间隔", "控制在 TRR 轨迹里保存原子速度的频率。坐标和速度由不同参数控制。"),
    "nstfout": ("全精度力输出间隔", "控制在 TRR 轨迹里保存原子受力的频率。原子数多或输出频繁时，文件可能很大。"),
    "nstxout-compressed": ("压缩坐标输出间隔", "控制写入一帧压缩坐标的频率。间隔越短，轨迹细节越多，文件通常也越大。"),
    "compressed-x-grps": ("压缩轨迹的原子组", "决定压缩坐标轨迹包含哪些原子。只存部分原子时，后续只能使用轨迹里保存的坐标做相应分析。"),
}

CHOICES = {
    "integrator": {"cg": "共轭梯度法。利用当前受力及前一次搜索方向来降低势能。", "steep": "最速下降法。沿当前降低势能最快的方向尝试移动。", "md": "蛙跳积分法。交错更新速度和位置，逐步计算原子的运动。"},
    "cutoff-scheme": {"verlet": "Verlet 近邻列表方案，使用缓冲范围管理短程相互作用。"},
    "ns-type": {"grid": "网格搜索。先把空间分格，再查邻近的格子。", "simple": "简单邻居搜索。"},
    "coulombtype": {"pme": "粒子网格 Ewald（PME），借助网格计算长程静电。", "cut-off": "静电截断。"},
    "vdwtype": {"cut-off": "按指定距离截断。", "pme": "用粒子网格方法处理长程色散。"},
    "vdw-modifier": {"force-switch": "力切换。让范德华力在切换区间内平滑降到零。", "potential-shift": "势能平移，使截断处的势能为零。", "none": "关闭截断修饰。"},
    "dispcorr": {"enerpres": "同时修正能量和压力。", "ener": "修正能量。", "no": "关闭色散修正。"},
    "pbc": {"xyz": "在 x、y、z 三个方向使用周期性边界。", "xy": "在 x、y 两个方向使用周期性边界。", "no": "关闭周期性边界。"},
    "constraints": {"h-bonds": "固定涉及氢原子的共价键长度。", "all-bonds": "固定所有键的长度。", "none": "此选项不额外把键转成约束。"},
    "constraint-algorithm": {"lincs": "使用 LINCS 算法修正受约束的键长。", "shake": "使用 SHAKE 算法迭代修正键长。"},
    "continuation": {"yes": "按接续已有状态处理起始约束。", "no": "在起始结构上应用约束。"},
    "tcoupl": {"v-rescale": "随机速度重缩放恒温器。通过缩放原子速度控制温度，并保留相应的温度涨落。", "no": "关闭温度耦合。", "nose-hoover": "使用 Nosé–Hoover 恒温器。"},
    "pcoupl": {"berendsen": "Berendsen 弱耦合控压。盒子体积逐渐响应压力偏差，体积涨落会受到抑制。", "c-rescale": "随机盒缩放控压。用随机项保留相应的体积涨落。", "parrinello-rahman": "Parrinello–Rahman 控压。通过模拟盒自身的动力学响应压力。", "no": "关闭压力耦合，模拟盒不通过控压调整。"},
    "pcoupltype": {"isotropic": "各向同性缩放。盒子三个方向使用同一比例。", "semiisotropic": "半各向同性缩放。平面两个方向一起缩放，另一方向单独缩放。", "anisotropic": "各向异性缩放。"},
    "refcoord-scaling": {"com": "缩放位置限制参考坐标的整体中心位置，组内相对位置保持。", "all": "缩放每个参考坐标。", "no": "参考坐标不随盒子缩放。"},
    "gen-vel": {"yes": "按指定温度的麦克斯韦分布生成初速度。", "no": "保留输入提供的速度，不重新采样。"},
    "comm-mode": {"linear": "移除质心的整体平移。", "angular": "移除整体平移与转动。", "none": "关闭质心运动移除。"},
}

UNITS = {
    "emtol": "kJ/(mol·nm)", "emstep": "nm", "dt": "ps", "nsteps": "步", "rlist": "nm",
    "rcoulomb": "nm", "rvdw": "nm", "rvdw-switch": "nm", "fourierspacing": "nm",
    "ref-t": "K", "tau-t": "ps", "ref-p": "bar", "tau-p": "ps", "compressibility": "bar⁻¹",
    "gen-temp": "K", "nstlist": "步", "nstcomm": "步", "nstcalcenergy": "步", "nstenergy": "步",
    "nstlog": "步", "nstxout": "步", "nstvout": "步", "nstfout": "步", "nstxout-compressed": "步",
    "pme-order": "阶", "lincs-order": "阶", "lincs-iter": "次",
}
GROUPS = {"system": "全体系", "protein": "蛋白", "non-protein": "非蛋白", "solu": "溶质", "solv": "溶剂"}
GROUP_PARAMETERS = {"tc-grps", "comm-grps", "compressed-x-grps"}
OPTIONAL_OUTPUTS = {"nstxout", "nstvout", "nstfout", "nstxout-compressed"}
NUMBER = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?", re.IGNORECASE)
HAN = re.compile(r"[\u3400-\u9fff]")

COMMENT_TRANSLATIONS = {
    "ions.mdp - used as input into grompp to generate ions.tpr": "ions.mdp 由 grompp 读取，用来生成加离子所需的 ions.tpr。",
    "minim.mdp - used as input into grompp to generate em.tpr": "minim.mdp 由 grompp 读取，用来生成能量最小化所需的 em.tpr。",
    "lysozyme in water (1aki) - gromacs 2018 tutorial preset for this workbench": "水中的溶菌酶（1AKI），本工作台采用的 GROMACS 2018 教程预设。",
    "parameters describing how to find the neighbors of each atom and how to calculate the interactions": "设置如何查找每个原子的邻居，以及如何计算原子间的相互作用。",
    "parameters describing what to do, when to stop and what to save": "设置要执行的计算、停止条件和需要保存的结果。",
    "run parameters": "运行参数。",
    "output control": "输出控制。",
    "neighborsearching": "近邻搜索。",
    "bond parameters": "键参数。",
    "electrostatics": "静电作用。",
    "dispersion correction": "色散修正。",
    "periodic boundary conditions": "周期性边界条件。",
    "periodic boundary conditions (yes/no)": "周期性边界条件（此处是旧注释，实际取值见参数行）。",
    "3-d pbc": "三维周期性边界条件。",
    "temperature coupling is on": "开启温度耦合。",
    "pressure coupling is off": "关闭压力耦合。",
    "pressure coupling is on": "开启压力耦合。",
    "pressure coupling on in npt": "在 NPT 阶段开启压力耦合。",
    "no pressure coupling in nvt": "NVT 阶段关闭压力耦合。",
    "velocity generation": "生成初速度的设置。",
    "velocity generation is off": "关闭初速度生成。",
    "algorithm (steep = steepest descent minimization; cg)": "算法选择。steep 为最速下降最小化，cg 为共轭梯度最小化。",
    "algorithm (steep = steepest descent minimization)": "算法选择。steep 表示最速下降最小化。",
    "leap-frog integrator": "蛙跳积分算法。",
    "energy step size": "能量最小化的步长参数。",
    "stop minimization when the maximum force < 1000.0 kj/mol/nm": "最大原子受力小于 1000.0 kJ/(mol·nm) 时结束最小化。",
    "maximum number of (minimization) steps to perform": "最多执行的最小化步数。",
    "position restrain the protein": "对蛋白施加位置限制。",
    "first dynamics run": "第一个动力学阶段。",
    "restarting after nvt": "从 NVT 阶段接续启动。",
    "restarting after npt": "从 NPT 阶段接续启动。",
    "cut-off for making neighbor list (short range forces)": "建立近邻列表的截断距离，用于短程作用。",
    "frequency to update the neighbor list and long range forces": "更新近邻列表及长程力的频率（模板原注释；现代 Verlet 参数含义见上方）。",
    "method to determine neighbor list (simple, grid)": "生成近邻列表的方法（简单搜索、网格搜索）。",
    "search neighboring grid cells": "搜索邻近的网格单元。",
    "treatment of long range electrostatic interactions": "长程静电作用的处理方法。",
    "particle mesh ewald for long-range electrostatics": "长程静电作用使用粒子网格 Ewald 方法。",
    "short-range electrostatic cut-off": "短程静电截断距离。",
    "short-range electrostatic cutoff (in nm)": "短程静电截断距离，单位 nm。",
    "short-range van der waals cut-off": "短程范德华截断距离。",
    "short-range van der waals cutoff (in nm)": "短程范德华截断距离，单位 nm。",
    "account for cut-off vdw scheme": "补偿范德华截断方案省略的长程色散贡献。",
    "accuracy of lincs": "与 LINCS 约束计算的精度有关。",
    "also related to accuracy": "也与计算精度有关。",
    "cubic interpolation": "三次插值。",
    "grid spacing for fft": "快速傅里叶变换网格的间距。",
    "holonomic constraints": "完整约束，例如把键长固定在指定值。",
    "all bonds (even heavy atom-h bonds) constrained": "模板注释写的是「约束所有键，包括重原子与氢原子的键」。实际约束范围见上方当前值。",
    "modified berendsen thermostat": "改进的 Berendsen 恒温器。",
    "assign velocities from maxwell distribution": "从麦克斯韦分布抽样，为原子赋予初速度。",
    "temperature for maxwell distribution": "麦克斯韦速度分布对应的温度。",
    "generate a random seed": "自动生成随机种子。",
    "time constant, in ps": "时间常数，单位 ps。",
    "reference temperature, one for each group, in k": "每组一个参考温度，单位 K。",
    "reference pressure, in bar": "参考压力，单位 bar。",
    "isothermal compressibility of water, bar^-1": "水的等温压缩率，单位 bar⁻¹。",
    "uniform scaling of box vectors": "模拟盒各方向使用同一比例缩放。",
    "one coupling groups - more accurate": "模板把单个控温组描述为更精确。分组应结合实际体系判断。",
    "two coupling groups - more accurate": "模板把两个控温组描述为更精确。分组应结合实际体系判断。",
    "nstxout-compressed replaces nstxtcout": "nstxout-compressed 替代旧参数 nstxtcout。",
    "replaces xtc-grps": "替代旧参数 xtc-grps。",
    "20 fs, largely irrelevant with verlet": "模板注明为 20 fs，在 Verlet 方案下此设置的实际作用可能受运行调优影响。",
    "20 fs, largely irrelevant with verlet scheme": "模板注明为 20 fs，在 Verlet 方案下此设置的实际作用可能受运行调优影响。",
}
OUTPUT_COMMENT = re.compile(r"(save compressed coordinates|save coordinates|save velocities|save energies|update log file) every ([\d.]+) ps", re.IGNORECASE)
OUTPUT_TRANSLATIONS = {
    "save compressed coordinates": "保存压缩坐标", "save coordinates": "保存坐标",
    "save velocities": "保存速度", "save energies": "保存能量", "update log file": "更新运行日志",
}


def translate_comment(comment):
    if HAN.search(comment):
        return comment
    if translation := COMMENT_TRANSLATIONS.get(comment.lower()):
        return translation
    if match := OUTPUT_COMMENT.fullmatch(comment):
        action, interval = match.groups()
        return f"模板记录的间隔为每 {interval} ps {OUTPUT_TRANSLATIONS[action.lower()]}一次。"
    if re.fullmatch(r"[\d.]+ fs", comment):
        return f"模板记录的时间为 {comment.replace('fs', '飞秒')}。"
    if re.fullmatch(r"[\d.]+ ps", comment):
        return f"模板记录的时间为 {comment.replace('ps', '皮秒')}。"
    if re.fullmatch(r"[\d.]+ = [\d.]+ ps", comment):
        steps, duration = comment.split(" = ")
        return f"模板注明 {steps} 步对应 {duration}。实际时长以当前 dt 和 nsteps 为准。"
    if comment == "2 * 500000 = 1000 ps (1 ns)":
        return "模板示例为每步 2 fs，500000 步合计 1000 ps（1 ns）。"
    return f"{comment}\n这条注释的中文译文暂未收录。"


def explain_value(key, value):
    if key == "define" and not value:
        return "空值，本行未定义任何拓扑宏。"
    if not value:
        return "当前未填写。"
    if key in CHOICES:
        return CHOICES[key].get(value.lower(), "此取值的中文释义暂未收录。")
    if key in GROUP_PARAMETERS:
        return "、".join(GROUPS.get(group.lower(), f"{group}（按项目索引组定义）") for group in value.split())
    if key == "define":
        macros = {"-DPOSRES": "定义 POSRES，启用拓扑中由它控制的位置限制。"}
        return "、".join(macros.get(macro, f"{macro}（含义由拓扑定义）") for macro in value.split())
    if key == "title":
        return f"用于标识本次运行的标题是「{value}」。"
    if key == "gen-seed" and NUMBER.fullmatch(value):
        return "让 GROMACS 自动选取随机种子。" if value == "-1" else f"使用 {value} 作为随机种子。"
    parts = value.split()
    if key in UNITS and all(NUMBER.fullmatch(part) for part in parts):
        if len(parts) == 1 and key in OPTIONAL_OUTPUTS and float(value) == 0:
            return "关闭这项轨迹输出。"
        if len(parts) == 1 and key == "nsteps" and float(value) == -1:
            return "运行步数不设上限。"
        if len(parts) == 1 and key == "dt":
            return f"每一步推进 {value} ps，也就是 {float(value) * 1000:g} fs。"
        return "、".join(f"{part} {UNITS[key]}" for part in parts) + "。"
    return "此取值的中文释义暂未收录。"


def explain_line(line, fallback_fields):
    stripped = line.strip()
    if stripped.startswith(";"):
        comment = stripped[1:].strip()
        return f"注释\n{translate_comment(comment)}" if comment else ""
    match = ASSIGNMENT.fullmatch(line)
    if not match:
        return f"原文\n{stripped}\n\n此行的中文释义暂未收录。" if stripped else ""
    original_key, value, comment = match.groups()
    key = normalize(original_key)
    entry = PARAMETERS.get(key) or fallback_fields.get(key)
    title, description = entry or (original_key, "此参数的中文释义暂未收录。")
    meaning = explain_value(key, value.strip()) if entry else "此取值的中文释义暂未收录。"
    sections = [
        f"中文名称\n{title}\n{original_key}",
        f"当前值的含义\n{value.strip() or '（空）'}\n{meaning}",
        f"用途与影响\n{description}",
    ]
    if comment:
        sections.append(f"原注释译文\n{translate_comment(comment)}")
    return "\n\n".join(sections)
