import re
import tkinter as tk
from display import pixels, size_window
from dataclasses import dataclass
from datetime import datetime
from decimal import Decimal, InvalidOperation
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

from mdp import em_output_name, filename, mdp_output_name, read_mdp
from receptor_ions import LIGAND_MODES
from mdp_editor import MdpEditor
from run_scripts_panel import RunScriptsPanel
from workflow import PHASES, read_project


STAGES = ("ions", "em", "nvt", "npt", "md")
EM_ONLY = {"emtol", "emstep"}
DYNAMICS_ONLY = {"dt", "duration", "tc-grps", "ref-t", "tau-t", "pcoupltype", "ref-p", "tau-p",
                 "compressibility", "continuation", "gen-vel", "gen-seed", "frame-ps"}
FIELDS = {
    "title": ("计算标题", "用于标识 MDP 的用途。"),
    "integrator": ("积分器", "求解分子运动的算法。EM 阶段显示能量最小化算法。"),
    "nsteps": ("步数上限", "此阶段的最大运行步数。能量最小化可在达到阈值后提前结束。"),
    "init-step": ("初始步编号", "用于步数和输出时间计算的起始步编号。"),
    "tinit": ("初始时间偏移 (ps)", "为模拟时间轴设置偏移。"),
    "dt": ("积分步长 (ps)", "每步的模拟时间。0.002 ps 等于 2 fs。"),
    "duration": ("阶段时长 (ps)", "积分步长乘以计划步数。"),
    "emtol": ("最大力阈值", "能量最小化的收敛目标，单位为 kJ/(mol·nm)。"),
    "emstep": ("最小化初始步长 (nm)", "最小化算法调整原子坐标的初始步长。"),
    "tcoupl": ("温度耦合", "调节温度的恒温算法。"),
    "tc-grps": ("控温分组", "分别应用温度耦合的原子组。各组依次对应 ref-t 和 tau-t。"),
    "ref-t": ("目标温度 (K)", "温度耦合的参考值。多个数值对应多个控温组。"),
    "tau-t": ("控温时间常数 (ps)", "描述温度耦合速度的时间常数。"),
    "pcoupl": ("压力耦合", "调节盒子压力的算法，例如 C-rescale 或 Berendsen。"),
    "pcoupltype": ("盒子缩放方式", "Isotropic 表示三个方向使用同一缩放因子。"),
    "ref-p": ("目标压力 (bar)", "压力耦合的参考值。各向同性时显示一个值。"),
    "tau-p": ("控压时间常数 (ps)", "描述压力耦合和盒子体积调整速度的时间常数。"),
    "compressibility": ("压缩率 (bar⁻¹)", "压力耦合采用的压缩率。各向同性时显示一个值。"),
    "dispcorr": ("长程色散修正", "EnerPres 修正能量和压力。No 表示关闭该修正。"),
    "coulombtype": ("静电计算方式", "PME 将静电作用分为实空间和倒易空间两部分处理。"),
    "rcoulomb": ("静电截断 (nm)", "输入参数中的实空间静电截断。运行时 PME 调优可能更新该值。"),
    "rvdw": ("范德华截断 (nm)", "范德华实空间作用的截断距离。"),
    "vdw-modifier": ("范德华截断修饰", "例如 Potential-shift 会平移势能，Force-switch 会平滑修饰力。"),
    "rvdw-switch": ("范德华切换起点 (nm)", "采用力或势能切换时开始平滑处理的距离。"),
    "cutoff-scheme": ("截断方案", "定义近邻搜索及短程非键相互作用的处理方式。"),
    "nstlist": ("邻居列表间隔 (步)", "输入设定的邻居列表更新间隔。GROMACS 可在启动时调优。"),
    "rlist": ("邻居列表半径 (nm)", "输入参数中的近邻列表搜索半径。"),
    "ns-type": ("旧版邻居搜索方式", "旧版本用它选择邻居搜索方式。现代 GROMACS 会忽略此字段。"),
    "pbc": ("周期性边界", "xyz 表示在三个方向应用周期性边界。"),
    "fourierspacing": ("傅里叶网格间距 (nm)", "PME 倒易空间网格的间距。"),
    "pme-order": ("PME 插值阶数", "将电荷映射到 PME 网格时使用的插值阶数。"),
    "runtime-nstlist": ("调优后邻居列表间隔 (步)", "GROMACS 日志中最近一次报告的邻居列表更新间隔。"),
    "runtime-rlist": ("调优后列表半径 (nm)", "GROMACS 日志中最近一次报告的邻居列表半径。"),
    "constraints": ("键长约束", "h-bonds 约束涉及氢原子的键长。"),
    "constraint-algorithm": ("约束算法", "求解键长约束的算法，例如 LINCS。"),
    "lincs-iter": ("LINCS 迭代次数", "LINCS 约束算法处理旋转长度修正的迭代次数。"),
    "lincs-order": ("LINCS 展开阶数", "LINCS 用于求解相互关联的键长约束的展开阶数。"),
    "define": ("拓扑预处理定义", "例如 -DPOSRES 启用拓扑里对应的位置限制。"),
    "include": ("拓扑搜索路径", "通过 -I 指定额外的拓扑依赖搜索目录。"),
    "continuation": ("连续积分设置", "控制起始步骤是否重新应用约束。检查点来源见窗口底部。"),
    "refcoord-scaling": ("约束参考坐标缩放", "控制压力耦合时如何缩放位置限制的参考坐标。"),
    "gen-vel": ("生成初速度", "此项控制预处理中是否生成初始速度。"),
    "gen-temp": ("初速度分布温度 (K)", "生成初速度时使用的参考温度。"),
    "gen-seed": ("初速度种子", "仅在生成初速度时使用。-1 指示 GROMACS 生成种子。"),
    "nstlog": ("日志写入间隔 (步)", "每隔多少步写一次 GROMACS 运行日志。"),
    "nstenergy": ("能量写入间隔 (步)", "每隔多少步向 EDR 文件写入能量统计。"),
    "nstxout": ("坐标写入间隔 (步)", "每隔多少步在 TRR 中保存坐标，0 表示关闭。"),
    "nstvout": ("速度写入间隔 (步)", "每隔多少步在 TRR 中保存速度，0 表示关闭。"),
    "nstxout-compressed": ("压缩轨迹间隔 (步)", "每隔多少步写一帧 XTC，0 表示关闭。"),
    "compressed-x-grps": ("压缩轨迹原子组", "XTC 文件中保存哪些原子组的坐标，System 表示全体系。"),
    "frame-ps": ("压缩轨迹间隔 (ps)", "压缩轨迹写入间隔乘以积分步长。"),
    "runtime-gpu": ("GPU 数量", "GROMACS 日志中最近一次报告的计算 GPU 数量。"),
    "runtime-threads": ("OpenMP 线程数", "GROMACS 日志中最近一次报告的 OpenMP 线程数。"),
}
KEY_VALUE = re.compile(r"^([\w-]+)\s*=\s*(.*)$")
VECTOR = re.compile(r"^(ref-t|tau-t):\s*(.+)$")
MATRIX_ROW = re.compile(r"^(ref-p|compressibility)\[\s*\d+\s*\]\s*=\s*\{([^}]+)\}")
NEIGHBOR_TUNING = re.compile(r"Changing nstlist from \d+ to (\d+), rlist from [\d.eE+-]+ to ([\d.eE+-]+)")
CHECKPOINT_LINE = re.compile(r"^Writing checkpoint, step (\d+) at (.+)")
RESUME_FILE = re.compile(r'\s-cpi\s+(?:"([^"]+)"|(\S+))')
RESUME_STEP = re.compile(r"\bcontinuing from step\s+(\d+),\s*([\d.eE+-]+)\s+ps")
NUMERIC = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?", re.IGNORECASE)


@dataclass(frozen=True)
class Parameter:
    value: str
    file: Path
    source: str


def number(text):
    return f"{Decimal(text).normalize():f}"


def read_log(path):
    values, matrices, progress = {}, {}, {}
    input_block = False
    pending_resume = False
    if path and path.is_file():
        with path.open(encoding="utf-8", errors="replace") as log:
            for line in log:
                line = line.strip()
                if line == "Input Parameters:":
                    input_block = True
                    matrices.clear()
                elif line.startswith("annealing-npoints:"):
                    input_block = False
                elif input_block:
                    if match := MATRIX_ROW.match(line):
                        matrices.setdefault(match[1], []).append([number(part.strip()) for part in match[2].split(",")])
                    elif match := KEY_VALUE.match(line) or VECTOR.match(line):
                        values[match[1].lower()] = " ".join(match[2].split())
                elif match := CHECKPOINT_LINE.match(line):
                    progress["checkpoint"] = (int(match[1]), match[2])
                elif match := NEIGHBOR_TUNING.match(line):
                    values["runtime-nstlist"], values["runtime-rlist"] = match.groups()
                elif match := re.match(r"(\d+) GPUs? selected for this run", line):
                    values["runtime-gpu"] = match[1]
                elif match := re.match(r"Using (\d+) OpenMP threads?", line):
                    values["runtime-threads"] = match[1]
                elif line.startswith("Restarting from checkpoint"):
                    pending_resume = True
                elif " -cpi " in line and (match := RESUME_FILE.search(line)):
                    progress["resume_file"] = match[1] or match[2]
                    pending_resume = True
                elif pending_resume and (match := RESUME_STEP.search(line)):
                    progress["resume_step"] = (int(match[1]), match[2])
                    pending_resume = False
    for key, rows in matrices.items():
        if len(rows) == 3 and all(len(row) == 3 for row in rows):
            diagonal = [rows[i][i] for i in range(3)]
            if len(set(diagonal)) == 1 and all(rows[i][j] == "0" for i in range(3) for j in range(3) if i != j):
                values[key] = diagonal[0]
            else:
                values[key] = " / ".join(" ".join(row) for row in rows)
    return values, progress


def stage_files(folder, phase, manual=False, *, output_name=None):
    if not manual:
        name = output_name or phase
        return folder / f"{name}.log", folder / mdp_output_name(name), folder / f"{name}.mdp"
    log = folder / f"{phase}.log"
    if phase == "md" and not log.is_file():
        preferred = folder / "md_0_1.log"
        candidates = sorted(folder.glob("md*.log"))
        if preferred.is_file():
            log = preferred
        elif len(candidates) == 1:
            log = candidates[0]
    reference = filename("em_steep" if phase == "em" else phase)
    files = (folder / f"{phase}.mdp", folder / reference, folder.parent / reference)
    template = next((path for path in files if path.is_file()), None)
    return log, None, template


def stage_details(paths, phase, manual=False):
    log, resolved, template = paths
    logged, progress = read_log(log)
    values = {}
    for path, source, parameters in (
        (template, "旧模板参考" if manual else "输入 MDP", read_mdp(template)),
        (resolved, "预处理输出 MDP", read_mdp(resolved)),
        (log, "GROMACS 运行日志", logged),
    ):
        values.update({key: Parameter(value, path, source) for key, value in parameters.items() if value})
    for key, a, b in (("duration", "dt", "nsteps"), ("frame-ps", "dt", "nstxout-compressed")):
        if phase != "em" and a in values and b in values:
            try:
                product = Decimal(values[a].value) * Decimal(values[b].value)
                if product > 0:
                    values[key] = Parameter(number(str(product)), values[b].file, f"由 {a} 和 {b} 换算")
            except InvalidOperation:
                pass
    return values, progress


def comparable(value):
    if value is None:
        return ()
    tokens = value.value.casefold().split()
    synonyms = {"yes": "true", "no": "false"}
    return tuple(number(token) if NUMERIC.fullmatch(token) else synonyms.get(token, token) for token in tokens)


def checkpoint_summary(folder, phase, values, progress):
    current = folder / f"{phase}.cpt"
    if not current.is_file():
        current = folder / f"{phase}_prev.cpt"
    parts = []
    if current.is_file():
        saved = datetime.fromtimestamp(current.stat().st_mtime).strftime("%Y-%m-%d %H:%M:%S")
        parts.append(f"检查点 {current.name} · {saved}")
        if current.name == f"{phase}.cpt" and (last := progress.get("checkpoint")):
            step = last[0]
            parts.append(f"保存步数 {step:,}")
            if dt := values.get("dt"):
                try:
                    initial = Decimal(values["tinit"].value) if "tinit" in values else Decimal(0)
                    elapsed = initial + Decimal(dt.value) * step
                    parts.append(f"模拟时间 {number(str(elapsed))} ps")
                except InvalidOperation:
                    pass
    if resumed := progress.get("resume_step"):
        parts.append(f"最近续跑 {progress.get('resume_file', '检查点')} · {resumed[1]} ps")
    elif resume_file := progress.get("resume_file"):
        parts.append(f"最近续跑来源 {resume_file}")
    return "  |  ".join(parts) or "此阶段暂无检查点记录。"


class RunDetails(tk.Toplevel):
    def __init__(self, parent, workbench, *, system_name):
        super().__init__(parent)
        self.workbench = workbench
        self.old = None
        self.values = ({}, {})
        self.title("运行参数详情")
        self.transient(parent)
        size_window(self, (1060, 660), (840, 490), center_on=parent)
        self.bind("<Escape>", lambda _event: self.close())
        self.protocol("WM_DELETE_WINDOW", self.close)

        body = ttk.Frame(self, padding=16)
        body.pack(fill="both", expand=True)
        heading = ttk.Frame(body)
        heading.pack(fill="x", pady=(0, 10))
        self.system_heading = ttk.Label(heading, text=system_name, style="Heading.TLabel",
                                        foreground="#b3262e", font=("Microsoft YaHei UI", 16, "bold"))
        self.system_heading.pack(side="left")
        self.heading = ttk.Label(heading, style="Heading.TLabel")
        self.heading.pack(side="left")
        tabs = ttk.Notebook(body)
        tabs.pack(fill="both", expand=True)
        project = self.workbench.project
        data = read_project(project) if project else {"phases": {}}
        initial = next((phase for phase in reversed(STAGES) if phase in data["phases"]), "em")
        template = self.workbench.active_em() if initial == "em" else initial
        self.editor = MdpEditor(tabs, template, FIELDS, workbench.load_mdp, workbench.save_mdp,
                                workbench.active_em, workbench.set_active_em, workbench.restore_mdp)
        tabs.add(self.editor, text="编辑 MDP")
        self.scripts = RunScriptsPanel(tabs, workbench)
        tabs.add(self.scripts, text="运行脚本")
        actual = ttk.Frame(tabs, padding=8)
        tabs.add(actual, text="实际运行参数")
        tabs.bind("<<NotebookTabChanged>>", lambda _event: self.scripts.refresh()
                  if tabs.select() == str(self.scripts) else None)
        if data["phases"]:
            tabs.select(actual)

        controls = ttk.Frame(actual)
        controls.pack(fill="x", pady=(0, 8))
        ttk.Label(controls, text="运行阶段").pack(side="left", padx=(0, 8))
        self.stage = ttk.Combobox(controls, state="readonly", values=["加离子", *(PHASES[phase] for phase in STAGES[1:])], width=16)
        self.stage.pack(side="left")
        self.stage.bind("<<ComboboxSelected>>", lambda _event: self.refresh())
        ttk.Button(controls, text="刷新", command=self.refresh).pack(side="left", padx=8)
        self.clear_button = ttk.Button(controls, text="取消对照", command=self.clear_comparison)
        self.clear_button.pack(side="right")
        ttk.Button(controls, text="选择旧日志目录…", command=self.choose_comparison).pack(side="right", padx=8)

        self.sources = ttk.Label(actual, style="Muted.TLabel", wraplength=810)
        self.sources.pack(anchor="w", pady=(0, 7))
        table = ttk.Frame(actual)
        table.pack(fill="both", expand=True)
        self.tree = ttk.Treeview(table, columns=("field", "current", "old"), show="headings", selectmode="browse")
        for key, label, width in (("field", "运行参数", 265), ("current", "本项目", 270), ("old", "旧运行", 260)):
            self.tree.heading(key, text=label)
            self.tree.column(key, width=pixels(self, width), minwidth=pixels(self, 140), stretch=True)
        self.tree.tag_configure("different", background="#fff0ca", foreground="#603f06")
        table.columnconfigure(0, weight=1)
        table.rowconfigure(0, weight=1)
        self.tree.grid(row=0, column=0, sticky="nsew")
        scrollbar = ttk.Scrollbar(table, orient="vertical", command=self.tree.yview)
        scrollbar.grid(row=0, column=1, sticky="ns")
        horizontal = ttk.Scrollbar(table, orient="horizontal", command=self.tree.xview)
        horizontal.grid(row=1, column=0, sticky="ew")
        self.tree.configure(yscrollcommand=scrollbar.set, xscrollcommand=horizontal.set)
        self.tree.bind("<<TreeviewSelect>>", lambda _event: self.explain())

        self.explanation = ttk.Label(actual, wraplength=810, justify="left")
        self.explanation.pack(anchor="w", pady=(9, 2))
        self.checkpoint = ttk.Label(actual, style="Muted.TLabel", wraplength=810, justify="left")
        self.checkpoint.pack(anchor="w", pady=(7, 0))
        self.stage.current(STAGES.index(initial))
        self.refresh()

    def close(self):
        if (self.editor.has_unsaved() or self.scripts.has_unsaved()) and not messagebox.askokcancel(
            "关闭运行参数详情", "有未保存的运行参数或命令修改。确定放弃修改并关闭吗？", parent=self,
        ):
            return False
        self.destroy()
        return True

    def choose_comparison(self):
        directory = filedialog.askdirectory(title="选择包含 em.log、nvt.log、npt.log 或 md_0_1.log 的旧目录", parent=self)
        if directory:
            self.old = Path(directory)
            self.refresh()

    def clear_comparison(self):
        self.old = None
        self.refresh()

    def update_heading(self):
        name = self.workbench.variables["name"].get().strip() or "新项目"
        self.heading.configure(text=f" · {name} · 运行参数详情")

    def refresh(self):
        self.update_heading()
        if self.scripts.winfo_ismapped():
            self.scripts.refresh()
        previous = self.tree.selection()
        self.tree.delete(*self.tree.get_children())
        self.values = ({}, {})
        self.tree.configure(displaycolumns=("field", "current", "old") if self.old else ("field", "current"))
        self.clear_button.configure(state="normal" if self.old else "disabled")
        self.checkpoint.configure(text="")
        phase = STAGES[self.stage.current()]
        try:
            project = self.workbench.project
            data = read_project(project) if project else {"phases": {}}
            entry = data["phases"].get("setup" if phase == "ions" else phase)
            current, old = {}, {}
            sources = []
            if phase == "ions" and self.workbench.is_prepared():
                sources.append("已建系体系不执行加离子阶段")
            elif entry:
                folder = project / entry["folder"]
                output_name = None
                if phase == "em":
                    name = em_output_name(data.get("em_mdp"), data["settings"]["mode"] in LIGAND_MODES)
                    if (folder / f"{name}.mdp").is_file():
                        output_name = name
                paths = stage_files(folder, phase, output_name=output_name)
                current, progress = stage_details(paths, phase)
                if phase == "md" and (extension := data.get("production_extension")):
                    target = extension["target"]
                    reference = folder / extension["directory"] / "extended.tpr"
                    current["nsteps"] = Parameter(str(target["steps"]), reference, "续跑目标 TPR")
                    duration = Decimal(str(target["dt"])) * target["steps"]
                    current["duration"] = Parameter(number(str(duration)), reference, "续跑目标 TPR")
                sources.append(f"本项目 {paths[0].name if paths[0].is_file() else paths[2].name}")
                if phase != "ions":
                    self.checkpoint.configure(text=checkpoint_summary(folder, phase, current, progress))
            else:
                sources.append("本项目此阶段尚未生成运行文件")
            if self.old:
                paths = stage_files(self.old, phase, manual=True)
                if paths[0].is_file():
                    old, _ = stage_details(paths, phase, manual=True)
                    sources.append(f"旧运行 {self.old.name} / {paths[0].name}")
                else:
                    sources.append(f"旧目录中未找到此阶段的日志 · {self.old.name}")
            self.sources.configure(text="  |  ".join(sources))
            self.values = current, old
            excluded = DYNAMICS_ONLY if phase in {"em", "ions"} else EM_ONLY
            for key, (label, _) in FIELDS.items():
                if key in excluded or (key not in current and key not in old):
                    continue
                left, right = current.get(key), old.get(key)
                differences = ("different",) if left and right and comparable(left) != comparable(right) else ()
                self.tree.insert("", "end", iid=key, values=(label, left.value if left else "—", right.value if right else "—"),
                                 tags=differences)
        except (OSError, ValueError, KeyError, InvalidOperation) as error:
            self.sources.configure(text=f"暂时无法读取运行参数。{error}")
        if previous and self.tree.exists(previous[0]):
            self.tree.selection_set(previous[0])
        self.explain()

    def explain(self):
        selection = self.tree.selection()
        if not selection:
            self.explanation.configure(text="选中参数可查看含义和文件来源。" if self.tree.get_children() else "暂无参数可显示。")
            return
        key = selection[0]
        details = [f"{key} · {FIELDS[key][1]}"]
        for title, values in zip(("本项目", "旧运行"), self.values):
            if parameter := values.get(key):
                details.append(f"{title} · {parameter.source} · {parameter.file}")
        self.explanation.configure(text="\n".join(details))
