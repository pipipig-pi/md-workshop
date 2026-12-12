import json
import math
import os
import queue
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import tkinter as tk
from tkinter import font as tkfont
from pathlib import Path
from tkinter import filedialog, messagebox, simpledialog, ttk

from analysis_panel import AnalysisPanel
from animation_panel import AnimationWindow
from box_geometry import BOX_SHAPES, preview_volumes
from custom_analysis import (KEY as CUSTOM_ANALYSIS_KEY, PLACEHOLDERS, TITLE as CUSTOM_ANALYSIS_TITLE,
                             custom_arguments, saved_custom)
from display import ScrollArea, configure_tk_scaling, enable_system_dpi, label_text_width, pixels, size_window, wrap_to_width
from estimates import LARGE_SYSTEM_BENCHMARK, LYSOZYME_BENCHMARK, Hardware, estimate_seconds, inspect_pdb, local_hardware, reference_for, wall_time
from hardware_monitor import HardwareMonitor
from ligand_parameter_panel import LigandParameterPanel
from fel import TITLE as FEL_TITLE, run_fel
from fel_panel import FelWindow
from force_fields import amber_force_fields, available_water_models, force_field_label
from ligand_parameters import ATP_CHARGE, ROUTES
from ligand_workflow import is_atp_ligand, validate_manual_ranges
from lysozyme import PRESET as LYSOZYME_PRESET, tutorial_mdps
from mdp import (Timing, default_em_mdp, em_output_name, mdp_output_name, parse_mdp, read_mdp, set_mdp_options,
                 template_text, validate_mdp)
from mmpbsa import run_mmpbsa
from mmpbsa_panel import MmpbsaWindow
from molecular_tools import BUNDLED_GROMACS, ROOT, complex_pdb, export_protein, inspect_cif, open_pymol, pdb_atom_count, write_pdb_export
from parameter_help import (ADVICE, LIGAND_ADVICE, FORCE_FIELDS, LIGAND_WATER_MODELS, MDP_STAGES, WATER_MODELS,
                            mdp_changes)
from pdb_input import STANDARD_RESIDUES, WATER_RESIDUES
from protein_repair_panel import ProteinRepairPanel
from receptor_ions import (ION_MODE, LIGAND_MODES, ion_identity, ion_label, receptor_with_ions,
                           selected_receptor_ions)
from report import current_report
from structure_import import inspect_complex_pdb, recommended_system, structural_ion_candidate, structure_version
from run_details import RunDetails
from trajectory_movie import export_animation
from tutorial_examples import (COMPLEX_METHOD, COMPLEX_PRESET, EXAMPLES, JZ4_MOL2, TUTORIAL_METHOD,
                               TUTORIAL_ROOT, choose_tutorial, validate_jz4)
from workflow import (PHASES, PHASE_DESCRIPTIONS, Settings, Workflow, create_project, write_json,
                      analysis_settings, engine_info, extended_timing, find_engine, gro_atom_count, input_directory,
                      mdp_lock_reason, production_timing,
                      project_mdp, read_project, save_analysis_settings, save_ligand_settings, save_project_mdp, save_run_parameters, select_em_mdp)


APP_TITLE = "GROMACS 动力学工坊"
APP_CREDIT = "md-workshop v1.0 · 开发者：PPG"
DEFAULT_OUTPUT = r"D:\GROMACS_MD\MDsoftware\Codex-app"
PDB_INPUT = "复合物（PDB文件）"
CIF_INPUT = "复合物（CIF 文件）"
COMPLEX_PAIR_INPUT = "受体（PDB文件）+配体（PDB/MOL2文件）"
RESUME_INPUT = "断点续跑（需要原项目文件夹）"
COMBINED_INPUTS = (PDB_INPUT, CIF_INPUT)
SYSTEMS = {"protein": "蛋白-蛋白体系", "ligand": "蛋白-配体体系", ION_MODE: "蛋白-蛋白-配体-离子体系"}
BACKGROUND = "#edf2f5"
PANEL = "#ffffff"
INK = "#17283b"
MUTED = "#496376"
STAGE_FONT = ("Microsoft YaHei UI", 10)
STAGE_BOLD_FONT = (*STAGE_FONT, "bold")
ACCENT = "#087179"
MODES = {"纯蛋白 · 从 PDB 建系": "protein", "已建系 · 导入 GRO 和 TOP": "prepared", "蛋白-配体": "ligand",
         SYSTEMS[ION_MODE]: ION_MODE}
DEVICES = {"自动": "auto", "CPU": "cpu", "NVIDIA GPU": "gpu"}
CHOICES = {"mode": MODES, "device": DEVICES, "force_field": FORCE_FIELDS, "water": WATER_MODELS, "box_shape": BOX_SHAPES}
PARAMETERS = (
    ("force_field", "力场", tuple(FORCE_FIELDS)),
    ("water", "水模型", tuple(WATER_MODELS)),
    ("padding", "盒边距 (nm)", ()), ("salt", "NaCl 浓度 (mol/L)", ()),
    ("temperature", "NVT 温度 (K)", ()), ("em_steps", "最小化步数上限", ()),
    ("nvt_ps", "NVT 时间 (ps)", ()), ("npt_ps", "NPT 时间 (ps)", ()),
    ("md_ns", "生产时间 (ns)", ()), ("save_ps", "轨迹保存间隔 (ps)", ()),
    ("device", "计算设备", tuple(DEVICES)), ("threads", "CPU 线程数", ()),
    ("box_shape", "盒子形状", tuple(BOX_SHAPES)),
)
PARAMETER_LABELS = {key: label for key, label, _ in PARAMETERS}


class Workbench:
    def __init__(self, root):
        self.root = root
        self.project = None
        self.system = "protein"
        self.combined_path = ""
        self.structure_stamp = None
        self.combined_protein = None
        self.combined_ligand = None
        self.combined_chain_map = []
        self.combined_archive = None
        self.combined_note = tk.StringVar(root)
        self.structural_ions = []
        self.pair_path = None
        self.pair_protein = None
        self.ion_note = tk.StringVar(root, "选择受体 PDB 后可确认要保留的结构离子。")
        self.details_window = None
        self.mmpbsa_window = None
        self.animation_window = None
        self.fel_window = None
        self.draft_mdps = {}
        self.draft_em = default_em_mdp(self.system)
        self.preset = None
        self.busy = False
        self.analysis_only = False
        self.close_after_pause = False
        self.phase = None
        self.pause = threading.Event()
        self.events = queue.Queue()
        self.fields = []
        self.stage_labels = {}
        self.parameter_fields = {}
        self.parameter_captions = {}
        self.summary = {}
        self.timings = {}
        self.stages = {}
        self.rates = {}
        self.completed_steps = {}
        self.hardware = Hardware()
        self.engine_profile = ("", "")
        self.amber_fields = {}
        self.saved_force_field = ""
        self.amber_waters = {}
        self.force_field_source = ""
        self.estimate_callback = None
        self.box_request = None
        self.box_result = None
        self.engine_callback = None
        self.engine_generation = 0
        self.running_engine_version = None
        self.help_key = "md_ns"
        self.variables = {key: tk.StringVar(root) for key, _, _ in PARAMETERS}
        self.variables.update({key: tk.StringVar(root) for key in
                               ("name", "gmx", "mode", "structure", "ligand", "output")})
        self.input_type = tk.StringVar(root, PDB_INPUT)
        self.resume_directory = tk.StringVar(root)
        self.status = tk.StringVar(root, "等待运行")
        self.context = tk.StringVar(root, "尚未创建项目")
        self.engine_label = tk.StringVar(root, "检测 GROMACS")
        self.progress = tk.DoubleVar(root, 0)
        self.percent = tk.StringVar(root, "—")
        self.stage_title = tk.StringVar(root)
        self.stage_description = tk.StringVar(root)
        self.help_text = tk.StringVar(root)
        self.same_values = tk.StringVar(root)
        self.atom_text = tk.StringVar(root)
        self.box_text = tk.StringVar(root)
        self.simulation_text = tk.StringVar(root)
        self.duration_text = tk.StringVar(root)
        self.substep = None
        self.build()
        self.variables["gmx"].trace_add("write", self.schedule_engine_check)
        self.variables["ligand"].trace_add("write", self.update_ligand_hint)
        self.new()
        self.root.protocol("WM_DELETE_WINDOW", self.close)
        self.root.after(100, self.poll)
        threading.Thread(target=lambda: self.events.put(("hardware", local_hardware())), daemon=True).start()

    def build(self):
        configure_tk_scaling(self.root)
        self.root.title(APP_TITLE)
        self.root.configure(bg=BACKGROUND)
        size_window(self.root, (1140, 835), (985, 650))
        self.root.option_add("*Font", "{Microsoft YaHei UI} 10")
        style = ttk.Style(self.root)
        style.theme_use("clam")
        style.configure(".", font=("Microsoft YaHei UI", 10))
        style.configure("Treeview", rowheight=pixels(self.root, 25))
        style.configure("TFrame", background=PANEL)
        style.configure("TLabel", background=PANEL, foreground=INK)
        style.configure("Muted.TLabel", foreground=MUTED)
        style.configure("Heading.TLabel", font=("Microsoft YaHei UI", 13, "bold"))
        style.configure("TButton", background="#e8f0f3", foreground=INK, bordercolor="#d0dfe6", padding=(11, 6))
        style.map("TButton", background=[("active", "#dce9ef")], foreground=[("disabled", "#8193a1")])
        style.configure("Primary.TButton", background=ACCENT, foreground="white", bordercolor=ACCENT, padding=(16, 8))
        style.map("Primary.TButton", background=[("disabled", "#d6e1e5"), ("active", "#0a626a")], foreground=[("disabled", "#647a89")])
        style.configure("Stage.TButton", anchor="w", padding=(5, 4), background=PANEL, borderwidth=0)
        style.configure("TEntry", padding=(7, 4))
        style.configure("TCombobox", padding=(7, 4))
        style.configure("TNotebook", background=BACKGROUND, borderwidth=0)
        style.configure("TNotebook.Tab", padding=(14, 7), background="#dbe6eb", foreground=INK)
        style.map("TNotebook.Tab", background=[("selected", PANEL)])
        style.configure("Horizontal.TProgressbar", background=ACCENT, troughcolor="#dbe7ec", borderwidth=0, thickness=9)

        hero = tk.Frame(self.root, bg="#132b3e", padx=24, pady=15)
        hero.pack(fill="x")
        brand = tk.Frame(hero, background="#132b3e")
        brand.pack(side="left")
        tk.Label(brand, text=APP_TITLE, bg="#132b3e", fg="#f2f8fc",
                 font=("Microsoft YaHei UI", 20, "bold")).pack(anchor="w")
        tk.Label(brand, text=APP_CREDIT, bg="#132b3e", fg="#b1dce0").pack(anchor="w")
        right = tk.Frame(hero, background="#132b3e")
        right.pack(side="right")
        modes = tk.Frame(right, background="#132b3e")
        modes.pack(anchor="e")
        self.system_buttons = {key: ttk.Button(modes, text=label, command=lambda k=key: self.change_system(k))
                               for key, label in SYSTEMS.items()}
        for button in self.system_buttons.values():
            button.pack(side="left", padx=(4, 0))
        tk.Label(right, textvariable=self.engine_label, bg="#132b3e", fg="#b1dce0").pack(anchor="e", pady=(4, 0))

        body = tk.Frame(self.root, bg=BACKGROUND, padx=18, pady=12)
        body.pack(fill="both", expand=True)
        body.columnconfigure(0, weight=1)
        body.rowconfigure(1, weight=1)

        toolbar = tk.Frame(body, bg=BACKGROUND)
        toolbar.grid(row=0, column=0, columnspan=2, sticky="ew", pady=(0, 9))
        self.new_button = ttk.Button(toolbar, text="新建项目", command=self.new)
        self.new_button.pack(side="left")
        self.open_button = ttk.Button(toolbar, text="打开项目", command=self.open)
        self.open_button.pack(side="left", padx=6)
        self.save_project_button = ttk.Button(toolbar, text="保存项目", command=self.save_project)
        self.save_project_button.pack(side="left")
        self.example_button = ttk.Button(toolbar, text="载入实例", command=lambda: choose_tutorial(self.root, self.load_example))
        self.example_button.pack(side="left", padx=6)
        self.report_button = ttk.Button(toolbar, text="查看分析报告", command=self.report)
        self.report_button.pack(side="right")
        self.folder_button = ttk.Button(toolbar, text="打开项目文件夹", command=self.open_folder)
        self.folder_button.pack(side="right", padx=6)
        self.details_button = ttk.Button(toolbar, text="运行参数详情", command=self.show_run_details)
        self.details_button.pack(side="right")

        self.tabs = ttk.Notebook(body)
        self.tabs.grid(row=1, column=0, sticky="nsew")
        self.configuration_scroll = ScrollArea(self.tabs)
        self.configuration = self.configuration_scroll.content
        self.configuration.configure(padding=(15, 12))
        self.tabs.add(self.configuration_scroll, text="项目与参数")
        self.configuration.columnconfigure(1, weight=1)
        self.path_field(0, "项目名称", "name")
        self.path_field(1, "GROMACS", "gmx", self.browse_engine)
        ttk.Label(self.configuration, text="输入类型").grid(row=2, column=0, sticky="w", pady=3)
        self.input_choice = ttk.Combobox(self.configuration, textvariable=self.input_type, state="readonly")
        self.input_choice.grid(row=2, column=1, sticky="ew", padx=(0, 6), pady=3)
        self.input_choice.bind("<<ComboboxSelected>>", self.input_type_changed)
        self.fields.append(self.input_choice)
        self.structure_label, self.structure_field = self.path_field(
            3, "PDB 结构文件", "structure", lambda: self.browse("structure"))
        self.path_field(4, "配体 PDB/MOL2", "ligand", lambda: self.browse("ligand"))
        self.ligand_row = self.configuration.grid_slaves(row=4)
        self.path_field(5, "输出位置", "output", lambda: self.browse("output"))
        self.ion_controls = ttk.Frame(self.configuration)
        self.ion_controls.grid(row=6, column=0, columnspan=3, sticky="ew", pady=(2, 4))
        self.ion_choose = ttk.Button(self.ion_controls, text="选择结构离子…", command=self.choose_receptor_ions)
        self.ion_choose.pack(side="left")
        ttk.Label(self.ion_controls, textvariable=self.ion_note, style="Muted.TLabel", wraplength=400,
                  justify="left").pack(side="left", fill="x", expand=True, padx=(6, 0))
        self.combined_controls = ttk.Frame(self.configuration)
        self.combined_controls.grid(row=7, column=0, columnspan=3, sticky="ew", pady=(2, 4))
        combined_buttons = ttk.Frame(self.combined_controls)
        combined_buttons.pack(fill="x")
        self.combined_choose = ttk.Button(combined_buttons, text="选择链／配体…", command=self.choose_components)
        self.combined_file_buttons = (
            self.combined_choose,
            ttk.Button(combined_buttons, text="导出 PDB…", command=self.save_structure_export),
            ttk.Button(combined_buttons, text="在 PyMOL 查看", command=self.view_structure),
        )
        self.component_label = ttk.Label(combined_buttons, textvariable=self.combined_note, style="Muted.TLabel",
                                         wraplength=525, justify="left")
        self.component_label.pack(side="left", fill="x", expand=True, padx=(6, 0))
        self.protein_repair = ProteinRepairPanel(self.combined_controls, self.adopt_protein_repair)
        self.ligand_parameters = LigandParameterPanel(self.configuration, lambda options: save_ligand_settings(self.project, options))
        self.ligand_parameters.grid(row=8, column=0, columnspan=3, sticky="ew", pady=(3, 6))
        ttk.Separator(self.configuration).grid(row=9, column=0, columnspan=3, sticky="ew", pady=(8, 8))
        parameters = ttk.Frame(self.configuration)
        parameters.grid(row=10, column=0, columnspan=3, sticky="ew")
        parameters.columnconfigure(1, weight=1, uniform="input")
        parameters.columnconfigure(3, weight=1, uniform="input")
        for index, (key, label, choices) in enumerate(PARAMETERS):
            row, side = divmod(index, 2)
            column = side * 2
            caption = ttk.Label(parameters, text=label)
            caption.grid(row=row, column=column, sticky="w", padx=(13 if side else 0, 6), pady=3)
            widget = self.input(parameters, key, choices)
            widget.grid(row=row, column=column + 1, sticky="ew", pady=3)
            self.parameter_fields[key] = widget
            self.parameter_captions[key] = caption
            for control in (caption, widget):
                control.bind("<Button-1>", lambda _event, field=key: self.show_parameter_help(field), add="+")
            widget.bind("<FocusIn>", lambda _event, field=key: self.show_parameter_help(field))
            if key in MDP_STAGES:
                widget.bind("<Return>", lambda _event, field=key: self.commit_field(field))
                widget.bind("<FocusOut>", lambda _event, field=key: self.commit_field(field))
                widget.bind("<Escape>", lambda _event, field=key: self.reset_field(field))
        help_area = ttk.Frame(self.configuration)
        help_area.grid(row=11, column=0, columnspan=3, sticky="ew", pady=(10, 4))
        ttk.Label(help_area, textvariable=self.help_text, wraplength=565, justify="left",
                  style="Muted.TLabel").pack(anchor="w")
        self.help_actions = ttk.Frame(help_area)
        self.help_actions.pack(fill="x", pady=(5, 0))
        self.preflight_button = ttk.Button(self.help_actions, command=lambda: self.apply_advice("preflight"))
        self.preflight_button.pack(side="left")
        self.production_button = ttk.Button(self.help_actions, command=lambda: self.apply_advice("production"))
        self.production_button.pack(side="left", padx=6)
        ttk.Label(self.help_actions, textvariable=self.same_values, style="Muted.TLabel", wraplength=530).pack(side="left")
        estimates = ttk.Frame(self.configuration)
        estimates.grid(row=12, column=0, columnspan=3, sticky="ew", pady=(6, 0))
        ttk.Separator(estimates).pack(fill="x", pady=(0, 7))
        for measure in (self.box_text, self.atom_text, self.simulation_text):
            label = ttk.Label(estimates, textvariable=measure, width=1, justify="left")
            label.pack(fill="x", pady=1)
            wrap_to_width(label)
        self.analysis_panel = AnalysisPanel(self.tabs, self.save_analysis, lambda: self.start(analysis_only=True),
                                            self.show_mmpbsa, self.show_animation, self.show_fel, self.edit_custom_analysis)
        self.tabs.add(self.analysis_panel, text="轨迹分析")
        ttk.Button(self.configuration, text="轨迹分析…", command=lambda: self.tabs.select(self.analysis_panel)).grid(
            row=13, column=0, columnspan=3, sticky="w", pady=(10, 0))
        for key in ("name", "structure", "mode", *PARAMETER_LABELS):
            self.variables[key].trace_add("write", lambda *_args, field=key: self.parameter_changed(field))
        self.ligand_parameters.selection.trace_add("write", lambda *_args: self.parameter_changed("force_field"))

        self.log_tab = ttk.Frame(self.tabs, padding=10)
        self.tabs.add(self.log_tab, text="运行日志")
        self.log_tab.columnconfigure(0, weight=1)
        self.log_tab.rowconfigure(0, weight=1)
        self.log = tk.Text(self.log_tab, wrap="word", state="disabled", bg="#132b3e", fg="#e4eff6",
                           padx=10, pady=8, font=("Consolas", 10), relief="flat", width=1, height=1)
        self.log.grid(row=0, column=0, sticky="nsew")
        scrollbar = ttk.Scrollbar(self.log_tab, orient="vertical", command=self.log.yview)
        scrollbar.grid(row=0, column=1, sticky="ns")
        self.log.configure(yscrollcommand=scrollbar.set)

        sidebar = ttk.Frame(body)
        sidebar.grid(row=1, column=1, sticky="nsew", padx=(12, 0))
        self.hardware_monitor = HardwareMonitor(sidebar)
        self.hardware_monitor.pack(side="bottom", fill="x", padx=12, pady=(6, 12))
        self.timeline_scroll = ScrollArea(sidebar, width=pixels(self.root, 266), hide_when_fitted=True)
        self.timeline_scroll.pack(fill="both", expand=True)
        timeline = self.timeline_scroll.content
        timeline.configure(padding=(13, 11))
        ttk.Label(timeline, text="运行阶段", style="Heading.TLabel").pack(anchor="w", pady=(0, 8))
        for phase, label in PHASES.items():
            frame = ttk.Frame(timeline)
            frame.pack(fill="x", pady=4)
            ttk.Button(frame, text=label, width=12, style="Stage.TButton",
                       command=lambda key=phase: self.show_stage(key)).pack(side="left")
            indicator = ttk.Label(frame, text="等待", width=8, style="Muted.TLabel")
            indicator.pack(side="right")
            self.stage_labels[phase] = indicator
        ttk.Separator(timeline).pack(fill="x", pady=(8, 13))
        self.timeline_text(timeline, self.stage_title)
        self.timeline_text(timeline, self.stage_description, muted=True, padding=(4, 12))
        ttk.Label(timeline, text="当前阶段进度", style="Muted.TLabel").pack(anchor="w")
        ttk.Progressbar(timeline, variable=self.progress, maximum=100).pack(fill="x", pady=(6, 2))
        percent_label = ttk.Label(timeline, textvariable=self.percent, style="Muted.TLabel")
        percent_label.pack(anchor="e")
        self.duration_display = tk.StringVar(self.root)
        duration_label = self.timeline_text(timeline, self.duration_display, muted=True, padding=(6, 0))
        status_label = self.timeline_text(timeline, self.status, padding=(10, 0))

        def update_duration_visibility(*_args):
            if not self.duration_text.get():
                duration_label.pack_forget()
            elif not duration_label.winfo_manager():
                duration_label.pack(fill="x", pady=(6, 0), after=percent_label)

        def fit_duration(event=None):
            if not self.duration_text.get():
                return
            summary, separator, source = self.duration_text.get().partition("（")
            width = label_text_width(duration_label)
            caption = self.duration_text.get()
            if separator and self.timeline_font.measure(caption) > width:
                caption = summary + "\n" + separator + source
            self.duration_display.set(caption)

        self.timeline_font = tkfont.Font(root=self.root, font=ttk.Style(self.root).lookup("Muted.TLabel", "font"))
        duration_label.bind("<Configure>", fit_duration, add="+")
        self.duration_text.trace_add("write", update_duration_visibility)
        self.duration_text.trace_add("write", lambda *_args: fit_duration())
        update_duration_visibility()

        def update_status_visibility(*_args):
            if self.status.get().startswith("正在运行 "):
                status_label.pack_forget()
            elif not status_label.winfo_manager():
                status_label.pack(fill="x", pady=(10, 0))

        self.status.trace_add("write", update_status_visibility)

        footer = tk.Frame(body, bg=BACKGROUND)
        footer.grid(row=2, column=0, columnspan=2, sticky="ew", pady=(11, 0))
        self.run_button = ttk.Button(footer, text="开始模拟", style="Primary.TButton", command=self.run_or_extend)
        self.run_button.pack(side="right")
        self.pause_button = ttk.Button(footer, text="暂停并保存", command=self.request_pause)
        self.pause_button.pack(side="right", padx=8)
        ttk.Entry(footer, textvariable=self.context, state="readonly", width=1).pack(
            side="left", fill="x", expand=True, padx=(0, 4))
        self.root.bind("<MouseWheel>", self.scroll_form, add="+")

    def scroll_form(self, event):
        for pane in (self.configuration_scroll, self.timeline_scroll, self.analysis_panel.scroll_area):
            if str(event.widget).startswith(f"{pane.content}."):
                return pane.scroll(event)

    def input(self, parent, key, choices):
        if choices:
            widget = ttk.Combobox(parent, textvariable=self.variables[key], values=choices, state="readonly", width=17)
        else:
            widget = ttk.Entry(parent, textvariable=self.variables[key], width=15)
        self.fields.append(widget)
        return widget

    def path_field(self, row, label, key, action=None):
        caption = ttk.Label(self.configuration, text=label)
        caption.grid(row=row, column=0, sticky="w", padx=(0, 11), pady=3)
        widget = self.input(self.configuration, key, ())
        widget.grid(row=row, column=1, sticky="ew", padx=(0, 6), pady=3)
        if action:
            button = ttk.Button(self.configuration, text="选择…", command=action)
            button.grid(row=row, column=2, sticky="e", pady=2)
            self.fields.append(button)
        return caption, widget

    def show_input_type(self):
        value = self.input_type.get()
        resume = value == RESUME_INPUT
        ligand = self.system in LIGAND_MODES
        ionic = self.system == ION_MODE
        self.input_choice.configure(values=(*COMBINED_INPUTS, *((COMPLEX_PAIR_INPUT,) if ligand else ()), RESUME_INPUT))
        label = {RESUME_INPUT: "已有项目文件夹", CIF_INPUT: "CIF 结构文件", PDB_INPUT: "PDB 结构文件",
                 COMPLEX_PAIR_INPUT: "含离子的受体 PDB" if ionic else "受体 PDB 文件"}[value]
        self.structure_label.configure(text=label)
        self.structure_field.configure(textvariable=self.resume_directory if resume else self.variables["structure"])
        for widgets, visible in ((self.ligand_row, value == COMPLEX_PAIR_INPUT),
                                 ((self.ion_controls,), ionic and (value == COMPLEX_PAIR_INPUT or resume and self.project is not None)),
                                 ((self.ligand_parameters,), ligand and (not resume or self.project is not None)),
                                 ((self.combined_controls,), not resume or self.combined_archive is not None)):
            for widget in widgets:
                (widget.grid if visible else widget.grid_remove)()
        for widget in self.combined_file_buttons:
            if value in COMBINED_INPUTS or self.combined_archive is not None:
                widget.pack(side="left", padx=(0, 5), before=self.component_label)
            else:
                widget.pack_forget()
        self.combined_choose.configure(text="选择链／配体／离子…" if ionic else "选择链／配体…" if ligand else "选择蛋白链…")
        self.parameter_captions["salt"].configure(text=self.parameter_label("salt"))

    def parameter_label(self, key):
        if key == "salt" and self.system == ION_MODE:
            return "额外添加 NaCl (mol/L)"
        return PARAMETER_LABELS[key]

    def input_type_changed(self, _event):
        if self.project is not None or self.busy:
            return
        self.clear_structure()
        self.variables["structure"].set("")
        self.variables["ligand"].set("")
        self.show_input_type()
        self.update_ligand_hint()
        self.update_status({"phases": {}, "state": "ready",
                            "message": "请选择已有项目文件夹。" if self.input_type.get() == RESUME_INPUT else "等待运行"})

    def set_settings(self, data):
        for key, value in data.items():
            if key not in self.variables:
                continue
            if key == "force_field" and self.system in LIGAND_MODES:
                self.saved_force_field = value
                value = force_field_label(value)
            elif key in CHOICES:
                choices = LIGAND_WATER_MODELS if key == "water" and self.system in LIGAND_MODES else CHOICES[key]
                value = next((label for label, identifier in choices.items() if identifier == value), value)
            self.variables[key].set(value)

    def force_field_id(self, label):
        if self.system not in LIGAND_MODES:
            return FORCE_FIELDS.get(label, label)
        saved = self.saved_force_field
        return self.amber_fields.get(label, saved if label == force_field_label(saved) else label)

    def refresh_force_fields(self):
        field = self.parameter_fields["force_field"]
        ligand = self.system in LIGAND_MODES
        choices = self.amber_fields if ligand else FORCE_FIELDS
        field.configure(values=tuple(choices),
                        state="disabled" if self.project is not None or self.busy or not choices else "readonly")

    def refresh_water_models(self):
        field = self.parameter_fields["water"]
        if self.system in LIGAND_MODES:
            installed = self.amber_waters.get(self.force_field_id(self.variables["force_field"].get()), ())
            choices = tuple(label for label, model in LIGAND_WATER_MODELS.items() if model in installed)
        else:
            choices = tuple(WATER_MODELS)
        locked = self.project is not None or self.busy
        field.configure(values=choices, state="disabled" if locked or not choices else "readonly")
        if not locked and choices and self.variables["water"].get() not in choices:
            self.variables["water"].set("TIP3P" if "TIP3P" in choices else choices[0])

    def run_script_settings(self):
        settings = {key: self.variables[key].get() for key in
                    ("gmx", "padding", "salt", "threads", "force_field", "water", "device", "box_shape")}
        settings["force_field"] = self.force_field_id(settings["force_field"])
        for key in ("water", "device", "box_shape"):
            choices = LIGAND_WATER_MODELS if key == "water" else CHOICES[key]
            settings[key] = choices.get(settings[key], settings[key])
        return settings

    def change_system(self, system):
        if not self.busy and self.system != system:
            if self.project and not messagebox.askyesno("切换体系", "要离开当前项目并切换到另一种体系吗？", parent=self.root):
                return
            self.new(system)

    def clear_structure(self):
        self.protein_repair.clear()
        self.combined_path = ""
        self.structure_stamp = None
        self.combined_protein = None
        self.combined_ligand = None
        self.combined_chain_map = []
        self.combined_archive = None
        self.combined_note.set("")
        self.structural_ions = []
        self.pair_path = None
        self.pair_protein = None
        self.ion_note.set("选择受体 PDB 后可确认要保留的结构离子。")
        self.ligand_parameters.set_atp(False)

    def update_ligand_hint(self, *_args):
        if self.project or self.system not in LIGAND_MODES:
            return
        if self.input_type.get() in COMBINED_INPUTS:
            self.ligand_parameters.set_atp(bool(self.combined_ligand and self.combined_ligand["name"].upper() == "ATP"))
            return
        path = Path(self.variables["ligand"].get().strip())
        try:
            is_atp = path.is_file() and path.suffix.lower() == ".pdb" and is_atp_ligand(
                path.read_text(encoding="utf-8", errors="replace"), ".pdb")
        except OSError:
            is_atp = False
        self.ligand_parameters.set_atp(is_atp)

    def new(self, system=None):
        if self.busy or not self.close_details():
            return False
        if system and system != self.system:
            self.system = system
            self.analysis_panel.set_system(system in LIGAND_MODES)
        self.project = None
        self.phase = None
        self.preset = None
        self.draft_mdps.clear()
        self.draft_trajectory_window = {}
        self.draft_command_edits = {}
        self.draft_em = default_em_mdp(self.system)
        self.substep = None
        self.rates.clear()
        self.completed_steps.clear()
        self.show_stage(None)
        self.clear_structure()
        self.ligand_parameters.reset()
        try:
            gmx = find_engine()
        except ValueError:
            gmx = ""
        if self.system in LIGAND_MODES:
            settings = Settings("", gmx, mode=self.system, force_field="amber14sb_parmbsc1", temperature=310,
                                em_steps=5000, nvt_ps=200, npt_ps=500, save_ps=20)
        else:
            settings = Settings("", gmx)
        self.set_settings(vars(settings))
        self.input_type.set(PDB_INPUT)
        self.resume_directory.set("")
        self.show_input_type()
        self.variables["structure"].set("")
        self.variables["ligand"].set("")
        self.variables["output"].set(DEFAULT_OUTPUT if Path(DEFAULT_OUTPUT).parent.is_dir() else str(ROOT / "projects"))
        self.load_analysis_draft()
        self.context.set("尚未创建项目")
        self.set_log("")
        self.update_status({"phases": {}, "state": "ready", "message": "等待运行"})
        self.refresh_mdp_summary()
        self.show_parameter_help("md_ns")
        self.tabs.select(self.configuration_scroll)
        self.configuration_scroll.canvas.yview_moveto(0)
        return True

    def load_example(self, key):
        title, name, structure, _, _ = EXAMPLES[key]
        ligand_demo = key == COMPLEX_PRESET
        try:
            content = inspect_complex_pdb(structure)
            ligand = next((item for item in content["ligands"] if item["name"] == "JZ4"), None)
            if ligand_demo:
                validate_jz4(ligand)
        except (OSError, ValueError) as error:
            messagebox.showerror("无法载入实例", str(error), parent=self.root)
            return
        gmx, output = (self.variables[field].get() for field in ("gmx", "output"))
        if not self.new("ligand" if ligand_demo else "protein"):
            return
        self.preset = key
        if ligand_demo:
            self.ligand_parameters.drafts["openbabel"]["charge"] = 0
            self.ligand_parameters.selection.set(ROUTES["openbabel"])
            self.set_settings({"name": name, "force_field": "amber14sb_parmbsc1", "water": "tip3p", "salt": 0})
        else:
            self.draft_em = default_em_mdp(self.system, tutorial=True)
            self.draft_mdps = tutorial_mdps()
            self.set_settings({"name": name, "force_field": "oplsaa", "water": "spce", "salt": 0, "padding": 1.0})
        self.variables["structure"].set(str(structure))
        self.set_components(str(structure), structure_version(structure), content["chains"], ligand if ligand_demo else None)
        if gmx:
            self.variables["gmx"].set(gmx)
        if output:
            self.variables["output"].set(output)
        self.context.set(f"已载入 2018 GROMACS 教程 · {title}")
        self.refresh_mdp_summary()

    def cancel_engine_check(self):
        self.engine_generation += 1
        if self.engine_callback is not None:
            self.root.after_cancel(self.engine_callback)
            self.engine_callback = None

    def schedule_engine_check(self, *_change):
        if self.busy:
            return
        self.cancel_engine_check()
        self.engine_profile = ("", "")
        if self.system in LIGAND_MODES:
            self.saved_force_field = self.force_field_id(self.variables["force_field"].get())
        self.amber_fields = {}
        self.amber_waters = {}
        self.force_field_source = "正在读取当前 GROMACS 的力场…"
        self.refresh_force_fields()
        self.refresh_water_models()
        self.schedule_estimates()
        generation = self.engine_generation
        path = self.variables["gmx"].get()
        self.engine_label.set("检测 GROMACS…")
        self.engine_callback = self.root.after(250, lambda: self.detect_engine(generation, path))

    def detect_engine(self, generation, path):
        self.engine_callback = None

        def check():
            profile = ("", "")
            fields = {}
            waters = {}
            detail = ""
            try:
                engine = find_engine(path)
                version, top, backend = engine_info(engine)
                fields = {force_field_label(identifier): identifier for identifier in amber_force_fields(top)}
                waters = {identifier: available_water_models(top, identifier) for identifier in fields.values()}
                profile = (version, backend)
                source = "内置引擎" if Path(engine) == BUNDLED_GROMACS else "本地引擎"
                label = f"GROMACS {version} · {source}"
                if fields:
                    detail = f"{source} · {len(fields)} 套 AMBER 力场"
                elif top and top.is_dir():
                    detail = f"{source}数据目录中未找到含水参数且与 GAFF 兼容的 AMBER 力场。"
                else:
                    detail = f"{source}的 GROMACS 拓扑数据目录不可用。"
            except (OSError, ValueError, subprocess.SubprocessError) as error:
                label = "无法验证 GROMACS 引擎" if path.strip() else "请选择 GROMACS 引擎"
                detail = f"读取力场失败。{error}"
            self.events.put(("engine", (generation, label, profile, fields, waters, detail)))

        threading.Thread(target=check, daemon=True).start()

    def browse_engine(self):
        name = filedialog.askopenfilename(parent=self.root, title="选择 GROMACS 可执行文件", filetypes=[("Windows 程序", "*.exe")])
        if name:
            self.variables["gmx"].set(name)

    def browse(self, key):
        if key == "structure" and self.input_type.get() == RESUME_INPUT:
            self.open()
            return
        if key == "output":
            current = Path(self.variables["output"].get())
            name = filedialog.askdirectory(parent=self.root, title="选择项目输出位置", initialdir=str(current) if current.is_dir() else None)
        elif key == "ligand":
            name = filedialog.askopenfilename(parent=self.root, title="选择配体结构", filetypes=[("配体 PDB 或 MOL2", "*.pdb *.mol2")])
        elif self.input_type.get() == CIF_INPUT:
            name = filedialog.askopenfilename(parent=self.root, title="选择 CIF 结构", filetypes=[("mmCIF", "*.cif *.mmcif")])
        else:
            name = filedialog.askopenfilename(parent=self.root, title="选择 PDB 结构", filetypes=[("PDB", "*.pdb")])
        if name:
            self.variables[key].set(name)
            if key == "structure":
                self.parameter_changed("structure")
                if self.input_type.get() in COMBINED_INPUTS:
                    self.choose_components()
                else:
                    self.choose_pair()
            elif key == "ligand" and self.pair_protein:
                self.refresh_component_note(self.structural_ions)

    def ion_selection_list(self, parent, candidates, previous):
        ttk.Label(parent, text="结构离子（可多选，使用力场的非键合模型）").pack(anchor="w", pady=(6, 0))
        frame = ttk.Frame(parent)
        frame.pack(fill="x", pady=(4, 8))
        if not candidates:
            ttk.Label(frame, text="该结构中未找到单原子离子。", style="Muted.TLabel").pack(anchor="w")
            return None
        listing = tk.Listbox(frame, selectmode="multiple", height=min(6, len(candidates)), width=53, exportselection=False)
        listing.pack(side="left", fill="x", expand=True)
        if len(candidates) > 6:
            scrollbar = ttk.Scrollbar(frame, orient="vertical", command=listing.yview)
            scrollbar.pack(side="right", fill="y")
            listing.configure(yscrollcommand=scrollbar.set)
        identities = {ion_identity(ion) for ion in previous}
        for position, ion in enumerate(candidates):
            listing.insert("end", ion_label(ion))
            if ion["issue"]:
                listing.itemconfigure(position, foreground=MUTED)
            elif ion_identity(ion) in identities or (not identities and structural_ion_candidate(ion)):
                listing.selection_set(position)
        return listing

    def choose_receptor_ions(self):
        return self.choose_pair()

    def choose_pair(self):
        path = self.variables["structure"].get().strip()
        if not path:
            messagebox.showinfo("选择受体", "请先选择受体 PDB。", parent=self.root)
            return False
        try:
            stamp = structure_version(path)
            found = inspect_complex_pdb(path)
            if found["ligands"] or found["other"]:
                raise ValueError("受体 PDB 含有配体或其他组分。请选择「复合物（PDB文件）」从同一份文件选取组分。")
            protein, mapping = export_protein(found["chains"], ligand_system=True, require_two=self.system == ION_MODE)
            gaps = self.protein_gaps(mapping, found["chains"])
            candidates = found["ions"]
        except (OSError, ValueError) as error:
            messagebox.showerror("无法读取受体 PDB", str(error), parent=self.root)
            return False

        if self.system != ION_MODE:
            if len(mapping) >= 2 and any(map(structural_ion_candidate, candidates)):
                choice = messagebox.askyesnocancel(
                    "识别到结构离子",
                    "是：切换到蛋白-蛋白-配体-离子体系。\n否：使用蛋白受体，省略识别到的离子。",
                    default=messagebox.YES, parent=self.root)
                if choice is None:
                    return False
                if choice:
                    pair_ligand = self.variables["ligand"].get()
                    if not self.switch_import_system(ION_MODE, path, COMPLEX_PAIR_INPUT):
                        return False
                    self.variables["ligand"].set(pair_ligand)
                    return self.choose_pair()
            self.set_pair_protein(path, stamp, protein, gaps, mapping, [])
            return True

        dialog = tk.Toplevel(self.root)
        dialog.title("选择受体中的结构离子")
        dialog.transient(self.root)
        dialog.withdraw()
        footer = ttk.Frame(dialog, padding=(15, 0, 15, 15))
        footer.pack(side="bottom", fill="x")
        scroll = ScrollArea(dialog, hide_when_fitted=True)
        scroll.pack(fill="both", expand=True)
        frame = ttk.Frame(scroll.content, padding=15)
        frame.pack(fill="x")
        listing = self.ion_selection_list(frame, candidates, self.structural_ions if path == self.pair_path else [])
        accepted = False

        def accept():
            nonlocal accepted
            try:
                ions = selected_receptor_ions([candidates[i] for i in listing.curselection()] if listing else [])
                self.set_pair_protein(path, stamp, protein, gaps, mapping, ions)
            except ValueError as error:
                messagebox.showerror("请选择结构离子", str(error), parent=dialog)
                return
            accepted = True
            dialog.destroy()

        ttk.Button(footer, text="确认选择", command=accept).pack(anchor="e")
        scroll.fit_contents()
        dialog.bind("<Escape>", lambda _event: dialog.destroy())
        size_window(dialog, center_on=self.root)
        dialog.grab_set()
        self.root.wait_window(dialog)
        return accepted

    def set_pair_protein(self, path, stamp, protein, gaps, mapping, ions):
        self.protein_repair.check(protein, gaps, mapping)
        self.pair_path, self.structure_stamp, self.pair_protein = path, stamp, protein
        self.combined_chain_map, self.structural_ions = mapping, ions
        if ions:
            self.ion_note.set(self.ion_summary(ions))
        self.refresh_component_note(ions)
        self.parameter_changed("structure")

    @staticmethod
    def protein_gaps(mapping, chains):
        return {row["pdb"]: chain.get("sequence_gaps") for row, chain in zip(mapping, chains)}

    @staticmethod
    def ion_summary(ions):
        labels = [f"{ion['element']} {ion['chain'] or '—'}:{ion['residue']}" for ion in ions[:5]]
        if len(ions) > len(labels):
            labels[-1] += " 等"
        return f"结构离子 {len(ions)} 个 · " + "、".join(labels)

    def switch_import_system(self, system, path, input_type):
        kept = {key: self.variables[key].get() for key in ("name", "gmx", "output")}
        if not self.new(system):
            return False
        self.set_settings(kept)
        self.input_type.set(input_type)
        self.show_input_type()
        self.variables["structure"].set(path)
        return True

    def choose_components(self, *, content=None, stamp=None, recommend=True):
        path = self.variables["structure"].get().strip()
        if not path:
            messagebox.showinfo("选择结构文件", "请先选择 PDB 或 CIF 结构文件。", parent=self.root)
            return False
        try:
            if content is None:
                stamp = structure_version(path)
                content = inspect_cif(path) if self.input_type.get() == CIF_INPUT else inspect_complex_pdb(path)
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            messagebox.showerror("无法读取结构", str(error), parent=self.root)
            return False
        self.combined_note.set(self.detected_components(content))
        if recommend:
            suggested = recommended_system(content)
            if suggested and suggested != self.system:
                stay = ("仅使用蛋白" if self.system == "protein" else
                        "继续选择蛋白和配体，省略结构离子" if suggested == ION_MODE else "保留当前体系")
                choice = messagebox.askyesnocancel(
                    "推荐体系", f"{self.combined_note.get()}\n\n"
                    f"是：切换到{SYSTEMS[suggested]}。\n否：{stay}。",
                    default=messagebox.YES, parent=self.root)
                if choice is None:
                    return False
                if choice:
                    if not self.switch_import_system(suggested, path, self.input_type.get()):
                        return False
                    return self.choose_components(content=content, stamp=stamp, recommend=False)
            elif self.system == "protein" and (suggested is None or content.get("other")):
                if not messagebox.askokcancel("确认仅使用蛋白",
                        f"{self.combined_note.get()}\n\n当前入口可提取蛋白链，是否继续？", parent=self.root):
                    return False
        minimum = 2 if self.system == ION_MODE else 1
        if self.system in LIGAND_MODES and (not content["ligands"] or len(content["chains"]) < minimum):
            messagebox.showinfo("组分不匹配",
                                f"配体体系需要 {minimum}–3 条蛋白链，以及一份可用的非共价小分子配体。",
                                parent=self.root)
            return False
        if self.input_type.get() == PDB_INPUT and self.system == "protein" and not self.combined_chain_map:
            try:
                self.set_components(path, stamp, content["chains"])
            except ValueError as error:
                messagebox.showerror("无法导入蛋白", str(error), parent=self.root)
                return False
            return True
        dialog = tk.Toplevel(self.root)
        ionic = self.system == ION_MODE
        dialog.title("选择蛋白链、配体和离子" if ionic else
                     "选择蛋白链和配体" if self.system in LIGAND_MODES else "选择蛋白链")
        dialog.transient(self.root)
        dialog.withdraw()
        footer = ttk.Frame(dialog, padding=(15, 0, 15, 15))
        footer.pack(side="bottom", fill="x")
        scroll = ScrollArea(dialog, hide_when_fitted=True)
        scroll.pack(fill="both", expand=True)
        frame = ttk.Frame(scroll.content, padding=15)
        frame.pack(fill="x")
        ttk.Label(frame, text="蛋白链（可多选）").pack(anchor="w")
        previous = {(item["source"], item.get("segment", "")) for item in self.combined_chain_map}
        chain_box = ttk.Frame(frame)
        chain_box.pack(fill="x", pady=(4, 8))
        chains = tk.Listbox(chain_box, selectmode="multiple", height=min(8, len(content["chains"])),
                            width=43, exportselection=False)
        chains.pack(side="left", fill="x", expand=True)
        if len(content["chains"]) > 8:
            scrollbar = ttk.Scrollbar(chain_box, orient="vertical", command=chains.yview)
            scrollbar.pack(side="right", fill="y")
            chains.configure(yscrollcommand=scrollbar.set)
        for position, chain in enumerate(content["chains"]):
            chains.insert("end", f'{chain["name"]} · {chain["first"]}–{chain["last"]} · '
                                 f'{chain["residues"]} 个残基 · {chain["atoms"]} 个原子')
            if not previous or (chain["name"], chain["segment"]) in previous:
                chains.selection_set(position)
        candidates = content["ligands"]
        choice = None
        if self.system in LIGAND_MODES:
            ttk.Label(frame, text="配体（选一份）").pack(anchor="w")
            names = [f'{i + 1}. {item["name"]} · {item["chain"] or "未标记"} {item["residue"]} · {item["atoms"]} 个原子'
                     for i, item in enumerate(candidates)]
            choice = ttk.Combobox(frame, values=names, state="readonly")
            choice.pack(fill="x", pady=(4, 8))
            if len(names) == 1:
                choice.current(0)
            if self.combined_ligand in candidates:
                choice.current(candidates.index(self.combined_ligand))
            if not names:
                ttk.Label(frame, text="未识别到小分子配体，可改用配对文件。").pack(anchor="w")

        ion_candidates = content.get("ions", [])
        ion_list = self.ion_selection_list(frame, ion_candidates, self.structural_ions) if ionic else None

        accepted = False

        def accept():
            nonlocal accepted
            try:
                selected = [content["chains"][position] for position in chains.curselection()]
                ligand = candidates[choice.current()] if choice is not None and choice.current() >= 0 else None
                ions = [ion_candidates[position] for position in ion_list.curselection()] if ion_list else []
                self.set_components(path, stamp, selected, ligand, ions=ions)
            except ValueError as error:
                messagebox.showerror("请选择结构", str(error), parent=dialog)
                return
            accepted = True
            dialog.destroy()

        ttk.Button(footer, text="确认选择", command=accept).pack(anchor="e")
        scroll.fit_contents()
        dialog.bind("<Escape>", lambda _event: dialog.destroy())
        size_window(dialog, center_on=self.root)
        dialog.grab_set()
        self.root.wait_window(dialog)
        return accepted

    @staticmethod
    def detected_components(content):
        chains = "、".join(chain["name"] for chain in content["chains"])
        pieces = [f"识别到 {len(content['chains'])} 条蛋白链（{chains}）"]
        if content["ligands"]:
            names = "、".join(dict.fromkeys(ligand["name"] for ligand in content["ligands"]))
            pieces.append(f"{len(content['ligands'])} 个配体候选（{names}）")
        ions = [ion for ion in content["ions"] if structural_ion_candidate(ion)]
        if ions:
            pieces.append(Workbench.ion_summary(ions))
        if content.get("other"):
            pieces.append("其他组分需核对：" + "、".join(content["other"]))
        return " · ".join(pieces)

    def set_components(self, path, stamp, chains, ligand=None, *, ions=()):
        if self.system in LIGAND_MODES and not ligand:
            raise ValueError("请选择一个非共价小分子配体。")
        if self.system == ION_MODE:
            ions = selected_receptor_ions(ions)
        protein, mapping = export_protein(chains, ligand_system=self.system in LIGAND_MODES, require_two=self.system == ION_MODE)
        self.protein_repair.check(protein, self.protein_gaps(mapping, chains), mapping)
        self.combined_path, self.structure_stamp = path, stamp
        self.combined_protein, self.combined_ligand, self.combined_chain_map = protein, ligand, mapping
        self.structural_ions = list(ions)
        self.refresh_component_note(ions)
        self.update_ligand_hint()
        self.parameter_changed("structure")

    def refresh_component_note(self, ions):
        labels = [item["source"] if item["source"] == item["pdb"] else f'{item["source"]} → {item["pdb"]}'
                  for item in self.combined_chain_map]
        protein = self.combined_protein or self.pair_protein
        note = "链 " + "、".join(labels) + f" · {pdb_atom_count(protein):,} 个蛋白原子"
        if self.combined_ligand:
            note += f' · {self.combined_ligand["name"]} {self.combined_ligand["atoms"]} 个配体原子'
        if self.pair_protein and (ligand_path := self.variables["ligand"].get().strip()):
            note += f" · 配体输入 {Path(ligand_path).name}"
        if ions:
            note += f" · {self.ion_summary(ions)}"
        self.combined_note.set(note)

    def adopt_protein_repair(self, pdb):
        path = self.variables["structure"].get().strip()
        if self.busy or self.project or not path or not self.input_is_current(path):
            return False
        if self.pair_path == path:
            self.pair_protein = pdb
        else:
            self.combined_protein = pdb
        self.refresh_component_note(self.structural_ions)
        self.parameter_changed("structure")
        return True

    def input_is_current(self, path):
        try:
            return path in (self.combined_path, self.pair_path) and self.structure_stamp == structure_version(path)
        except OSError:
            return False

    def save_structure_export(self):
        source = self.variables["structure"].get().strip()
        if not self.combined_archive and not self.input_is_current(source):
            if not self.choose_components():
                return
        try:
            if self.combined_archive:
                inputs = self.combined_archive.parent
                protein = (inputs / "protein.pdb").read_text(encoding="ascii")
                stored_ligand = inputs / "ligand.pdb"
                ligand = stored_ligand.read_text(encoding="ascii") if stored_ligand.is_file() else None
                source_receptor = inputs / "receptor.pdb"
                receptor = source_receptor.read_text(encoding="ascii") if source_receptor.is_file() else None
            else:
                protein = self.combined_protein
                ligand = self.combined_ligand["pdb"] if self.combined_ligand else None
                receptor = receptor_with_ions(protein, self.structural_ions) if protein and self.structural_ions else None
        except (OSError, ValueError) as error:
            messagebox.showerror("无法读取 PDB", str(error), parent=self.root)
            return
        if not protein:
            return
        dialog = tk.Toplevel(self.root)
        dialog.title("导出 PDB")
        dialog.transient(self.root)
        body = ttk.Frame(dialog, padding=16)
        body.pack(fill="both", expand=True)
        ttk.Label(body, text=f"protein.pdb · 蛋白 · {pdb_atom_count(protein):,} 个原子").pack(anchor="w", pady=(0, 6))
        if receptor:
            ttk.Label(body, text=f"receptor.pdb · 蛋白和结构离子 · {pdb_atom_count(receptor):,} 个原子").pack(anchor="w", pady=(0, 6))
        include_complex = tk.BooleanVar(dialog, value=False)
        if ligand:
            ttk.Label(body, text=f"ligand.pdb · 配体 · {pdb_atom_count(ligand):,} 个原子").pack(anchor="w")
            composition = "蛋白＋结构离子＋配体" if receptor else "蛋白＋配体"
            ttk.Checkbutton(body, variable=include_complex, text=f"另存 complex.pdb（{composition}）").pack(
                anchor="w", pady=(6, 2))

        def save():
            files = {"protein.pdb": protein}
            if receptor:
                files["receptor.pdb"] = receptor
            if ligand:
                files["ligand.pdb"] = ligand
                if include_complex.get():
                    try:
                        files["complex.pdb"] = complex_pdb(receptor or protein, ligand)
                    except ValueError as error:
                        messagebox.showerror("无法合并 PDB", str(error), parent=dialog)
                        return
            path = filedialog.askdirectory(parent=dialog, title="选择 PDB 导出目录", mustexist=True)
            if not path:
                return
            self.export_pdb_directory(Path(path), files, dialog)

        ttk.Button(body, text="选择目录并导出…", command=save, style="Primary.TButton").pack(anchor="e", pady=(12, 0))
        dialog.bind("<Escape>", lambda _event: dialog.destroy())
        size_window(dialog, center_on=self.root)
        dialog.grab_set()
        self.root.wait_window(dialog)

    def export_pdb_directory(self, directory, files, dialog):
        existing = [name for name in files if (directory / name).exists()]
        if existing and not messagebox.askokcancel(
                "替换 PDB 文件", f"{directory}\n\n以下文件已存在，确定替换吗？\n" + "\n".join(existing), parent=dialog):
            return
        completed, errors = [], []
        for name, pdb in files.items():
            try:
                write_pdb_export(directory / name, pdb)
                completed.append(f"{name} · {pdb_atom_count(pdb):,} 个原子")
            except (OSError, UnicodeError) as error:
                errors.append(f"{name} · {error}")
        summary = f"{directory}\n\n" + "\n".join(completed)
        if errors:
            self.status.set(f"已导出 {len(completed)} 份 PDB，{len(errors)} 份保存失败。")
            messagebox.showerror("PDB 导出未全部完成", summary + "\n\n保存失败\n" + "\n".join(errors), parent=dialog)
        else:
            self.status.set(f"已导出 {len(completed)} 份 PDB。")
            messagebox.showinfo("PDB 导出完成", summary, parent=dialog)
            dialog.destroy()

    def view_structure(self):
        try:
            open_pymol(self.combined_archive or self.variables["structure"].get())
        except (OSError, ValueError) as error:
            messagebox.showerror("无法打开 PyMOL", str(error), parent=self.root)

    def open(self):
        selected = filedialog.askdirectory(parent=self.root, title="选择包含 project.json 的项目文件夹")
        if not selected:
            return
        directory = Path(selected)
        try:
            data = read_project(directory)
            settings = Settings(**data["settings"])
            settings.validate()
        except (ValueError, TypeError, KeyError, OSError) as error:
            messagebox.showerror("无法打开项目", str(error), parent=self.root)
            return
        if not self.close_details():
            return
        self.project, self.phase = directory, None
        self.clear_structure()
        system = settings.mode if settings.has_ligand else "protein"
        if self.system != system:
            self.system = system
            self.analysis_panel.set_system(system in LIGAND_MODES)
        self.preset = data.get("preset")
        self.substep = None
        self.rates.clear()
        self.completed_steps.clear()
        self.set_settings(vars(settings))
        self.input_type.set(RESUME_INPUT)
        self.ligand_parameters.load(data.get("ligand_parameters", {}))
        self.resume_directory.set(str(directory))
        inputs = input_directory(directory, data)
        archived = inputs / "original.cif"
        if data.get("original_complex_pdb"):
            archived = inputs / "original.pdb"
        if system == ION_MODE:
            self.structural_ions = data.get("structural_ions", [])
            self.ion_note.set(self.ion_summary(self.structural_ions))
        if archived.is_file():
            self.combined_archive = archived
            self.combined_note.set("已归档的结构选择")
        self.show_input_type()
        filename = ("system.gro" if settings.mode == "prepared" else
                    "protein.pdb" if settings.has_ligand or data.get("original_complex_pdb") else "original.pdb")
        self.variables["structure"].set(str(inputs / filename))
        self.variables["ligand"].set("")
        self.analysis_panel.load(analysis_settings(directory, data), saved="analysis_settings" in data)
        self.variables["output"].set(str(directory.parent))
        self.context.set(str(directory))
        log = directory / "workflow.log"
        if log.is_file():
            with log.open("rb") as file:
                file.seek(max(0, log.stat().st_size - 80_000))
                self.set_log(file.read().decode("utf-8", errors="replace"))
        else:
            self.set_log("")
        self.update_status(data)
        self.refresh_mdp_summary()
        for phase, timing in self.timings.items():
            entry = data["phases"].get(phase)
            if not entry or entry.get("done") or "completed_steps" in entry:
                continue
            log_path = directory / entry["folder"] / f"{phase}.log"
            try:
                with log_path.open("rb") as log_file:
                    log_file.seek(max(0, log_path.stat().st_size - 96_000))
                    checkpoints = re.findall(rb"^Writing checkpoint, step (\d+) at ", log_file.read(), re.MULTILINE)
            except OSError:
                continue
            if checkpoints:
                self.completed_steps[phase] = max(0, int(checkpoints[-1]) - timing.initial_step)
        self.show_stage(next((phase for phase in PHASES if not data["phases"].get(phase, {}).get("done")), "analysis"))

    def report_path(self):
        if self.project:
            data = read_project(self.project)
            stage = data["phases"].get("analysis", {})
            if not stage.get("done"):
                stage = data.get("last_completed_analysis", {})
            if stage.get("done"):
                return self.project / stage["folder"] / "report.html"
        return None

    def report(self):
        if path := self.report_path():
            try:
                report = current_report(path, self.variables["name"].get(), ligand=self.system in LIGAND_MODES)
                os.startfile(report)
            except (OSError, ValueError, KeyError, TypeError) as error:
                messagebox.showerror("无法打开分析报告", str(error), parent=self.root)

    def open_folder(self):
        if self.project:
            os.startfile(self.project)

    def show_run_details(self):
        if self.details_open():
            self.details_window.refresh()
            self.details_window.editor.refresh()
            self.details_window.lift()
        else:
            self.details_window = RunDetails(self.root, self, system_name=SYSTEMS[self.system])

    def details_open(self):
        return self.details_window is not None and self.details_window.winfo_exists()

    def close_details(self):
        return not self.details_open() or self.details_window.close()

    def is_prepared(self):
        return MODES.get(self.variables["mode"].get()) == "prepared"

    def active_em(self):
        return read_project(self.project).get("em_mdp", "em_steep") if self.project else self.draft_em

    def set_active_em(self, template):
        if self.busy:
            raise ValueError("模拟正在运行。请暂停后修改后续阶段的参数。")
        if self.project:
            select_em_mdp(self.project, template)
        else:
            self.draft_em = template
        self.refresh_mdp_summary()

    def load_mdp(self, template):
        if self.project:
            data = read_project(self.project)
            content = project_mdp(self.project, data, template)
            reason = mdp_lock_reason(self.project, data, template)
        else:
            content = self.draft_mdps.get(template)
            if content is None:
                content = template_text(template, ligand=self.system in LIGAND_MODES)
            reason = "此项目导入已建系体系，加离子 MDP 不适用。" if template == "ions" and self.is_prepared() else ""
        if self.busy and not reason:
            reason = "模拟正在运行。可在暂停后修改尚未启动的阶段。"
        return content, reason

    def restore_mdp(self, template):
        return tutorial_mdps()[template] if self.preset == LYSOZYME_PRESET else template_text(template, ligand=self.system in LIGAND_MODES)

    def save_mdp(self, template, content):
        if self.busy:
            raise ValueError("模拟正在运行。请暂停后修改后续阶段的参数。")
        if self.project:
            save_project_mdp(self.project, template, content)
        else:
            validate_mdp(template, content)
            self.draft_mdps[template] = content
        self.refresh_mdp_summary()
        return "已保存到当前配置。点击「保存项目」可写入磁盘。" if self.project is None else ""

    def show_parameter_help(self, key):
        self.help_key = key
        advice = LIGAND_ADVICE.get(key, ADVICE[key]) if self.system in LIGAND_MODES else ADVICE[key]
        description = advice.description
        if key == "salt" and self.system == ION_MODE:
            description = "按模拟盒体积额外加入 NaCl，不抵扣输入中的结构离子。填 0 时仅补中和所需的反离子。"
        if key == "force_field" and self.system in LIGAND_MODES and self.force_field_source:
            description += f" {self.force_field_source}"
        self.help_text.set(f"{self.parameter_label(key)} · {description}")
        if key in {"salt", "box_shape"}:
            self.help_actions.pack_forget()
            return
        if not self.help_actions.winfo_manager():
            self.help_actions.pack(fill="x", pady=(5, 0))
        if advice.preflight:
            enabled = self.parameter_fields[key].instate(["!disabled", "!readonly"]) and not self.busy
            for name, button in (("preflight", self.preflight_button), ("production", self.production_button)):
                title = "预跑" if name == "preflight" else "正式"
                button.configure(text=f"{title} {getattr(advice, name)} {advice.unit}", state="normal" if enabled else "disabled")
                if not button.winfo_manager():
                    button.pack(side="left", padx=(0, 6))
            self.same_values.set("")
        else:
            for button in (self.preflight_button, self.production_button):
                button.pack_forget()
            current = self.variables[key].get()
            self.same_values.set(f"预跑 {current} · 正式 {current}" if current else "")

    def apply_advice(self, name):
        key = self.help_key
        advice = LIGAND_ADVICE.get(key, ADVICE[key]) if self.system in LIGAND_MODES else ADVICE[key]
        value = getattr(advice, name)
        if not value:
            return
        if key in MDP_STAGES:
            self.commit_field(key, value)
        else:
            self.variables[key].set(value)

    def reset_field(self, key):
        self.variables[key].set(self.summary.get(key, "—"))
        return "break"

    def commit_field(self, key, text=None):
        text = self.variables[key].get().strip() if text is None else text
        if key not in self.summary or text == self.summary[key] or self.busy:
            return True
        phase = MDP_STAGES[key]
        template = self.active_em() if phase == "em" else phase
        try:
            content, reason = self.load_mdp(template)
            if reason:
                raise ValueError(reason)
            if self.details_open():
                editor = self.details_window.editor
                editor.capture()
                if template in editor.pending:
                    raise ValueError("请先保存「运行参数详情」中此阶段的未保存修改。")
            changes = mdp_changes(key, text, parse_mdp(content))
            self.save_mdp(template, set_mdp_options(content, changes))
            if self.details_open():
                self.details_window.editor.refresh()
        except (OSError, RuntimeError, ValueError, OverflowError) as error:
            self.reset_field(key)
            self.help_text.set(f"{self.parameter_label(key)} · {error}")
            return False
        return True

    def parameter_changed(self, key):
        if key == "name" and self.details_open():
            self.details_window.update_heading()
        if key == "structure":
            structure = self.variables["structure"].get().strip()
            if self.combined_path and self.combined_path != structure:
                self.clear_structure()
            if self.pair_path and self.pair_path != structure:
                self.clear_structure()
            self.analysis_panel.update_source(structure, protein=self.combined_protein or self.pair_protein)
        if key == "force_field":
            self.refresh_water_models()
        if key == self.help_key:
            self.show_parameter_help(key)
        if key in {"structure", "mode", "padding", "box_shape", "water", "salt", "device", "threads"} or key in MDP_STAGES:
            self.schedule_estimates()

    def refresh_mdp_summary(self):
        data = read_project(self.project) if self.project else None

        def values(template, phase):
            if data:
                if entry := data["phases"].get(phase):
                    directory = self.project / entry["folder"]
                    name = em_output_name(template, self.system in LIGAND_MODES) if phase == "em" else phase
                    resolved = read_mdp(directory / mdp_output_name(name))
                    if resolved and mdp_lock_reason(self.project, data, template):
                        if phase == "md" and (extension := data.get("production_extension")):
                            resolved["nsteps"] = str(extension["target"]["steps"])
                        return resolved
                return parse_mdp(project_mdp(self.project, data, template))
            return parse_mdp(self.load_mdp(template)[0])

        try:
            em = values(self.active_em(), "em")
            nvt, npt, md = (values(phase, phase) for phase in ("nvt", "npt", "md"))
            times = {phase: Timing.from_mdp(parameters) for phase, parameters in (("nvt", nvt), ("npt", npt), ("md", md))}
            temperatures = dict.fromkeys(nvt.get("ref-t", "").split())
            summary = {"em_steps": em.get("nsteps", "—"), "temperature": " / ".join(temperatures) or "—"}
            for field, phase, scale in (("nvt_ps", "nvt", 1), ("npt_ps", "npt", 1), ("md_ns", "md", 1000)):
                timing = times[phase]
                summary[field] = f"{timing.duration / scale:g}" if timing.steps >= 0 else "不限"
            stride = int(md.get("nstxout-compressed", "0")) or int(md.get("nstxout", "0"))
            summary["save_ps"] = f"{stride * times['md'].dt:g}" if stride > 0 else "关闭"
            self.timings = times
        except (OSError, ValueError):
            summary = dict.fromkeys(MDP_STAGES, "—")
            self.timings = {}
        self.summary = summary
        self.set_settings(summary)
        self.schedule_estimates()

    def schedule_estimates(self):
        if self.estimate_callback is not None:
            self.root.after_cancel(self.estimate_callback)
        self.estimate_callback = self.root.after(160, self.refresh_estimates)

    def box_volume(self):
        if self.is_prepared() or self.input_type.get() == RESUME_INPUT and self.project is None:
            self.box_text.set("")
            return None
        stage = self.stages.get("setup", {})
        if self.project and stage.get("done"):
            folder = self.project / stage["folder"]
            try:
                result = json.loads((folder / "box.json").read_text(encoding="utf-8"))
                value, cubic = result["volume_nm3"], result["cubic_volume_nm3"]
            except (OSError, ValueError, KeyError):
                self.box_text.set("")
                return None
            label = "建系盒体积"
        else:
            try:
                source = Path(self.variables["structure"].get()).resolve()
                padding = float(self.variables["padding"].get())
                shape = BOX_SHAPES[self.variables["box_shape"].get()]
                if not source.is_file() or not math.isfinite(padding) or not 1 <= padding <= 10:
                    raise ValueError
                if self.input_type.get() == CIF_INPUT and not self.combined_protein:
                    raise ValueError
                engine = find_engine(self.variables["gmx"].get())
                stamp = structure_version(source)
            except (OSError, ValueError, KeyError):
                self.box_request = None
                self.box_result = None
                self.box_text.set("")
                return None
            pdb = self.combined_protein or self.pair_protein
            key = (engine, source, stamp, padding, shape, pdb)
            if self.box_request != key:
                self.box_request = key
                self.box_result = None

                def measure():
                    try:
                        volumes = preview_volumes(engine, source, pdb, padding, shape)
                    except (OSError, ValueError, subprocess.SubprocessError):
                        volumes = ()
                    self.events.put(("box", (key, volumes)))

                threading.Thread(target=measure, daemon=True).start()
            if not self.box_result:
                self.box_text.set("正在估算盒体积…" if self.box_result is None else "盒体积暂不可用。")
                return None
            value, cubic = self.box_result
            label = "按输入结构估算盒体积"
            if self.system in LIGAND_MODES and pdb:
                label = "按输入蛋白估算盒体积"
        self.box_text.set(f"{label} {value:,.2f} nm³ · 立方盒 {cubic:,.2f} nm³ · 体积差 {(value / cubic - 1):+.1%}")
        return value

    def display_atom_count(self):
        volume = self.box_volume()
        if self.input_type.get() == RESUME_INPUT and self.project is None:
            self.atom_text.set("选择已有项目后显示体系原子数。")
            return None
        structure = self.variables["structure"].get().strip()
        if not structure:
            self.atom_text.set("选择结构文件后显示体系原子数。")
            return None
        source = Path(structure)
        try:
            if self.is_prepared():
                count = gro_atom_count(source)
                self.atom_text.set(f"已建系 GRO · {count:,} 个原子（文件实值）")
                return count
            stage = self.stages.get("setup", {})
            if self.project and stage.get("done"):
                count = gro_atom_count(self.project / stage["folder"] / "system.gro")
                try:
                    pdb = inspect_pdb(source, frozenset(STANDARD_RESIDUES), frozenset(WATER_RESIDUES))
                    prefix = f"输入 PDB · {pdb.records:,} 条原子记录   ｜   "
                except (OSError, ValueError):
                    prefix = ""
                self.atom_text.set(f"{prefix}含水与离子 · {count:,} 个原子（建系实值）")
                return count
            if not self.project and (self.input_type.get() == CIF_INPUT or
                                     self.system in LIGAND_MODES and self.input_type.get() == PDB_INPUT):
                if not self.combined_protein:
                    self.atom_text.set("选择结构中的组分后显示原子数。")
                    return None
                protein_count = sum(line.startswith(("ATOM  ", "HETATM")) for line in self.combined_protein.splitlines())
                ligand_count = self.combined_ligand["atoms"] if self.combined_ligand else 0
                self.atom_text.set(f"已选结构 · {protein_count + ligand_count + len(self.structural_ions):,} 个原子（建系前）")
                return None
            pdb = inspect_pdb(source, frozenset(STANDARD_RESIDUES), frozenset(WATER_RESIDUES))
            label = f"输入 PDB · {pdb.records:,} 条原子记录"
            padding = float(self.variables["padding"].get().strip())
            salt = float(self.variables["salt"].get().strip())
            if not (math.isfinite(padding) and math.isfinite(salt) and padding > 0 and salt >= 0):
                raise ValueError("请检查盒边距和盐浓度。")
            shape = BOX_SHAPES[self.variables["box_shape"].get()]
            if shape != "cubic" and volume is None:
                self.atom_text.set(label)
                return None
            count = pdb.solvated_atoms(padding, LIGAND_WATER_MODELS[self.variables["water"].get()], salt, volume=volume)
            self.atom_text.set(f"{label}   ｜   预计含水体系约 {round(count, -2):,} 个原子")
            return count
        except (OSError, KeyError, ValueError, OverflowError) as error:
            detail = str(error) if isinstance(error, ValueError) and not str(error).isascii() else "检查结构、盒边距和水模型。"
            self.atom_text.set(f"原子数暂不可用。{detail}")
            return None

    def refresh_estimates(self):
        self.estimate_callback = None
        atoms = self.display_atom_count()
        if not self.timings:
            self.simulation_text.set("模拟时长暂不可用，请检查 MDP。")
        elif all(timing.steps >= 0 for timing in self.timings.values()):
            nvt, npt, md = (self.timings[phase].duration for phase in ("nvt", "npt", "md"))
            self.simulation_text.set(f"模拟时长 {(nvt + npt + md) / 1000:g} ns · NVT {nvt:g} ps + NPT {npt:g} ps + 生产 {md / 1000:g} ns")
        else:
            self.simulation_text.set("部分阶段未限制运行步数。")
        if self.stages.get("analysis", {}).get("done"):
            self.duration_text.set("")
            return
        if not atoms or not self.timings:
            self.duration_text.set("预计耗时待测")
            return
        try:
            threads = int(self.variables["threads"].get())
        except ValueError:
            self.duration_text.set("预计耗时待测")
            return
        device = DEVICES.get(self.variables["device"].get())
        reference = reference_for(atoms, device, self.hardware, self.engine_profile, threads,
                                  (LYSOZYME_BENCHMARK, LARGE_SYSTEM_BENCHMARK))
        seconds, _ = estimate_seconds(atoms, threads, self.timings, reference, self.stages,
                                      self.rates, self.completed_steps)
        if seconds > 0:
            measured = [phase.upper() for phase in self.timings
                        if self.rates.get(phase) and not self.stages.get(phase, {}).get("done")]
            source = f"本机测速 {'、'.join(measured)}" if measured else "历史测速"
            self.duration_text.set(f"预计耗时 {wall_time(seconds * 0.8)}–{wall_time(seconds * 1.3)}（{source}）")
        else:
            self.duration_text.set("预计耗时待测")

    def timeline_text(self, parent, value, *, muted=False, padding=(0, 0)):
        label = ttk.Label(parent, textvariable=value, anchor="w", justify="left",
                          style="Muted.TLabel" if muted else "TLabel", width=1)
        label.pack(fill="x", pady=padding)
        wrap_to_width(label)
        return label

    def show_stage(self, phase):
        selected = phase or self.phase or "setup"
        if selected == self.phase and self.substep:
            task, description = self.substep
            self.stage_title.set(f"{PHASES[selected]} · {task}")
        else:
            description = PHASE_DESCRIPTIONS[selected]
            self.stage_title.set(PHASES[selected])
        self.stage_description.set(description)

    def refresh_fields(self):
        locked = self.project is not None or self.busy
        for widget in self.fields:
            state = "disabled" if locked else "readonly" if isinstance(widget, ttk.Combobox) else "normal"
            widget.configure(state=state)
        if not locked and self.input_type.get() == RESUME_INPUT:
            self.structure_field.configure(state="readonly")
        self.refresh_force_fields()
        self.refresh_water_models()
        self.combined_choose.configure(state="disabled" if locked else "normal")
        self.protein_repair.set_locked(locked)
        self.ion_choose.configure(state="disabled" if locked else "normal")
        setup = self.stages.get("setup", {})
        self.ligand_parameters.update_run_state(editable=self.project is not None and not self.busy and not setup.get("done"),
                                               charge=setup.get("ligand_charge_e"))
        for key, phase in MDP_STAGES.items():
            state = "normal"
            if self.busy:
                state = "readonly"
            elif self.project:
                data = {"phases": self.stages, "settings": {"mode": MODES[self.variables["mode"].get()]}}
                template = self.active_em() if phase == "em" else phase
                if mdp_lock_reason(self.project, data, template):
                    state = "readonly"
            self.parameter_fields[key].configure(state=state)
        self.show_parameter_help(self.help_key)

    def update_status(self, data):
        state = data["state"]
        message = data["message"].splitlines()[0]
        phases = data["phases"]
        self.stages = phases
        self.schedule_estimates()
        resumable = set()
        if self.project and state in {"error", "paused"}:
            for phase, entry in phases.items():
                folder = self.project / entry["folder"]
                if not entry.get("done") and (folder / f"{phase}.tpr").is_file() and (
                    (folder / f"{phase}.cpt").is_file() or (folder / f"{phase}_prev.cpt").is_file()
                ):
                    resumable.add(phase)
        if state == "error":
            message = "找到检查点。可继续运行，工作台会先验证检查点。" if resumable else f"{message} 请查看运行日志。"
        self.status.set(message)
        for phase, label in self.stage_labels.items():
            if phases.get(phase, {}).get("done"):
                label.configure(text="已完成", foreground="#166534", font=STAGE_BOLD_FONT)
            elif phase == self.phase and self.busy and state == "running":
                label.configure(text="运行中", foreground="#1D4ED8", font=STAGE_BOLD_FONT)
            elif phase in resumable:
                label.configure(text="可续跑", foreground=ACCENT, font=STAGE_FONT)
            elif phase in phases and state == "error":
                label.configure(text="待重试", foreground="#a54027", font=STAGE_FONT)
            else:
                label.configure(text="等待", foreground=MUTED, font=STAGE_FONT)
        if not self.busy:
            self.progress.set(100 if state == "complete" else 0)
            self.percent.set("100%" if state == "complete" else "—")
        self.refresh_fields()
        mode = "disabled" if self.busy else "normal"
        for button in (self.new_button, self.open_button, self.example_button):
            button.configure(state=mode)
        for name, button in self.system_buttons.items():
            button.configure(state=mode, style="Primary.TButton" if name == self.system else "TButton")
        choose = self.project is None and self.input_type.get() == RESUME_INPUT
        self.save_project_button.configure(state=mode if self.project is None and not choose else "disabled")
        run_label = "选择项目" if choose else "继续运行" if self.project and state != "ready" else "开始模拟"
        completed = state == "complete"
        can_extend = completed and phases.get("md", {}).get("done")
        self.run_button.configure(text="延长生产模拟…" if can_extend else run_label,
                                  state="disabled" if completed and not can_extend else mode)
        self.pause_button.configure(state="normal" if self.busy and not self.analysis_only and not self.pause.is_set() else "disabled")
        self.folder_button.configure(state="normal" if self.project else "disabled")
        report = self.report_path()
        self.report_button.configure(state="normal" if report and report.is_file() else "disabled")
        index_stage = next((phases[key] for key in ("analysis", "em") if phases.get(key, {}).get("chains")), {})
        index_folder = index_stage.get("folder")
        index = self.project / index_folder / "index.ndx" if self.project and index_folder else None
        extra = saved_custom(data) if self.project else self.draft_command_edits.get("analysis", {}).get(CUSTOM_ANALYSIS_KEY)
        self.analysis_panel.custom_status.set("已设置" if extra else "未设置")
        self.analysis_panel.update_state(busy=self.busy, has_project=self.project is not None,
                                         production_done=phases.get("md", {}).get("done", False),
                                         chains=index_stage.get("chains"), index=index,
                                         ions=data.get("structural_ions", ()))

    def confirm_atp4_template(self, ligand, options):
        if options.get("route") not in ROUTES or options.get("charge") != ATP_CHARGE or options.get("atp4_template"):
            return True
        path = Path(ligand or "")
        if path.suffix.lower() != ".pdb" or not path.is_file() or not is_atp_ligand(
                path.read_text(encoding="utf-8", errors="replace"), ".pdb"):
            return True
        accepted = messagebox.askyesno(
            "使用内置 ATP⁴⁻ 模板",
            "是否使用内置 ATP⁴⁻ 模板？\n\n"
            "工作台会沿用 ATP 的重原子坐标，按模板指定键级和形式电荷。所选方法会重新计算部分电荷。",
            default=messagebox.NO, parent=self.root,
        )
        if accepted:
            options["atp4_template"] = True
            return True
        next_step = "请在「配体 PDB/MOL2」中选择该文件，再保存或开始建系。"
        if self.project:
            next_step = "原项目输入已归档。请新建项目并选择该 MOL2 文件。"
        elif self.input_type.get() in COMBINED_INPUTS:
            next_step = f"请导出受体 PDB，再切换到「{COMPLEX_PAIR_INPUT}」选入受体和该 MOL2。"
        messagebox.showinfo(
            "需要 ATP⁴⁻ MOL2",
            "请提供净电荷为 −4 e、明确标注质子化位点、键级和形式电荷的 ATP .mol2 文件。\n\n" + next_step,
            parent=self.root,
        )
        return False

    def ensure_project(self):
        pending = [(key, self.variables[key].get().strip()) for key in MDP_STAGES
                   if self.variables[key].get().strip() != self.summary.get(key)]
        if any(not self.commit_field(key, value) for key, value in pending):
            return False
        if self.details_open() and self.details_window.editor.has_unsaved():
            messagebox.showinfo("保存运行参数", "请先在「运行参数详情」保存尚未保存的 MDP。", parent=self.root)
            self.details_window.lift()
            return False
        if not self.run_scripts_saved():
            return False
        if self.project:
            if self.system not in LIGAND_MODES:
                return True
            data = read_project(self.project)
            config = data.get("ligand_parameters", {}).copy()
            if data["phases"].get("setup", {}).get("done") or config.get("atp4_template"):
                return True
            if not self.confirm_atp4_template(input_directory(self.project, data) / "ligand.pdb", config):
                return False
            if config.get("atp4_template"):
                self.ligand_parameters.load(save_ligand_settings(self.project, {"atp4_template": True}))
            return True
        if self.input_type.get() == RESUME_INPUT:
            raise ValueError("请选择包含 project.json 的已有项目文件夹。")
        path = self.variables["structure"].get().strip()
        if not self.input_is_current(path):
            if self.input_type.get() in COMBINED_INPUTS:
                if not self.choose_components():
                    return False
            elif not self.choose_pair():
                return False
        value = {key: field.get().strip() for key, field in self.variables.items()}
        if not value["output"]:
            raise ValueError("请选择项目输出位置。")
        ligand_system = self.system in LIGAND_MODES
        index = self.analysis_panel.settings()["index"]
        if ligand_system and index.get("mode") == "manual":
            validate_manual_ranges(index)
        settings = Settings(
            name=value["name"], gmx=find_engine(value["gmx"]), mode=self.system,
            force_field=self.force_field_id(value["force_field"]), water=LIGAND_WATER_MODELS[value["water"]], padding=float(value["padding"]),
            salt=float(value["salt"]), device=DEVICES[value["device"]], threads=int(value["threads"]),
            box_shape=BOX_SHAPES[value["box_shape"]],
            temperature=310 if ligand_system else 300, em_steps=5000 if ligand_system else 10000,
            nvt_ps=200 if ligand_system else 100, npt_ps=500 if ligand_system else 100,
            save_ps=20 if ligand_system else 2,
        )
        options = {"mdps": self.draft_mdps, "em_mdp": self.draft_em, "preset": self.preset,
                   "trajectory_window": self.draft_trajectory_window, "command_edits": self.draft_command_edits}
        if ligand_system:
            options["ligand_options"] = self.ligand_parameters.options()
        if self.preset in EXAMPLES:
            title, _, structure, page, _ = EXAMPLES[self.preset]
            if Path(path).resolve() == structure.resolve():
                options["tutorial"] = {"title": title, "source": TUTORIAL_ROOT + page}
                if self.preset == COMPLEX_PRESET:
                    options["tutorial"].update(default_method=COMPLEX_METHOD, original_method=TUTORIAL_METHOD)
            else:
                options["preset"] = None
        if self.system == ION_MODE:
            options["ions"] = self.structural_ions
        if self.input_type.get() in COMBINED_INPUTS:
            with tempfile.TemporaryDirectory(prefix="gmx-structure-") as directory:
                exported = Path(directory) / "protein.pdb"
                exported.write_text(self.combined_protein, encoding="ascii")
                ligand = None
                if self.combined_ligand:
                    if (options.get("tutorial") and self.preset == COMPLEX_PRESET
                            and self.combined_ligand["name"] == "JZ4"):
                        ligand = JZ4_MOL2
                    else:
                        ligand = Path(directory) / "ligand.pdb"
                        ligand.write_text(self.combined_ligand["pdb"], encoding="ascii")
                if ligand_system and not self.confirm_atp4_template(ligand, options["ligand_options"]):
                    return False
                source_path = value["structure"]
                self.project = create_project(value["output"], settings, exported, ligand=ligand,
                                              cif=source_path if self.input_type.get() == CIF_INPUT else None,
                                              original_pdb=source_path if self.input_type.get() == PDB_INPUT else None,
                                              chain_map=self.combined_chain_map, **options)
        else:
            if not self.confirm_atp4_template(value["ligand"], options["ligand_options"]):
                return False
            self.project = create_project(value["output"], settings, value["structure"], ligand=value["ligand"],
                                          protein_input=self.pair_protein, chain_map=self.combined_chain_map, **options)
        if ligand_system:
            self.ligand_parameters.load(read_project(self.project)["ligand_parameters"])
        self.variables["gmx"].set(settings.gmx)
        self.context.set(str(self.project))
        return True

    def save_project(self):
        try:
            if not self.ensure_project():
                return
            self.commit_analysis_settings()
            self.update_status(read_project(self.project))
            self.status.set("项目已保存。可开始模拟。")
            if self.details_open():
                self.details_window.refresh()
                self.details_window.editor.refresh()
        except (ValueError, KeyError, OSError, RuntimeError) as error:
            messagebox.showerror("无法保存项目", str(error), parent=self.root)

    def commit_analysis_settings(self):
        save_analysis_settings(self.project, self.analysis_panel.settings())
        self.analysis_panel.load(analysis_settings(self.project, read_project(self.project)), saved=True)

    def analysis_draft_path(self):
        return ROOT / "projects" / f".analysis-draft-{self.system}.json"

    def load_analysis_draft(self):
        path = self.analysis_draft_path()
        try:
            draft = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(draft, dict):
                raise ValueError("Invalid analysis draft")
        except (OSError, ValueError):
            draft = {}
        if command := draft.get(CUSTOM_ANALYSIS_KEY):
            self.draft_command_edits.setdefault("analysis", {})[CUSTOM_ANALYSIS_KEY] = command
        self.analysis_panel.load(draft, saved=bool(draft))

    def save_analysis(self):
        try:
            if self.project:
                self.commit_analysis_settings()
                note = "分析设置已保存到项目。"
            else:
                path = self.analysis_draft_path()
                path.parent.mkdir(exist_ok=True)
                draft = self.analysis_panel.settings()
                if self.system in LIGAND_MODES and draft["index"].get("mode") == "manual":
                    validate_manual_ranges(draft["index"])
                if command := self.draft_command_edits.get("analysis", {}).get(CUSTOM_ANALYSIS_KEY):
                    draft[CUSTOM_ANALYSIS_KEY] = command
                write_json(path, draft)
                note = "分析草稿已保存，建项目时自动带入。"
            self.analysis_panel.ready.set(note)
            self.status.set(note)
        except (ValueError, KeyError, OSError, RuntimeError) as error:
            messagebox.showerror("无法保存分析设置", str(error), parent=self.root)

    def edit_custom_analysis(self, *, parent=None):
        if self.busy:
            return
        parent = parent or self.root
        if self.project:
            saved = saved_custom(read_project(self.project))
        else:
            saved = self.draft_command_edits.get("analysis", {}).get(CUSTOM_ANALYSIS_KEY, {})
        dialog = tk.Toplevel(parent)
        dialog.title(CUSTOM_ANALYSIS_TITLE)
        dialog.transient(parent)
        size_window(dialog, (700, 335), (550, 300), center_on=parent)
        body = ttk.Frame(dialog, padding=15)
        body.pack(fill="both", expand=True)
        ttk.Label(body, text="GROMACS 命令（留空时自动跳过）").pack(anchor="w")
        command = tk.StringVar(dialog, saved.get("command", ""))
        entry = ttk.Entry(body, textvariable=command)
        entry.pack(fill="x", pady=(4, 6))
        ttk.Label(body, text=" · ".join(f"{key} {label}" for key, label in PLACEHOLDERS.items()),
                  style="Muted.TLabel").pack(anchor="w")
        ttk.Label(body, text="例如 gmx gyrate -s {tpr} -f {trajectory} -o rg.xvg",
                  style="Muted.TLabel").pack(anchor="w", pady=(0, 8))
        ttk.Label(body, text="交互输入（每行一个选组或选择表达式）").pack(anchor="w")
        groups = tk.Text(body, height=3, width=45, wrap="none")
        groups.insert("1.0", saved.get("stdin", "").rstrip("\n"))
        groups.pack(fill="both", expand=True, pady=(4, 8))
        footer = ttk.Frame(body)
        footer.pack(fill="x")

        def save():
            line = command.get().strip()
            stdin = groups.get("1.0", "end-1c").strip()
            value = None
            try:
                if line:
                    custom_arguments(find_engine(self.variables["gmx"].get()), line)
                    value = {"command": line, "stdin": stdin + "\n" if stdin else ""}
                self.save_custom_analysis(value)
            except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
                messagebox.showerror("无法保存自定义分析命令", str(error), parent=dialog)
                return
            dialog.destroy()

        def clear():
            command.set("")
            groups.delete("1.0", "end")

        ttk.Button(footer, text="保存", command=save, style="Primary.TButton").pack(side="right")
        ttk.Button(footer, text="取消", command=dialog.destroy).pack(side="right", padx=6)
        ttk.Button(footer, text="清空命令", command=clear).pack(side="left")
        dialog.bind("<Escape>", lambda _event: dialog.destroy())
        dialog.grab_set()
        entry.focus_set()

    def save_custom_analysis(self, value):
        if self.project:
            save_run_parameters(self.project, {}, command_updates={("analysis", CUSTOM_ANALYSIS_KEY): value})
        else:
            path = self.analysis_draft_path()
            try:
                draft = json.loads(path.read_text(encoding="utf-8"))
            except (FileNotFoundError, ValueError):
                draft = {}
            if not isinstance(draft, dict):
                draft = {}
            if value:
                draft[CUSTOM_ANALYSIS_KEY] = value
            else:
                draft.pop(CUSTOM_ANALYSIS_KEY, None)
            path.parent.mkdir(exist_ok=True)
            write_json(path, draft)
            edits = self.draft_command_edits.setdefault("analysis", {})
            if value:
                edits[CUSTOM_ANALYSIS_KEY] = value
            else:
                edits.pop(CUSTOM_ANALYSIS_KEY, None)
        self.analysis_panel.custom_status.set("已设置" if value else "未设置")
        if self.details_open():
            self.details_window.scripts.refresh()

    def run_scripts_saved(self):
        if not self.details_open() or not self.details_window.scripts.has_unsaved():
            return True
        messagebox.showinfo("保存运行脚本", "请先保存「运行脚本」中的修改。", parent=self.root)
        self.details_window.lift()
        return False

    def show_mmpbsa(self):
        if not self.project or self.busy:
            return
        if self.mmpbsa_window and self.mmpbsa_window.winfo_exists():
            if self.mmpbsa_window.project == self.project:
                self.mmpbsa_window.lift()
                return
            self.mmpbsa_window.destroy()
        self.mmpbsa_window = MmpbsaWindow(self.root, self.project, self.start_mmpbsa)

    def start_mmpbsa(self, window, inspection, tools, receptor, partner, owners, overrides, sample, grid):
        if self.busy or window.project != self.project:
            raise ValueError("项目已切换或工作台正在运行。请打开当前项目的 MM/PBSA 窗口。")
        directory = self.project
        data = read_project(directory)
        if not data.get("phases", {}).get("md", {}).get("done"):
            raise ValueError("请先完成生产模拟。")
        self.busy = self.analysis_only = True
        self.cancel_engine_check()
        self.running_engine_version = None
        self.phase = "analysis"
        self.substep = ("MM/PBSA", "正在检查项目输入。")
        self.update_status(data)
        self.show_stage("analysis")
        self.status.set("正在运行 MM/PBSA…")
        self.progress.set(0)
        self.percent.set("—")
        self.tabs.select(self.log_tab)

        def run():
            message = "MM/PBSA 已完成。"
            try:
                path, result = run_mmpbsa(directory, inspection, tools, receptor, partner, owners, overrides, sample,
                                         emit=lambda kind, value: self.events.put((kind, value)), grid=grid)
                self.events.put(("mmpbsa_result", (window, path, result)))
                if result["state"] != "complete":
                    message = result["error"].splitlines()[0]
            except (OSError, ValueError, KeyError, RuntimeError) as error:
                message = str(error).splitlines()[0]
                self.events.put(("mmpbsa_result", (window, None, {"error": str(error)})))
            finally:
                self.events.put(("finished", message))

        threading.Thread(target=run, daemon=True).start()
        return True

    def show_animation(self):
        if not self.project or self.busy:
            return
        if self.animation_window and self.animation_window.winfo_exists():
            if self.animation_window.project == self.project:
                self.animation_window.lift()
                return
            self.animation_window.destroy()
        self.animation_window = AnimationWindow(self.root, self.project, self.start_animation)

    def start_animation(self, window, options):
        if self.busy or window.project != self.project:
            raise ValueError("项目已切换或工作台正在运行。请打开当前项目的动画导出窗口。")
        directory = self.project
        data = read_project(directory)
        if not data["phases"].get("md", {}).get("done"):
            raise ValueError("请先完成生产模拟。")
        self.busy = self.analysis_only = True
        self.cancel_engine_check()
        self.running_engine_version = None
        self.phase = "analysis"
        self.substep = ("导出轨迹动画", "正在读取生产轨迹。")
        self.update_status(data)
        self.show_stage("analysis")
        self.status.set("正在导出轨迹动画…")
        self.progress.set(0)
        self.percent.set("—")

        def run():
            path = None
            try:
                path, result = export_animation(directory, options, lambda kind, value: self.events.put((kind, value)))
            except (OSError, KeyError, RuntimeError, ValueError) as error:
                result = {"state": "error", "error": str(error)}
            self.events.put(("animation_result", (window, path, result)))
            message = {"complete": "轨迹动画导出完成。", "partial": "已导出 PDB，视频生成失败。",
                       "error": "轨迹动画导出失败。"}[result["state"]]
            self.events.put(("finished", message))

        threading.Thread(target=run, daemon=True).start()

    def show_fel(self):
        if self.busy:
            return
        if self.fel_window and self.fel_window.winfo_exists():
            if self.fel_window.project == self.project:
                self.fel_window.lift()
                return
            self.fel_window.destroy()
        try:
            self.fel_window = FelWindow(self.root, self.project, self.start_fel)
        except (OSError, ValueError, KeyError, TypeError) as error:
            messagebox.showerror("无法打开自由能景观", str(error), parent=self.root)

    def start_fel(self, window, source, destination, parameters, style, runtime, redraw=None):
        if self.busy or window.project != self.project:
            raise ValueError("项目已切换或工作台正在运行。请重新打开自由能景观窗口。")
        project = self.project
        data = read_project(project) if project else {"state": "ready", "message": "等待运行", "phases": {}}
        if source and source.source == "trajectory":
            selected = read_project(source.project)
            if not selected["phases"].get("md", {}).get("done"):
                raise ValueError("选中的项目须先完成生产模拟。")
        gmx = self.variables["gmx"].get()
        self.busy = self.analysis_only = True
        self.cancel_engine_check()
        self.running_engine_version = None
        self.phase = "analysis"
        self.substep = (FEL_TITLE, "正在准备 RMSD 和 Rg。")
        self.update_status(data)
        self.show_stage("analysis")
        self.status.set("正在计算自由能景观…")
        self.progress.set(0)
        self.percent.set("—")

        def emit(kind, value):
            self.events.put((kind, value))
            if kind == "substep":
                self.events.put(("fel_step", (window, value)))

        def run():
            path = None
            try:
                path, result = run_fel(destination, gmx, source, parameters, style, runtime, emit, redraw=redraw)
            except (OSError, KeyError, RuntimeError, ValueError) as error:
                result = {"state": "error", "error": str(error)}
            self.events.put(("fel_result", (window, path, result)))
            finished = result["state"] == "complete"
            self.events.put(("finished", "自由能景观计算完成。" if finished else "自由能景观计算失败。"))

        threading.Thread(target=run, daemon=True).start()

    def resume_engine(self):
        configured = self.variables["gmx"].get()
        try:
            return find_engine(configured), None
        except ValueError:
            if not configured or not BUNDLED_GROMACS.is_file():
                raise
            message = f"原 GROMACS 引擎找不到：\n{configured}\n\n改用内置 GROMACS 2025.4 继续当前项目？"
            if not messagebox.askyesno("确认续跑引擎", message, parent=self.root):
                return None, None
            return str(BUNDLED_GROMACS), str(BUNDLED_GROMACS)

    def run_or_extend(self):
        if self.busy:
            return
        if not self.project:
            self.start()
            return
        try:
            data = read_project(self.project)
            production = data["phases"].get("md", {})
            if data["state"] != "complete" or not production.get("done"):
                self.start()
                return
            engine, override = self.resume_engine()
            if not engine or not self.run_scripts_saved():
                return
            tpr = self.project / production["folder"] / "md.tpr"
            current = production_timing(engine, tpr)
            additional = simpledialog.askfloat("延长生产模拟",
                                               f"当前生产终点 {current.end_time / 1000:g} ns。请输入追加时长（ns）。",
                                               initialvalue=100, parent=self.root)
            if additional is None:
                return
            target = extended_timing(current, additional)
            actual = (target.end_time - current.end_time) / 1000
            if messagebox.askyesno("确认延长生产模拟",
                                   f"当前终点 {current.end_time / 1000:g} ns\n"
                                   f"追加 {actual:g} ns\n新目标 {target.end_time / 1000:g} ns\n\n"
                                   "将在原项目中接续写入生产轨迹，原分析报告会保留。", parent=self.root):
                self.start(extension=additional, expected=current, engine_override=override)
        except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
            messagebox.showerror("无法延长生产模拟", str(error), parent=self.root)

    def start(self, *, analysis_only=False, extension=None, expected=None, engine_override=None):
        try:
            if not analysis_only and self.project is None and self.input_type.get() == RESUME_INPUT:
                self.open()
                return
            if analysis_only:
                if not self.run_scripts_saved():
                    return
                if not self.project or not read_project(self.project)["phases"].get("md", {}).get("done"):
                    raise ValueError("请先完成生产模拟，再运行所选分析。")
                if not (self.analysis_panel.settings()["selection"] or saved_custom(read_project(self.project))):
                    raise ValueError("请至少勾选一项分析，或保存一条自定义分析命令。")
            elif not self.ensure_project():
                return
            if not analysis_only and extension is None:
                engine, engine_override = self.resume_engine()
                if not engine:
                    return
            self.commit_analysis_settings()
            self.phase = None
            self.substep = None
            self.show_stage(None)
            self.pause.clear()
            self.analysis_only = analysis_only
            self.busy = True
            self.cancel_engine_check()
            self.engine_profile = ("", "")
            self.running_engine_version = None
            self.engine_label.set("正在验证 GROMACS…")
            self.update_status(read_project(self.project))
            if self.details_open():
                self.details_window.editor.refresh()
                self.details_window.refresh()
            self.status.set("正在启动 GROMACS…")
        except (ValueError, KeyError, OSError, RuntimeError) as error:
            self.busy = False
            self.analysis_only = False
            self.schedule_engine_check()
            messagebox.showerror("无法启动", str(error), parent=self.root)
            return
        self.tabs.select(self.log_tab)
        directory = self.project
        def run():
            error_message = None
            try:
                workflow = Workflow(directory, lambda kind, value: self.events.put((kind, value)), self.pause)
                if analysis_only:
                    workflow.reanalyse()
                else:
                    workflow.run(extension=extension, expected=expected, engine_override=engine_override)
            except Exception as error:
                error_message = str(error)
                self.events.put(("failure", error_message))
            finally:
                self.events.put(("finished", error_message))
        threading.Thread(target=run, daemon=True).start()

    def request_pause(self):
        self.pause.set()
        self.pause_button.configure(state="disabled")
        self.status.set("已请求暂停，正在保存进度。")

    def close(self):
        if not self.busy:
            if self.close_details():
                self.root.destroy()
            return
        if self.analysis_only:
            self.close_after_pause = messagebox.askyesno("分析正在运行", "是否在分析完成后关闭工作台？", parent=self.root)
            return
        if self.pause.is_set() or messagebox.askyesno(
            "暂停并关闭", "是否保存模拟进度，再关闭工作台？", parent=self.root,
        ):
            if self.busy:
                self.close_after_pause = True
                self.request_pause()
            else:
                self.root.destroy()

    def set_log(self, text):
        self.log.configure(state="normal")
        self.log.delete("1.0", "end")
        self.log.insert("end", text)
        self.log.configure(state="disabled")
        self.log.see("end")

    def poll(self):
        lines = []
        for _ in range(1500):
            try:
                kind, value = self.events.get_nowait()
            except queue.Empty:
                break
            if kind == "log":
                lines.append(value)
            elif kind == "engine" and not self.busy and value[0] == self.engine_generation:
                self.engine_label.set(value[1])
                self.engine_profile = value[2]
                self.amber_fields, self.amber_waters, self.force_field_source = value[3:]
                self.refresh_force_fields()
                if self.project is None and self.system in LIGAND_MODES and self.amber_fields:
                    selection = self.variables["force_field"]
                    if selection.get() not in self.amber_fields:
                        selection.set(force_field_label("amber14sb_parmbsc1") if "amber14sb_parmbsc1" in self.amber_fields.values()
                                      else next(iter(self.amber_fields)))
                self.refresh_water_models()
                if self.system in LIGAND_MODES and self.help_key == "force_field":
                    self.show_parameter_help(self.help_key)
                self.schedule_estimates()
            elif kind == "engine_ready" and self.busy:
                self.engine_profile = value
                self.running_engine_version = value[0]
                self.engine_label.set(f"GROMACS {value[0]} · 本地引擎")
                self.schedule_estimates()
            elif kind == "hardware":
                self.hardware = value
                self.schedule_estimates()
            elif kind == "box":
                key, volumes = value
                if key == self.box_request:
                    self.box_result = volumes
                    self.schedule_estimates()
            elif kind == "state":
                if value["settings"]["gmx"] != self.variables["gmx"].get():
                    self.variables["gmx"].set(value["settings"]["gmx"])
                self.update_status(value)
                if value.get("production_extension") and value["state"] == "paused":
                    self.refresh_mdp_summary()
                    md = value["phases"]["md"]
                    if not md.get("done"):
                        self.completed_steps["md"] = md.get("completed_steps", 0)
            elif kind == "phase":
                self.phase = value
                self.substep = None
                self.show_stage(value)
                self.progress.set(0)
                self.percent.set("—")
                self.update_status(read_project(self.project))
            elif kind == "substep":
                self.substep = value
                self.show_stage(self.phase)
            elif kind == "step":
                self.progress.set(value)
                self.percent.set(f"{value}%")
            elif kind == "speed":
                phase, completed, rate = value
                self.rates[phase], self.completed_steps[phase] = rate, completed
                self.schedule_estimates()
            elif kind == "pause_status":
                self.status.set(value)
            elif kind == "failure":
                self.status.set(value.splitlines()[0])
                lines.append(value)
            elif kind == "fel_step":
                window, step = value
                if window.winfo_exists():
                    window.show_step(*step)
            elif kind == "fel_result":
                window, directory, result = value
                if window.winfo_exists():
                    window.show_result(directory, result)
            elif kind == "animation_result":
                window, directory, result = value
                if window.winfo_exists():
                    window.show_result(directory, result)
            elif kind == "mmpbsa_result":
                window, directory, result = value
                if window.winfo_exists():
                    if directory:
                        window.show_result(directory, result)
                    else:
                        window.running = False
                        window.input_choice.configure(state="readonly")
                        window.status.set(result["error"])
                        window.refresh()
            elif kind == "finished":
                self.busy = False
                self.analysis_only = False
                if self.running_engine_version is None:
                    self.schedule_engine_check()
                latest = (read_project(self.project) if self.project
                          else {"state": "ready", "message": "等待运行", "phases": {}})
                self.update_status(latest)
                if value:
                    self.status.set(value.splitlines()[0])
                self.refresh_mdp_summary()
                if self.details_open():
                    self.details_window.editor.refresh()
                    self.details_window.refresh()
                if self.close_after_pause and latest["state"] in {"paused", "complete"}:
                    self.root.destroy()
                    return
                self.close_after_pause = False
        if lines:
            self.log.configure(state="normal")
            self.log.insert("end", "\n".join(lines) + "\n")
            if int(self.log.index("end-1c").split(".")[0]) > 2600:
                self.log.delete("1.0", "end-1900l")
            self.log.configure(state="disabled")
            self.log.see("end")
        self.hardware_monitor.tick(self.busy)
        self.root.after(100, self.poll)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--run":
        Workflow(Path(sys.argv[2]), lambda kind, value: print(value) if kind == "log" else None).run()
    else:
        enable_system_dpi()
        root = tk.Tk()
        Workbench(root)
        root.mainloop()
