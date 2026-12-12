import ntpath
import re
import subprocess
import tkinter as tk
from functools import lru_cache
from pathlib import Path
from tkinter import messagebox, ttk

from custom_analysis import KEY as CUSTOM_ANALYSIS_KEY
from command_parameters import (NON_GROMACS, apply_edit, arguments_by_flag, parse_edit, validate_mdrun_device,
                                windows_arguments)
from parameter_help import FORCE_FIELDS, WATER_MODELS
from receptor_ions import ION_MODE, LIGAND_MODES, STRUCTURAL_ION_GROUP
from run_commands import (ANALYSIS_FIELDS, EDITABLE_FIELDS, TOOL_HELP, Step, analysis_window, phase_locked,
                          read_commands, setup_steps, simulation_steps, threads_locked, trajectory_steps)
from trajectory_analysis import (CHAIN_GROUPS, COMPLEX_CHAIN_GROUPS, COMPLEX_OPTIONS, ENERGY_TERMS,
                                 LEGACY_CHAIN_GROUPS, OPTIONS, PROTEIN_AB_GROUP, normalize_analysis_input)
from workflow import PHASES, PHASE_DIRECTORIES, Settings, read_project, save_run_parameters


VIEWS = ("运行前预览", "实际执行记录", "旧日志命令")


def short_engine_command(command, engine=""):
    first_argument = re.match(r'"[^"]+"|\S+', command)
    if not first_argument:
        return command
    executable = first_argument[0].strip('"')
    name = ntpath.splitext(ntpath.basename(executable))[0]
    if name.casefold() in {"gmx", "gmx_mpi"}:
        name = name.casefold()
    elif not engine or ntpath.normcase(executable) != ntpath.normcase(engine):
        return command
    # Keep the recorded argument text and its Windows quoting intact.
    return subprocess.list2cmdline([name]) + command[first_argument.end():]


def powershell_input_command(command, stdin):
    executable, *arguments = windows_arguments(command)
    if not stdin.strip() or "\x00" in stdin:
        raise ValueError("请先填写有效的交互输入。")

    def literal(value):
        return "'" + value.replace("'", "''") + "'"

    def shell_argument(value):
        return value if re.fullmatch(r"[-\w./\\:]+", value) else literal(value)

    prefix = "" if re.fullmatch(r"[-\w.]+", executable) else "& "
    input_lines = ", ".join(literal(line) for line in stdin.splitlines())
    legacy = any('"' in value for value in arguments)
    if legacy:
        # Preserve quoted arguments when copying older execution records.
        arguments = [value.replace('"', '\\"') for value in arguments]
    invocation = " ".join(shell_argument(value) for value in (executable, *arguments))
    pipeline = f"{input_lines} | {prefix}{invocation}"
    if legacy:
        return f"& {{ $PSNativeCommandArgumentPassing = 'Legacy'; {pipeline} }}"
    return pipeline


@lru_cache(maxsize=6)
def index_atom_counts(path, modified_ns, size):
    counts = {}
    name = None
    with path.open(encoding="utf-8-sig") as stream:
        for raw in stream:
            line = raw.partition(";")[0].strip()
            if line.startswith("[") and line.endswith("]"):
                name = line[1:-1].strip()
                counts.setdefault(name, 0)
            elif name is not None:
                counts[name] += len(line.split())
    return counts


class RunScriptsPanel(ttk.Frame):
    def __init__(self, parent, workbench):
        super().__init__(parent, padding=8)
        self.workbench = workbench
        self.pending = {}
        self.command_drafts = {}
        self.resets = set()
        self.editing = None
        self.loading_editor = False
        self.values = {}
        self.steps = {}
        self.records = {}
        self.fields = {}
        self.baseline = {}
        self.rendered_field_step = None
        self.data = {}
        self.phase = "setup"
        self.mode = "protein"

        top = ttk.Frame(self)
        top.pack(fill="x", pady=(0, 8))
        ttk.Label(top, text="运行阶段").pack(side="left")
        self.phase_choice = ttk.Combobox(top, values=tuple(PHASES.values()), width=15, state="readonly")
        self.phase_choice.current(0)
        self.phase_choice.pack(side="left", padx=6)
        self.view = ttk.Combobox(top, values=VIEWS, width=15, state="readonly")
        self.view.current(0)
        self.view.pack(side="left", padx=(2, 6))
        for choice in (self.phase_choice, self.view):
            choice.bind("<<ComboboxSelected>>", lambda _event: self.refresh())
        ttk.Button(top, text="刷新", command=self.refresh).pack(side="left")
        self.status = ttk.Label(top, style="Muted.TLabel")
        self.status.pack(side="right")

        columns = ttk.Panedwindow(self, orient="horizontal")
        columns.pack(fill="both", expand=True)
        navigation = ttk.Frame(columns, padding=(0, 0, 6, 0))
        self.tree = ttk.Treeview(navigation, show="tree", selectmode="browse", height=10)
        self.tree.column("#0", width=186, minwidth=90)
        self.tree.pack(side="left", fill="both", expand=True)
        scrollbar = ttk.Scrollbar(navigation, orient="vertical", command=self.tree.yview)
        scrollbar.pack(side="left", fill="y")
        self.tree.configure(yscrollcommand=scrollbar.set)
        self.tree.bind("<<TreeviewSelect>>", self.show_step)
        columns.add(navigation, weight=1)

        middle = ttk.Frame(columns, padding=(6, 0))
        ttk.Label(middle, text="命令", style="Heading.TLabel").pack(anchor="w", pady=(0, 4))
        self.command_text = self.text_box(middle, 39)
        self.parameters = ttk.Frame(middle)
        self.parameters.pack(fill="x", pady=(8, 0))
        self.parameters.columnconfigure(1, weight=1)
        self.editor = ttk.Frame(middle, padding=(0, 4))
        self.editor.columnconfigure(0, weight=1)
        self.command_value = tk.StringVar(self)
        self.command_entry = ttk.Entry(self.editor, textvariable=self.command_value)
        self.command_entry.grid(row=0, column=0, columnspan=2, sticky="ew")
        ttk.Label(self.editor, text="输入输出、程序及步骤衔接由工作台管理。", style="Muted.TLabel").grid(
            row=1, column=0, columnspan=2, sticky="w", pady=(3, 0))
        self.stdin_label = ttk.Label(self.editor, text="交互输入 · 每个选择单独一行")
        self.stdin_label.grid(row=2, column=0, sticky="w", pady=(4, 0))
        self.stdin_editor = tk.Text(self.editor, height=3, width=36, wrap="word")
        self.stdin_editor.grid(row=3, column=0, sticky="ew")
        self.stdin_scrollbar = ttk.Scrollbar(self.editor, orient="vertical", command=self.stdin_editor.yview)
        self.stdin_scrollbar.grid(row=3, column=1, sticky="ns")
        self.stdin_editor.configure(yscrollcommand=self.stdin_scrollbar.set)
        self.stdin_editor.bind("<<Modified>>", self.input_edited)
        self.command_value.trace_add("write", self.capture_edit)
        columns.add(middle, weight=3)

        right = ttk.Frame(columns, padding=(6, 0, 0, 0))
        ttk.Label(right, text="步骤说明", style="Heading.TLabel").pack(anchor="w", pady=(0, 4))
        self.help = self.text_box(right, 27)
        self.help.tag_configure("heading", font=("Microsoft YaHei UI", 10, "bold"), foreground="#087179")
        columns.add(right, weight=2)

        buttons = ttk.Frame(self)
        buttons.pack(side="bottom", fill="x", pady=(8, 0), before=columns)
        self.save_button = ttk.Button(buttons, text="保存修改", style="Primary.TButton", command=self.save)
        self.save_button.pack(side="right")
        self.reset_button = ttk.Button(buttons, text="恢复默认", command=self.restore)
        self.reset_button.pack(side="right", padx=(0, 6))
        self.copy_button = ttk.Button(buttons, text="复制命令", command=self.copy_command)
        self.copy_button.pack(side="right", padx=(0, 6))
        self.edit_button = ttk.Button(buttons, text="编辑命令…", command=self.open_editor)
        self.edit_button.pack(side="right", padx=(0, 6))
        self.command_line = ""
        self.command_input = None

    @staticmethod
    def text_box(parent, width):
        frame = ttk.Frame(parent)
        frame.pack(fill="both", expand=True)
        output = tk.Text(frame, wrap="word", height=8, width=width, padx=7, pady=6,
                         state="disabled", font=("Microsoft YaHei UI", 10), background="white")
        output.pack(side="left", fill="both", expand=True)
        bar = ttk.Scrollbar(frame, orient="vertical", command=output.yview)
        bar.pack(side="left", fill="y")
        output.configure(yscrollcommand=bar.set)
        return output

    @staticmethod
    def set_text(widget, content):
        if widget.get("1.0", "end-1c") == content:
            return
        widget.configure(state="normal")
        widget.delete("1.0", "end")
        widget.insert("1.0", content)
        widget.configure(state="disabled")

    def has_unsaved(self):
        return bool(self.pending or self.command_drafts or self.resets)

    def refresh(self):
        phase_index = self.phase_choice.current()
        self.phase = tuple(PHASES)[phase_index]
        project = self.workbench.project
        try:
            self.data = read_project(project) if project else {}
            self.mode = self.data.get("settings", {}).get("mode", self.workbench.system)
            settings = self.data["settings"] if project else self.workbench.run_script_settings()
            window = self.data.get("trajectory_window", {}) if project else self.workbench.draft_trajectory_window
            self.values = {**settings, **window}
            selected = self.tree.selection()
            self.steps = self.preview(settings, window)
            self.records = self.history()
            items = ([(step.key, step.title) for step in self.steps.values()] if self.view.current() == 0 else
                     [(key, record.get("title") or record["command"]) for key, record in self.records.items()])
            if [(key, self.tree.item(key, "text")) for key in self.tree.get_children()] != items:
                self.tree.delete(*self.tree.get_children())
                for key, title in items:
                    self.tree.insert("", "end", iid=key, text=title)
                if items:
                    self.tree.selection_set(selected[0] if selected and self.tree.exists(selected[0]) else items[0][0])
            self.update_buttons()
        except (OSError, ValueError, KeyError, TypeError) as error:
            self.steps = {}
            self.records = {}
            self.tree.delete(*self.tree.get_children())
            self.status.configure(text=str(error))
        self.show_step()

    def preview(self, settings, window):
        if self.view.current() != 0:
            return {}
        settings = {**settings, **self.pending}
        ligand = self.mode not in {"protein", "prepared"}
        if self.phase == "setup":
            route = self.workbench.ligand_parameters.route
            topology = self.data.get("topology", "merge_topol.top" if ligand else "topol.top")
            options = self.data.get("ligand_parameters", {}) or self.workbench.ligand_parameters.drafts.get(route, {})
            steps = setup_steps({**settings, "cofactor_kind": options.get("kind", "atp")}, self.mode, route, topology,
                                options.get("charge"))
        elif self.phase == "analysis":
            options = COMPLEX_OPTIONS if ligand else OPTIONS
            analysis = self.workbench.analysis_panel.settings()
            pending_window = {**window, **{key: value for key, value in self.pending.items() if key in ANALYSIS_FIELDS}}
            try:
                pending_window = analysis_window(pending_window)
            except ValueError:
                pending_window = window
            steps = trajectory_steps(ligand, options, analysis["selection"], ENERGY_TERMS, pending_window,
                                     analysis["index"]["mode"], filter_edited=bool(self.saved_edit("filter")),
                                     custom_enabled=bool(self.saved_edit(CUSTOM_ANALYSIS_KEY)))
        else:
            project = self.workbench.project
            em_folder = self.data.get("phases", {}).get("em", {}).get("folder")
            rebuild_index = bool(project and self.phase == "nvt" and em_folder
                                 and not (project / em_folder / "index.ndx").is_file())
            steps = simulation_steps(self.phase, settings, ligand, self.workbench.active_em(),
                                     rebuild_index=rebuild_index)
            entry = self.data.get("phases", {}).get(self.phase, {})
            if (project and self.phase in {"nvt", "npt", "md"} and not entry.get("done")
                    and phase_locked(project, self.data, self.phase)):
                run = steps[-1]
                steps = [Step(run.key, "从检查点续跑", run.tool,
                              "读取已有检查点，继续使用原 TPR，并在 GROMACS 核对输出文件后追加结果。",
                              (*run.arguments, "-cpi", "〈可读取的检查点〉", "-append"), run.fields)]
        return {step.key: step for step in steps}

    def history(self):
        project = self.workbench.project
        if not project or self.view.current() == 0:
            return {}
        if self.view.current() == 2:
            path = project / "workflow.log"
            if not path.is_file():
                return {}
            with path.open(encoding="utf-8", errors="replace") as stream:
                records = [{"command": line[2:].rstrip(), "title": f"日志第 {number} 行", "legacy": True}
                           for number, line in enumerate(stream, 1) if line.startswith("$ ")]
        else:
            base = PHASE_DIRECTORIES[self.phase]
            dirs = sorted(path for path in project.iterdir() if path.is_dir()
                          and re.fullmatch(rf"{re.escape(base)}(?:-[0-9]+)?", path.name))
            folder = self.data.get("phases", {}).get(self.phase, {}).get("folder")
            if folder and Path(folder).name == folder and (project / folder).is_dir() and project / folder not in dirs:
                dirs.append(project / folder)
            records = []
            for directory in dirs:
                for record in read_commands(directory / "commands.jsonl"):
                    label = record.get("title") or record.get("tool") or "运行命令"
                    records.append({**record, "title": f"{directory.name} · {label}", "stage_folder": directory.name})
        return {f"record-{number}": record for number, record in enumerate(records)}

    def can_edit(self, keys):
        project = self.workbench.project
        if self.workbench.busy:
            return False
        if self.phase == "analysis":
            return True
        if keys == ("threads",) and project and threads_locked(project, self.data):
            return False
        return not project or not phase_locked(project, self.data, self.phase)

    def show_step(self, _event=None):
        selection = self.tree.selection()
        key = selection[0] if selection else ""
        step = self.steps.get(key)
        record = self.records.get(key)
        if self.editing and self.editing[0] != (self.phase, key):
            self.close_editor()
        editable = bool(step and step.key != "box-reference"
                        and (step.arguments or step.key == CUSTOM_ANALYSIS_KEY) and self.can_edit(()))
        self.edit_button.configure(state="normal" if editable else "disabled")
        if not editable:
            self.close_editor()
        self.render_fields(step)
        if step:
            if draft := self.command_drafts.get((self.phase, step.key)):
                self.sync_fields(step, draft[-2])
            self.show_preview(step)
        elif record:
            self.show_record(record)
        else:
            self.command_line = ""
            self.command_input = None
            self.set_text(self.command_text, "这一阶段没有可显示的命令。"
                          if self.view.current() == 0 else "暂无记录。旧项目可切换到「旧日志命令」。")
            self.set_text(self.help, "")
        self.update_buttons()

    def update_buttons(self):
        dirty = self.has_unsaved()
        self.status.configure(text="未保存的修改" if dirty else "")
        self.save_button.configure(state="normal" if dirty and not self.workbench.busy else "disabled")
        selection = self.tree.selection()
        custom = bool(selection and selection[0] == CUSTOM_ANALYSIS_KEY)
        self.reset_button.configure(state="disabled" if custom else self.edit_button.cget("state"))

    def saved_edit(self, key):
        data = self.data.get("command_edits", {}) if self.workbench.project else self.workbench.draft_command_edits
        return {} if (self.phase, key) in self.resets else data.get(self.phase, {}).get(key, {})

    def format_step(self, step, *, original=False):
        engine = self.values.get("gmx") or "gmx.exe"
        launcher = () if step.tool in NON_GROMACS else (engine,)
        edit = {} if original else self.saved_edit(step.key)
        arguments, stdin = apply_edit(step.arguments[1:], step.stdin, edit, tool=step.tool)
        if self.phase == "analysis":
            stdin = normalize_analysis_input(step.tool, stdin, ligand=self.mode in LIGAND_MODES)
        command = short_engine_command(subprocess.list2cmdline([*launcher, step.tool, *arguments]), engine)
        return command, stdin

    def open_editor(self):
        selected = self.tree.selection()
        if not selected or self.edit_button.instate(("disabled",)):
            return
        step = self.steps[selected[0]]
        if step.key == CUSTOM_ANALYSIS_KEY:
            self.workbench.edit_custom_analysis(parent=self.winfo_toplevel())
            return
        key = (self.phase, step.key)
        engine = self.values.get("gmx") or "gmx.exe"
        baseline, default_input = self.format_step(step, original=True)
        command, stdin = self.format_step(step)
        if draft := self.command_drafts.get(key):
            _, step, engine, baseline, default_input, command, stdin = draft
        self.editing = (key, step, engine, baseline, default_input)
        self.loading_editor = True
        self.command_value.set(command)
        self.stdin_editor.delete("1.0", "end")
        self.stdin_editor.insert("1.0", stdin[:-1] if stdin.endswith("\n") else stdin)
        self.stdin_editor.edit_modified(False)
        self.loading_editor = False
        if step.stdin or step.tool == "pdb2gmx":
            self.stdin_editor.configure(height=min(6, max(3, len(stdin.splitlines()))))
            self.stdin_label.grid()
            self.stdin_editor.grid()
            self.stdin_scrollbar.grid()
        else:
            self.stdin_label.grid_remove()
            self.stdin_editor.grid_remove()
            self.stdin_scrollbar.grid_remove()
        self.editor.pack(fill="x", before=self.parameters)
        self.command_entry.focus_set()

    def close_editor(self):
        self.editing = None
        self.editor.pack_forget()

    def input_edited(self, _event):
        if self.stdin_editor.edit_modified():
            self.stdin_editor.edit_modified(False)
            self.capture_edit()

    def capture_edit(self, *_args):
        if self.loading_editor or not self.editing:
            return
        key, step, _, _, _ = self.editing
        value = self.command_value.get().strip()
        stdin = self.stdin_editor.get("1.0", "end-1c")
        if stdin:
            stdin += "\n"
        self.command_drafts[key] = (*self.editing, value, stdin)
        self.sync_fields(step, value)
        self.show_preview(step)
        self.update_buttons()

    def sync_fields(self, step, command):
        if not step.fields:
            return
        try:
            prefix = 1 if step.tool in NON_GROMACS else 2
            _, options = arguments_by_flag(windows_arguments(command)[prefix:])
        except ValueError:
            return
        self.loading_editor = True
        try:
            for name in step.fields:
                if name in self.fields:
                    self.fields[name].set(" ".join(options.get(EDITABLE_FIELDS[name][1], ())))
        finally:
            self.loading_editor = False

    @staticmethod
    def visible_fields(step):
        return ("stride",) if step and step.key == "hbond_solvent" else step.fields if step else ()

    def render_fields(self, step):
        keys = self.visible_fields(step)
        enabled = bool(keys and self.can_edit(keys))
        signature = (self.phase, step.key if step else "", enabled,
                     tuple(str(self.values.get(key, "")) for key in keys))
        if signature != self.rendered_field_step:
            self.rendered_field_step = signature
            for widget in self.parameters.winfo_children():
                widget.destroy()
            self.fields.clear()
            self.baseline.clear()
            for row, key in enumerate(keys):
                label, _, _ = EDITABLE_FIELDS[key]
                raw = str(self.values.get(key, ""))
                self.baseline[key] = raw
                value = tk.StringVar(self, value=self.pending.get(key, raw))
                self.fields[key] = value
                ttk.Label(self.parameters, text=label).grid(row=row, column=0, sticky="w", padx=(0, 6), pady=2)
                field = ttk.Entry(self.parameters, textvariable=value, state="normal" if enabled else "disabled")
                field.grid(row=row, column=1, sticky="ew", pady=2)
                field.bind("<FocusIn>", lambda _event, k=key, s=step: self.show_preview(s, k))
                value.trace_add("write", lambda *_args, k=key: self.edit(k))
        self.save_button.configure(state="normal" if self.has_unsaved() and not self.workbench.busy else "disabled")

    def edit(self, key):
        if self.loading_editor:
            return
        value = self.fields[key].get().strip()
        if value == self.baseline[key]:
            self.pending.pop(key, None)
        else:
            self.pending[key] = value
        self.update_buttons()
        selected = self.tree.selection()
        if selected:
            self.steps = self.preview(self.values, self.data.get("trajectory_window", {})
                                      if self.workbench.project else self.workbench.draft_trajectory_window)
            step = self.steps[selected[0]]
            command_key = (self.phase, step.key)
            if self.editing and self.editing[0] == command_key:
                try:
                    arguments = windows_arguments(self.command_value.get())
                    prefix = 1 if step.tool in NON_GROMACS else 2
                    flag = EDITABLE_FIELDS[key][1]
                    arguments, _ = apply_edit(arguments[prefix:], "", {"options": {flag: [value] if value else None}})
                    self.command_value.set(subprocess.list2cmdline(windows_arguments(self.command_value.get())[:prefix] + arguments))
                except ValueError:
                    pass
            elif draft := self.command_drafts.get(command_key):
                try:
                    *context, text, stdin = draft
                    prefix = 1 if step.tool in NON_GROMACS else 2
                    command = windows_arguments(text)
                    flag = EDITABLE_FIELDS[key][1]
                    arguments, _ = apply_edit(command[prefix:], "", {"options": {flag: [value] if value else None}})
                    self.command_drafts[command_key] = (*context, subprocess.list2cmdline(command[:prefix] + arguments), stdin)
                except ValueError:
                    pass
            self.show_preview(step, key)

    def analysis_index_help(self, folder=None):
        project = self.workbench.project
        if folder is None:
            folder = self.data.get("phases", {}).get("analysis", {}).get("folder")
        directory = project / folder if project and folder and Path(folder).name == folder else None
        ligand = self.mode in LIGAND_MODES
        panel = self.workbench.analysis_panel
        groups = {"System": "全体系", "Protein": "全蛋白", "Backbone": "蛋白主链", "Water": "水分子"}
        chain_groups = COMPLEX_CHAIN_GROUPS if ligand else CHAIN_GROUPS
        chain_descriptions = {name: f"{scope.upper()} 链蛋白" for scope, name in chain_groups.items()}
        chain_descriptions[PROTEIN_AB_GROUP] = "A、B 链并集"
        groups.update(chain_descriptions)
        if ligand:
            groups.update({"MOL": "配体", "MOL_Heavy": "配体重原子，用于配体 RMSF",
                           "SOLU": "完整溶质，含蛋白、配体和保留的结构离子",
                           "SOLV": "水与游离离子"})
            if self.mode == ION_MODE:
                groups[STRUCTURAL_ION_GROUP] = "保留的结构离子"

        files = [("index.ndx", "按生产 TPR 的全体系原子编号分组。")]
        if not ligand and ("protein-md" in self.steps or directory and (directory / "protein-index.ndx").is_file()):
            files.append(("protein-index.ndx", "按拟合后的仅蛋白轨迹重新编号，供蛋白结构分析使用。"))
        sections = []
        for filename, purpose in files:
            path = directory / filename if directory else None
            try:
                metadata = path.stat() if path else None
                counts = index_atom_counts(path, metadata.st_mtime_ns, metadata.st_size) if metadata else None
            except (OSError, UnicodeError):
                counts = None
            if counts is not None:
                lines = [f"{folder} · 实际分组与原子数"]
                for name, number in counts.items():
                    manual = name.startswith("Analysis_")
                    base = name.removeprefix("Analysis_")
                    purpose_of_group = groups.get(LEGACY_CHAIN_GROUPS.get(base, base))
                    if purpose_of_group:
                        prefix = "手动分析组 · " if manual else ""
                        lines.append(f"{name} · {prefix}{purpose_of_group} · {number:,} 个原子")
                if len(lines) == 1:
                    lines.append("索引中尚无可显示的分组。")
            else:
                expected = groups.copy()
                if filename == "protein-index.ndx":
                    expected.update(System="拟合轨迹保留的所有蛋白原子")
                    expected.pop("Water")
                if panel.single_chain and not ligand:
                    for name in chain_descriptions:
                        expected.pop(name)
                if ligand and panel.chains:
                    if len(panel.chains) < 3:
                        expected.pop(COMPLEX_CHAIN_GROUPS["c"])
                    if len(panel.chains) == 1:
                        expected.pop(COMPLEX_CHAIN_GROUPS["b"])
                        expected.pop(PROTEIN_AB_GROUP)
                lines = ["生成后显示实际分组和原子数。"]
                lines.extend(f"{name} · {description}" for name, description in expected.items())
                if ligand:
                    lines.append("手动选区的组名以 Analysis_ 开头。")
            sections.append((filename, "\n".join([purpose, *lines])))
        return sections

    def show_preview(self, step, focused=None):
        draft = self.command_drafts.get((self.phase, step.key))
        if step.key == CUSTOM_ANALYSIS_KEY:
            saved = self.saved_edit(step.key)
            command, stdin = saved.get("command", ""), saved.get("stdin", "")
        else:
            command, stdin = draft[-2:] if draft else self.format_step(step) if step.arguments else ("", "")
        self.command_line = command
        self.command_input = stdin if self.phase == "analysis" and (step.stdin or stdin) else None
        name = PHASE_DIRECTORIES[self.phase]
        command = self.command_line or ("未设置命令，运行时自动跳过。" if step.key == CUSTOM_ANALYSIS_KEY
                                        else "此步骤当前由工作台管理或未启用。")
        lines = [f"{name}\n\n{command}"]
        if step.tool == "mdrun" and self.values.get("device") == "cpu":
            lines.append("进程环境  GMX_DISABLE_GPU_DETECTION=1")
        if (stdin or self.command_input is not None) and self.command_line:
            lines.append(f"交互输入\n{stdin.rstrip() or '（待填写）'}")
        elif self.phase == "analysis":
            lines.append("无需交互输入")
        self.set_text(self.command_text, "\n\n".join(lines))
        sections = [("用途", step.description)]
        if self.phase == "analysis" and step.key == "index":
            sections.extend(self.analysis_index_help())
        if (step.key == "filter" and not draft and not self.saved_edit(step.key)
                and not any(str(self.pending.get(key, self.values.get(key, ""))) for key in ANALYSIS_FIELDS)):
            sections.append(("运行条件", "当前会使用完整轨迹。可编辑并保存这条命令以启用截取。"))
        if step.arguments and step.key != "box-reference":
            sections.append(("命令编辑", "可调整执行参数。〈…〉是实际运行时由工作台填入的文件或计算值。"
                             if self.can_edit(()) else "本阶段已完成、正在运行或已有待续跑检查点。"))
        if self.visible_fields(step):
            keys = (focused,) if focused else self.visible_fields(step)
            sections.append(("参数含义", "\n\n".join(f"{EDITABLE_FIELDS[key][1]}  {EDITABLE_FIELDS[key][2]}" for key in keys)))
            if not self.can_edit(step.fields):
                sections.append(("编辑状态", "该步骤或参数当前处于只读状态。"))
        self.show_help(sections)

    def show_record(self, record):
        self.command_line = short_engine_command(record["command"], self.values.get("gmx") or "")
        tool = record.get("tool", "")
        stdin = record.get("stdin", "")
        self.command_input = (stdin or None) if self.phase == "analysis" else None
        directory = record.get("directory")
        folder = record.get("stage_folder")
        lines = [f"{folder}\n\n{self.command_line}" if folder else self.command_line]
        if record.get("environment", {}).get("GMX_DISABLE_GPU_DETECTION") == "1":
            lines.append("进程环境  GMX_DISABLE_GPU_DETECTION=1")
        if stdin:
            lines.append(f"交互输入\n{stdin.rstrip()}")
        elif self.phase == "analysis" and tool == "rama":
            lines.append("无需交互输入")
        self.set_text(self.command_text, "\n\n".join(lines))
        sections = [("用途", TOOL_HELP.get(tool, "这是日志中记录的实际调用。"))]
        if self.phase == "analysis" and tool == "make_ndx" and folder and "-o index.ndx" in self.command_line:
            sections.extend(self.analysis_index_help(folder))
        if record.get("legacy"):
            sections.append(("记录来源", "命令按旧版工作流日志的顺序列出。"))
        scripts = {"tleap": "leap.in", "python": "convert.py"}
        if tool in scripts and self.workbench.project and directory:
            try:
                path = (Path(directory) / scripts[tool]).resolve()
                path.relative_to(self.workbench.project.resolve())
                if path.is_file():
                    with path.open(encoding="utf-8", errors="replace") as stream:
                        lines.append(f"生成的辅助脚本  {path.name}\n{stream.read(16000)}")
                    self.set_text(self.command_text, "\n\n".join(lines))
            except (OSError, ValueError):
                pass
        self.show_help(sections)

    def show_help(self, sections):
        plain_text = "".join(f"{title}\n{description}\n\n" for title, description in sections)
        if self.help.get("1.0", "end-1c") == plain_text:
            return
        self.help.configure(state="normal")
        self.help.delete("1.0", "end")
        for title, description in sections:
            self.help.insert("end", title, "heading")
            self.help.insert("end", f"\n{description}\n\n")
        self.help.configure(state="disabled")

    def copy_command(self):
        if not self.command_line:
            return
        command = self.command_line
        if self.command_input is not None:
            try:
                command = powershell_input_command(command, self.command_input)
            except ValueError as error:
                messagebox.showerror("无法复制命令", str(error), parent=self)
                return
        self.clipboard_clear()
        self.clipboard_append(command)

    def restore(self):
        selection = self.tree.selection()
        if not selection or self.reset_button.instate(("disabled",)):
            return
        step = self.steps[selection[0]]
        key = (self.phase, step.key)
        self.command_drafts.pop(key, None)
        if self.saved_edit(step.key):
            self.resets.add(key)
        self.close_editor()
        defaults = Settings("", "")
        if self.can_edit(step.fields):
            tutorial_defaults = {"salt": 0, "force_field": "oplsaa", "water": "spce"}
            for name, field in self.fields.items():
                value = "" if name in ANALYSIS_FIELDS else getattr(defaults, name)
                if self.workbench.preset == "lysozyme-2018":
                    value = tutorial_defaults.get(name, value)
                field.set(str(value))
        self.show_step()

    def collect_command_edits(self):
        edits = dict.fromkeys(self.resets, None)
        updates = {}
        for location, step, engine, baseline, default_input, command, stdin in self.command_drafts.values():
            try:
                original = windows_arguments(baseline)
                changed = windows_arguments(command)
                prefix = 1 if step.tool in NON_GROMACS else 2
                if original[:prefix] != changed[:prefix]:
                    raise ValueError("请保留程序名和子命令。")
                fields = {EDITABLE_FIELDS[name][1]: name for name in step.fields}
                required = [flag for flag, name in fields.items() if name not in ANALYSIS_FIELDS]
                edit = parse_edit(engine, step.tool, step.key, original[prefix:], changed[prefix:],
                                  default_input, stdin, required, ligand=self.mode in LIGAND_MODES)
                options = edit.get("options", {})
                if step.tool == "mdrun":
                    validate_mdrun_device(self.values.get("device"), changed[prefix:], mdp_template=step.mdp_template)
                for flag, name in fields.items():
                    if flag not in options:
                        continue
                    values = options.pop(flag)
                    value = values[0] if values else ""
                    numeric = name not in {"force_field", "water"}
                    if name in updates and (float(updates[name]) != float(value) if numeric and value and updates[name]
                                            else updates[name] != value):
                        raise ValueError(f"{flag} 对应同一个项目设置，请在已编辑的各步骤填入一致的值。")
                    updates[name] = value
                if not options:
                    edit.pop("options", None)
                edits[location] = edit
            except (OSError, ValueError, subprocess.SubprocessError) as error:
                raise ValueError(f"{PHASES[location[0]]} · {step.title}：{error}") from error
        return edits, updates

    @staticmethod
    def typed_settings(updates):
        typed = {}
        for name, value in updates.items():
            if name in ANALYSIS_FIELDS:
                continue
            try:
                if name in {"force_field", "water"}:
                    if value not in (FORCE_FIELDS if name == "force_field" else WATER_MODELS).values():
                        raise ValueError
                    typed[name] = value
                else:
                    typed[name] = int(value) if name == "threads" else float(value)
            except ValueError:
                raise ValueError(f"请核对{EDITABLE_FIELDS[name][0]}的填写值。") from None
        return typed

    def save(self):
        if not self.has_unsaved() or self.workbench.busy:
            return
        try:
            project = self.workbench.project
            commands, shared = self.collect_command_edits()
            fields = {**self.pending, **shared}
            updates = self.typed_settings(fields)
            window = None
            if ANALYSIS_FIELDS.keys() & fields.keys():
                saved = self.data.get("trajectory_window", {}) if project else self.workbench.draft_trajectory_window
                window = analysis_window({**saved, **{key: value for key, value in fields.items()
                                                     if key in ANALYSIS_FIELDS}})
            if project:
                save_run_parameters(project, updates, window, commands)
            else:
                shared_settings = {key: self.values[key] for key in ("force_field", "water", "device")
                                   if key in self.values}
                Settings("运行脚本草稿", "", mode=self.mode, **{**shared_settings, **updates}).validate()
                if window is not None:
                    self.workbench.draft_trajectory_window = window
                for (phase, key), edit in commands.items():
                    existing = self.workbench.draft_command_edits.setdefault(phase, {})
                    if edit:
                        existing[key] = edit
                    else:
                        existing.pop(key, None)
            self.workbench.set_settings(updates)
        except (OSError, RuntimeError, ValueError) as error:
            messagebox.showerror("无法保存运行脚本", str(error), parent=self)
            return
        self.pending.clear()
        self.command_drafts.clear()
        self.resets.clear()
        self.close_editor()
        self.refresh()
        self.status.configure(text="修改已保存。")
