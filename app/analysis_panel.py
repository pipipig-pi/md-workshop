from pathlib import Path
import tkinter as tk
from tkinter import filedialog, font, ttk

from analysis_guide import GUIDES
from display import ScrollArea, configure_checkbuttons, pixels, size_window
from index_summary import index_rows
from pdb_input import pdb_chain_preview, pdb_chain_residues
from trajectory_analysis import (COMPLEX_OPTIONS, COMPLEX_OPTION_GROUPS, ENERGY_TERMS, OPTIONS,
                                 RMSF_SCOPE_VERSION, complex_option_applies, manual_bounds, selection_for)


INDEX_MODES = {"自动识别 A/B 链": "auto", "手动指定": "manual", "导入已有索引": "import"}
RANGE_TYPES = {"链内残基范围": "residue", "全体系原子范围": "atom"}
COMPLEX_RANGE_TYPES = {**RANGE_TYPES, "起始原子号＋原子数": "count"}
COMPLEX_INDEX_MODES = {"自动识别蛋白链和配体": "auto", "手动指定": "manual"}
OPTION_GROUPS = {
    "RMSD": ("rmsd_protein", "rmsd_a", "rmsd_b", "rmsd"),
    "RMSF": ("rmsf_protein", "rmsf_a", "rmsf_b", "rmsf"),
    "回旋半径（RG）": ("gyrate", "gyrate_a", "gyrate_b"),
    "SASA": ("sasa", "sasa_a", "sasa_b", "sasa_hydrophobic", "sasa_hydrophilic_a", "sasa_hydrophilic_b"),
}


class AnalysisPanel(ttk.Frame):
    def __init__(self, parent, save, run, mmpbsa, animation, fel, edit_custom):
        super().__init__(parent, padding=(13, 10))
        self.mode = tk.StringVar(self)
        self.index_path = tk.StringVar(self)
        self.preview = tk.StringVar(self)
        self.chains = {}
        self.chain_fields = {}
        self.ligand = False
        self.options = OPTIONS
        self.index_modes = INDEX_MODES
        self.choices = {}
        self.checks = {}
        self.option_groups = []
        self.custom = set()
        self.busy = False
        self.guide = None
        configure_checkbuttons(self)

        self.scroll_area = ScrollArea(self)
        self.canvas = self.scroll_area.canvas
        self.index_box = index = ttk.LabelFrame(self.scroll_area.content, text="分链索引", padding=(9, 6))
        index.pack(fill="x", pady=(0, 8))
        self.mode_input = ttk.Combobox(index, textvariable=self.mode, values=tuple(INDEX_MODES), width=19)
        self.mode_input.pack(anchor="w")
        self.mode_input.bind("<<ComboboxSelected>>", self.update_method)
        self.preview_label = ttk.Label(index, textvariable=self.preview, style="Muted.TLabel",
                                       wraplength=600, justify="left")
        self.preview_label.pack(anchor="w", pady=(3, 1))
        self.index_summary = ttk.Frame(index)
        self.index_summary.columnconfigure(0, weight=1)
        columns = ("group", "range", "composition", "count", "name")
        self.index_table = ttk.Treeview(self.index_summary, columns=columns, show="headings", selectmode="none")
        for column, title in zip(columns, ("分组", "原子编号", "残基或组成", "原子数", "索引组")):
            self.index_table.heading(column, text=title, anchor="w")
            self.index_table.column(column, anchor="e" if column == "count" else "w",
                                    stretch=column == "composition")
        self.index_table.grid(row=0, column=0, sticky="ew")
        self.index_table.bind("<MouseWheel>", self.scroll)
        self.index_bar = ttk.Scrollbar(self.index_summary, orient="horizontal", command=self.index_table.xview)
        self.index_table.configure(xscrollcommand=self.update_index_scrollbar)

        self.manual = ttk.Frame(index)
        self.manual.columnconfigure(2, weight=1)
        self.manual.columnconfigure(3, weight=1)
        self.manual_widgets = []
        for row, chain in enumerate(("a", "b", "c", "ligand")):
            kind = tk.StringVar(self)
            label = tk.StringVar(self)
            span = tk.StringVar(self)
            self.chain_fields[chain] = {"kind": kind, "chain": label, "range": span}
            caption = ttk.Label(self.manual, text="配体组" if chain == "ligand" else f"{chain.upper()} 组")
            caption.grid(row=row, column=0, sticky="w", padx=(0, 6), pady=3)
            picker = ttk.Combobox(self.manual, values=tuple(RANGE_TYPES), textvariable=kind, width=12)
            picker.grid(row=row, column=1, sticky="ew", padx=(0, 6))
            picker.bind("<<ComboboxSelected>>", self.update_method)
            chain_entry = ttk.Entry(self.manual, textvariable=label, width=9)
            chain_entry.grid(row=row, column=2, sticky="ew", padx=(0, 6))
            span_entry = ttk.Entry(self.manual, textvariable=span, width=13)
            span_entry.grid(row=row, column=3, sticky="ew")
            self.manual_widgets.append((chain, caption, picker, chain_entry, span_entry, kind))
            for variable in (label, span):
                variable.trace_add("write", self.update_range_hint)
        self.range_hint = tk.StringVar(self)
        ttk.Label(self.manual, textvariable=self.range_hint, style="Muted.TLabel", wraplength=580).grid(
            row=4, column=0, columnspan=4, sticky="w")

        self.import_row = ttk.Frame(index)
        self.index_entry = ttk.Entry(self.import_row, textvariable=self.index_path)
        self.index_entry.pack(side="left", fill="x", expand=True)
        self.index_button = ttk.Button(self.import_row, text="选择…", command=self.browse_index)
        self.index_button.pack(side="left", padx=(6, 0))

        footer = ttk.Frame(self)
        footer.pack(side="bottom", fill="x", pady=(8, 0))
        actions = ttk.Frame(footer)
        actions.pack(fill="x")
        actions.columnconfigure(0, weight=1)
        tools = ttk.Frame(actions)
        tools.grid(row=0, column=0, sticky="w")
        primary = ttk.Frame(actions)
        primary.grid(row=0, column=1, sticky="e")
        self.run_button = ttk.Button(primary, text="运行所选分析", command=run, style="Primary.TButton")
        self.run_button.pack(side="right", fill="y")
        self.save_button = ttk.Button(primary, text="保存分析设置", command=save)
        self.save_button.pack(side="right", fill="y", padx=(0, 6))
        ttk.Button(tools, text="分析说明", command=self.show_guide).pack(side="left", fill="y", padx=(0, 8))
        self.mmpbsa_button = ttk.Button(tools, text="MM/PBSA", command=mmpbsa, state="disabled")
        self.mmpbsa_button.pack(side="left", fill="y", padx=(0, 8))
        self.animation_button = ttk.Button(tools, text="导出轨迹动画…", command=animation, state="disabled")
        self.animation_button.pack(side="left", fill="y", padx=(0, 8))
        self.fel_button = ttk.Button(tools, text="自由能景观（FEL）", command=fel)
        self.fel_button.pack(side="left", fill="y")
        self.ready = tk.StringVar(self)
        self.ready_label = ttk.Label(footer, textvariable=self.ready, style="Muted.TLabel", justify="left")
        self.ready_label.pack(fill="x", pady=(5, 0))

        def arrange_actions(event):
            inline = event.width >= tools.winfo_reqwidth() + primary.winfo_reqwidth() + pixels(self, 8)
            if not inline and primary.grid_info()["row"] == 0:
                primary.grid(row=1, column=0, columnspan=2, sticky="e", pady=(6, 0))
            elif inline and primary.grid_info()["row"] == 1:
                primary.grid(row=0, column=1, columnspan=1, sticky="e", pady=0)
            self.ready_label.configure(wraplength=max(1, event.width))

        actions.bind("<Configure>", arrange_actions)

        self.scroll_area.pack(fill="both", expand=True)
        self.custom_status = tk.StringVar(self, "未设置")
        extra = ttk.Frame(self.scroll_area.content)
        extra.pack(fill="x", pady=(0, 8))
        self.custom_button = ttk.Button(extra, text="自定义分析命令…", command=edit_custom)
        self.custom_button.pack(side="left")
        ttk.Label(extra, textvariable=self.custom_status, style="Muted.TLabel").pack(side="left", padx=8)
        self.entries = ttk.Frame(self.scroll_area.content)
        self.entries.pack(fill="x")
        self.entries.bind("<MouseWheel>", self.scroll)
        self.set_system(False)

    def show_guide(self):
        if self.guide is not None and self.guide.winfo_exists():
            self.guide.lift()
            return
        window = self.guide = tk.Toplevel(self)
        window.title("分析说明")
        window.transient(self.winfo_toplevel())
        size_window(window, (640, 400), (390, 250), center_on=self.winfo_toplevel())
        frame = ttk.Frame(window, padding=14)
        frame.pack(fill="both", expand=True)
        category = ttk.Combobox(frame, values=[title for title, _ in GUIDES.values()], state="readonly", width=24)
        category.pack(anchor="w", pady=(0, 8))
        category.current(0)
        body = ttk.Frame(frame)
        body.pack(fill="both", expand=True)
        reader = tk.Text(body, wrap="word", relief="flat", padx=10, pady=10, spacing1=5, bg="#ffffff")
        reader.pack(side="left", fill="both", expand=True)
        scrollbar = ttk.Scrollbar(body, orient="vertical", command=reader.yview)
        scrollbar.pack(side="right", fill="y")
        reader.configure(yscrollcommand=scrollbar.set)

        def show(_event=None):
            title, paragraphs = tuple(GUIDES.values())[category.current()]
            reader.configure(state="normal")
            reader.delete("1.0", "end")
            reader.insert("end", title + "\n\n" + "\n\n".join(paragraphs))
            reader.configure(state="disabled")
            reader.yview_moveto(0)

        category.bind("<<ComboboxSelected>>", show)
        window.bind("<Escape>", lambda _event: window.destroy())
        show()

    def set_system(self, ligand):
        self.ligand = ligand
        self.options = COMPLEX_OPTIONS if ligand else OPTIONS
        self.index_modes = COMPLEX_INDEX_MODES if ligand else INDEX_MODES
        self.index_box.configure(text="分链及配体索引" if ligand else "分链索引")
        self.mode_input.configure(values=tuple(self.index_modes))
        for widget in self.entries.winfo_children():
            widget.destroy()
        self.choices = {name: tk.BooleanVar(self) for name in self.options}
        self.checks.clear()
        self.option_groups.clear()
        groups = dict(COMPLEX_OPTION_GROUPS if ligand else OPTION_GROUPS)
        if ligand:
            groups["SASA"] += tuple(key for key in self.options if key.startswith("sasa_hydro"))
        groups["氢键分析"] = tuple(key for key in ("hbond", "hbond_ab", "hbond_ligand", "hbond_solvent") if key in self.options)
        groups["距离分析"] = tuple(key for key in self.options if key.startswith("distance_"))
        groups["能量分析"] = tuple(ENERGY_TERMS)
        grouped = {key for keys in groups.values() for key in keys}
        groups["其他分析"] = tuple(key for key in self.options if key not in grouped)
        for heading, keys in groups.items():
            self.add_options(self.entries, heading, keys)
        self.chains = {}
        self.index_summary.pack_forget()
        self.load({})
        self.canvas.yview_moveto(0)

    def add_options(self, parent, heading, keys):
        group = ttk.LabelFrame(parent, text=heading, padding=(8, 4))
        group.pack(fill="x", pady=(0, 7))
        group.bind("<MouseWheel>", self.scroll)
        for column in (0, 1):
            group.columnconfigure(column, weight=1, uniform="analysis")
        self.option_groups.append(keys)
        for key in keys:
            item = self.options[key]
            checkbox = ttk.Checkbutton(group, text=item.title, variable=self.choices[key],
                                       style="Analysis.TCheckbutton",
                                       command=lambda option=key: self.custom.add(option))
            checkbox.bind("<MouseWheel>", self.scroll)
            self.checks[key] = checkbox

    def layout_options(self):
        show_c = self.ligand and len(self.chains) == 3
        show_full_ligand = self.ligand and (
            self.choices["rmsf_complex_ligand"].get()
            or self.index_modes.get(self.mode.get()) == "manual" and bool(self.chain_fields["ligand"]["range"].get().strip())
        )
        for keys in self.option_groups:
            position = 0
            for key in keys:
                if (self.ligand and not complex_option_applies(key, len(self.chains))
                        or self.ligand and self.c_option(key) and not show_c
                        or key == "rmsf_complex_ligand" and not show_full_ligand):
                    self.checks[key].grid_remove()
                    continue
                row, column = divmod(position, 2)
                self.checks[key].grid(row=row, column=column, sticky="w", padx=(0, 8), pady=2)
                position += 1

    @property
    def single_chain(self):
        return not self.ligand and len(self.chains) == 1

    @staticmethod
    def c_option(key):
        return key.endswith("_c") or key == "distance_c_ligand"

    def range_types(self, chain):
        if not self.ligand:
            return RANGE_TYPES
        return {label: kind for label, kind in COMPLEX_RANGE_TYPES.items() if chain != "ligand" or kind != "residue"}

    def update_range_hint(self, *_change):
        if not hasattr(self, "range_hint"):
            return
        note = "残基方式填链名或拓扑分子编号、链内残基范围。原子范围从 1 开始。"
        if self.ligand:
            note += " 留空的组按拓扑自动识别。"
            for chain, fields in self.chain_fields.items():
                kind = self.range_types(chain).get(fields["kind"].get())
                if kind in {"atom", "count"} and fields["range"].get():
                    if not self.show_range(chain):
                        continue
                    try:
                        lo, hi = manual_bounds({"kind": kind, "chain": fields["chain"].get(), "range": fields["range"].get()})
                    except ValueError:
                        continue
                    title = "配体" if chain == "ligand" else chain.upper()
                    note += f" {title} {lo}–{hi}（{hi - lo + 1} 个原子）。"
        self.range_hint.set(note)
        if self.ligand and self.option_groups:
            self.layout_options()

    def scroll(self, event):
        return self.scroll_area.scroll(event)

    def browse_index(self):
        path = filedialog.askopenfilename(parent=self, title="选择分链索引", filetypes=[("GROMACS 索引", "*.ndx")])
        if path:
            self.index_path.set(path)
            self.update_method()

    def load(self, config, *, saved=False):
        index = config.get("index", {})
        mode = index.get("mode", "auto")
        self.mode.set(next((label for label, value in self.index_modes.items() if value == mode), next(iter(self.index_modes))))
        self.index_path.set(index.get("path", ""))
        for chain, fields in self.chain_fields.items():
            values = index.get(chain, {})
            types = self.range_types(chain)
            fields["kind"].set(next((label for label, key in types.items() if key == values.get("kind")),
                                    next(iter(types))))
            fields["chain"].set(values.get("chain", chain.upper()))
            fields["range"].set(values.get("range", ""))
        selected = selection_for(config, self.options) if saved else tuple(self.options)
        for key, choice in self.choices.items():
            choice.set(key in selected)
        self.custom = set(self.options) if saved else set()
        self.update_method()

    def settings(self):
        if self.single_chain:
            return {"selection": [key for key, value in self.choices.items() if value.get() and not self.options[key].chain],
                    "index": {"mode": "auto"}}
        mode = self.index_modes[self.mode.get()]
        config = {"mode": mode}
        if mode == "import":
            config["path"] = self.index_path.get().strip()
        elif mode == "manual":
            config.update({chain: {"kind": self.range_types(chain)[fields["kind"].get()], "chain": fields["chain"].get().strip(),
                                  "range": fields["range"].get().strip()}
                           for chain, fields in self.chain_fields.items()
                           if self.show_range(chain)})
        result = {"selection": [key for key, value in self.choices.items() if value.get() and (
                      not self.ligand or complex_option_applies(key, len(self.chains)))], "index": config}
        if self.ligand:
            result["rmsf_scope_version"] = RMSF_SCOPE_VERSION
        return result

    def update_source(self, source, *, protein=None):
        self.chains = pdb_chain_residues(protein) if protein else pdb_chain_preview(Path(source))
        self.index_summary.pack_forget()
        self.update_method()

    def update_method(self, _event=None):
        mode = self.index_modes[self.mode.get()]
        self.manual.pack_forget()
        self.import_row.pack_forget()
        if not self.single_chain and mode == "manual":
            self.manual.pack(fill="x", pady=(3, 0))
        elif not self.single_chain and mode == "import":
            self.import_row.pack(fill="x", pady=(3, 0))
        if self.chains:
            summary = "，".join(f"{chain} 链 {min(ids)[0]}–{max(ids)[0]}（{len(ids)} 个残基）"
                               for chain, ids in self.chains.items())
            note = "单链蛋白，A/B 分析不可用。" if self.single_chain else "分析时按生产拓扑核对原子编号。"
            self.preview.set(f"输入蛋白 · {summary}。{note}")
        else:
            self.preview.set("选择 PDB 查看链标识。也可用拓扑链、原子范围或配套索引分组。")
        available = bool({"A", "B"} <= self.chains.keys() or mode == "manual"
                         or mode == "import" and self.index_path.get())
        self.layout_options()
        for key, option in self.options.items():
            if option.chain and self.single_chain:
                self.choices[key].set(False)
                self.custom.discard(key)
            elif not self.ligand and option.chain and key not in self.custom:
                self.choices[key].set(available)
        self.update_range_hint()
        self.refresh_controls()

    def update_index_scrollbar(self, first, last):
        self.index_bar.set(first, last)
        if float(first) > 0 or float(last) < 1:
            self.index_bar.grid(row=1, column=0, sticky="ew")
        else:
            self.index_bar.grid_remove()

    def show_index_rows(self, rows):
        items = self.index_table.get_children()
        if tuple(self.index_table.item(item, "values") for item in items) != rows:
            self.index_table.delete(*items)
            for row in rows:
                self.index_table.insert("", "end", values=row)
            columns = self.index_table["columns"]
            text = font.Font(root=self, font=ttk.Style(self).lookup("Treeview", "font") or "TkDefaultFont")
            for column, cells in zip(columns, zip(*rows)):
                width = max(map(text.measure, (*cells, self.index_table.heading(column, "text")))) + pixels(self, 20)
                self.index_table.column(column, width=width, minwidth=width)
            self.index_table.configure(height=len(rows))
            self.index_table.xview_moveto(0)
        self.index_summary.pack(fill="x", after=self.preview_label, pady=(3, 1))

    def update_state(self, *, busy, has_project, production_done, chains, index=None, ions=()):
        self.busy = busy
        enabled = "disabled" if busy else "normal"
        self.save_button.configure(state=enabled)
        self.custom_button.configure(state=enabled)
        self.run_button.configure(state=enabled if production_done else "disabled")
        self.mmpbsa_button.configure(state=enabled if production_done else "disabled")
        self.animation_button.configure(state=enabled if production_done else "disabled")
        self.fel_button.configure(state=enabled)
        self.ready.set("可用已有轨迹运行分析" if production_done else
                       "生产结束后运行所选分析" if has_project else "可先保存分析草稿")
        rows = tuple(index_rows(chains, index=index, ions=ions)) if chains else ()
        if rows:
            self.show_index_rows(rows)
        else:
            self.index_summary.pack_forget()
        self.refresh_controls()

    def show_range(self, scope):
        if scope == "ligand":
            return self.ligand
        if scope == "a" or not self.ligand:
            return scope in {"a", "b"}
        return len(self.chains) >= {"b": 2, "c": 3}[scope] or not self.chains

    def refresh_controls(self):
        state = "disabled" if self.busy else "normal"
        index_state = "disabled" if self.busy or self.single_chain else "normal"
        choice_state = "disabled" if index_state == "disabled" else "readonly"
        self.mode_input.configure(state=choice_state)
        self.index_entry.configure(state=index_state)
        self.index_button.configure(state=index_state)
        for key, checkbox in self.checks.items():
            checkbox.configure(state="disabled" if self.single_chain and self.options[key].chain else state)
        for scope, caption, picker, chain, span, kind in self.manual_widgets:
            visible = self.show_range(scope)
            for widget in (caption, picker, chain, span):
                (widget.grid if visible else widget.grid_remove)()
            picker.configure(values=tuple(self.range_types(scope)))
            picker.configure(state=choice_state)
            chain.configure(state="disabled" if self.range_types(scope).get(kind.get()) == "atom" else index_state)
            span.configure(state=index_state)

