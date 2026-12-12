import tkinter as tk

from display import size_window
from pathlib import Path
from tkinter import messagebox, ttk

from ligand_comparison import LigandComparison
from ligand_parameters import ARCHIVED_ROUTES, ROUTES, amber_command, configured_amber_prefix, parameter_options


class LigandParameterPanel(ttk.LabelFrame):
    def __init__(self, parent, save_options):
        super().__init__(parent, text="小分子拓扑生成", padding=(8, 5))
        self.selection = tk.StringVar(self)
        self.summary = tk.StringVar(self)
        self.save_options = save_options
        self.comparison = None
        self.columnconfigure(0, weight=1)
        self.choice = ttk.Combobox(self, textvariable=self.selection, values=tuple(ROUTES.values()), state="readonly")
        self.choice.grid(row=0, column=0, sticky="ew")
        self.choice.bind("<<ComboboxSelected>>", lambda _event: self.refresh())
        self.configure_button = ttk.Button(self, text="设置…", command=self.edit)
        self.configure_button.grid(row=0, column=1, sticky="e", padx=(6, 0))
        ttk.Button(self, text="参数对比…", command=self.compare).grid(row=0, column=2, sticky="e", padx=(6, 0))
        self.force_field = ttk.Label(self, style="Muted.TLabel")
        self.force_field.grid(row=1, column=0, columnspan=3, sticky="w", pady=(5, 0))
        summary = ttk.Label(self, textvariable=self.summary, style="Muted.TLabel", width=1, anchor="w")
        summary.grid(row=2, column=0, columnspan=3, sticky="ew", pady=(3, 0))
        self.reset()

    @property
    def route(self):
        if self.saved is not None:
            return self.saved.get("route", "legacy")
        return next((key for key, label in ROUTES.items() if label == self.selection.get()), "")

    def reset(self):
        self.saved = None
        self.can_edit = False
        self.atp = False
        self.result = None
        self.drafts = {route: {"route": route} for route in ROUTES}
        self.drafts["am1bcc"]["amber_prefix"] = configured_amber_prefix()
        self.selection.set("")
        self.refresh()

    def load(self, config):
        self.saved = config.copy()
        self.selection.set(ROUTES.get(self.route, ARCHIVED_ROUTES.get(self.route, "历史项目")))
        self.refresh()

    def refresh(self):
        route = self.route
        saved = self.saved is not None
        self.choice.configure(state="disabled" if saved else "readonly")
        editable = route in ROUTES and (not saved or self.can_edit)
        self.configure_button.configure(state="normal" if editable else "disabled")
        field = {"am1bcc": "GAFF2", "openbabel": "GAFF", "legacy": "GAFF"}.get(route)
        if field:
            label = ROUTES.get(route, ROUTES["openbabel"])
            self.force_field.configure(text=f"{label} 为 {field}")
            self.force_field.grid()
        else:
            self.force_field.grid_remove()
        if route in ROUTES:
            config = self.saved if saved else self.drafts[route]
            charge = config.get("charge")
            summary = (f"目标净电荷 {int(charge):+d} e" if charge not in (None, "")
                       else "请在设置中填写配体净电荷")
        else:
            summary = "旧项目的配体设置已归档" if saved else "请选择拓扑生成方式"
        if self.result is not None:
            summary += f" · 拓扑净电荷 {self.result:+.4f} e"
        self.summary.set(summary.replace("-", "−"))

    def compare(self):
        if self.comparison is None or not self.comparison.winfo_exists():
            self.comparison = LigandComparison(self)
        self.comparison.show_guide()

    def set_atp(self, is_atp):
        self.atp = is_atp
        self.refresh()

    def update_run_state(self, *, editable, charge):
        self.can_edit = editable
        self.result = charge
        self.refresh()

    def options(self):
        if self.route not in ROUTES:
            raise ValueError("请选择小分子拓扑生成方式。")
        config = parameter_options(self.drafts[self.route])
        if config["route"] == "am1bcc":
            amber_command(config["amber_prefix"], Path.cwd(), "tleap")
        return config

    def edit(self):
        route = self.route
        config = self.saved if self.saved is not None else self.drafts[route]
        parent = self.winfo_toplevel()
        dialog = tk.Toplevel(parent)
        dialog.title(ROUTES[route])
        dialog.transient(parent)
        body = ttk.Frame(dialog, padding=14)
        body.pack(fill="both", expand=True)
        body.columnconfigure(1, weight=1)
        variables = {}

        def field(row, key, label):
            variables[key] = tk.StringVar(dialog, config.get(key, ""))
            ttk.Label(body, text=label).grid(row=row, column=0, sticky="w", padx=(0, 7), pady=4)
            ttk.Entry(body, textvariable=variables[key], width=43).grid(row=row, column=1, sticky="ew")

        field(0, "charge", "配体净电荷（e）")
        if route == "am1bcc":
            field(1, "amber_prefix", "AmberTools 环境")
        hint = "ATP PDB 可填 −3 或 −4 e。" if self.atp else "填写整数净电荷，中性配体填 0。"
        ttk.Label(body, text=hint, style="Muted.TLabel").grid(row=2, columnspan=2, sticky="w", pady=4)

        def accept():
            chosen = {key: value.get().strip() for key, value in variables.items()}
            try:
                updated = parameter_options({**config, **chosen})
                if self.saved is not None:
                    self.load(self.save_options(chosen))
                else:
                    self.drafts[route] = updated
            except (OSError, RuntimeError, ValueError) as error:
                messagebox.showerror("参数设置", str(error), parent=dialog)
                return
            self.refresh()
            dialog.destroy()

        buttons = ttk.Frame(body)
        buttons.grid(row=3, columnspan=2, sticky="e", pady=(10, 0))
        ttk.Button(buttons, text="取消", command=dialog.destroy).pack(side="left", padx=(0, 6))
        ttk.Button(buttons, text="应用", command=accept).pack(side="left")
        dialog.bind("<Escape>", lambda _event: dialog.destroy())
        size_window(dialog, center_on=parent)
        dialog.grab_set()
