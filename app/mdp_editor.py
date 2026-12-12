import tkinter as tk
from tkinter import messagebox, ttk

from mdp import EM_TEMPLATES, TEMPLATES, Timing, filename, parse_mdp
from mdp_help import explain_line


HELP_HEADINGS = {"中文名称", "当前值的含义", "用途与影响", "原注释译文"}


class MdpEditor(ttk.Frame):
    def __init__(self, parent, initial, fields, load, save, get_em, set_em, restore):
        super().__init__(parent, padding=8)
        self.choices = tuple(TEMPLATES)
        self.fields = fields
        self.load = load
        self.save = save
        self.get_em = get_em
        self.set_em = set_em
        self.restore = restore
        self.template = None
        self.pending = {}
        self.original = ""
        self.help_text = ""

        controls = ttk.Frame(self)
        controls.pack(fill="x", pady=(0, 8))
        self.stage = ttk.Combobox(controls, values=[filename(key) for key in self.choices],
                                  width=22, state="readonly")
        self.stage.current(self.choices.index(initial))
        self.stage.pack(side="left")
        self.stage.bind("<<ComboboxSelected>>", lambda _event: self.refresh())
        self.stage_name = ttk.Label(controls)
        self.stage_name.pack(side="left", padx=10)
        self.use_button = ttk.Button(controls, text="用于能量最小化", command=self.choose_em)
        self.use_button.pack(side="right")

        panes = ttk.Frame(self)
        panes.pack(fill="both", expand=True)
        panes.columnconfigure(0, weight=1)
        panes.rowconfigure(0, weight=1)
        self.editor = tk.Text(panes, wrap="none", undo=True, width=52, height=13, padx=9, pady=7,
                              font=("Consolas", 10), background="white")
        self.editor.grid(row=0, column=0, sticky="nsew")
        scroll_y = ttk.Scrollbar(panes, orient="vertical", command=self.editor.yview)
        scroll_y.grid(row=0, column=1, sticky="ns")
        scroll_x = ttk.Scrollbar(panes, orient="horizontal", command=self.editor.xview)
        scroll_x.grid(row=1, column=0, sticky="ew")
        self.editor.configure(yscrollcommand=scroll_y.set, xscrollcommand=scroll_x.set)
        notes = ttk.Frame(panes, padding=(12, 0))
        notes.grid(row=0, column=2, rowspan=2, sticky="nsew")
        notes.columnconfigure(0, weight=1)
        notes.rowconfigure(1, weight=1)
        ttk.Label(notes, text="参数说明", style="Heading.TLabel").grid(row=0, column=0, sticky="w")
        self.help = tk.Text(notes, width=31, height=8, wrap="word", padx=7, pady=7,
                            font=("Microsoft YaHei UI", 10), state="disabled", background="white")
        self.help.tag_configure("heading", font=("Microsoft YaHei UI", 10, "bold"), foreground="#087179")
        self.help.grid(row=1, column=0, sticky="nsew", pady=(8, 8))
        help_scroll = ttk.Scrollbar(notes, orient="vertical", command=self.help.yview)
        help_scroll.grid(row=1, column=1, sticky="ns", pady=(8, 8))
        self.help.configure(yscrollcommand=help_scroll.set)
        self.summary = ttk.Label(notes, wraplength=270, justify="left", style="Muted.TLabel")
        self.summary.grid(row=2, column=0, columnspan=2, sticky="w")

        footer = ttk.Frame(self)
        footer.pack(side="bottom", fill="x", pady=(10, 0), before=panes)
        self.save_button = ttk.Button(footer, text="保存 MDP", style="Primary.TButton", command=self.save_current)
        self.save_button.pack(side="right")
        self.restore_button = ttk.Button(footer, text="恢复模板", command=self.restore_current)
        self.restore_button.pack(side="right", padx=8)
        self.hint = ttk.Label(footer, style="Muted.TLabel", wraplength=435, justify="left")
        self.hint.pack(side="left", fill="x", expand=True, anchor="w")
        self.editor.bind("<ButtonRelease-1>", self.explain_after_event)
        self.editor.bind("<KeyRelease>", self.explain_after_event)
        self.editor.bind("<<Paste>>", self.explain_after_event)
        self.editor.bind("<<Cut>>", self.explain_after_event)
        self.editor.bind("<Control-s>", self.save_current)
        self.refresh()

    def content(self):
        return self.editor.get("1.0", "end-1c")

    def capture(self):
        if self.template:
            content = self.content()
            if content != self.original:
                self.pending[self.template] = content
            else:
                self.pending.pop(self.template, None)

    def has_unsaved(self):
        self.capture()
        return bool(self.pending)

    def refresh(self):
        self.capture()
        template = self.choices[self.stage.current()]
        try:
            content, reason = self.load(template)
        except (OSError, ValueError) as error:
            content, reason = "", str(error)
        active = template == self.get_em() if template in EM_TEMPLATES else False
        self.stage_name.configure(text=TEMPLATES[template] + (" · 当前使用" if active else ""))
        choose_label = {"em_steep": "只执行最速下降", "em_cg": "最速下降后执行共轭梯度"}
        self.use_button.configure(text=choose_label.get(template, "用于能量最小化"),
                                  state="normal" if template in EM_TEMPLATES and not active and not reason else "disabled")
        self.save_button.configure(state="disabled" if reason else "normal")
        self.restore_button.configure(state="disabled" if reason else "normal")
        hint = "先执行最速下降。共轭梯度模板默认启用柔性水，并关闭键长约束。" if template == "em_cg" else (
            "点击参数行查看中文说明，使用英文分号（;）添加注释。")
        self.hint.configure(text=reason or hint)
        changed = template != self.template or content != self.original
        self.template, self.original = template, content
        if changed or self.content() != self.pending.get(template, content):
            self.replace_editor(self.pending.get(template, content))
        self.editor.configure(state="disabled" if reason else "normal")
        self.explain()

    def replace_editor(self, content):
        self.editor.configure(state="normal")
        self.editor.delete("1.0", "end")
        self.editor.insert("1.0", content)
        self.editor.mark_set("insert", "1.0")
        self.editor.edit_reset()

    def save_current(self, _event=None):
        if not self.save_button.instate(["disabled"]):
            try:
                note = self.save(self.template, self.content())
            except (OSError, RuntimeError, ValueError) as error:
                messagebox.showerror("无法保存 MDP", str(error), parent=self)
            else:
                self.pending.pop(self.template, None)
                self.original = self.content()
                self.refresh()
                self.hint.configure(text=note or f"已保存 {filename(self.template)}。")
        return "break"

    def restore_current(self):
        self.replace_editor(self.restore(self.template))
        self.hint.configure(text="已载入模板。点击「保存 MDP」应用。")
        self.explain()

    def choose_em(self):
        try:
            self.set_em(self.template)
        except (OSError, RuntimeError, ValueError) as error:
            messagebox.showerror("无法选择最小化方法", str(error), parent=self)
        else:
            self.refresh()

    def explain_after_event(self, _event):
        self.after_idle(self.explain)

    def explain(self):
        line = self.editor.get("insert linestart", "insert lineend")
        text = explain_line(line, self.fields) or "将光标移到参数行，查看中文名称、当前值、用途和注释。"
        if text != self.help_text:
            self.help_text = text
            self.help.configure(state="normal")
            self.help.delete("1.0", "end")
            self.help.insert("1.0", text)
            previous = ""
            for row, part in enumerate(text.splitlines(), 1):
                if not previous and part in HELP_HEADINGS:
                    self.help.tag_add("heading", f"{row}.0", f"{row}.end")
                previous = part
            self.help.configure(state="disabled")
            self.help.yview_moveto(0)
        values = parse_mdp(self.content())
        if self.template in {"nvt", "npt", "md"}:
            try:
                timing = Timing.from_mdp(values)
                stride = int(values.get("nstxout-compressed", 0))
                kind = "XTC"
                if not stride:
                    stride = int(values.get("nstxout", 0))
                    kind = "TRR"
                duration = f"计划时长 {timing.duration:g} ps" if timing.steps >= 0 else "计划时长不设上限"
                output = f"每 {stride * timing.dt:g} ps 保存一帧 {kind}" if stride > 0 else "坐标轨迹关闭"
                self.summary.configure(text=f"{duration}\n{output}")
            except ValueError:
                self.summary.configure(text="检查步长、步数及轨迹写入间隔。")
        else:
            steps = values.get("nsteps")
            self.summary.configure(text=f"步数上限 {steps}" if steps else "")
