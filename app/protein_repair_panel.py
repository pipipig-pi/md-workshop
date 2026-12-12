import tkinter as tk
from tkinter import messagebox, ttk

from display import size_window, wrap_to_width
from protein_repair import RepairSession, inspect_protein, merge_repair, residue_gap_lines, terminal_gap_details


class ProteinRepairPanel(ttk.LabelFrame):
    def __init__(self, parent, apply_protein):
        super().__init__(parent, text="蛋白结构检查", padding=(8, 5))
        self.apply_protein = apply_protein
        self.session = None
        self.callback = None
        self.protein = None
        self.chain_gaps = {}
        self.chain_mapping = []
        self.issues = []
        self.targets = []
        self.candidate = None
        self.applied = False
        self.locked = False
        self.output_signature = None
        self.summary = tk.StringVar(self)
        self.path = tk.StringVar(self)
        self.input_path = tk.StringVar(self)
        self.output_path = tk.StringVar(self)
        self.status = tk.StringVar(self)

        self.heading = ttk.Frame(self)
        self.heading.pack(fill="x")
        self.actions = ttk.Frame(self.heading)
        self.actions.pack(side="right")
        summary = ttk.Label(self.heading, textvariable=self.summary, width=1, justify="left")
        summary.pack(side="left", fill="x", expand=True)
        wrap_to_width(summary)
        self.details = ttk.Button(self.actions, text="查看明细…", command=self.show_issues)
        self.start_button = ttk.Button(self.actions, text="用 SPDBV 脚本修复", command=self.start)

        self.guide = ttk.Frame(self)
        ttk.Label(self.guide, text="1. 如果 SPDBV 弹出「About Swiss-PdbViewer…」，先关闭弹窗。\n"
                                   "2. 在 SPDBV 点击 File → Run Script…，选择下方的脚本。\n"
                                   "3. 回到工作台核对新增原子，再点击「采用修复结果」。",
                  justify="left").pack(anchor="w", pady=(3, 2))
        self.path_row(self.guide, "脚本", self.path)
        self.manual_button = ttk.Button(self.guide, text="脚本未输出？查看手动打开和另存方法", command=self.show_manual)
        self.manual_button.pack(anchor="w", pady=(3, 0))
        self.manual = ttk.Frame(self.guide)
        ttk.Label(self.manual, text="用 File → Open PDB File… 打开下方输入。出现重建侧链提示时点「确定」。\n"
                                    "用 File → Save → Current Layer… 另存到下方输出路径。",
                  wraplength=670, justify="left").pack(anchor="w", pady=(3, 2))
        self.path_row(self.manual, "输入", self.input_path)
        self.path_row(self.manual, "输出", self.output_path)
        footer = ttk.Frame(self.guide)
        footer.pack(fill="x", pady=(3, 0))
        ttk.Label(footer, textvariable=self.status, wraplength=510, justify="left").pack(side="left", fill="x")
        self.adopt_button = ttk.Button(footer, text="采用修复结果", command=self.adopt)
        self.adopt_button.pack(side="right")

    def check(self, protein, chain_gaps, mapping):
        issues = inspect_protein(protein, chain_gaps)
        self.clear()
        self.protein = protein
        self.chain_gaps = chain_gaps
        self.chain_mapping = mapping
        self.show_check_summary(issues)
        self.set_locked(False)
        self.pack(fill="x", pady=(5, 0))

    def show_check_summary(self, issues):
        self.issues = issues
        backbone = {issue.residue for issue in issues if issue.kind == "backbone"}
        self.targets = [issue for issue in issues if issue.kind == "sidechain" and issue.residue not in backbone]
        sidechains = sum(issue.kind == "sidechain" for issue in issues)
        missing = sum(issue.kind == "residue" for issue in issues)
        parts = [f"缺侧链重原子 {sidechains} 个残基", f"缺主链重原子 {len(backbone)} 个残基"]
        unknown = any(issue.kind == "unknown" for issue in issues)
        if missing or not unknown:
            parts.append(f"整残基缺失 {missing} 个")
        if unknown:
            parts.append("整残基缺失无法确认" if not missing else "部分链的整残基缺失无法确认")
        pending = sum(issue.kind in {"unsupported", "ambiguous"} for issue in issues)
        if pending:
            parts.append(f"{pending} 项需人工核对")
        self.summary.set(" · ".join(parts))
        if issues:
            self.details.pack(side="left", padx=(0, 4))
        else:
            self.details.pack_forget()
        if self.targets:
            self.start_button.pack(side="left")
        else:
            self.start_button.pack_forget()

    def clear(self):
        self.release_session()
        self.protein = None
        self.chain_gaps = {}
        self.chain_mapping = []
        self.issues = []
        self.targets = []
        self.candidate = None
        self.applied = False
        self.output_signature = None
        self.summary.set("")
        self.path.set("")
        self.input_path.set("")
        self.output_path.set("")
        self.status.set("")
        for widget in (self, self.guide, self.manual, self.details, self.start_button):
            widget.pack_forget()

    def release_session(self):
        if self.callback is not None:
            self.after_cancel(self.callback)
            self.callback = None
        if self.session is not None:
            self.session.cleanup()
            self.session = None

    def set_locked(self, locked):
        self.locked = locked
        waiting = self.callback is not None
        self.start_button.configure(state="disabled" if locked or self.applied or waiting else "normal")
        self.adopt_button.configure(state="normal" if self.candidate and not locked and not self.applied else "disabled")

    def start(self):
        if not self.targets or self.locked or self.applied or self.callback is not None:
            return
        self.release_session()
        self.candidate = None
        self.output_signature = None
        try:
            self.session = RepairSession(self.protein)
        except (OSError, ValueError) as error:
            self.set_locked(self.locked)
            messagebox.showerror("无法启动内置 SPDBV", str(error), parent=self.winfo_toplevel())
            return
        self.path.set(str(self.session.script))
        self.input_path.set(str(self.session.input))
        self.output_path.set(str(self.session.output))
        self.guide.pack(fill="x")
        self.status.set("等待 SPDBV 输出")
        self.callback = self.after(500, self.check_result)
        self.set_locked(self.locked)

    def path_row(self, parent, title, value):
        row = ttk.Frame(parent)
        row.pack(fill="x", pady=(0, 2))
        ttk.Label(row, text=title).pack(side="left", padx=(0, 5))
        ttk.Entry(row, textvariable=value, state="readonly", width=1).pack(side="left", fill="x", expand=True)
        ttk.Button(row, text="复制路径", command=lambda: self.copy_path(value.get())).pack(side="left", padx=(5, 0))

    def copy_path(self, path):
        self.clipboard_clear()
        self.clipboard_append(path)

    def show_manual(self):
        self.manual.pack(fill="x", after=self.manual_button)

    def settled_output(self, session):
        try:
            info = session.output.stat()
        except FileNotFoundError:
            return False
        signature = (info.st_size, info.st_mtime_ns)
        settled = signature == self.output_signature
        self.output_signature = signature
        return settled

    def check_result(self):
        self.callback = None
        session = self.session
        if session is None:
            return
        try:
            if session.finished.is_file() or self.settled_output(session):
                candidate = session.output.read_text(encoding="ascii", errors="replace")
                self.candidate = merge_repair(self.protein, candidate, self.targets)
                count = sum(len(issue.atoms) for issue in self.targets)
                self.status.set(f"修复结果待确认 · 新增 {count} 个侧链重原子，可查看明细。")
            elif session.process.poll() is not None and not session.output.is_file():
                self.status.set("SPDBV 已关闭。未收到完整修复结果，可再次启动。")
            else:
                self.callback = self.after(500, self.check_result)
        except (OSError, ValueError) as error:
            self.status.set(f"复检失败。{error}")
        self.set_locked(self.locked)

    def adopt(self):
        if self.locked or self.applied or not self.candidate or not self.apply_protein(self.candidate):
            return
        self.applied = True
        count = sum(len(issue.atoms) for issue in self.targets)
        self.protein = self.candidate
        self.show_check_summary(inspect_protein(self.protein, self.chain_gaps))
        self.status.set(f"已采用 {count} 个新增侧链重原子，已复检。")
        self.set_locked(self.locked)

    def show_issues(self):
        parent = self.winfo_toplevel()
        dialog = tk.Toplevel(parent)
        dialog.title("蛋白结构检查明细")
        dialog.transient(parent)
        footer = ttk.Frame(dialog, padding=(10, 0, 10, 10))
        footer.pack(side="bottom", fill="x")
        ttk.Button(footer, text="关闭", command=dialog.destroy).pack(side="right")
        frame = ttk.Frame(dialog, padding=10)
        frame.pack(fill="both", expand=True)
        text = tk.Text(frame, width=64, height=14, wrap="word")
        scrollbar = ttk.Scrollbar(frame, command=text.yview)
        text.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side="right", fill="y")
        text.pack(fill="both", expand=True)
        for row in self.chain_mapping:
            if row["source"] != row["pdb"]:
                text.insert("end", f"原始链 {row['source']} → 工作链 {row['pdb']}\n")
        for line in residue_gap_lines(self.issues):
            text.insert("end", line + "\n")
        for line in terminal_gap_details(self.protein, self.issues):
            text.insert("end", line + "\n")
        if any(issue.kind in {"backbone", "residue", "sidechain"} for issue in self.issues):
            text.insert("end", "\n用 SPDBV 脚本修复只能为已有完整主链的残基补侧链重原子。"
                              "例如，亮氨酸主链完整而侧链少了一个碳原子时，可由脚本补齐。\n")
            if any(issue.kind in {"backbone", "residue"} for issue in self.issues):
                text.insert("end", "主链重原子或整个残基缺失时，需要另行建模。\n")
            if not self.targets:
                text.insert("end", "当前结构没有符合条件的待修复残基，因此不显示「用 SPDBV 脚本修复」按钮。\n")
            text.insert("end", "\n")
        for issue in self.issues:
            if issue.kind == "residue":
                continue
            if issue in self.targets and self.candidate:
                chain, number, name = issue.residue
                label = "已加入" if self.applied else "候选新增"
                text.insert("end", f"{chain} 链 {name} {number} · {label} {'、'.join(issue.atoms)}\n")
            else:
                text.insert("end", issue.description() + "\n")
        text.configure(state="disabled")
        dialog.bind("<Escape>", lambda _event: dialog.destroy())
        size_window(dialog, (625, 355), (410, 215), center_on=parent)

    def destroy(self):
        self.release_session()
        super().destroy()
