"""Settings and results for standalone trajectory animation exports."""

import math
import os
import tkinter as tk
from tkinter import messagebox, ttk

from display import ScrollArea, configure_checkbuttons, size_window
from trajectory_movie import ExportSettings


class AnimationWindow(tk.Toplevel):
    def __init__(self, parent, project, start):
        super().__init__(parent)
        configure_checkbuttons(self)
        self.project = project
        self.start = start
        self.title("导出轨迹动画")
        self.transient(parent)
        size_window(self, (580, 380), (490, 345), center_on=parent)
        actions = ttk.Frame(self, padding=(14, 4, 14, 12))
        actions.pack(side="bottom", fill="x")
        scroll = ScrollArea(self, hide_when_fitted=True)
        scroll.pack(fill="both", expand=True)
        body = ttk.Frame(scroll.content, padding=14)
        body.pack(fill="x")
        self.pdb = tk.BooleanVar(self, True)
        self.mp4 = tk.BooleanVar(self, True)
        self.begin = tk.StringVar(self)
        self.end = tk.StringVar(self)
        self.interval = tk.StringVar(self, "100")
        self.seconds = tk.StringVar(self, "30")
        self.status = tk.StringVar(self, "留空起止时间可使用完整生产轨迹。")
        formats = ttk.Frame(body)
        formats.grid(row=0, column=0, columnspan=2, sticky="w", pady=(0, 12))
        self.pdb_button = ttk.Checkbutton(formats, text="多帧 PDB", style="Analysis.TCheckbutton", variable=self.pdb, command=self.refresh)
        self.mp4_button = ttk.Checkbutton(formats, text="MP4（1280 × 720）", style="Analysis.TCheckbutton", variable=self.mp4, command=self.refresh)
        self.pdb_button.pack(side="left", padx=(0, 16))
        self.mp4_button.pack(side="left")
        self.entries = []
        for row, (text, value) in enumerate((("起始时间（ps）", self.begin), ("结束时间（ps）", self.end),
                                              ("抽帧间隔（ps）", self.interval), ("视频时长（秒）", self.seconds)), 1):
            ttk.Label(body, text=text).grid(row=row, column=0, sticky="w", padx=(0, 12), pady=4)
            entry = ttk.Entry(body, textvariable=value, width=18)
            entry.grid(row=row, column=1, sticky="w")
            self.entries.append(entry)
        message = ttk.Label(body, textvariable=self.status, style="Muted.TLabel", justify="left")
        message.grid(row=5, column=0, columnspan=2, sticky="new", pady=12)
        message.bind("<Configure>", lambda event: message.configure(wraplength=max(1, event.width)))
        body.rowconfigure(5, weight=1)

        self.folder_button = ttk.Button(actions, text="打开导出文件夹", state="disabled", command=self.open_folder)
        self.folder_button.pack(side="left")
        self.run_button = ttk.Button(actions, text="开始导出", style="Primary.TButton", command=self.run)
        self.run_button.pack(side="right")
        self.directory = None
        self.running = False

    def refresh(self):
        state = "disabled" if self.running else "normal"
        for widget in (self.pdb_button, self.mp4_button, *self.entries):
            widget.configure(state=state)
        if not self.mp4.get():
            self.entries[-1].configure(state="disabled")
        self.run_button.configure(state=state if self.pdb.get() or self.mp4.get() else "disabled")

    def run(self):
        try:
            options = ExportSettings.parse(self.begin.get().strip(), self.end.get().strip(), self.interval.get(),
                                           self.seconds.get(), self.pdb.get(), self.mp4.get())
            self.start(self, options)
        except (ValueError, OSError, KeyError) as error:
            messagebox.showerror("无法开始导出", str(error), parent=self)
            return
        self.running = True
        self.status.set("正在导出。处理进度可在工作台的运行日志查看。")
        self.refresh()

    def open_folder(self):
        if self.directory:
            try:
                os.startfile(self.directory)
            except OSError as error:
                messagebox.showerror("无法打开导出文件夹", str(error), parent=self)

    def show_result(self, directory, result):
        self.running = False
        self.refresh()
        self.directory = directory
        self.folder_button.configure(state="normal" if directory else "disabled")
        names = "、".join(result.get("outputs", {}).values())
        lines = [f"已保存 {names}"] if names else []
        times = result.get("frame_times_ps", [])
        if times:
            gaps = [b - a for a, b in zip(times, times[1:])]
            detail = f"{len(times)} 帧 · {times[0]:g}–{times[-1]:g} ps"
            if gaps:
                lo, hi = min(gaps), max(gaps)
                interval = f"{lo:g}" if math.isclose(lo, hi, abs_tol=1e-5) else f"{lo:g}–{hi:g}"
                detail += f" · 实际帧间隔 {interval} ps"
            lines.append(detail)
        if error := result.get("error"):
            stage = result.get("stage", "导出")
            lines.append(f"{stage}失败 · {error.splitlines()[0]}")
        self.status.set("\n".join(lines))
