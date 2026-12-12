"""Desktop settings and results for a standalone Windows MM/PBSA run."""

import json
import os
from pathlib import Path
import queue
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from display import ScrollArea, configure_checkbuttons, size_window, wrap_to_width
from mmpbsa import preload
from mmpbsa_inputs import BUNDLED_APBS_LABEL, InputMismatchError, Tools, discover, latest_run, resolve_bash, sampling


ION_DESTINATIONS = {"请选择": "", "纳入受体": "receptor", "纳入结合伙伴": "partner", "不纳入": "omit"}


class MmpbsaWindow(tk.Toplevel):
    def __init__(self, parent, project, start):
        super().__init__(parent)
        self.project, self.start_run = project, start
        self.transient(parent)
        self.title("MM/PBSA")
        size_window(self, (1020, 820), (730, 540), center_on=parent)
        configure_checkbuttons(self)
        self.data, self.candidates = None, []
        self.info = None
        self.tools = None
        self.checking = False
        self.running = False
        self.responses = queue.Queue()
        self.result = latest_run(project)
        self.status = tk.StringVar(self)
        self.sources = [tk.StringVar(self) for _ in range(3)]
        self.input_hint = tk.StringVar(self)
        self.versions = tk.StringVar(self)
        self.groups = tk.StringVar(self)
        self.times = tk.StringVar(self)
        self.summary = tk.StringVar(self)
        self.grid_spacing = tk.StringVar(self, "0.5")

        actions = ttk.Frame(self, padding=(14, 5))
        actions.pack(side="bottom", fill="x")
        self.run_button = ttk.Button(actions, text="运行 MM/PBSA", command=self.run, style="Primary.TButton")
        self.run_button.pack(side="right")
        self.open_button = ttk.Button(actions, text="打开结果目录", command=self.open_result)
        self.open_button.pack(side="right", padx=8)
        ttk.Label(actions, textvariable=self.status, wraplength=310, style="Muted.TLabel").pack(side="left", fill="x")

        scroll = ScrollArea(self)
        scroll.pack(fill="both", expand=True, padx=12, pady=(10, 0))
        body = ttk.Frame(scroll.content, padding=6)
        body.pack(fill="x")
        layout = ttk.Frame(body)
        layout.pack(fill="x")
        layout.columnconfigure((0, 1), weight=1, uniform="half")
        left = ttk.Frame(layout)
        left.grid(row=0, column=0, sticky="nsew", padx=(0, 5))
        right = ttk.Frame(layout)
        right.grid(row=0, column=1, sticky="nsew", padx=(5, 0))
        tools = ttk.LabelFrame(left, text="Windows 工具", padding=7)
        tools.pack(fill="x")
        tools.columnconfigure(1, weight=1)
        self.bash_path = tk.StringVar(self)
        self.bash_caption = tk.StringVar(self)
        ttk.Label(tools, text="Git Bash").grid(row=0, column=0, sticky="w")
        bash_label = ttk.Label(tools, textvariable=self.bash_caption, width=1, justify="left")
        bash_label.grid(row=0, column=1, sticky="ew", padx=6)
        wrap_to_width(bash_label)
        bash_actions = ttk.Frame(tools)
        bash_actions.grid(row=0, column=2, sticky="e", pady=2)
        ttk.Button(bash_actions, text="选择其他 Bash…", command=self.choose_bash).pack(side="left")
        self.bash_reset = ttk.Button(bash_actions, text="使用内置版", command=lambda: self.bash_path.set(""))
        self.bash_reset.pack(side="left", padx=(5, 0))
        self.update_bash_caption()
        self.apbs_path = tk.StringVar(self)
        self.apbs_caption = tk.StringVar(self, BUNDLED_APBS_LABEL)
        ttk.Label(tools, text="APBS").grid(row=1, column=0, sticky="w")
        apbs_label = ttk.Label(tools, textvariable=self.apbs_caption, width=1, justify="left")
        apbs_label.grid(row=1, column=1, sticky="ew", padx=6)
        wrap_to_width(apbs_label)
        apbs_actions = ttk.Frame(tools)
        apbs_actions.grid(row=1, column=2, sticky="e", pady=2)
        ttk.Button(apbs_actions, text="选择其他 APBS…", command=self.choose_apbs).pack(side="left")
        self.apbs_reset = ttk.Button(apbs_actions, text="使用内置版", state="disabled",
                                     command=lambda: self.apbs_path.set(""))
        self.apbs_reset.pack(side="left", padx=(5, 0))
        self.bash_path.trace_add("write", self.bash_changed)
        self.apbs_path.trace_add("write", self.apbs_changed)
        versions = ttk.Label(tools, textvariable=self.versions, width=1, justify="left")
        versions.grid(row=2, columnspan=3, sticky="ew")
        wrap_to_width(versions)

        inputs = ttk.LabelFrame(body, text="项目输入", padding=7)
        inputs.pack(fill="x", pady=(0, 6), before=layout)
        source_pick = ttk.Frame(inputs)
        source_pick.pack(fill="x")
        self.input_choice = ttk.Combobox(source_pick, state="readonly", width=1)
        self.input_choice.pack(side="left", fill="x", expand=True)
        self.input_choice.bind("<<ComboboxSelected>>", lambda _event: self.change_input())
        self.inspect_button = ttk.Button(source_pick, text="检查输入与工具", command=self.inspect)
        self.inspect_button.pack(side="right", padx=(6, 0))
        hint = ttk.Label(inputs, textvariable=self.input_hint, width=1, style="Muted.TLabel", justify="left")
        hint.pack(fill="x", pady=(4, 0))
        wrap_to_width(hint)
        paths = ttk.Frame(inputs)
        paths.pack(fill="x", pady=(4, 0))
        paths.columnconfigure(1, weight=1)
        for row, (caption, value) in enumerate(zip(("轨迹", "TPR", "索引"), self.sources, strict=True)):
            ttk.Label(paths, text=caption).grid(row=row, column=0, sticky="w", padx=(0, 7))
            ttk.Entry(paths, textvariable=value, state="readonly", width=1).grid(row=row, column=1, sticky="ew", pady=1)

        sample = ttk.LabelFrame(left, text="采样时间（ps）", padding=7)
        sample.pack(fill="x", pady=(6, 0))
        self.window = []
        for column, (label, value) in enumerate((("起点", ""), ("终点", ""), ("间隔", "1000"))):
            variable = tk.StringVar(self, value)
            variable.trace_add("write", self.refresh)
            self.window.append(variable)
            ttk.Label(sample, text=label).grid(row=0, column=column*2, padx=(0, 4))
            ttk.Entry(sample, textvariable=variable, width=7).grid(row=0, column=column*2+1, padx=(0, 6))
        ttk.Button(sample, text="100 ps 试跑", command=lambda: self.window[2].set("100")).grid(row=0, column=6)
        times = ttk.Label(sample, textvariable=self.times, width=1)
        times.grid(row=1, columnspan=7, sticky="ew")
        wrap_to_width(times)
        ttk.Label(sample, text="PB 网格目标间距（Å）").grid(row=2, columnspan=3, sticky="w", pady=3)
        ttk.Entry(sample, textvariable=self.grid_spacing, width=10).grid(row=2, column=3, sticky="w")
        ttk.Button(sample, text="网格间距说明", command=self.show_grid_help).grid(
            row=2, column=4, columnspan=3, sticky="w", padx=(6, 0), pady=3
        )

        selection = ttk.LabelFrame(right, text="结合分组", padding=7)
        selection.pack(fill="x")
        self.group_choices = {}
        self.group_checks = []
        self.group_box = ttk.Frame(selection)
        self.group_box.pack(fill="x")
        self.group_box.columnconfigure(0, weight=1)
        for column, heading in enumerate(("分组（原子数）", "受体", "结合伙伴")):
            ttk.Label(self.group_box, text=heading).grid(row=0, column=column, sticky="w", padx=3)
        groups = ttk.Label(selection, textvariable=self.groups, width=1, justify="left")
        groups.pack(fill="x", pady=(4, 0))
        wrap_to_width(groups)

        self.ion_box = ttk.LabelFrame(left, text="结构离子", padding=7)
        self.ion_box.columnconfigure(3, weight=1)
        self.ions = {}
        summary = ttk.Label(left, textvariable=self.summary, width=1, justify="left")
        summary.pack(fill="x", pady=(9, 0))
        wrap_to_width(summary)
        self.load_result()
        try:
            self.data, self.candidates = discover(project)
            self.input_choice.configure(values=tuple(choice.source for choice in self.candidates))
            self.input_choice.current(0)
            self.change_input()
            self.after(100, lambda: self.inspect(auto=True))
        except (OSError, ValueError, KeyError) as error:
            self.status.set(str(error))
        self.after(100, self.poll)

    def choose_bash(self):
        path = filedialog.askopenfilename(parent=self, title="选择 Git for Windows 的 bash.exe",
                                          filetypes=[("Git Bash", "bash.exe"), ("Windows 程序", "*.exe")])
        if path:
            self.bash_path.set(path)

    def update_bash_caption(self):
        requested = self.bash_path.get()
        try:
            _, source = resolve_bash(requested)
        except ValueError:
            source = "待配置"
        self.bash_caption.set(source)
        self.bash_reset.configure(state="normal" if requested else "disabled")

    def bash_changed(self, *_event):
        self.update_bash_caption()
        self.invalidate()

    def choose_apbs(self):
        path = filedialog.askopenfilename(parent=self, title="选择其他 APBS", filetypes=[("Windows 程序", "*.exe")])
        if path:
            self.apbs_path.set(path)

    def apbs_changed(self, *_event):
        path = self.apbs_path.get().strip()
        self.apbs_caption.set(f"外部 APBS · {path}" if path else BUNDLED_APBS_LABEL)
        self.apbs_reset.configure(state="normal" if path else "disabled")
        self.invalidate()

    def invalidate(self, *_event):
        self.info = None
        self.versions.set("")
        if self.checking or self.running:
            return
        self.status.set("请检查输入与工具。")
        self.refresh()

    def show_grid_help(self):
        messagebox.showinfo(
            "PB 网格间距说明",
            "网格间距是 APBS 求解泊松–玻尔兹曼方程时相邻格点的目标距离。"
            "工作台根据体系尺寸和可用格点数生成网格，各方向的实际间距可能与填写值略有差别。\n\n"
            "0.35–0.4 Å　网格更密，适合检查关键结果对网格间距是否收敛。耗时和内存用量会增加。\n\n"
            "0.5 Å　精度与计算成本较均衡，适合作为常规 MM/PBSA 计算的默认值。\n\n"
            "0.75–1.0 Å　适合初步试跑或内存受限的大体系。网格较粗，数值误差可能更大。",
            parent=self,
        )

    def change_input(self):
        index = self.input_choice.current()
        if index >= 0:
            files = self.candidates[index]
            if files.index is None:
                hint = "读取原始生产轨迹，根据生产 TPR 和项目记录重建索引。"
            else:
                hint = "读取原始生产轨迹，复用配套索引。"
            self.input_hint.set(hint)
            for field, value in zip(self.sources, (files.trajectory, files.tpr, files.index or "根据生产 TPR 重建"), strict=True):
                field.set(str(value))
        else:
            self.input_hint.set("")
            for field in self.sources:
                field.set("")
        self.invalidate()

    def inspect(self, *, auto=False):
        if self.checking or self.running or self.input_choice.current() < 0:
            return
        try:
            tools = Tools.resolve(self.data["settings"]["gmx"], self.bash_path.get().strip(), self.apbs_path.get().strip())
        except ValueError as error:
            self.status.set(str(error))
            return
        self.bash_caption.set(tools.bash_source)
        selected = self.input_choice.current()
        source = self.candidates[selected]
        fallback = [(i, item) for i, item in enumerate(self.candidates)
                    if i != selected and item.trajectory.parent == item.tpr.parent and not item.protein_only]
        requested = self.bash_path.get(), self.apbs_path.get()
        self.info = None
        self.checking = True
        self.input_choice.configure(state="disabled")
        self.status.set("正在读取轨迹、TPR 和索引…")
        self.refresh()

        def check():
            candidates = [(selected, source), *(fallback if auto else [])]
            for number, candidate in candidates:
                try:
                    info = preload(self.project, self.data, candidate, tools)
                except InputMismatchError as error:
                    problem = str(error)
                except (OSError, ValueError, RuntimeError, KeyError, IndexError) as error:
                    problem = str(error)
                    break
                else:
                    self.responses.put((tools, info, "", requested, number))
                    return
            self.responses.put((tools, None, problem, requested, selected))

        threading.Thread(target=check, daemon=True).start()

    def poll(self):
        try:
            tools, info, error, requested, selected = self.responses.get_nowait()
        except queue.Empty:
            pass
        else:
            self.checking = False
            self.input_choice.configure(state="readonly")
            if requested != (self.bash_path.get(), self.apbs_path.get()):
                error = "工具路径已改变，请重新检查。"
            self.status.set(error or "输入检查通过。")
            if not error:
                if self.input_choice.current() != selected:
                    self.input_choice.current(selected)
                    self.change_input()
                    self.status.set("已改用配套的生产阶段输入。")
                self.show_inspection(tools, info)
            self.refresh()
        self.after(100, self.poll)

    def show_inspection(self, tools, info):
        self.tools, self.info = tools, info
        versions = info.versions
        bash = versions["Git Bash"].split()
        bash_version = bash[3] if bash[:3] == ["GNU", "bash,", "version"] and len(bash) > 3 else versions["Git Bash"]
        self.versions.set(f"GROMACS {versions['GROMACS']} · APBS {versions['APBS']}\n"
                          f"Bash {bash_version} · {versions['GNU AWK'].split(',')[0]}")
        names = sorted(info.groups, key=lambda name: (name not in {"Protein", "MOL", "Protein_chain_A",
                                    "Protein_chain_B", "Protein_chain_C", "Protein_AB"}, name))
        for widget in self.group_box.grid_slaves():
            if widget.grid_info()["row"] != 0:
                widget.destroy()
        self.group_choices.clear()
        self.group_checks.clear()
        defaults = info.default_groups()
        for row, name in enumerate(names, 1):
            ttk.Label(self.group_box, text=f"{name} · {len(info.groups[name]):,}").grid(
                row=row, column=0, sticky="w", padx=3)
            flags = tuple(tk.BooleanVar(self, name in group) for group in defaults)
            self.group_choices[name] = flags
            for column, flag in enumerate(flags, 1):
                check = ttk.Checkbutton(self.group_box, variable=flag, command=self.refresh, style="Analysis.TCheckbutton")
                check.grid(row=row, column=column)
                self.group_checks.append(check)
        self.ion_box.pack_forget()
        for widget in self.ion_box.winfo_children():
            widget.destroy()
        self.ions = {}
        if self.info.ions:
            self.ion_box.pack(fill="x", pady=7, before=self.ion_box.master.winfo_children()[-1])
            for col, label in enumerate(("原子", "归属", "PB 半径（Å）", "半径来源")):
                ttk.Label(self.ion_box, text=label).grid(row=0, column=col, sticky="w", padx=4)
            for row, (number, label) in enumerate(self.info.ions.items(), 1):
                owner, radius, citation = (tk.StringVar(self, value) for value in ("请选择", "", ""))
                self.ions[number] = (owner, radius, citation)
                ttk.Label(self.ion_box, text=f"{label} · {number}").grid(row=row, column=0, sticky="w", padx=4)
                ttk.Combobox(self.ion_box, textvariable=owner, values=tuple(ION_DESTINATIONS), state="readonly",
                             width=12).grid(row=row, column=1, sticky="w", padx=4, pady=2)
                ttk.Entry(self.ion_box, textvariable=radius, width=10).grid(row=row, column=2, sticky="w", padx=4)
                ttk.Entry(self.ion_box, textvariable=citation, width=1).grid(row=row, column=3, sticky="ew", padx=4)
                owner.trace_add("write", self.refresh)

    def selections(self):
        sides = [tuple(name for name, flags in self.group_choices.items() if flags[side].get()) for side in range(2)]
        owners = {number: ION_DESTINATIONS[fields[0].get()] for number, fields in self.ions.items()}
        if "" in owners.values():
            raise ValueError("请为每颗结构离子选择归属。")
        atoms = self.info.selections(*sides, owners)
        return sides, owners, atoms

    def refresh(self, *_event):
        for check in self.group_checks:
            check.configure(state="disabled" if not self.info or self.running or self.checking else "normal")
        self.inspect_button.configure(state="disabled" if self.checking or self.running or not self.candidates else "normal")
        self.open_button.configure(state="normal" if self.result else "disabled")
        runnable = False
        if self.info:
            times = self.info.times
            try:
                _, _, _, frames = sampling(times, *(value.get() for value in self.window))
                self.times.set(f"轨迹 {times[0]:g}–{times[-1]:g} ps · {len(times)} 帧 · 预计采样 {len(frames)} 帧")
                runnable = True
            except ValueError as error:
                self.times.set(str(error))
            try:
                (receptor, partner), owners, (a, b) = self.selections()
                left = "＋".join([*receptor, *(self.ions_label(n) for n, side in owners.items() if side == "receptor")])
                right = "＋".join([*partner, *(self.ions_label(n) for n, side in owners.items() if side == "partner")])
                self.groups.set(f"{right}（{len(b):,} 个原子）与 {left}（{len(a):,} 个原子）的结合")
            except ValueError as error:
                self.groups.set(str(error))
                runnable = False
        else:
            self.times.set("")
            self.groups.set("")
        self.run_button.configure(state="normal" if runnable and not self.running and not self.checking else "disabled")

    def ions_label(self, number):
        return f"{self.info.ions[number]} {number}"

    def run(self):
        try:
            (receptor, partner), owners, _ = self.selections()
            overrides = {}
            for number, (_, radius, citation) in self.ions.items():
                if radius.get().strip() or citation.get().strip():
                    overrides[number] = (float(radius.get()), citation.get().strip())
            if not self.start_run(self, self.info, self.tools, receptor, partner, owners, overrides,
                                  tuple(value.get() for value in self.window), self.grid_spacing.get()):
                return
        except (ValueError, OSError) as error:
            messagebox.showerror("无法启动 MM/PBSA", str(error), parent=self)
            return
        self.running = True
        self.status.set("正在计算。运行日志显示当前阶段。")
        self.input_choice.configure(state="disabled")
        self.refresh()

    def load_result(self):
        if not self.result:
            return
        try:
            result = json.loads((self.result / "mmpbsa.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return
        self.show_result(self.result, result)

    def show_result(self, directory, result):
        self.result = directory
        self.running = False
        self.input_choice.configure(state="readonly")
        if result["state"] == "complete":
            energies = result["energy_kj_mol"]
            values = [f"{label}  {energies[key]['value']:.3f}（DH {energies[key]['debye_huckel']:.3f}）"
                      for key, label in (("dH", "ΔH"), ("-TdS", "−TΔS"), ("dG", "ΔG"))]
            self.status.set("MM/PBSA 已完成。")
            grid = result.get("pb_grid_target_angstrom", 0.5)
            self.summary.set(f"{directory.name} · {result['time_ps']['actual_frames']} 帧 · {grid:g} Å 目标网格 · kJ/mol\n"
                             + "\n".join(values))
        elif result["state"] == "failed":
            self.status.set("MM/PBSA 运行失败。")
            self.summary.set(f"{directory.name} · {result.get('stage', '输入检查')}\n{result.get('error', '')}")
        else:
            self.summary.set(f"{directory.name} · 运行记录尚无完成状态")
        self.refresh()

    def open_result(self):
        if self.result:
            os.startfile(self.result)
