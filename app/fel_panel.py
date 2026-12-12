"""Choose FEL inputs, configure the plots and preview saved images."""

from dataclasses import replace
from pathlib import Path
import os
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from display import ScrollArea, pixels, size_window, work_bounds, wrap_to_width
from fel import FelParameters, PLOTS, REFERENCE_TEMPERATURE, REPORT, TITLE
from fel_data import FelInput, SCOPES, imported_data, project_sources
from fel_runtime import REFERENCE_DIR, find_runtime
from fel_style import COLORMAPS, METHODS_2D, METHODS_3D, PlotStyle
from workflow import Settings, read_project


SOURCES = {"已有工作台项目": "project", "手选 RMSD 与 RG 文件": "pair", "导入三列 output.xvg": "combined"}
TIME_UNITS = {"自动读取": "auto", "ps": "ps", "ns": "ns"}
PROJECT_INPUTS = {"使用已有分析曲线": "project", "从生产轨迹计算所选曲线": "trajectory"}
SCOPE_2D = (
    ("cmap2", "色图", COLORMAPS), ("method2", "插值方式", METHODS_2D),
    ("width2", "图宽（英寸）"), ("height2", "图高（英寸）"), ("dpi2", "分辨率（DPI）"),
    ("xticks2", "横轴刻度间隔数"), ("yticks2", "纵轴刻度间隔数"), ("title2", "图标题"),
)
SCOPE_3D = (
    ("cmap3", "色图", COLORMAPS), ("method3", "插值方式", METHODS_3D), ("refine", "插值网格细化倍数"),
    ("rows", "曲面采样行数"), ("columns", "曲面采样列数"),
    ("elevation", "俯仰角（°）"), ("azimuth", "方位角（°）"), ("projection", "显示底面等高线"),
    ("contours", "投影等高线数量"), ("alpha", "投影不透明度（0–1）"),
    ("width3", "图宽（英寸）"), ("height3", "图高（英寸）"), ("dpi3", "分辨率（DPI）"), ("title3", "图标题"),
)
COMMON = (
    ("xlabel", "横轴标题"), ("ylabel", "纵轴标题"), ("energy_label", "能量与色条标题"),
    ("low", "色条下限（留空自动）"), ("high", "色条上限（留空自动）"),
)


class FelWindow(tk.Toplevel):
    def __init__(self, parent, project, start):
        super().__init__(parent)
        self.project, self.start = project, start
        self.input_project = None
        self.directory = self.last_success = None
        self.running = False
        self.previews = {}
        self.candidates = {"project": {}, "trajectory": {}}
        self.parameters = {}
        self.style_variables = {}
        self.style_choices = {}
        self.controls = {}
        self.title(TITLE)
        self.transient(parent)
        size_window(self, (890, 668), (635, 485), center_on=parent)
        self.protocol("WM_DELETE_WINDOW", self.close)
        self.bind("<Escape>", lambda _event: self.close())

        footer = ttk.Frame(self, padding=(12, 6, 12, 10))
        footer.pack(side="bottom", fill="x")
        self.action_buttons = {}
        for title, command in (
            ("打开结果目录", self.open_output), ("2D 预览", lambda: self.preview_plot(0)),
            ("3D 预览", lambda: self.preview_plot(1)), ("查看报告", lambda: self.open_output(REPORT)),
        ):
            button = self.action_buttons[title] = ttk.Button(footer, text=title, command=command, state="disabled")
            button.pack(side="left", padx=(0, 4))
        self.run_button = ttk.Button(footer, text="计算并出图", command=self.run, style="Primary.TButton")
        self.run_button.pack(side="right")
        self.redraw_button = ttk.Button(footer, text="重绘", command=lambda: self.run(redraw=True), state="disabled")
        self.redraw_button.pack(side="right", padx=(0, 5))

        self.status = tk.StringVar(self)
        status = ttk.Label(self, textvariable=self.status, style="Muted.TLabel", anchor="w", justify="left")
        status.pack(side="bottom", fill="x", padx=14, pady=4)
        wrap_to_width(status)

        tabs = ttk.Notebook(self)
        tabs.pack(fill="both", expand=True, padx=12, pady=(10, 0))
        body = self.add_tab(tabs, "输入与 SHAM")
        self.source = tk.StringVar(self, next(iter(SOURCES)) if project else "手选 RMSD 与 RG 文件")
        self.dropdown(body, 0, "数据来源", self.source, SOURCES, self.switch)
        self.project_frame = ttk.Frame(body)
        self.project_frame.grid(row=1, column=0, columnspan=4, sticky="ew")
        self.project_frame.columnconfigure(1, weight=1)
        self.project_path = tk.StringVar(self)
        self.path_row(self.project_frame, 0, "项目目录", self.project_path, self.browse_project, readonly=True)
        self.project_source = tk.StringVar(self, next(iter(PROJECT_INPUTS)))
        self.dropdown(self.project_frame, 1, "曲线来源", self.project_source, PROJECT_INPUTS, self.switch_project_input)
        self.metric = tk.StringVar(self)
        self.metric_choice = self.dropdown(self.project_frame, 2, "分析对象", self.metric, (), self.update_project_source)
        self.selection_detail = tk.StringVar(self)
        note = ttk.Label(self.project_frame, textvariable=self.selection_detail, width=1, justify="left", style="Muted.TLabel")
        note.grid(row=3, column=0, columnspan=4, sticky="ew", pady=(3, 6))
        wrap_to_width(note)

        self.file_rows = {}
        for index, (key, title) in enumerate((("rmsd", "RMSD 文件"), ("rg", "RG 文件"), ("combined", "三列 XVG")), 2):
            path = tk.StringVar(self)
            widgets = self.path_row(body, index, title, path, lambda value=path: self.browse(value))
            unit = tk.StringVar(self, "自动读取")
            picker = ttk.Combobox(body, textvariable=unit, values=tuple(TIME_UNITS), width=10, state="readonly")
            picker.grid(row=index, column=3, sticky="w", padx=(4, 0))
            self.controls[picker] = "readonly"
            self.file_rows[key] = (path, unit, (*widgets, picker))

        self.destination = tk.StringVar(self, str(project) if project else "")
        self.path_row(body, 5, "保存位置", self.destination, lambda: self.browse(self.destination, directory=True))
        self.allow_unmatched = tk.BooleanVar(self, False)
        self.checkbox(body, 6, "有未匹配帧时仅使用共同帧", self.allow_unmatched)
        button = ttk.Button(body, text="检查时间配对", command=self.check_pairing)
        button.grid(row=7, column=0, columnspan=4, sticky="w", pady=(3, 5))
        self.controls[button] = "normal"
        ttk.Button(body, text="打开参考文件夹", command=self.open_reference).grid(row=7, column=2, columnspan=2,
                                                                      sticky="e", pady=(3, 5))

        config = ttk.LabelFrame(body, text="SHAM 计算参数", padding=8)
        config.grid(row=8, column=0, columnspan=4, sticky="ew", pady=(5, 0))
        for index, (key, caption, value) in enumerate((
            ("temperature", "温度（K）", REFERENCE_TEMPERATURE), ("nx", "RMSD 网格数", 32),
            ("ny", "RG 网格数", 32), ("levels", "能级数", 25),
        )):
            self.parameters[key] = tk.StringVar(self, str(value))
            ttk.Label(config, text=caption).grid(row=index//2, column=(index%2)*2, sticky="w", padx=(0, 6))
            entry = ttk.Entry(config, width=9, textvariable=self.parameters[key])
            entry.grid(row=index//2, column=(index%2)*2+1, sticky="w", padx=(0, 14), pady=3)
            self.controls[entry] = "normal"

        self.add_style(tabs, "2D 绘图", SCOPE_2D)
        self.add_style(tabs, "3D 绘图", SCOPE_3D)
        self.add_style(tabs, "轴标题与色条", COMMON)
        if project:
            try:
                self.set_project(Path(project))
            except (OSError, ValueError, KeyError, TypeError) as error:
                self.selection_detail.set(f"无法读取当前项目。{error}")
        self.switch()

    def add_tab(self, tabs, title):
        scroll = ScrollArea(tabs, hide_when_fitted=True)
        tabs.add(scroll, text=title)
        body = ttk.Frame(scroll.content, padding=14)
        body.columnconfigure(1, weight=1)
        body.pack(fill="x")
        return body

    def label(self, parent, row, title):
        widget = ttk.Label(parent, text=title)
        widget.grid(row=row, column=0, sticky="w", padx=(0, 8), pady=3)
        return widget

    def path_row(self, parent, row, title, value, command, *, readonly=False):
        label = self.label(parent, row, title)
        entry = ttk.Entry(parent, textvariable=value, state="readonly" if readonly else "normal")
        entry.grid(row=row, column=1, sticky="ew", pady=3)
        button = ttk.Button(parent, text="选择…", command=command)
        button.grid(row=row, column=2, padx=(6, 0))
        self.controls[entry] = "readonly" if readonly else "normal"
        self.controls[button] = "normal"
        return label, entry, button

    def dropdown(self, parent, row, title, value, choices, command=None):
        self.label(parent, row, title)
        widget = ttk.Combobox(parent, textvariable=value, values=tuple(choices), state="readonly")
        widget.grid(row=row, column=1, columnspan=2, sticky="ew", pady=3)
        if command:
            widget.bind("<<ComboboxSelected>>", command)
        self.controls[widget] = "readonly"
        return widget

    def checkbox(self, parent, row, title, value):
        widget = ttk.Checkbutton(parent, text=title, variable=value, style="Analysis.TCheckbutton")
        widget.grid(row=row, column=0, columnspan=3, sticky="w", pady=4)
        self.controls[widget] = "normal"

    def add_style(self, tabs, title, items):
        body = self.add_tab(tabs, title)
        defaults = PlotStyle()
        for row, (key, label, *choice) in enumerate(items):
            value = getattr(defaults, key)
            if choice:
                options = choice[0]
                self.style_choices[key] = options
                var = self.style_variables[key] = tk.StringVar(self, next(k for k, v in options.items() if v == value))
                self.dropdown(body, row, label, var, options)
            elif isinstance(value, bool):
                self.checkbox(body, row, label, self.style_variables.setdefault(key, tk.BooleanVar(self, value)))
            else:
                self.label(body, row, label)
                var = self.style_variables[key] = tk.StringVar(self, "" if value is None else str(value))
                widget = ttk.Entry(body, textvariable=var)
                widget.grid(row=row, column=1, sticky="ew", pady=3)
                self.controls[widget] = "normal"

    def browse(self, value, *, directory=False):
        if directory:
            parent = Path(value.get()).expanduser()
            selected = filedialog.askdirectory(parent=self, title="选择 FEL 保存位置",
                                               initialdir=str(parent) if parent.is_dir() else None)
        else:
            selected = filedialog.askopenfilename(parent=self, filetypes=[("XVG 文件", "*.xvg"), ("所有文件", "*.*")])
        if selected:
            value.set(selected)

    def browse_project(self):
        previous = str(self.input_project) if self.input_project else ""
        selected = filedialog.askdirectory(parent=self, title="选择包含 project.json 的工作台项目")
        if selected:
            try:
                self.set_project(Path(selected))
            except (OSError, ValueError, KeyError, TypeError) as error:
                messagebox.showerror("无法读取项目", str(error), parent=self)
                return
            if self.destination.get() in {"", previous}:
                self.destination.set(selected)

    def set_project(self, folder):
        existing, calculated = project_sources(folder)
        self.candidates.update(project=existing, trajectory=calculated)
        self.input_project = folder
        self.project_path.set(str(folder))
        self.project_source.set(next(iter(PROJECT_INPUTS)) if existing or not calculated else tuple(PROJECT_INPUTS)[1])
        self.switch_project_input()

    def switch(self, _event=None):
        mode = SOURCES[self.source.get()]
        (self.project_frame.grid if mode == "project" else self.project_frame.grid_remove)()
        for key, (_, _, widgets) in self.file_rows.items():
            visible = mode == "combined" if key == "combined" else mode == "pair"
            for widget in widgets:
                (widget.grid if visible else widget.grid_remove)()
        self.status.set("请检查时间单位再计算。RMSD 和总 RG 的长度单位使用 nm。")

    def switch_project_input(self, _event=None):
        choices = self.candidates[PROJECT_INPUTS[self.project_source.get()]]
        self.metric_choice.configure(values=tuple(choices))
        self.metric.set(next(iter(choices), ""))
        self.update_project_source()

    def update_project_source(self, _event=None):
        source = self.candidates[PROJECT_INPUTS[self.project_source.get()]].get(self.metric.get())
        if not source:
            detail = "请选一个包含分析曲线或已完成生产模拟的工作台项目。"
        elif source.source == "trajectory":
            scope = SCOPES[source.scope]
            if source.scope in {"ligand", "complex", "ab", "c"}:
                fit = "以生产起点为参考，用受体骨架拟合。"
            else:
                ligand = Settings(**read_project(source.project)["settings"]).has_ligand
                fit = ("以生产起点为参考，用受体骨架拟合。" if ligand else
                       f"以能量最小化构象为参考，用{scope}原子拟合。")
            detail = f"将从项目轨迹计算{scope}的 RMSD 和总 RG。{fit} 使用项目的轨迹分析时间设置。"
        else:
            rmsd, rg = source.files
            detail = f"{rmsd.parent}\nRMSD {rmsd.name} · RG {rg.name}"
        self.selection_detail.set(detail)

    def selected_input(self):
        mode = SOURCES[self.source.get()]
        if mode == "project":
            choices = self.candidates[PROJECT_INPUTS[self.project_source.get()]]
            if self.metric.get() not in choices:
                raise ValueError("请先选择项目和一组 RMSD／RG 曲线。")
            return replace(choices[self.metric.get()], allow_unmatched=self.allow_unmatched.get())
        keys = ("combined",) if mode == "combined" else ("rmsd", "rg")
        paths = tuple(Path(self.file_rows[key][0].get().strip()).expanduser().resolve() for key in keys)
        if any(not p.is_file() or p.suffix.lower() != ".xvg" for p in paths):
            raise ValueError("请选择有效的 XVG 文件。")
        return FelInput(mode, paths, tuple(TIME_UNITS[self.file_rows[key][1].get()] for key in keys),
                        allow_unmatched=self.allow_unmatched.get())

    def check_pairing(self):
        try:
            source = self.selected_input()
            if source.source == "trajectory":
                self.status.set("先计算所选 RMSD 和 RG，日志将显示实际配对帧数。")
                return
            self.status.set(imported_data(source).summary)
        except (OSError, ValueError, KeyError) as error:
            self.status.set(str(error))

    def refresh(self):
        for widget, ready in self.controls.items():
            widget.configure(state="disabled" if self.running else ready)
        self.run_button.configure(state="disabled" if self.running else "normal")
        self.redraw_button.configure(state="normal" if self.last_success and not self.running else "disabled")

    def run(self, *, redraw=False):
        try:
            source = None if redraw else self.selected_input()
            root = self.destination.get().strip()
            if not root:
                raise ValueError("请选择 FEL 结果的保存路径。")
            if not redraw and source.source != "trajectory":
                data = imported_data(source)
                self.status.set(data.summary)
                data.validate(source.allow_unmatched)
            parameters = FelParameters.parse(**{key: var.get() for key, var in self.parameters.items()}) if not redraw else None
            style = PlotStyle.parse({key: self.style_choices.get(key, {}).get(var.get(), var.get())
                                     for key, var in self.style_variables.items()})
            if parameters:
                style.validate_grid_size(parameters.nx, parameters.ny)
            runtime = find_runtime()
            self.start(self, source, root, parameters, style, runtime, self.last_success if redraw else None)
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            messagebox.showerror(f"无法启动{TITLE}", str(error), parent=self)
            return
        self.running = True
        self.status.set("正在准备绘图环境和输入数据…")
        self.refresh()

    def show_step(self, step, detail):
        self.status.set(f"{step} · {detail}")

    def show_result(self, directory, result):
        self.directory = directory
        self.running = False
        success = result["state"] == "complete"
        if success:
            self.last_success = directory
            first, last = result["time_ps"]
            self.status.set(f"已完成 · {result['frames']:,} 帧 · {first:g}–{last:g} ps")
        else:
            self.status.set(f"{result.get('stage', '计算')}失败 · {result['error'].splitlines()[0]}")
        self.refresh()
        for title, button in self.action_buttons.items():
            button.configure(state="normal" if (directory if title == "打开结果目录" else self.last_success) else "disabled")
        if success:
            for index in (1, 0):
                self.preview_plot(index)
            self.arrange_previews()

    def open_reference(self):
        try:
            os.startfile(REFERENCE_DIR)
        except OSError as error:
            messagebox.showerror("无法打开 FEL 参考文件夹", f"{REFERENCE_DIR}\n{error}", parent=self)

    def open_output(self, name=None):
        folder = self.last_success if name else self.directory
        if folder:
            try:
                os.startfile(folder / name if name else folder)
            except OSError as error:
                messagebox.showerror("无法打开结果", str(error), parent=self)

    def preview_plot(self, index):
        if not self.last_success:
            return
        try:
            from PIL import Image, ImageTk
            filename = self.last_success / PLOTS[index]
            old = self.previews.get(index)
            if old and old.winfo_exists():
                if getattr(old, "filename", None) == filename:
                    old.lift()
                    return
                old.destroy()
            popup = self.previews[index] = tk.Toplevel(self)
            popup.title(("2D" if index == 0 else "3D") + " 自由能景观")
            popup.transient(self)
            popup.filename = filename
            size_window(popup, (730, 575), (500, 420), center_on=self)
            image_area = ttk.Label(popup, anchor="center")
            footer = ttk.Frame(popup, padding=(12, 5, 12, 10))
            footer.pack(side="bottom", fill="x")
            ttk.Button(footer, text="打开原图", command=lambda p=filename: self.open_image(p)).pack(side="left")
            ttk.Button(footer, text="关闭", command=popup.destroy).pack(side="right")
            image_area.pack(fill="both", expand=True)
            with Image.open(filename) as original:
                image = original.copy()
            image_info = ttk.Label(footer, anchor="center")
            image_info.pack(side="left", fill="x", expand=True, padx=6)
            # Fit the preview to the window using the saved PNG as the source.
            def resize(event):
                preview = image.copy()
                preview.thumbnail((max(1, event.width-12), max(1, event.height-12)), Image.Resampling.LANCZOS)
                image_area.photo = ImageTk.PhotoImage(preview, master=popup)
                image_area.configure(image=image_area.photo)
                zoom = 100 * preview.width / image.width
                image_info.configure(text=f"{filename.name}  ·  {image.width} × {image.height} px  ·  {zoom:.1f}%")
            image_area.bind("<Configure>", resize)
            popup.bind("<Escape>", lambda _event: popup.destroy())
        except (OSError, tk.TclError, ImportError) as error:
            self.status.set(f"已保存图像，可在结果目录打开。预览失败 · {error}")

    def arrange_previews(self):
        if not all(index in self.previews and self.previews[index].winfo_exists() for index in (0, 1)):
            return
        self.update_idletasks()
        left, top, right, bottom = work_bounds(self)
        first, second = (self.previews[index] for index in (0, 1))
        gap = pixels(self, 24)
        width = first.winfo_width() + second.winfo_width() + gap
        height = max(first.winfo_height(), second.winfo_height())
        if right - left < width + 2 * gap:
            return
        x = self.winfo_rootx() + (self.winfo_width() - width) // 2
        y = self.winfo_rooty() + (self.winfo_height() - height) // 2
        x = max(left, min(x, right - width - gap))
        y = max(top, min(y, bottom - height - pixels(self, 42)))
        first.geometry(f"+{x}+{y}")
        second.geometry(f"+{x + first.winfo_width() + gap}+{y}")

    def open_image(self, filename):
        try:
            os.startfile(filename)
        except OSError as error:
            messagebox.showerror("无法打开原图", str(error), parent=self)

    def close(self):
        if not self.running:
            self.destroy()

