import tkinter as tk
import webbrowser
from tkinter import ttk

from display import pixels, size_window
from ligand_parameters import ATP_CHARGE_HINT, CHARGE_MATCH_HINT, ROUTE_ADVICE, ROUTES


ATP_ROWS = (
    ("O1A · α 磷酸末端氧（e）", "−0.90095", "−0.75910", "−0.87990", "−0.90410"),
    ("O2A · α 磷酸末端氧（e）", "−0.90095", "−0.27420", "−0.87990", "−0.90410"),
    ("O1G · γ 磷酸末端氧（e）", "−0.78512", "−0.79200", "−0.95260", "−1.03270"),
)
ATP_LINKS = (
    ("Meagher 参数 · 表 1", "https://pubs.rsc.org/en/content/articlepdf/2025/cp/d4cp04270k#page=3"),
    ("Hu 等 · 表 S1", "https://chemrxiv.org/engage/api-gateway/chemrxiv/assets/orp/resource/item/"
     "66d160c3f3f4b0529099531f/original/Chemrxiv20240830_TPffs.pdf#page=37"),
)
EGCG_ROWS = (
    ("羰基氧（e）", "−0.55302", "−0.24490", "−0.61047"),
    ("酯基单键氧（e）", "−0.41692", "−0.45340", "−0.51841"),
    ("环内醚氧（e）", "−0.30592", "−0.48000", "−0.47413"),
    ("同一个酚羟基的氧（e）", "−0.48812", "−0.50320", "−0.59365"),
    ("同一个酚羟基的氢（e）", "+0.43298", "+0.29230", "+0.44452"),
    ("羰基平衡键长（nm）", "0.12190", "0.12183", "0.12183"),
    ("羰基键伸缩力常数（kJ·mol⁻¹·nm⁻²）", "494,214", "533,627", "533,630"),
)
EGCG_LINKS = (
    ("RCSB · 中性 EGCG 结构", "https://www.rcsb.org/ligand/KDH"),
    ("Loschwitz 等 · EGCG 拓扑", "https://data.mendeley.com/datasets/phxtv76n5s/3"),
)


class LigandComparison(tk.Toplevel):
    def __init__(self, parent):
        super().__init__(parent)
        root = parent.winfo_toplevel()
        self.title("小分子拓扑参数对比")
        self.transient(root)
        size_window(self, (1060, 465), (565, 360), center_on=root)
        self.bind("<Escape>", lambda _event: self.destroy())

        content = ttk.Frame(self, padding=12)
        content.pack(fill="both", expand=True)
        tabs = self.tabs = ttk.Notebook(content)
        tabs.pack(fill="both", expand=True)
        self.guide = self.add_guide(tabs)
        self.add_example(
            tabs, "ATP⁴⁻（−4 e）", ("Meagher 未缩放参数", "Hu 等 B3LYP–RESP"), ATP_ROWS,
            "两条路线使用同一 ATP⁴⁻ 结构，均生成 43 个原子，净电荷为 −4 e。"
            "O1A 与 O2A 在两套文献参数中取相同电荷，本次两条工作台路线得到的分布见表。",
            ATP_LINKS,
        )
        self.add_example(
            tabs, "中性 EGCG（0 e）", ("Loschwitz 等 GAFF＋RESP",), EGCG_ROWS,
            "两条路线使用同一份中性 EGCG MOL2，均生成 51 个原子，净电荷为 0 e。"
            "AmberTools 的羰基氧电荷更接近文献。Sobtop 的羰基平衡键长和力常数更接近文献。",
            EGCG_LINKS,
        )
        ttk.Button(content, text="关闭", command=self.destroy).pack(anchor="e", pady=(8, 0))

    def show_guide(self):
        self.tabs.select(self.guide)
        self.lift()

    def add_guide(self, tabs):
        page = ttk.Frame(tabs, padding=10)
        tabs.add(page, text="方法与电荷说明")
        text = tk.Text(page, wrap="word", relief="flat", width=1, height=1, bg="#ffffff",
                       padx=pixels(self, 12), pady=pixels(self, 8), spacing2=pixels(self, 4))
        text.pack(side="left", fill="both", expand=True)
        scrollbar = ttk.Scrollbar(page, orient="vertical", command=text.yview)
        scrollbar.pack(side="right", fill="y")
        text.configure(yscrollcommand=scrollbar.set)
        text.tag_configure("heading", font=("Microsoft YaHei UI", 10, "bold"), spacing3=pixels(self, 5))
        sections = (
            ("两种方法与运行环境", "\n\n".join(ROUTE_ADVICE.values())),
            ("配体与蛋白力场", "本工作台将 GAFF 或 GAFF2 配体与 AMBER 系列蛋白力场配套使用。"
                             "Sobtop 优先分配 GAFF 原子类型，必要时用 UFF 补充。"),
            ("ATP 的 −3 e 与 −4 e", ATP_CHARGE_HINT + "在模板确认中选择「否」时，请提供对应 −4 e 的 ATP⁴⁻ .mol2 文件。"),
            ("电荷不匹配怎么处理", CHARGE_MATCH_HINT),
        )
        for title, description in sections:
            text.insert("end", title + "\n", "heading")
            text.insert("end", description + "\n\n")
        text.configure(state="disabled")
        return page

    def add_example(self, tabs, title, references, rows, description, sources):
        page = ttk.Frame(tabs, padding=10)
        tabs.add(page, text=title)

        summary = ttk.Label(page, text=description, justify="left", style="Muted.TLabel", width=1)
        summary.pack(fill="x", pady=(0, 7))
        summary.bind("<Configure>", lambda event: summary.configure(wraplength=event.width))

        links = ttk.Frame(page)
        links.pack(side="bottom", fill="x", pady=(7, 0))
        for label, url in sources:
            ttk.Button(links, text=label, command=lambda url=url: webbrowser.open(url, new=2)).pack(
                side="left", padx=(0, 5))

        table = ttk.Frame(page)
        table.pack(fill="both", expand=True)
        table.columnconfigure(0, weight=1)
        table.rowconfigure(0, weight=1)
        headings = ("参数与单位", ROUTES["am1bcc"], ROUTES["openbabel"], *references)
        columns = tuple(str(i) for i in range(len(headings)))
        values = ttk.Treeview(table, columns=columns, show="headings", selectmode="none", height=len(rows))
        for column, label in zip(columns, headings):
            values.heading(column, text=label)
            first = column == "0"
            width = pixels(self, 275 if first else 170)
            values.column(column, width=width, minwidth=width, anchor="w" if first else "center")
        for row in rows:
            values.insert("", "end", values=row)
        values.grid(row=0, column=0, sticky="nsew")
        vertical = ttk.Scrollbar(table, orient="vertical", command=values.yview)
        horizontal = ttk.Scrollbar(table, orient="horizontal", command=values.xview)
        vertical.grid(row=0, column=1, sticky="ns")
        horizontal.grid(row=1, column=0, sticky="ew")
        values.configure(yscrollcommand=vertical.set, xscrollcommand=horizontal.set)
