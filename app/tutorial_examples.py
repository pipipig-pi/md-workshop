"""Built-in structures and the 2018 GROMACS tutorial chooser."""

from pathlib import Path
import tkinter as tk
from tkinter import ttk
import webbrowser

from PIL import Image, ImageOps, ImageTk

from display import pixels, size_window
from ligand_workflow import compare_heavy_atoms, heavy_mol2, heavy_pdb, mol2_atoms
from lysozyme import PRESET as WATER_PRESET, STRUCTURE as WATER_PDB


TUTORIAL_ROOT = "http://www.mdtutorials.com/gmx/2018/"
COMPLEX_PRESET = "3htb-2018"
COMPLEX_PDB = Path(__file__).with_name("demo-3htb.pdb")
JZ4_MOL2 = Path(__file__).with_name("demo-jz4.mol2")
EXAMPLES = {
    WATER_PRESET: ("Lysozyme in Water · 1AKI", "Lysozyme-in-Water-1AKI", WATER_PDB, "lysozyme/index.html",
                   "纯蛋白实例 · OPLS-AA/L + SPC/E"),
    COMPLEX_PRESET: ("Protein-Ligand Complex · 3HTB", "Protein-Ligand-Complex-3HTB", COMPLEX_PDB, "complex/index.html",
                     "T4 溶菌酶 L99A/M102Q 与 JZ4（2-丙基苯酚）"),
}
COMPLEX_METHOD = "工作台默认 AMBER14SB_parmbsc1 / TIP3P + GAFF（Open Babel＋Sobtop）"
TUTORIAL_METHOD = "原教程使用 CHARMM36m + CGenFF"


def validate_jz4(ligand):
    """The bundled bond orders belong only to the experimental 3HTB pose."""
    if not ligand or not JZ4_MOL2.is_file():
        raise ValueError("3HTB 实例缺少配体 JZ4 或其键级文件。")
    atoms = mol2_atoms(JZ4_MOL2, require_connected=True)
    lines = [line for line in ligand["pdb"].splitlines() if line.startswith(("ATOM  ", "HETATM"))]
    compare_heavy_atoms(heavy_pdb(lines), heavy_mol2(atoms))


def choose_tutorial(parent, load):
    dialog = tk.Toplevel(parent)
    dialog.title("载入实例")
    dialog.transient(parent)
    width, height = size_window(dialog, (760, 422), (640, 390), center_on=parent)
    text_width = max(1, min(pixels(dialog, 330), width // 2 - pixels(dialog, 39)))
    cover_size = (pixels(dialog, 228), max(1, min(pixels(dialog, 220), height - pixels(dialog, 178))))
    body = ttk.Frame(dialog, padding=(12, 8))
    body.pack(fill="both", expand=True)
    body.columnconfigure((0, 1), weight=1, uniform="tutorial")
    ttk.Label(body, text="Justin A. Lemkul · 2018 GROMACS 教程", style="Heading.TLabel").grid(
        row=0, columnspan=2, sticky="w", pady=(0, 10))
    dialog.covers = []

    def accept(key):
        dialog.destroy()
        load(key)

    for column, (key, (title, _, pdb, page, description)) in enumerate(EXAMPLES.items()):
        card = ttk.LabelFrame(body, text=title, padding=(10, 7))
        card.grid(row=1, column=column, sticky="nsew", padx=(0, 6) if column == 0 else (6, 0))
        cover_path = pdb.with_suffix(".png")
        if cover_path.is_file():
            with Image.open(cover_path) as source:
                cover = ImageOps.pad(source.convert("RGB"), cover_size, Image.Resampling.LANCZOS, color="white")
            image = ImageTk.PhotoImage(cover, master=dialog)
            dialog.covers.append(image)
            ttk.Label(card, image=image).pack(pady=(0, 6))
        ttk.Label(card, text=description, wraplength=text_width).pack(anchor="w")
        if key == COMPLEX_PRESET:
            ttk.Label(card, text=f"{COMPLEX_METHOD}\n{TUTORIAL_METHOD}", wraplength=text_width,
                      justify="left", style="Muted.TLabel").pack(anchor="w", pady=(2, 0))
        buttons = ttk.Frame(card)
        buttons.pack(side="bottom", fill="x", pady=(7, 0))
        ttk.Button(buttons, text="打开教程", command=lambda url=page: webbrowser.open(TUTORIAL_ROOT + url)).pack(side="left")
        ttk.Button(buttons, text="载入", style="Primary.TButton", command=lambda item=key: accept(item)).pack(side="right")
    ttk.Button(body, text="2018 教程总览", command=lambda: webbrowser.open(TUTORIAL_ROOT + "index.html")).grid(
        row=2, columnspan=2, sticky="w", pady=(9, 0))
    dialog.minsize(*size_window(dialog, center_on=parent))
    dialog.bind("<Escape>", lambda _event: dialog.destroy())
    dialog.grab_set()
