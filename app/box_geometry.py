"""Measure GROMACS box geometries from their actual GRO vectors."""

import math
import subprocess
import tempfile
from pathlib import Path


BOX_SHAPES = {"立方盒": "cubic", "主轴对齐长方体": "rectangular",
              "菱形十二面体": "dodecahedron", "截角八面体": "octahedron"}


def box_arguments(coordinates, padding, shape="cubic", *, output="box.gro"):
    gmx_shape = "triclinic" if shape == "rectangular" else shape
    return ["editconf", "-f", str(coordinates), "-o", output, "-c", "-d", str(padding), "-bt", gmx_shape,
            *(("-princ",) if shape == "rectangular" else ())]


def gro_box_volume(path):
    with path.open("rb") as stream:
        stream.seek(max(0, path.stat().st_size - 512))
        values = tuple(map(float, stream.read().splitlines()[-1].split()))
    if len(values) == 3:
        volume = math.prod(values)
    elif len(values) == 9:
        xx, yy, zz, xy, xz, yx, yz, zx, zy = values
        volume = (xx * (yy * zz - yz * zy) - xy * (yx * zz - yz * zx) + xz * (yx * zy - yy * zx))
    else:
        raise ValueError("GRO 文件的模拟盒矢量格式无效。")
    if not math.isfinite(volume) or volume <= 0:
        raise ValueError("模拟盒体积无效。")
    return volume


def preview_volumes(engine, structure, pdb_text, padding, shape):
    with tempfile.TemporaryDirectory(prefix="gmx-box-") as temporary:
        work = Path(temporary)
        if pdb_text:
            structure = work / "solute.pdb"
            structure.write_text(pdb_text, encoding="ascii")
        for kind in dict.fromkeys(("cubic", shape)):
            selection = b"System\n" if kind == "rectangular" else b""
            result = subprocess.run([engine, *box_arguments(structure, padding, kind, output=f"{kind}.gro")],
                                    input=selection, capture_output=True, cwd=work, timeout=30,
                                    creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            if result.returncode:
                raise ValueError("GROMACS 无法从输入结构计算盒体积。")
        return gro_box_volume(work / f"{shape}.gro"), gro_box_volume(work / "cubic.gro")
