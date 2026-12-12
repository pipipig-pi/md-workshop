"""Render ordered PDB states with the bundled headless PyMOL interpreter."""

import json
import sys
from pathlib import Path


WIDTH, HEIGHT = 1280, 720


def render_frames(pdb, roles_file, frame_count):
    import pymol2

    roles = json.loads(Path(roles_file).read_text(encoding="ascii"))
    with pymol2.PyMOL() as pymol:
        cmd = pymol.cmd
        cmd.set("retain_order", 1)
        cmd.load(pdb, "molecule", discrete=0, zoom=0)
        if cmd.count_states("molecule") != frame_count:
            raise RuntimeError("PyMOL 读取的构象数与 PDB 不一致。")
        cmd.hide("everything", "all")
        cmd.show("cartoon", "polymer.protein")
        cmd.util.cbc("polymer.protein", _self=cmd)
        for label, representation, color in (("ligand", "sticks", "orange"), ("ions", "spheres", "magenta")):
            indices = roles[label]
            if indices:
                cmd.select_list(label, "molecule", indices, mode="index")
                if cmd.count_atoms(label) != len(indices):
                    raise RuntimeError(f"PyMOL {label} 选组与 PDB 不一致。")
                cmd.show(representation, label)
                cmd.color(color, label)
        cmd.set("sphere_scale", 0.45)
        cmd.bg_color("black")
        cmd.set("ray_opaque_background", 1)
        cmd.set("ray_shadows", 0)
        cmd.set("antialias", 1)
        cmd.orient("all", state=1, animate=0)
        cmd.zoom("all", buffer=3, state=0, animate=0)
        view = cmd.get_view()
        for frame in range(1, frame_count + 1):
            cmd.frame(frame, trigger=0)
            cmd.set_view(view, animate=0)
            cmd.png(f"frame-{frame:06d}.png", WIDTH, HEIGHT, ray=1, quiet=1)
            print(f"FRAME {frame}", flush=True)


if __name__ == "__main__":
    render_frames(sys.argv[1], sys.argv[2], int(sys.argv[3]))
