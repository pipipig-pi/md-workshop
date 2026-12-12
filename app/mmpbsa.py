"""Run and archive Windows MM/PBSA independently of the simulation stages."""

import csv
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import tempfile

from mmpbsa_inputs import FLOAT, ToolRun, allocate_run, discover, file_signature, frame_times
from mmpbsa_inputs import inspect_input, recorded_folder, sampling, stage_file
from mmpbsa_script import REFERENCE, adapted_script
from trajectory_analysis import append_ndx
from workflow import project_lock, write_json


RECEPTOR = "WBReceptor"
PARTNER = "WBPartner"
COMPLEX = "WBComplex"
RAW_ENERGY = "_pid~MMPBSA.dat"
RAW_RESIDUES = "_pid~res_MMPBSA.dat"
ENERGY_COLUMNS = (
    "binding", "binding_DH", "MM", "MM_DH", "PB", "SA", "Coulomb", "Coulomb_DH",
    "VDW", "PB_complex", "PB_receptor", "PB_partner", "SA_complex", "SA_receptor", "SA_partner",
)


def sha256(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            value.update(block)
    return value.hexdigest()


def preload(root, data, source, tools):
    with tempfile.TemporaryDirectory(prefix="gmx-mmpbsa-check-") as temporary:
        return inspect_input(root, data, source, ToolRun(tools, Path(temporary)))


def csv_table(path, headers, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.writer(stream)
        writer.writerow(headers)
        writer.writerows(rows)


def number_text(number):
    return format(number, ".12g")


def prepare_trajectory(run, source, receptor, partner, window):
    work = run.work
    trajectory = "input" + source.trajectory.suffix.lower()
    stage_file(source.trajectory, work / trajectory)
    stage_file(source.tpr, work / "input.tpr")
    combined = sorted(receptor + partner)
    if len(combined) > 99999:
        raise ValueError("所选复合体超过参考脚本的 PDB 原子编号上限 99,999。")
    index = work / "mmpbsa.ndx"
    append_ndx(index, {RECEPTOR: receptor, PARTNER: partner, COMPLEX: combined})
    begin, end, interval = map(number_text, window)
    run.command(work, "trjconv", "-s", "input.tpr", "-f", trajectory, "-n", index.name,
                "-o", "whole.xtc", "-pbc", "whole", "-b", begin, "-e", end, "-dt", interval,
                stdin=f"{COMPLEX}\n")
    run.command(work, "convert-tpr", "-s", "input.tpr", "-n", index.name, "-o", "complex.tpr",
                stdin=f"{COMPLEX}\n")
    times = frame_times(run, "whole.xtc", "complex.tpr")
    mapped = {original: local for local, original in enumerate(combined, 1)}
    append_ndx(work / "complex.ndx", {RECEPTOR: [mapped[n] for n in receptor],
                                     PARTNER: [mapped[n] for n in partner], COMPLEX: mapped.values()})
    for source_name, target, options, groups in (
        ("whole.xtc", "centered.xtc", ("-pbc", "mol", "-center"), (PARTNER, COMPLEX)),
        ("centered.xtc", "clustered.xtc", ("-pbc", "cluster"), (COMPLEX, COMPLEX)),
        ("clustered.xtc", "_pid.pdb", ("-fit", "rot+trans"), (PARTNER, COMPLEX)),
    ):
        run.command(work, "trjconv", "-s", "complex.tpr", "-f", source_name, "-n", "complex.ndx",
                    "-o", target, *options, stdin="\n".join(groups) + "\n")
    return times


def check_pdb(path, times, n_atoms):
    frame_times = []
    count = 0
    models = 0
    with path.open(encoding="ascii", errors="replace") as stream:
        for line in stream:
            if line.startswith("TITLE"):
                if match := re.search(rf"\bt=\s*({FLOAT})", line):
                    frame_times.append(float(match[1]))
            elif line.startswith(("ATOM  ", "HETATM")):
                count += 1
                if int(line[6:11]) != count:
                    raise ValueError("拟合 PDB 的原子编号与约化 TPR 顺序不一致。")
            elif line.startswith("ENDMDL"):
                if count != n_atoms:
                    raise ValueError(f"拟合轨迹第 {models+1} 帧的原子数与分组不一致。")
                count = 0
                models += 1
    if models != len(times) or len(frame_times) != len(times) or count:
        raise ValueError("拟合 PDB 的帧数或时间戳与采样轨迹不一致。")
    if any(not math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-3) for a, b in zip(frame_times, times)):
        raise ValueError("拟合 PDB 的时间戳与采样轨迹不一致。")


def parameters(path, receptor, partner, ions, overrides, manifest, archive):
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 3:
        raise ValueError("参考脚本未生成有效的 TPR 参数表。")
    try:
        types = int(lines[1])
        if types <= 0:
            raise ValueError("没有非键参数。")
        for number, line in enumerate(lines[2:2 + types]):
            fields = line.split()
            if len(fields) != 2 * types + 1 or int(fields[0]) != number:
                raise ValueError("C6/C12 参数矩阵不完整。")
            if any(not math.isfinite(float(field)) for field in fields[1:]):
                raise ValueError("C6/C12 参数矩阵含无效数值。")
        rows = [line.split() for line in lines[2 + types:]]
        numbers = sorted(receptor + partner)
        if len(rows) != len(numbers):
            raise ValueError(f"参数表有 {len(rows)} 条记录，预期 {len(numbers)} 条。")
        charges = {"Pro": 0.0, "Lig": 0.0}
        receptor = set(receptor)
        invalid = []
        table = []
        for local, (row, number) in enumerate(zip(rows, numbers, strict=True), 1):
            side = "Pro" if number in receptor else "Lig"
            if len(row) != 11 or int(row[0]) != local or int(row[6]) != number or row[-1] != side:
                raise ValueError(f"参数表第 {local} 行与输入索引不一致。")
            charge, radius, sigma, epsilon = (float(row[i]) for i in (1, 2, 4, 5))
            if not all(math.isfinite(v) for v in (charge, sigma, epsilon)) or not 0 <= int(row[3]) < types:
                raise ValueError(f"原子 {number} 的电荷或 Lennard-Jones 参数无效。")
            label = ions.get(number, row[9])
            source = "参考脚本 mBondi"
            if number in overrides:
                if number not in ions:
                    raise ValueError(f"原子 {number} 不是可指定 PB 半径的结构离子。")
                radius, source = overrides[number]
                radius = float(radius)
                if not source.strip() or not math.isfinite(radius) or radius <= 0:
                    raise ValueError(f"请填写原子 {number} 的正数 PB 半径及参数来源。")
                row[2] = format(radius, ".12g")
            if not math.isfinite(radius) or radius <= 0:
                invalid.append(f"{label} · 原子 {number} · PB 半径 {radius:g} Å · {source}")
            table.append((number, local, side, label, row[8], charge, radius, source, sigma, epsilon))
            charges[side] += charge
    except (IndexError, ValueError) as error:
        raise ValueError(f"无法核对 TPR 原子参数。{error}") from error
    manifest["charge_e"] = {"receptor": charges["Pro"], "partner": charges["Lig"]}
    manifest["structural_ions"] = [dict(atom=row[0], name=row[3], charge_e=row[5], pb_radius_angstrom=(
        row[6] if math.isfinite(row[6]) else None), source=row[7], lj_sigma_angstrom=row[8], lj_epsilon_kj_mol=row[9])
        for row in table if row[0] in ions]
    csv_table(archive / "atom-parameters.csv", ("TPR atom", "complex atom", "side", "atom", "residue ID", "charge (e)",
              "PB radius (Å)", "radius source", "LJ sigma (Å)", "LJ epsilon (kJ/mol)"), table)
    path.write_text("\n".join([*lines[:2 + types], *(" ".join(row) for row in rows)]) + "\n", encoding="utf-8", newline="\n")
    if invalid:
        raise ValueError("PB 半径校验失败，尚未启动 APBS。\n" + "\n".join(invalid[:12]))


def verify_energy(work, times, archive):
    lines = (work / RAW_ENERGY).read_text(encoding="utf-8").splitlines()
    prefix = re.compile(r"^\s*_pid~frame(\d+)\s+(.+)$")
    summary_pattern = re.compile(rf"\s*(dH|-TdS|dG)=\s*({FLOAT})\s*\(\s*({FLOAT})\s*\)")
    summary, rows = {}, {}
    for line in lines:
        if match := prefix.match(line):
            index = int(match[1])
            values = [float(part) for part in re.findall(FLOAT, match[2])]
            if len(values) != len(ENERGY_COLUMNS) or index in rows or not all(map(math.isfinite, values)):
                raise ValueError(f"第 {index} 帧的 MM/PBSA 分项缺失、重复或无效。")
            rows[index] = values
        if match := summary_pattern.match(line):
            summary[match[1]] = {"value": float(match[2]), "debye_huckel": float(match[3])}
    if set(rows) != set(range(1, len(times) + 1)) or summary.keys() != {"dH", "-TdS", "dG"}:
        raise ValueError("MM/PBSA 能量表帧数或 ΔH、−TΔS、ΔG 汇总不完整。")
    if any(not math.isfinite(value) for pair in summary.values() for value in pair.values()):
        raise ValueError("MM/PBSA 汇总含非有限能量。")
    for key in ("value", "debye_huckel"):
        if not math.isclose(summary["dH"][key] + summary["-TdS"][key], summary["dG"][key], abs_tol=0.003):
            raise ValueError("MM/PBSA 的 ΔH、−TΔS 和 ΔG 汇总不一致。")
    residue_lines = (work / RAW_RESIDUES).read_text(encoding="utf-8").splitlines()
    labels = re.findall(r"([PL]~\S+?)\(with DH\)", residue_lines[0])
    if not labels or len(set(labels)) != len(labels):
        raise ValueError("逐残基 MM/PBSA 标签缺失或重复。")
    residue_rows = []
    for line in residue_lines[1:]:
        if match := prefix.match(line):
            index = int(match[1])
            values = [float(part) for part in re.findall(FLOAT, match[2])]
            if len(values) != 2 * len(labels) or not all(map(math.isfinite, values)):
                raise ValueError(f"第 {index} 帧的逐残基能量不完整。")
            residue_rows.append((index, *values))
    if [row[0] for row in residue_rows] != list(range(1, len(times) + 1)):
        raise ValueError("逐残基 MM/PBSA 的有效帧数不一致。")
    csv_table(archive / "binding-energy.csv", ("frame", "time (ps)", *[f"{key} (kJ/mol)" for key in ENERGY_COLUMNS]),
              ((i, time, *rows[i]) for i, time in enumerate(times, 1)))
    csv_table(archive / "residue-energy.csv", ("frame", "time (ps)", *(f"{label} {key} (kJ/mol)" for label in labels
              for key in ("binding", "binding_DH"))), ((i, times[i-1], *row) for i, *row in residue_rows))
    return summary


def archive_outputs(work, directory):
    for pattern in ("*.dat", "*.out", "*.apbs", "_pid.*", "mmpbsa.ndx", "complex.ndx", "run-mmpbsa.bash", "run-tool.bash"):
        for path in work.glob(pattern):
            if path.is_file():
                shutil.copyfile(path, directory / path.name)


def identity_files(root, data, source):
    md = recorded_folder(root, data["phases"]["md"])
    production = [file for file in md.iterdir() if file.is_file() and file.suffix.casefold() in {".xtc", ".trr", ".tpr", ".cpt"}]
    return sorted(set([*production, *source.files()]))


def run_mmpbsa(root, inspection, tools, receptor_groups, partner_groups, assignments, overrides, window, emit, *, grid=0.5):
    try:
        grid = float(grid)
    except (TypeError, ValueError) as error:
        raise ValueError("请输入有效的 PB 网格目标间距（Å）。") from error
    if not math.isfinite(grid) or grid <= 0:
        raise ValueError("PB 网格目标间距须为正数。")
    root = root.resolve()
    with project_lock(root):
        data, candidates = discover(root)
        source = inspection.files
        if source not in candidates or tuple(file_signature(path) for path in source.files()) != inspection.signatures:
            raise ValueError("项目输入已经变化。请重新读取配套轨迹、TPR 和索引。")
        receptor, partner = inspection.selections(receptor_groups, partner_groups, assignments)
        begin, end, interval, predicted = sampling(inspection.times, *window)
        if set(overrides) - (set(receptor) | set(partner)):
            raise ValueError("请只为本次已纳入的结构离子设置 PB 半径。")
        directory = allocate_run(root)
        manifest = {"state": "running", "source": source.source, "atom_count": inspection.atoms,
                    "trajectory": str(source.trajectory), "tpr": str(source.tpr),
                    "source_index": str(source.index) if source.index else None,
                    "versions": inspection.versions, "tools": {key: str(getattr(tools, key)) for key in ("bash", "gmx", "apbs")},
                    "time_ps": {"begin": begin, "end": end, "interval": interval, "predicted_frames": len(predicted),
                                "source_frames": len(inspection.times)},
                    "groups": {"receptor": list(receptor_groups), "partner": list(partner_groups),
                               "receptor_atoms": len(receptor), "partner_atoms": len(partner), "ions": assignments},
                    "script_sha256": sha256(REFERENCE), "pb_grid_target_angstrom": grid}
        manifest_path = directory / "mmpbsa.json"
        write_json(manifest_path, manifest)

        def step(label, description):
            manifest["stage"] = label
            emit("substep", (label, description))
            emit("log", f"{label} · {description}")

        try:
            files = identity_files(root, data, source)
            before = {str(path.relative_to(root)): sha256(path) for path in files}
            manifest["original_sha256"] = before
            with (directory / "mmpbsa.log").open("w", encoding="utf-8") as log, (
                tempfile.TemporaryDirectory(prefix="gmx-mmpbsa-")
            ) as temporary:
                work = Path(temporary)
                run = ToolRun(tools, work, log, emit)
                try:
                    step("核对输入", f"{source.trajectory.name} · {source.tpr.name} · {len(receptor):,}/{len(partner):,} 原子")
                    manifest["versions"] = run.versions()
                    step("采样与轨迹预处理", f"{begin:g}–{end:g} ps，每 {interval:g} ps，预计 {len(predicted)} 帧")
                    times = prepare_trajectory(run, source, receptor, partner, (begin, end, interval))
                    manifest["time_ps"]["actual_frames"] = len(times)
                    manifest["time_ps"]["sampling_matches_preview"] = tuple(predicted) == times
                    if tuple(predicted) != times:
                        emit("log", f"按 GROMACS 的实际采样结果分析 {len(times)} 帧，时间戳见 frames.csv。")
                    csv_table(directory / "frames.csv", ("frame", "time (ps)"), enumerate(times, 1))
                    check_pdb(work / "_pid.pdb", times, len(receptor) + len(partner))
                    (work / "run-mmpbsa.bash").write_text(adapted_script(), encoding="utf-8", newline="\n")
                    args = ("run-mmpbsa.bash", "-f", "whole.xtc", "-s", "input.tpr",
                            "-n", "mmpbsa.ndx", "-pro", RECEPTOR, "-lig", PARTNER)
                    step("核对电荷与半径", f"已采到 {len(times)} 帧，逐原子检查 PB 半径")
                    run.call(*args, env={"WB_STAGE": "2", "WB_GRID": number_text(grid)}, label="TPR 参数提取")
                    parameters(work / "_pid.qrv", receptor, partner, inspection.ions, overrides, manifest, directory)
                    step("MM/PBSA 与 APBS", f"逐帧计算 {len(times)} 帧的结合能")
                    try:
                        run.call(*args, env={"WB_STAGE": "3", "WB_GRID": number_text(grid)}, label="MM/PBSA 与 APBS")
                    except ValueError as error:
                        for output in work.glob("_pid~frame*.out"):
                            flags = ("Unable to allocate memory", "Out of memory")
                            with output.open(encoding="utf-8", errors="replace") as stream:
                                if any(any(flag in line for flag in flags) for line in stream):
                                    raise ValueError(f"APBS 在 {grid:g} Å 目标网格上内存不足。可调整网格间距后重跑。"
                                                     f"\n详见 {output.name}。") from error
                        raise
                    step("核对能量与归档", "检查逐帧能量、逐残基能量和汇总")
                    manifest["energy_kj_mol"] = verify_energy(work, times, directory)
                finally:
                    archive_outputs(work, directory)
                    after = {str(path.relative_to(root)): sha256(path) for path in files}
                    manifest["original_sha256_verified"] = before == after
                    if before != after:
                        raise ValueError("分析期间生产文件或源分析文件的校验值发生变化。")
        except (OSError, ValueError, RuntimeError, IndexError) as error:
            manifest.update(state="failed", error=str(error))
            emit("log", str(error))
        else:
            manifest["state"] = "complete"
        finally:
            write_json(manifest_path, manifest)
        return directory, manifest
