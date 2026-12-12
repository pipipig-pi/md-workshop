import math
import os
import shutil
import subprocess
from dataclasses import dataclass
from functools import lru_cache


@dataclass(frozen=True)
class PdbSize:
    records: int
    heavy_atoms: int
    hydrogens: int
    residues: int
    diameter_nm: float

    def solvated_atoms(self, padding, water, salt, *, volume=None):
        water_density = {"spc": 32.6, "spce": 33.3, "tip3p": 33.0, "tip4p": 33.2, "tip4pew": 33.3}[water]
        sites = 4 if water in {"tip4p", "tip4pew"} else 3
        if volume is None:
            volume = (self.diameter_nm + 2 * padding) ** 3
        water_count = max(0, round((volume - 0.135 * self.residues) * water_density))
        added_ions = min(water_count, 2 * round(salt * 0.602214 * volume))
        solute = self.heavy_atoms + max(self.hydrogens, round(self.heavy_atoms * 0.96))
        return solute + sites * water_count - (sites - 1) * added_ions


def inspect_pdb(path, protein, water):
    info = path.stat()
    return _inspect_pdb(path, info.st_size, info.st_mtime_ns, protein, water)


@lru_cache(maxsize=8)
def _inspect_pdb(path, _length, _modified, protein, water):
    records = hydrogens = 0
    coordinates, residues = {}, set()
    models = 0
    with path.open(encoding="ascii", errors="replace") as source:
        for line in source:
            if line.startswith("MODEL "):
                models += 1
                if models > 1:
                    raise ValueError("检测到多个 PDB 构象。请选择单模型结构。")
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            records += 1
            residue = line[17:20].strip()
            if residue in water or residue not in protein:
                continue
            key = (line[21:27], line[12:16])
            xyz = tuple(float(line[start:start + 8]) for start in (30, 38, 46))
            if not all(map(math.isfinite, xyz)):
                raise ValueError("PDB 含有无效坐标。")
            element = line[76:78].strip().upper() or line[12:16].strip().lstrip("0123456789")[:1].upper()
            occupancy = float(line[54:60].strip() or "1")
            priority = (line[16] == " ", occupancy, line[16] == "A")
            if key not in coordinates or priority > coordinates[key][0]:
                coordinates[key] = priority, xyz, element
            residues.add(line[21:27])
    if not coordinates:
        raise ValueError("PDB 中未找到可估算的标准蛋白原子。")
    points = []
    for _, xyz, element in coordinates.values():
        points.append(xyz)
        hydrogens += element in {"H", "D"}
    # A few farthest-point sweeps approximate the cubic-box diameter in linear time.
    extremes = [min(points, key=lambda point: point[axis]) for axis in range(3)]
    def farthest(start):
        return max(points, key=lambda point: math.dist(start, point))
    diameter = max(math.dist(end, farthest(end)) for end in map(farthest, extremes)) / 10
    return PdbSize(records, len(points) - hydrogens, hydrogens, len(residues), diameter)


def gpu_name():
    executable = shutil.which("nvidia-smi")
    if not executable:
        return ""
    try:
        result = subprocess.run([executable, "--query-gpu=name", "--format=csv,noheader"],
                                timeout=5, capture_output=True, text=True, errors="replace",
                                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        names = result.stdout.strip().splitlines()
        return names[0].strip() if result.returncode == 0 and len(names) == 1 else ""
    except (OSError, subprocess.TimeoutExpired):
        return ""


@dataclass(frozen=True)
class Hardware:
    cpu: str = ""
    gpu: str = ""
    logical_threads: int = 0


def local_hardware():
    cpu = ""
    try:
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
            cpu = winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
    except (ImportError, OSError):
        pass
    return Hardware(cpu, gpu_name(), os.cpu_count() or 0)


@dataclass(frozen=True)
class Benchmark:
    atoms: int
    rates: tuple
    setup_seconds: float
    em_seconds: float


def steps_per_second(ns_per_day):
    return ns_per_day * 500000 / 86400  # local calibration used dt = 0.002 ps


# Historical timings for a large solvated system, converted to integration steps per second.
LARGE_SYSTEM_BENCHMARK = Benchmark(481369, tuple(map(steps_per_second, (98.184, 97.081, 99.09))), 3, 40)
LYSOZYME_BENCHMARK = Benchmark(33876, tuple(map(steps_per_second, (540.011, 454.746, 488.137))), 0.83, 3.77)
THREAD_SCALE = {4: 70.487 / 75.226, 8: 1, 12: 1, 16: 66.081 / 75.226}


def reference_for(atoms, device, hardware, engine, threads, benchmarks):
    calibrated = (hardware.cpu.casefold() == "amd ryzen 7 9800x3d 8-core processor"
                  and hardware.gpu.casefold() == "nvidia geforce rtx 5080"
                  and hardware.logical_threads == 16 and engine == ("2025.4", "CUDA"))
    if not calibrated or not atoms or device not in {"auto", "gpu"} or threads not in THREAD_SCALE:
        return None
    candidates = [ref for ref in benchmarks if 0.24 <= atoms / ref.atoms <= 4.2]
    return min(candidates, key=lambda ref: abs(math.log(atoms / ref.atoms)), default=None)


def estimate_seconds(atoms, threads, timings, reference, stages, rates, steps):
    expected = 0.0
    missing = []
    scale = atoms / reference.atoms if reference else 1
    for phase, timing in timings.items():
        if stages.get(phase, {}).get("done"):
            continue
        rate = rates.get(phase)
        if not rate and reference:
            rate = reference.rates[("nvt", "npt", "md").index(phase)] * THREAD_SCALE[threads] / max(0.35, scale)
        if timing.steps < 0 or not rate:
            missing.append(phase.upper())
        else:
            expected += max(0, timing.steps - steps.get(phase, stages.get(phase, {}).get("completed_steps", 0))) / rate
    for phase, label, typical in (("setup", "建系", reference.setup_seconds if reference else None),
                                  ("em", "最小化", reference.em_seconds if reference else None),
                                  ("analysis", "分析", None)):
        if stages.get(phase, {}).get("done"):
            continue
        if typical is not None:
            expected += max(1, typical * scale)
        else:
            missing.append(label)
    return expected, missing


def wall_time(seconds):
    if seconds < 90:
        return f"{max(1, round(seconds))} 秒"
    if seconds < 3600:
        return f"{round(seconds / 60)} 分钟"
    return f"{seconds / 3600:.1f} 小时"
