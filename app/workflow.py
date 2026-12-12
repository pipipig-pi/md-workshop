import json
import math
import msvcrt
import os
import re
import shutil
import subprocess
import tempfile
import threading
import time
from collections import deque
from contextlib import contextmanager
from dataclasses import asdict, dataclass, replace
from itertools import count
from pathlib import Path

from box_geometry import BOX_SHAPES, box_arguments, gro_box_volume
from command_parameters import (SELECTION_INPUT_FLAGS, TRAJECTORY_PREPARATION, apply_edit, arguments_by_flag,
                                validate_input, validate_mdrun_device)
from complex_analysis import ComplexAnalysis
from compute_device import DISABLE_GPU, cpu_arguments, effective_device
from force_fields import (SOLVENT_COORDINATES, amber_defaults_match, require_amber_force_field,
                          topology_defaults, water_model_menu)
from ligand_parameters import ROUTES, parameter_options
from ligand_workflow import (check_retained_ions, group_summary, manual_complex_groups, merge_complex,
                             prepare_ligand, simulation_index, validate_manual_ranges)
from lysozyme import PRESET as LYSOZYME_PRESET
from mdp import (EM_TEMPLATES, TEMPLATES, Timing, default_em_mdp, em_output_name, filename, parse_mdp, read_mdp,
                 read_text, template_text, upgrade_legacy_cg_mdp, validate_mdp, with_include, write_mdp)
from molecular_tools import BUNDLED_GROMACS, GROMACS_DEFAULT
from pdb_input import ligand_receptor, pdb_chain_preview, protein_pdb, validate_protein
from receptor_ions import ION_MODE, LIGAND_MODES, read_ion_receptor, receptor_with_ions, selected_receptor_ions
from run_commands import (analysis_window, ion_arguments, mdrun_arguments, minimization_input,
                          minimization_stages, phase_locked, record_command, threads_locked)
from trajectory_analysis import (CHAIN_OPTIONS, COMPLEX_CHAIN_GROUPS, COMPLEX_OPTIONS, DEFAULT_OPTIONS,
                                 LEGACY_CHAIN_GROUPS, OPTIONS, RMSF_SCOPE_VERSION, TrajectoryAnalysis,
                                 complex_option_applies, normalize_analysis_input, protein_atoms, read_ndx, selection_for)


PHASES = {
    "setup": "体系准备",
    "em": "能量最小化",
    "nvt": "NVT 平衡",
    "npt": "NPT 平衡",
    "md": "生产模拟",
    "analysis": "轨迹分析",
}
PHASE_DIRECTORIES = {phase: f"{index}-{phase}" for index, phase in enumerate(PHASES, 2)}
PHASE_DESCRIPTIONS = {
    "setup": "生成拓扑、建立盒子、溶剂化并加离子，为模拟准备初始体系。",
    "em": "调整原子坐标以降低势能，缓解初始结构中的原子重叠和过大的作用力。",
    "nvt": "保持粒子数和盒子体积固定，通过温度耦合让体系温度接近设定值。",
    "npt": "通过压力耦合让模拟盒体积调整，使体系在目标温度和压力下达到合适的密度。",
    "md": "依据生产阶段参数推进体系，保存轨迹和能量数据供后续分析。",
    "analysis": "处理周期性边界，计算结构和能量指标，并生成项目报告。",
}
COMMAND_STEPS = {
    "pdb2gmx": ("生成拓扑", "识别蛋白原子和残基，按所选力场补氢并生成拓扑。"),
    "editconf": ("建立模拟盒", "将蛋白居中并留出指定边距，为水分子和周期性边界提供空间。"),
    "solvate": ("溶剂化", "用水分子填充模拟盒，让蛋白质在水环境中进行模拟。"),
    "genion": ("加入离子", "用离子替换部分水分子，中和体系电荷并达到设置的盐浓度。"),
    "grompp": ("准备运行输入", "核对坐标、拓扑和 MDP 参数，生成 GROMACS 计算使用的 TPR 文件。"),
    "rms": ("计算 RMSD", "将结构与参考构象对齐，测量原子位置的总体偏离。"),
    "rmsf": ("计算 RMSF", "计算各残基随时间的局部位置波动。"),
    "gyrate": ("计算回旋半径（RG）", "衡量蛋白质整体构象的紧凑程度。"),
    "sasa": ("计算溶剂可及面积", "衡量蛋白质可与溶剂接触的表面积。"),
    "hbond": ("统计氢键", "按距离和角度条件统计轨迹中的氢键。"),
    "dssp": ("分析二级结构", "识别各帧中蛋白质的螺旋、折叠等二级结构。"),
    "energy": ("提取能量与热力学量", "从 EDR 文件读取能量、温度、压力或体积随时间的变化。"),
    "rama": ("计算拉氏图数据", "提取主链二面角，观察蛋白局部构象。"),
    "distance": ("计算分组间距离", "测量所选分组质心之间的距离。"),
}
INCLUDE = re.compile(rb'^\s*#\s*include\s+["<]([^">]+)[">]', re.MULTILINE)
STEP = re.compile(r"\bstep\s+(\d+)\b", re.IGNORECASE)
CHECKPOINT_TIME = re.compile(r"Last frame[^\r\n]*\btime\s+([\d.eE+-]+)")
DYNAMICS = {"nvt", "npt", "md"}
DT = 0.002


@dataclass(frozen=True)
class Settings:
    name: str
    gmx: str
    mode: str = "protein"
    force_field: str = "charmm36m"
    water: str = "tip3p"
    padding: float = 1.0
    salt: float = 0.15
    temperature: float = 300.0
    em_steps: int = 10000
    nvt_ps: float = 100.0
    npt_ps: float = 100.0
    md_ns: float = 1.0
    save_ps: float = 2.0
    device: str = "auto"
    threads: int = 8
    obabel: str = ""  # Accepted from older project files.
    box_shape: str = "cubic"

    @property
    def has_ligand(self):
        return self.mode in LIGAND_MODES

    def steps(self, phase):
        duration = {"nvt": self.nvt_ps, "npt": self.npt_ps, "md": self.md_ns * 1000}
        return self.em_steps if phase == "em" else round(duration[phase] / DT)

    def validate(self):
        if not self.name.strip():
            raise ValueError("请输入项目名称。")
        if self.mode not in {"protein", "prepared", *LIGAND_MODES} or self.device not in {"auto", "cpu", "gpu"}:
            raise ValueError("体系类型或计算设备无效。")
        if self.box_shape not in BOX_SHAPES.values():
            raise ValueError("请选择有效的模拟盒形状。")
        if self.has_ligand and not self.force_field:
            raise ValueError("请选择所选 GROMACS 引擎中的 AMBER 蛋白力场。")
        water_models = SOLVENT_COORDINATES if self.has_ligand else {"tip3p", "spce", "spc"}
        if not re.fullmatch(r"[a-zA-Z0-9_-]+", self.force_field) or self.water not in water_models:
            raise ValueError("力场或水模型无效。")
        limits = {
            "盒边距": (self.padding, 1, 10), "盐浓度": (self.salt, 0, 2),
            "温度": (self.temperature, 250, 400), "EM 步数": (self.em_steps, 100, 1000000),
            "NVT 时间": (self.nvt_ps, DT, 1000000), "NPT 时间": (self.npt_ps, DT, 1000000),
            "生产时间": (self.md_ns, 0.00002, 10000), "保存间隔": (self.save_ps, DT, 10000),
            "线程数": (self.threads, 1, 128),
        }
        for label, (value, lower, upper) in limits.items():
            if not math.isfinite(value) or not lower <= value <= upper:
                raise ValueError(f"{label}必须在 {lower:g} 到 {upper:g} 之间。")
        if round(self.save_ps / DT) > self.steps("md") // 2:
            raise ValueError("保存间隔最多为生产模拟时间的一半。")
        if self.steps("md") // round(self.save_ps / DT) > 2_000_000:
            raise ValueError("预计轨迹超过 200 万帧，请增大保存间隔。")


def find_engine(path=""):
    path = path.strip()
    if path.startswith('"') and path.endswith('"'):
        path = path[1:-1].strip()
    if path:
        candidate = Path(path).expanduser().resolve()
        if candidate.is_file() and candidate.suffix.lower() == ".exe":
            return str(candidate)
        raise ValueError("请选择有效的 GROMACS 可执行文件（gmx.exe）。")
    if BUNDLED_GROMACS.is_file():
        return str(BUNDLED_GROMACS)
    candidate = shutil.which("gmx") or shutil.which("gmx_mpi")
    if not candidate and GROMACS_DEFAULT.is_file():
        candidate = str(GROMACS_DEFAULT)
    if not candidate:
        raise ValueError("系统找不到 GROMACS。请选择 gmx.exe。")
    return candidate


def engine_info(path):
    engine = Path(find_engine(path))
    command = [str(engine), "--version"]
    for _ in range(2):
        result = subprocess.run(command, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                                errors="replace", timeout=12, check=True, creationflags=subprocess.CREATE_NO_WINDOW)
        output = result.stdout + "\n" + result.stderr
        if output.strip():
            break
    if not output.strip():
        raise ValueError("GROMACS 未返回版本信息，请检查所选引擎是否能正常启动。")
    version = re.search(r"GROMACS version:\s*(\d{4})[^\r\n]*", output)
    if not version or int(version.group(1)) < 2024:
        raise ValueError("需要 GROMACS 2024 或更新版本。")
    prefix = re.search(r"Data prefix:\s*([^\r\n]+)", output)
    local_top = engine.parent.parent / "share" / "gromacs" / "top"
    reported_top = Path(prefix[1].strip()) / "share" / "gromacs" / "top" if prefix else None
    top = local_top if local_top.is_dir() else reported_top
    support = re.search(r"^GPU support:[ \t]*([^\r\n]+)", output, re.MULTILINE)
    return version.group(0).split(":", 1)[1].strip(), top, support[1].strip() if support else ""


def checkpoint_time(engine, path):
    result = subprocess.run([engine, "check", "-f", path.name], cwd=path.parent,
                            capture_output=True, text=True, errors="replace", timeout=10,
                            creationflags=subprocess.CREATE_NO_WINDOW)
    match = CHECKPOINT_TIME.search(result.stdout + result.stderr)
    if result.returncode or not match:
        raise ValueError(f"GROMACS 无法读取检查点 {path.name}。")
    value = float(match[1])
    if not math.isfinite(value):
        raise ValueError(f"检查点 {path.name} 的模拟时间无效。")
    return value



def production_timing(engine, tpr):
    if not tpr.is_file():
        raise CheckpointError("生产阶段缺少 md.tpr。")
    with tempfile.TemporaryDirectory(prefix="gmx-tpr-info-") as temporary:
        output = Path(temporary) / "timing.mdp"
        result = subprocess.run([engine, "dump", "-s", str(tpr), "-om", output.name], cwd=temporary,
                                stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                                text=True, errors="replace", timeout=30, creationflags=subprocess.CREATE_NO_WINDOW)
        if result.returncode or not output.is_file():
            raise CheckpointError(f"无法读取 {tpr.name} 的模拟步长和终点。{result.stderr.strip()[-500:]}")
        values = read_mdp(output)
        if not values or not {"nsteps", "dt", "tinit", "init-step"} <= values.keys():
            raise CheckpointError(f"{tpr.name} 中没有完整的步进参数。")
        return Timing.from_mdp(values)


def extended_timing(current, additional_ns):
    if current.steps <= 0 or not math.isfinite(additional_ns) or additional_ns <= 0:
        raise ValueError("请输入有效的追加时长（ns）。")
    steps = additional_ns * 1000 / current.dt
    if not math.isfinite(steps) or steps > 2**63 - 1 - current.steps:
        raise ValueError("追加时长超过 GROMACS 支持的步数范围。")
    extra_steps = round(steps)
    if not extra_steps:
        raise ValueError(f"追加时长至少需要一个时间步（{current.dt:g} ps）。")
    return replace(current, steps=current.steps + extra_steps)

def write_json(path, value):
    temporary = None
    try:
        with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as stream:
            temporary = Path(stream.name)
            json.dump(value, stream, ensure_ascii=False, indent=2)
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def copy_topology(source, target, root, out, visited):
    source = source.resolve()
    if source in visited:
        return
    visited.add(source)
    content = source.read_bytes()
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(content)
    for name in INCLUDE.findall(content):
        relative = Path(os.fsdecode(name))
        if relative.is_absolute() or relative.drive:
            raise ValueError(f"拓扑引用了绝对路径 {relative}。请改为同目录下的相对路径。")
        candidate = (source.parent / relative).resolve()
        if not candidate.is_relative_to(root):
            raise ValueError(f"拓扑引用超出所选目录 {relative}。请把依赖放到拓扑目录。")
        if not candidate.is_file():
            candidate = (root / relative).resolve()
        if candidate.is_file():
            if not candidate.is_relative_to(root):
                raise ValueError(f"拓扑依赖超出所选目录 {relative}。")
            copy_topology(candidate, out / candidate.relative_to(root), root, out, visited)
        # GROMACS resolves installed force-field includes and reports other missing files.


def gro_atom_count(structure):
    with structure.open(encoding="ascii", errors="replace") as file:
        file.readline()
        count = int(file.readline())
    if count <= 0:
        raise ValueError("GRO 的原子总数必须为正数。")
    return count


def read_chain_index(index, structure):
    atom_count = gro_atom_count(structure)
    chains = {"Protein_chain_A": set(), "Protein_chain_B": set()}
    current = None
    for line in index.read_text(encoding="utf-8-sig").splitlines():
        line = line.split(";", 1)[0].strip()
        if line.startswith("[") and line.endswith("]"):
            current = chains.get(line[1:-1].strip())
        elif line and current is not None:
            current.update(int(atom) for atom in line.split())
    left, right = chains.values()
    if not left or not right or left & right or min(left | right) < 1 or max(left | right) > atom_count:
        raise ValueError("索引需包含不重叠的 Protein_chain_A 和 Protein_chain_B，且原子编号必须与 GRO 对应。")


def project_folder_name(name):
    name = name.strip()
    stem = name.split(".", 1)[0].rstrip().upper()
    if (not name or name.endswith(".") or re.search(r'[<>:"/\\|?*\x00-\x1f]', name)
            or stem in {"CON", "PRN", "AUX", "NUL", "CONIN$", "CONOUT$"}
            or re.fullmatch(r"(?:COM|LPT)[1-9¹²³]", stem)):
        raise ValueError("请使用有效的 Windows 文件夹名称作为项目名称。")
    return name


def create_project(parent, settings, structure, topology=None, index=None, *, mdps=None, em_mdp=None, preset=None,
                   ligand=None, cif=None, chain_map=None, ligand_options=None, ions=None, trajectory_window=None,
                   command_edits=None, original_pdb=None, protein_input=None, tutorial=None):
    settings.validate()
    trajectory_window = analysis_window(trajectory_window or {})
    complex_system = settings.has_ligand
    if complex_system:
        require_amber_force_field(engine_info(settings.gmx)[1], settings.force_field, settings.water)
    ionic_receptor = settings.mode == ION_MODE
    folder_name = project_folder_name(settings.name)
    if em_mdp is None:
        em_mdp = default_em_mdp(settings.mode, tutorial=preset == LYSOZYME_PRESET)
    if em_mdp not in EM_TEMPLATES:
        raise ValueError("请选择能量最小化模板。")
    presets = {template: (mdps or {}).get(template) for template in TEMPLATES}
    for template, edited in presets.items():
        presets[template] = template_text(template, ligand=complex_system) if edited is None else edited
        validate_mdp(template, presets[template])
    structure = Path(structure).resolve()
    expected = ".gro" if settings.mode == "prepared" else ".pdb"
    if not structure.is_file() or structure.suffix.lower() != expected:
        raise ValueError(f"请选择有效的 {expected} 文件。")
    if settings.mode != "prepared":
        if protein_input is not None:
            protein = protein_pdb(protein_input.splitlines())
            if ionic_receptor:
                _, candidates = read_ion_receptor(structure)
                ions = selected_receptor_ions(candidates, ions)
        elif ionic_receptor and not (cif or original_pdb):
            protein, candidates = read_ion_receptor(structure)
            ions = selected_receptor_ions(candidates, ions)
        else:
            protein = validate_protein(structure)
            if ionic_receptor:
                ions = selected_receptor_ions(ions or [])
        if complex_system:
            protein, mapping = ligand_receptor(protein, require_two=ionic_receptor)
            chain_map = chain_map or mapping
            ligand = Path(ligand or "").resolve()
            if not ligand.is_file() or ligand.suffix.lower() not in {".pdb", ".mol2"}:
                raise ValueError("请选择配体 PDB 或 MOL2 文件。")
            if not ligand_options or ligand_options.get("route") not in ROUTES:
                raise ValueError("请选择小分子拓扑生成方式并填写配体净电荷。")
            ligand_options = parameter_options(ligand_options)
            if ionic_receptor:
                receptor = receptor_with_ions(protein, ions)
    else:
        topology = Path(topology or "").resolve()
        if not topology.is_file() or topology.suffix.lower() != ".top":
            raise ValueError("请选择与坐标配套的 .top 文件。")
        if index:
            index = Path(index).resolve()
            if not index.is_file() or index.suffix.lower() != ".ndx":
                raise ValueError("请选择有效的 .ndx 文件。")
            read_chain_index(index, structure)
    parent = Path(parent).resolve()
    parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".creating-project-", dir=parent) as temporary:
        directory = Path(temporary) / "project"
        inputs = directory / "1-input"
        inputs.mkdir(parents=True)
        ligand_config = {}
        if settings.mode != "prepared":
            (inputs / "protein.pdb").write_text(protein, encoding="ascii")
            shutil.copyfile(original_pdb or structure, inputs / "original.pdb")
            if cif:
                shutil.copyfile(cif, inputs / "original.cif")
            if complex_system:
                shutil.copyfile(ligand, inputs / ("ligand" + ligand.suffix.lower()))
                ligand_config = {"ligand_parameters": ligand_options}
                if ionic_receptor:
                    (inputs / "receptor.pdb").write_text(receptor, encoding="ascii")
                    ligand_config["structural_ions"] = [{key: ion[key] for key in
                                                         ("name", "chain", "residue", "segment", "element", "type", "charge_e")}
                                                        for ion in ions]
        else:
            shutil.copyfile(structure, inputs / "system.gro")
            copy_topology(topology, inputs / topology.name, topology.parent, inputs, set())
            if index:
                shutil.copyfile(index, inputs / "chains.ndx")
        mdp_folder = inputs / "mdp"
        mdp_folder.mkdir(exist_ok=True)
        for template, content in presets.items():
            write_mdp(mdp_folder / filename(template), content)
        write_json(directory / "project.json", {
            "settings": {key: value for key, value in asdict(settings).items() if key != "obabel"},
            "topology": "merge_topol.top" if complex_system else topology.name if topology else "topol.top",
            "input_folder": inputs.name, "em_mdp": em_mdp, "preset": preset,
            "chain_map": chain_map or [],
            **({"tutorial": tutorial} if tutorial else {}),
            **({"original_complex_pdb": True} if original_pdb else {}),
            "phases": {}, "message": "等待运行", "state": "ready",
            "trajectory_window": trajectory_window,
            "command_edits": command_edits or {},
            **ligand_config,
        })
        # Windows renames atomically and rejects an existing destination.
        for number in count(1):
            candidate = parent / (folder_name if number == 1 else f"{folder_name}-{number}")
            try:
                return directory.rename(candidate)
            except FileExistsError:
                continue


def read_project(directory):
    return json.loads((directory / "project.json").read_text(encoding="utf-8"))


def save_run_parameters(directory, updates, window=None, command_updates=None):
    with project_lock(directory):
        data = read_project(directory)
        if set(updates) - {"padding", "salt", "threads", "force_field", "water"}:
            raise ValueError("运行脚本包含不可编辑的项目参数。")
        if {"padding", "salt", "force_field", "water"} & updates.keys():
            if data["settings"]["mode"] == "prepared" or phase_locked(directory, data, "setup"):
                raise ValueError("体系准备参数已锁定。")
        if "threads" in updates and threads_locked(directory, data):
            raise ValueError("模拟已完成或存在待续跑的检查点，CPU 线程数已锁定。")
        settings = {**data["settings"], **updates}
        updated_settings = Settings(**settings)
        updated_settings.validate()
        if updated_settings.has_ligand and {"force_field", "water"} & updates.keys():
            require_amber_force_field(engine_info(updated_settings.gmx)[1], updated_settings.force_field, updated_settings.water)
        data["settings"] = settings
        if window is not None:
            data["trajectory_window"] = analysis_window(window)
        if command_updates:
            commands = data.setdefault("command_edits", {})
            for (phase, key), edit in command_updates.items():
                if phase not in PHASES:
                    raise ValueError("运行命令的阶段无效。")
                if phase != "analysis" and phase_locked(directory, data, phase):
                    raise ValueError(f"{PHASES[phase]}的运行命令已锁定。")
                entries = commands.setdefault(phase, {})
                if edit:
                    entries[key] = edit
                else:
                    entries.pop(key, None)
        write_json(directory / "project.json", data)


def save_ligand_settings(directory, updates):
    with project_lock(directory):
        data = read_project(directory)
        config = data.get("ligand_parameters", {})
        route = config.get("route")
        allowed = {"charge", "atp4_template"}
        if route == "am1bcc":
            allowed.add("amber_prefix")
        if route not in ROUTES or data["phases"].get("setup", {}).get("done") or updates.keys() - allowed:
            raise ValueError("此项目的配体建系参数已锁定。")
        options = parameter_options({**config, **updates})
        data["ligand_parameters"] = options
        write_json(directory / "project.json", data)
        return options


def input_directory(directory, data):
    return directory / data.get("input_folder", "input")


def analysis_settings(directory, data):
    inputs = input_directory(directory, data)
    config = data.get("analysis_settings", {}).copy()
    chains = pdb_chain_preview(inputs / "protein.pdb")
    if data["settings"]["mode"] in LIGAND_MODES:
        edits = data.get("command_edits", {}).get("analysis", {})
        selected = selection_for(config, COMPLEX_OPTIONS, command_edits=edits)
        count = len(chains) or len(data.get("chain_map") or ())
        selected = [key for key in selected if complex_option_applies(key, count)]
        return {**config, "selection": list(selected), "index": config.get("index", {"mode": "auto"}),
                "rmsf_scope_version": RMSF_SCOPE_VERSION}
    if len(chains) == 1:
        return {"selection": [key for key in config.get("selection", DEFAULT_OPTIONS)
                              if key in OPTIONS and not OPTIONS[key].chain], "index": {"mode": "auto"}}
    index = config.get("index", {}).copy()
    if not index and (inputs / "chains.ndx").is_file():
        index = {"mode": "import", "path": "chains.ndx"}
    if index.get("mode") == "import":
        index["path"] = str(inputs / index.get("path", ""))
    config["index"] = index
    if "selection" not in config:
        config["selection"] = list(DEFAULT_OPTIONS)
        if {"A", "B"} <= chains.keys() or index.get("mode") == "import":
            config["selection"].extend(CHAIN_OPTIONS)
    return config


def save_analysis_settings(directory, config):
    with project_lock(directory):
        data = read_project(directory)
        inputs = input_directory(directory, data)
        index = config.get("index", {}).copy()
        if data["settings"]["mode"] in LIGAND_MODES and index.get("mode") == "manual":
            validate_manual_ranges(index)
            em = data["phases"].get("em", {})
            if em.get("done"):
                folder = directory / em["folder"]
                names = {"Protein", "MOL", *COMPLEX_CHAIN_GROUPS.values()}
                saved_groups = read_ndx(folder / "index.ndx", names | LEGACY_CHAIN_GROUPS.keys())
                groups = {name: set(saved_groups[name]) for name in names if name in saved_groups}
                for old, name in LEGACY_CHAIN_GROUPS.items():
                    if name in names and old in saved_groups and name not in groups:
                        groups[name] = set(saved_groups[old])
                name = em_output_name(data.get("em_mdp"), ligand=True)
                tpr = folder / f"{name}.tpr"
                production = data["phases"].get("md", {})
                if production.get("done"):
                    tpr = directory / production["folder"] / "md.tpr"
                records = protein_atoms(find_engine(data["settings"]["gmx"]), tpr, sorted(groups["Protein"] | groups["MOL"]))
                manual_complex_groups(index, groups, records)
        if index.get("mode") == "import":
            source = Path(index.get("path", "")).resolve()
            if not source.is_file() or source.suffix.lower() != ".ndx":
                raise ValueError("请选择配套的 .ndx 分链索引文件。")
            if source.parent != inputs.resolve():
                destination = inputs / "analysis-source.ndx"
                temporary = destination.with_suffix(".tmp")
                try:
                    shutil.copyfile(source, temporary)
                    temporary.replace(destination)
                finally:
                    temporary.unlink(missing_ok=True)
                source = destination
            index["path"] = source.name
        if data["settings"]["mode"] in LIGAND_MODES:
            edits = data.get("command_edits", {}).get("analysis", {})
            selected = selection_for(config, COMPLEX_OPTIONS, command_edits=edits)
            config = {**config, "selection": list(selected), "rmsf_scope_version": RMSF_SCOPE_VERSION}
        data["analysis_settings"] = {**config, "index": index}
        write_json(directory / "project.json", data)


def project_mdp(directory, data, template):
    path = input_directory(directory, data) / "mdp" / filename(template)
    if path.is_file():
        content = read_text(path)
        if template == "em_cg" and not data["phases"].get("em", {}).get("done"):
            return upgrade_legacy_cg_mdp(content, ligand=data["settings"]["mode"] in LIGAND_MODES)
        return content
    if "input_folder" in data or template == "em_cg":
        return template_text(template, ligand=data["settings"]["mode"] in LIGAND_MODES)
    phase = "em" if template == "em_steep" else template
    return legacy_mdp(phase, Settings(**data["settings"]))


def mdp_lock_reason(directory, data, template):
    phase = "setup" if template == "ions" else "em" if template in EM_TEMPLATES else template
    if phase == "setup" and data["settings"]["mode"] == "prepared":
        return "此项目导入已建系体系，加离子 MDP 不适用。"
    entry = data["phases"].get(phase)
    if entry and entry.get("done"):
        return "此阶段已完成。用于重算时请创建新项目。"
    if entry and phase in DYNAMICS:
        work = directory / entry["folder"]
        if (work / f"{phase}.tpr").is_file() and any(
            (work / f"{phase}{suffix}.cpt").is_file() for suffix in ("", "_prev")
        ):
            return "此阶段已有检查点，续跑使用原 TPR 和检查点。"
    return ""


def save_project_mdp(directory, template, content):
    validate_mdp(template, content)
    with project_lock(directory):
        data = read_project(directory)
        if reason := mdp_lock_reason(directory, data, template):
            raise ValueError(reason)
        folder = input_directory(directory, data) / "mdp"
        folder.mkdir(exist_ok=True)
        write_mdp(folder / filename(template), content)


def select_em_mdp(directory, template):
    if template not in EM_TEMPLATES:
        raise ValueError("请选择能量最小化模板。")
    with project_lock(directory):
        data = read_project(directory)
        if reason := mdp_lock_reason(directory, data, template):
            raise ValueError(reason)
        data["em_mdp"] = template
        write_json(directory / "project.json", data)


@contextmanager
def project_lock(directory):
    with (directory / "run.lock").open("a+b") as lock:
        if lock.tell() == 0:
            lock.write(b"\0")
            lock.flush()
        lock.seek(0)
        try:
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError as error:
            raise RuntimeError("此项目已在另一个进程中运行。") from error
        try:
            yield
        finally:
            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_UNLCK, 1)


def legacy_mdp(phase, config):
    parameters = {
        "cutoff-scheme": "Verlet", "pbc": "xyz", "nstlist": 10,
        "coulombtype": "PME", "rcoulomb": 1.0, "rvdw": 1.0,
    }
    if phase in {"ions", "em"}:
        parameters.update(integrator="steep", emtol=1000, emstep=0.01, nsteps=config.em_steps)
        if phase == "ions":
            parameters["coulombtype"] = "Cut-off"
    else:
        stride = min(config.steps(phase), round(config.save_ps / DT))
        parameters.update({
            "integrator": "md", "dt": DT, "nsteps": config.steps(phase),
            "constraints": "h-bonds", "continuation": "no" if phase == "nvt" else "yes",
            "tcoupl": "V-rescale", "tc-grps": "System", "tau-t": 0.1, "ref-t": config.temperature,
            "gen-vel": "yes" if phase == "nvt" else "no", "gen-temp": config.temperature,
            "gen-seed": 48031, "nstlog": stride, "nstenergy": stride,
            "nstxout-compressed": stride if phase == "md" else 0,
            "pcoupl": "no" if phase == "nvt" else "C-rescale",
        })
        if phase != "md":
            parameters["define"] = "-DPOSRES"
        if phase != "nvt":
            parameters.update({"pcoupltype": "isotropic", "tau-p": 5, "ref-p": 1,
                               "compressibility": "4.5e-5", "refcoord-scaling": "com"})
    return "".join(f"{key} = {value}\n" for key, value in parameters.items())


class PreprocessingError(RuntimeError):
    def __init__(self, message, warnings, warning_count):
        super().__init__(message)
        self.warnings = warnings
        self.warning_count = warning_count


class CheckpointError(ValueError):
    pass


class Workflow:
    def __init__(self, directory, emit, pause=None):
        self.directory = Path(directory).resolve()
        self.emit = emit
        self.pause = pause or threading.Event()
        self.previous_setup = None

    def pause_at_checkpoint(self, process, directory, phase, timing, finished, result):
        while not finished.is_set():
            if self.pause.wait(0.25):
                break
        if finished.is_set():
            return
        self.emit("pause_status", "正在等待下一个检查点，保存后会暂停。")
        requested = time.time_ns()
        path = directory / f"{phase}.cpt"
        while not finished.wait(0.25):
            try:
                saved = path.stat()
                if saved.st_mtime_ns < requested:
                    continue
                elapsed = checkpoint_time(self.settings.gmx, path)
                verified = path.stat()
                if (verified.st_mtime_ns, verified.st_size) != (saved.st_mtime_ns, saved.st_size):
                    continue
            except (OSError, ValueError, subprocess.TimeoutExpired):
                continue
            if process.poll() is not None or (timing.steps >= 0 and elapsed >= timing.end_time - timing.dt / 2):
                return
            try:
                process.terminate()
            except OSError as error:
                self.emit("pause_status", f"无法停止进程，将在此阶段完成后暂停。{error}")
            else:
                result.append(elapsed)
            return

    def resume_checkpoint(self, directory, phase):
        candidates = [directory / f"{phase}.cpt", directory / f"{phase}_prev.cpt"]
        existing = [path for path in candidates if path.is_file()]
        for path in existing:
            try:
                elapsed = checkpoint_time(self.settings.gmx, path)
            except (OSError, ValueError, subprocess.TimeoutExpired):
                continue
            self.emit("log", f"从 {path.name} 继续 {PHASES[phase]}，检查点时间 {elapsed:g} ps。")
            return path
        if existing:
            names = "、".join(path.name for path in existing)
            raise CheckpointError(f"{PHASES[phase]}的检查点无法读取（{names}）。请检查项目原始文件。")
        return None

    def checkpoint_for_stage(self, directory, phase, prior):
        if phase not in DYNAMICS:
            return None
        tpr = directory / f"{phase}.tpr"
        started = bool(prior) and (
            self.data["state"] == "paused" or "completed_steps" in prior or
            any((directory / f"{phase}{suffix}").is_file()
                for suffix in (".edr", ".xtc", ".trr", ".cpt", "_prev.cpt"))
        )
        if started and not tpr.is_file():
            raise CheckpointError(f"{PHASES[phase]}无法续跑，缺少 {tpr.name}。")
        checkpoint = self.resume_checkpoint(directory, phase) if tpr.is_file() else None
        if started and checkpoint is None:
            raise CheckpointError(f"{PHASES[phase]}无法续跑，缺少 {phase}.cpt 或 {phase}_prev.cpt。")
        return checkpoint

    def edit_command(self, key, tool, arguments, stdin, *, mdp_template=""):
        if not key:
            return arguments, stdin
        phase = getattr(self, "command_phase", "setup")
        edits = getattr(self, "data", {}).get("command_edits", {}).get(phase, {})
        edit = edits.get(key)
        if not edit:
            return arguments, stdin
        default_input = stdin or ""
        arguments, stdin = apply_edit(arguments, stdin, edit, tool=tool)
        if phase == "analysis":
            stdin = normalize_analysis_input(tool, stdin, ligand=self.settings.has_ligand)
        if tool == "mdrun":
            validate_mdrun_device(self.settings.device, arguments, mdp_template=mdp_template)
        if phase == "analysis" and (tool in SELECTION_INPUT_FLAGS or key in TRAJECTORY_PREPARATION):
            _, options = arguments_by_flag(arguments)
            validate_input(tool, key, default_input, stdin or "", options, ligand=self.settings.has_ligand)
        if phase == "analysis":
            self.analysis_commands[key] = {"command": subprocess.list2cmdline(["gmx", tool, *arguments]),
                                           "stdin": stdin or ""}
        return arguments, stdin

    def command(self, directory, *arguments, stdin=None, stdin_prefix="", phase=None, timing=None, step=None,
                key=None, mdp_template=""):
        tool = arguments[0]
        values, stdin = self.edit_command(key, tool, arguments[1:], stdin, mdp_template=mdp_template)
        if stdin_prefix:
            stdin = stdin_prefix + (stdin or "")
        arguments = (tool, *values)
        if details := step or COMMAND_STEPS.get(tool):
            self.emit("substep", details)
        command = [self.settings.gmx, *arguments]
        environment = {}
        if tool == "mdrun" and getattr(self, "active_device", self.settings.device) == "cpu":
            environment[DISABLE_GPU] = "1"
            if self.settings.device == "auto":
                command[2:] = cpu_arguments(values)
        self.record_command(directory, command, stdin, tool, details[0] if details else "", environment=environment)
        tail = deque(maxlen=120)
        log_line = "$ " + subprocess.list2cmdline(command)
        log_path = getattr(self, "command_log", self.directory / "workflow.log")
        with log_path.open("a", encoding="utf-8", buffering=1) as log:
            if tool == "mdrun" and getattr(self, "device_fallback", ""):
                notice = f"计算设备 自动 → CPU（{self.device_fallback}）。"
                log.write(notice + "\n")
                self.emit("log", notice)
            log.write(log_line + "\n")
            self.emit("log", log_line)
            with subprocess.Popen(
                command, cwd=directory, env={**os.environ, **environment} if environment else None,
                stdin=subprocess.PIPE if stdin else subprocess.DEVNULL,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace",
                creationflags=subprocess.CREATE_NO_WINDOW,
            ) as process:
                finished = threading.Event()
                paused_at = []
                watcher = None
                last_measurement = None
                if phase in DYNAMICS and timing is not None:
                    watcher = threading.Thread(target=self.pause_at_checkpoint,
                                               args=(process, directory, phase, timing, finished, paused_at), daemon=True)
                    watcher.start()
                if stdin:
                    try:
                        process.stdin.write(stdin)
                        process.stdin.close()
                    except BrokenPipeError:
                        pass
                try:
                    for raw in process.stdout:
                        line = raw.strip()
                        tail.append(line)
                        if not line:
                            continue
                        log.write(line + "\n")
                        if timing and timing.steps > 0 and (match := STEP.search(line)):
                            completed = int(match[1]) - timing.initial_step
                            self.emit("step", min(100, max(0, completed * 100 // timing.steps)))
                            now = time.monotonic()
                            if last_measurement is None:
                                last_measurement = now, completed
                            else:
                                since, previous = last_measurement
                                if now - since >= 6 and completed > previous:
                                    self.emit("speed", (phase, completed, (completed - previous) / (now - since)))
                                    last_measurement = now, completed
                        self.emit("log", line)
                    returncode = process.wait()
                finally:
                    finished.set()
                    if watcher:
                        watcher.join()
                if paused_at:
                    note = f"已校验检查点并暂停 {PHASES[phase]}，保存到 {paused_at[0]:g} ps。"
                    log.write(note + "\n")
                    self.emit("log", note)
                    return paused_at[0]
                if returncode:
                    lines = [line for line in tail if line]
                    first_error = next((i for i, line in enumerate(lines)
                                        if line.startswith(("ERROR", "Fatal error", "System I/O error"))), None)
                    detail = lines[first_error:first_error + 9] if first_error is not None else lines[-9:]
                    message = f"{tool} 失败。\n" + "\n".join(detail)
                    if tool == "grompp":
                        captured = "\n".join(tail)
                        warnings = re.findall(r"(?m)^WARNING \d+[^\n]*:\n(.+(?:\n[^\n]+)*)", captured)
                        warnings = [" ".join(warning.split()) for warning in warnings]
                        count = re.search(r"Too many warnings \((\d+)\)", captured)
                        raise PreprocessingError(message + "\n" + "\n".join(warnings), warnings,
                                                 int(count[1]) if count else 0)
                    if tool == "energy" and any(line.startswith("No energy terms selected") for line in lines):
                        if any("does not match anything" in line for line in lines):
                            return False
                    raise RuntimeError(message)

    def record_command(self, directory, command, stdin, tool, title="", *, environment=None):
        work = getattr(self, "command_stage", None)
        if work is not None:
            record_command(work, directory, command, stdin, tool, title, environment=environment)

    def preprocess(self, work, template, *arguments, step=None, key=None):
        if not self.settings.has_ligand:
            self.run_preprocessing(work, template, arguments, step=step, key=key)
            return
        expanded = work / ".amber-defaults.top"
        try:
            self.run_preprocessing(work, template, (*arguments, "-pp", expanded.name), step=step, key=key)
            if not amber_defaults_match(topology_defaults(expanded)):
                (work / arguments[arguments.index("-o") + 1]).unlink(missing_ok=True)
                raise ValueError("生效的拓扑 [ defaults ] 与 AMBER 配体不兼容。请核对力场及 MDP 的 define。")
        finally:
            expanded.unlink(missing_ok=True)

    def run_preprocessing(self, work, template, arguments, *, step=None, key=None):
        try:
            self.command(work, "grompp", *arguments, step=step, key=key)
        except PreprocessingError as error:
            # The tutorials intentionally start with a charged state before genion and use Berendsen.
            expected = {
                "ions": "You are using Ewald electrostatics in a system with net charge",
                "npt": "The Berendsen barostat does not generate any strictly correct ensemble",
                "md": "The Berendsen barostat does not generate any strictly correct ensemble",
            }.get(template)
            if not expected or error.warning_count != 1 or len(error.warnings) != 1 or not error.warnings[0].startswith(expected):
                raise
            note = f"{filename(template)} · 保留所选参数，继续处理这条预期警告。{error.warnings[0]}"
            with (self.directory / "workflow.log").open("a", encoding="utf-8") as log:
                log.write(note + "\n")
            self.emit("log", note)
            if self.settings.has_ligand:
                (work / ".amber-defaults.top").unlink(missing_ok=True)
            self.command(work, "grompp", *arguments, "-maxwarn", "1", step=step, key=key)

    def store(self, state, message):
        self.data.update(state=state, message=message)
        write_json(self.directory / "project.json", self.data)
        self.emit("state", self.data.copy())

    def queue_extension(self, additional_ns, expected):
        entry = self.data["phases"].get("md", {})
        if not entry.get("done") or any(not self.data["phases"].get(phase, {}).get("done")
                                        for phase in ("setup", "em", "nvt", "npt")):
            raise CheckpointError("请先完成生产模拟，再延长生产阶段。")
        work = self.folder("md")
        if work.resolve().parent != self.directory:
            raise CheckpointError("生产阶段目录必须位于项目下。")
        tpr = work / "md.tpr"
        checkpoint = work / "md.cpt"
        for path in (tpr, checkpoint, work / "md.log", work / "md.edr"):
            if not path.is_file():
                raise CheckpointError(f"延长生产模拟缺少 {path.name}。")
        if not any((work / f"md.{suffix}").is_file() for suffix in ("xtc", "trr")):
            raise CheckpointError("延长生产模拟缺少原生产轨迹 md.xtc 或 md.trr。")
        current = production_timing(self.settings.gmx, tpr)
        if expected is not None and expected != current:
            raise CheckpointError("生产 TPR 已在确认后改变，请重新打开延长模拟窗口。")
        target = extended_timing(current, additional_ns)
        saved = checkpoint_time(self.settings.gmx, checkpoint)
        if abs(saved - current.end_time) > current.dt / 2:
            raise CheckpointError(f"md.cpt 保存于 {saved:g} ps，与生产 TPR 的终点 {current.end_time:g} ps 不一致。")
        archive = Path(tempfile.mkdtemp(prefix="extension-", dir=work))
        candidate = archive / "extended.tpr"
        self.command(work, "convert-tpr", "-s", "md.tpr", "-o", str(candidate.relative_to(work)),
                     "-nsteps", str(target.steps), step=("延长生产 TPR", "保留原来的生产参数和检查点。"))
        if production_timing(self.settings.gmx, candidate) != target:
            raise CheckpointError("新 TPR 的步长或目标步数与确认值不一致。")
        shutil.copy2(tpr, archive / tpr.name)
        self.data["production_extension"] = {
            "directory": archive.name, "before": asdict(current), "target": asdict(target)
        }
        analysis = self.data["phases"].pop("analysis", {})
        if analysis.get("done"):
            self.data["last_completed_analysis"] = analysis
        entry.update(done=False, completed_steps=current.steps)
        self.store("paused", f"已准备将生产模拟延长至 {target.end_time / 1000:g} ns。")

    def install_extended_tpr(self, work, checkpoint, extension):
        if not checkpoint:
            raise CheckpointError("延长生产模拟需要原生产检查点。")
        name = extension["directory"]
        if not name.startswith("extension-") or Path(name).name != name:
            raise CheckpointError("续跑 TPR 归档目录无效。")
        target = Timing(**extension["target"])
        before = Timing(**extension["before"])
        tpr = work / "md.tpr"
        candidate = work / name / "extended.tpr"
        current = production_timing(self.settings.gmx, tpr)
        saved = checkpoint_time(self.settings.gmx, checkpoint)
        if saved < before.end_time - target.dt / 2 or saved > target.end_time + target.dt / 2:
            raise CheckpointError(f"{checkpoint.name} 的时间 {saved:g} ps 不在本次续跑范围内。")
        if current == before and production_timing(self.settings.gmx, candidate) == target:
            # The pending target is already durable. Installation can be retried after interruption.
            staging = work / name / "install.tpr"
            shutil.copy2(candidate, staging)
            os.replace(staging, tpr)
        elif current != target:
            raise CheckpointError("生产 TPR 与记录的续跑目标不一致。")
        return target

    def run(self, *, extension=None, expected=None, engine_override=None):
        with project_lock(self.directory):
            self.data = read_project(self.directory)
            self.settings = Settings(**self.data["settings"])
            self.settings.validate()
            self.settings = replace(self.settings, gmx=find_engine(engine_override or self.settings.gmx))
            try:
                version, self.engine_top, backend = engine_info(self.settings.gmx)
                self.emit("engine_ready", (version, backend))
                needs_mdrun = extension is not None or any(
                    not self.data["phases"].get(phase, {}).get("done") for phase in ("em", *DYNAMICS)
                )
                self.active_device, self.device_fallback = (
                    effective_device(self.settings.device, backend) if needs_mdrun else (self.settings.device, "")
                )
                if engine_override:
                    self.data["settings"]["gmx"] = self.settings.gmx
                if extension is not None:
                    self.queue_extension(extension, expected)
                for phase, label in PHASES.items():
                    prior = self.data["phases"].get(phase, {})
                    if prior.get("done"):
                        continue
                    if self.pause.is_set():
                        self.store("paused", "已暂停。可以继续运行。")
                        return
                    old = self.directory / prior.get("folder", "_")
                    checkpoint = self.checkpoint_for_stage(old, phase, prior)
                    work = old if checkpoint else self.create_stage(phase)
                    self.command_stage = work
                    self.command_phase = phase
                    entry = {"folder": work.name, "done": False}
                    if checkpoint and "completed_steps" in prior:
                        entry["completed_steps"] = prior["completed_steps"]
                    elapsed = prior.get("elapsed_seconds", 0) if checkpoint else 0
                    started = time.monotonic()
                    self.data["phases"][phase] = entry
                    self.store("running", f"正在运行 {label}")
                    self.emit("phase", phase)
                    if phase == "setup":
                        ligand_charge = self.prepare(work)
                        if ligand_charge is not None:
                            entry["ligand_charge_e"] = ligand_charge
                    elif phase == "analysis":
                        entry.update(self.analyse(work))
                    else:
                        saved_at = self.simulate(phase, work, checkpoint)
                        if saved_at is not None:
                            timing = Timing.from_mdp(self.stage_parameters(work, phase))
                            entry["completed_steps"] = max(0, round((saved_at - timing.initial_time) / timing.dt)
                                                           - timing.initial_step)
                            entry["elapsed_seconds"] = round(elapsed + time.monotonic() - started, 2)
                            self.store("paused", f"{label}已保存至 {saved_at:g} ps。可以继续运行。")
                            return
                    entry["elapsed_seconds"] = round(elapsed + time.monotonic() - started, 2)
                    entry["done"] = True
                    self.store("running", f"已完成 {label}")
                self.store("complete", "模拟与分析已完成。")
            except CheckpointError as error:
                if not self.data["phases"].get("md", {}).get("done") or extension is None:
                    self.store("paused", str(error))
                raise
            except Exception as error:
                if not self.data["phases"].get("md", {}).get("done") or extension is None:
                    self.store("error", str(error))
                raise

    def reanalyse(self):
        with project_lock(self.directory):
            self.data = read_project(self.directory)
            if not self.data["phases"].get("md", {}).get("done"):
                raise ValueError("请先完成生产模拟，再运行所选分析。")
            self.settings = Settings(**self.data["settings"])
            self.settings = replace(self.settings, gmx=find_engine(self.settings.gmx))
            version, self.engine_top, backend = engine_info(self.settings.gmx)
            self.emit("engine_ready", (version, backend))
            base = PHASE_DIRECTORIES["analysis"]
            for number in count(1):
                work = self.directory / (base if number == 1 else f"{base}-{number}")
                try:
                    work.mkdir()
                except FileExistsError:
                    continue
                break
            self.emit("phase", "analysis")
            self.command_stage = work
            self.command_phase = "analysis"
            start = time.monotonic()
            result = self.analyse(work)
            if result["issues"] and not (result["results"] or result["outputs"]):
                note = next(iter(result["issues"].values()))
                raise RuntimeError(f"未生成所选分析结果。{note}\n详情：{work / 'report.html'}")
            self.data["phases"]["analysis"] = {
                "folder": work.name, "done": True, "elapsed_seconds": round(time.monotonic() - start, 2), **result,
            }
            self.store("complete", "分析完成。部分项目未执行，详情见报告。" if result["issues"] else "所选分析已完成。")

    def folder(self, phase):
        return self.directory / self.data["phases"][phase]["folder"]

    def create_stage(self, phase):
        if phase == "setup":
            self.previous_setup = None
        if "input_folder" not in self.data:
            return Path(tempfile.mkdtemp(prefix=f"{phase}-", dir=self.directory))
        work = self.directory / PHASE_DIRECTORIES[phase]
        if phase == "analysis" and self.data.get("production_extension"):
            for number in count(1):
                candidate = work if number == 1 else work.with_name(f"{work.name}-{number}")
                try:
                    candidate.mkdir()
                except FileExistsError:
                    continue
                return candidate
        if work.exists():
            archive = self.directory / "attempts"
            if work.resolve().parent != self.directory or archive.resolve().parent != self.directory:
                raise ValueError("阶段目录与归档目录必须位于项目下。")
            archive.mkdir(exist_ok=True)
            attempt = Path(tempfile.mkdtemp(prefix=f"{phase}-", dir=archive))
            archived = work.rename(attempt / work.name)
            if phase == "setup":
                self.previous_setup = archived
            self.emit("log", f"已归档上次未完成的输出 · {attempt.relative_to(self.directory)}")
        work.mkdir()
        return work

    def prepare(self, work):
        config = self.settings
        source = input_directory(self.directory, self.data)
        ligand_charge = None
        if config.mode == "prepared":
            self.emit("substep", ("复用已有体系", "复制配套 GRO、拓扑及其依赖，沿用已有的溶剂和离子。"))
            shutil.copytree(source, work, dirs_exist_ok=True,
                            ignore=lambda directory, _names: [filename(key) for key in TEMPLATES]
                            if Path(directory) == source / "mdp" else [])
            if self.engine_top:
                for topology in list(work.rglob("*.top")) + list(work.rglob("*.itp")):
                    for name in INCLUDE.findall(topology.read_bytes()):
                        parts = Path(os.fsdecode(name)).parts
                        if parts and parts[0].endswith(".ff"):
                            field = work / parts[0]
                            installed = self.engine_top / parts[0]
                            if not field.exists() and installed.is_dir():
                                shutil.copytree(installed, field)
            return
        if config.has_ligand:
            require_amber_force_field(self.engine_top, config.force_field, config.water)
        if self.engine_top:
            field = self.engine_top / f"{config.force_field}.ff"
            if field.is_dir():
                shutil.copytree(field, work / field.name)
                if config.force_field == "charmm36":
                    # MET1 and MET2 in the ether databases outrank protein termini for MET.
                    # This input mode accepts standard protein residues only.
                    for suffix in ("n", "c"):
                        ether_termini = work / field.name / f"ethers.{suffix}.tdb"
                        if ether_termini.is_file():
                            ether_termini.rename(ether_termini.with_suffix(".tdb.disabled"))
        shutil.copyfile(source / "protein.pdb", work / "protein.pdb")
        top, coordinates = self.data["topology"], "processed.gro"
        if config.has_ligand:
            water_code, water_input = config.water, ""
            if config.water == "tip4pew":
                # pdb2gmx exposes TIP4P-Ew in the force field menu, not the -water enum.
                water_code = "select"
                menu = water_model_menu(work / f"{config.force_field}.ff")
                water_input = f"{menu.index(config.water) + 1}\n"
            structural_ions = self.data.get("structural_ions", []) if config.mode == ION_MODE else []
            if config.mode == ION_MODE:
                if not structural_ions:
                    raise ValueError("项目缺少选中的结构离子记录。")
                shutil.copyfile(source / "receptor.pdb", work / "receptor.pdb")
                self.command(work, "pdb2gmx", "-f", "receptor.pdb", "-o", "rep_gmx.gro", "-p", "topol.top",
                             "-ignh", "-chainsep", "id_or_ter", "-merge", "no", "-ff", config.force_field,
                             "-water", water_code, stdin_prefix=water_input, key="receptor", step=("构建蛋白及结构离子拓扑", "在同一次建系中生成蛋白及每个结构离子的拓扑。"))
            ligand = prepare_ligand(self, work, source, self.previous_setup, self.data.get("ligand_parameters"))
            ligand_charge = json.loads((ligand / "parameters.json").read_text(encoding="utf-8"))["charge_e"]
            if not structural_ions:
                self.command(work, "pdb2gmx", "-f", "protein.pdb", "-o", "rep_gmx.gro", "-p", "topol.top",
                             "-ignh", "-chainsep", "id", "-merge", "no", "-ff", config.force_field, "-water", water_code,
                             stdin_prefix=water_input, key="receptor")
            order = "蛋白链、结构离子、配体" if structural_ions else "蛋白链、配体"
            self.emit("substep", ("合并受体和配体", f"按{order}的顺序合并坐标和拓扑。"))
            components = merge_complex(work, ligand, structural_ions=structural_ions)
            write_json(work / "components.json", components)
            coordinates = "merge_gmx.gro"
        else:
            self.command(work, "pdb2gmx", "-f", "protein.pdb", "-o", coordinates, "-p", top,
                         "-ignh", "-ff", config.force_field, "-water", config.water, key="receptor")
        self.command(work, *box_arguments(coordinates, config.padding, config.box_shape), key="box",
                     stdin="System\n" if config.box_shape == "rectangular" else None)
        volume = gro_box_volume(work / "box.gro")
        reference = volume
        edits = self.data.get("command_edits", {}).get("setup", {}).get("box", {})
        if config.box_shape != "cubic" or {"-bt", "-princ", "-box", "-angles"} & edits.get("options", {}).keys():
            self.command(work, *box_arguments(coordinates, config.padding, output="cubic-reference.gro"),
                         step=("计算立方盒参考体积", "使用同一组溶质坐标和盒边距。"))
            reference = gro_box_volume(work / "cubic-reference.gro")
        write_json(work / "box.json", {"shape": config.box_shape, "padding_nm": config.padding,
                                      "volume_nm3": volume, "cubic_volume_nm3": reference})
        solvent = SOLVENT_COORDINATES[config.water]
        if config.has_ligand:
            shutil.copyfile(self.engine_top / solvent, work / solvent)
        self.command(work, "solvate", "-cp", "box.gro", "-cs", solvent, "-o", "water.gro", "-p", top, key="water")
        content = project_mdp(self.directory, self.data, "ions")
        validate_mdp("ions", content)
        write_mdp(work / "ions.mdp", content)
        self.preprocess(work, "ions", "-f", "ions.mdp", "-c", "water.gro", "-p", top, "-o", "ions.tpr", key="ions-input",
                        step=("准备加离子输入", "将溶剂化后的结构转换为加离子所需的 TPR。"))
        self.command(work, *ion_arguments(top, config.salt, config.has_ligand), stdin="SOL\n", key="ions")
        if config.mode == ION_MODE:
            check_retained_ions(work / "box.gro", work / "system.gro", components["structural_ions"])
        return ligand_charge

    def minimize(self, work, setup):
        coordinates = setup / "system.gro"
        topology = os.path.relpath(setup / self.data["topology"], work)
        method = self.data.get("em_mdp", "em_steep")
        for name, template, label in minimization_stages(method, self.settings.has_ligand):
            step = f"准备{label}输入"
            try:
                content = project_mdp(self.directory, self.data, template)
                validate_mdp(template, content)
                write_mdp(work / f"{name}.mdp", with_include(content, setup.name))
                arguments = minimization_input(name, os.path.relpath(coordinates, work), topology)
                self.preprocess(work, template, *arguments[1:], key=f"{name}-input",
                                step=(step, COMMAND_STEPS["grompp"][1]))
                step = label
                self.command(work, *self.mdrun_arguments(name, mdp_template=template), key=name,
                             step=(step, PHASE_DESCRIPTIONS["em"]), mdp_template=template)
            except (OSError, RuntimeError, ValueError) as error:
                raise RuntimeError(f"{step}未完成。\n{error}") from error
            coordinates = work / f"{name}.gro"
            if not coordinates.is_file() or coordinates.stat().st_size == 0:
                raise RuntimeError(f"{label}尚未生成最终坐标 {coordinates.name}。")
        if self.settings.has_ligand:
            self.build_simulation_index(work, setup)

    def mdrun_arguments(self, name, *, mdp_template=""):
        return mdrun_arguments(name, self.settings.device, self.settings.threads, self.settings.has_ligand,
                               mdp_template=mdp_template)

    def simulate(self, phase, work, checkpoint):
        setup = self.folder("setup")
        if phase == "em":
            self.minimize(work, setup)
            return None
        prev = {"nvt": "em", "npt": "nvt", "md": "npt"}[phase]
        if checkpoint is None:
            previous = self.folder(prev)
            name = em_output_name(self.data.get("em_mdp"), self.settings.has_ligand) if prev == "em" else prev
            coordinates = previous / f"{name}.gro"
            content = project_mdp(self.directory, self.data, phase)
            validate_mdp(phase, content)
            write_mdp(work / f"{phase}.mdp", with_include(content, setup.name))
            extra = ["-r", os.path.relpath(coordinates, work)]
            if phase in {"npt", "md"}:
                extra += ["-t", os.path.relpath(previous / f"{prev}.cpt", work)]
            if self.settings.has_ligand:
                if phase == "nvt" and not (previous / "index.ndx").is_file():
                    self.build_simulation_index(previous, setup)
                extra += ["-n", os.path.relpath(self.folder("em") / "index.ndx", work)]
            self.preprocess(work, phase, "-f", f"{phase}.mdp", "-c", os.path.relpath(coordinates, work),
                            "-p", os.path.relpath(setup / self.data["topology"], work), "-o", f"{phase}.tpr", *extra,
                            key=f"{phase}-input")
        extension = self.data.get("production_extension") if phase == "md" else None
        timing = (self.install_extended_tpr(work, checkpoint, extension) if extension else
                  Timing.from_mdp(self.stage_parameters(work, phase)))
        if extension and abs(checkpoint_time(self.settings.gmx, checkpoint) - timing.end_time) <= timing.dt / 2:
            if (work / "md.gro").is_file():
                return None
            raise CheckpointError("检查点已达到目标终点，但缺少最终 md.gro。")
        arguments = self.mdrun_arguments(phase)
        if checkpoint:
            arguments.extend(["-cpi", checkpoint.name, "-append"])
        label = f"从检查点续跑{PHASES[phase]}" if checkpoint else f"执行{PHASES[phase]}"
        saved_at = self.command(work, *arguments, phase=phase, timing=timing, key=phase,
                                step=(label, PHASE_DESCRIPTIONS[phase]))
        if saved_at is None:
            if not (work / f"{phase}.gro").is_file():
                raise RuntimeError(f"{phase} 尚未生成最终坐标。")
            if extension:
                reached = checkpoint_time(self.settings.gmx, work / "md.cpt")
                if abs(reached - timing.end_time) > timing.dt / 2:
                    raise CheckpointError(f"生产检查点只到达 {reached:g} ps，尚未达到 {timing.end_time:g} ps。")
        return saved_at

    def build_simulation_index(self, work, setup):
        info = json.loads((setup / "components.json").read_text(encoding="utf-8"))
        name = em_output_name(self.data.get("em_mdp"), self.settings.has_ligand)
        groups, atoms = simulation_index(self, work, work / f"{name}.tpr", work / "index.ndx", **info)
        self.data["phases"]["em"]["chains"] = group_summary(groups, atoms)

    def stage_parameters(self, work, phase):
        parameters = (read_mdp(work / "mdout.mdp") or read_mdp(work / f"{phase}.mdp")
                      or parse_mdp(legacy_mdp(phase, self.settings)))
        if phase == "md" and (extension := self.data.get("production_extension")):
            parameters["nsteps"] = str(extension["target"]["steps"])
        return parameters

    def analyse(self, work):
        self.analysis_commands = {}
        analysis = ComplexAnalysis if self.settings.has_ligand else TrajectoryAnalysis
        config = analysis_settings(self.directory, self.data)
        config["trajectory_window"] = self.data.get("trajectory_window", {})
        return analysis(self, work, config).run()
