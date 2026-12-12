import json

from command_parameters import apply_edit, arguments_by_flag
from ligand_workflow import group_summary, itp_sections, manual_complex_groups, simulation_index
from receptor_ions import STRUCTURAL_ION_GROUP
from trajectory_analysis import (COMPLEX_OPTIONS, COMPLEX_SCOPES, COMPLEX_TARGETS, HYDROPHILIC, HYDROPHOBIC,
                                 TIME_PS, TrajectoryAnalysis, append_ndx, read_ndx, sasa_selection_input, xvg)


class ComplexAnalysis(TrajectoryAnalysis):
    options = COMPLEX_OPTIONS
    always_index = True

    def __init__(self, workflow, work, config):
        super().__init__(workflow, work, config)
        self.analysis_groups = {key: value[1] for key, value in COMPLEX_SCOPES.items()}
        self.invalid_manual = None
        self.ligand_rmsf_inputs = set()
        setup = workflow.folder("setup")
        self.components = json.loads((setup / "components.json").read_text(encoding="utf-8"))
        atoms = itp_sections(setup / "lig.itp")["atoms"]
        first = self.components["protein_count"] + len(self.components.get("structural_ions", [])) + 1
        self.ligand_labels = {number: atom[4] for number, atom in enumerate(atoms, first)
                              if float(atom[7]) > 2.2}

    def prepare_index(self, chain_requested):
        groups, self.records = simulation_index(self.workflow, self.work, self.tpr, self.index_path, **self.components)
        self.groups = groups
        if self.index.get("mode") == "manual":
            try:
                self.prepare_manual()
            except (ValueError, KeyError) as error:
                self.invalid_manual = error
                self.issue("手动分析索引", error)
        ab_name = self.analysis_groups["ab"]
        if not self.invalid_manual and ab_name in groups:
            protein, ab = groups["Protein"], groups[ab_name]
            relation = ("两组原子编号完全一致。拟合、采样和计算参数一致时结果相同。" if protein == ab else
                        f"两组选区不同，重合 {len(protein & ab):,} 个原子。")
            self.index_note = (f"Protein 是全蛋白（{len(protein):,} 个原子），{ab_name} 是本次 A、B 链并集"
                               f"（{len(ab):,} 个原子）。{relation}")
        selected = {name: self.groups[group] for name, group in self.analysis_groups.items() if group in self.groups}
        summaries = {**selected, "SOLU": groups["SOLU"], "SOLV": groups["SOLV"]}
        if STRUCTURAL_ION_GROUP in groups:
            summaries[STRUCTURAL_ION_GROUP] = groups[STRUCTURAL_ION_GROUP]
        self.chains = group_summary(summaries, self.records)
        self.files["index.ndx"] = "分链、配体及结构离子索引" if STRUCTURAL_ION_GROUP in groups else "分链及配体分析索引"

    def prepare_manual(self):
        extra = {"Analysis_" + name: atoms for name, atoms in manual_complex_groups(self.index, self.groups, self.records).items()}
        append_ndx(self.index_path, extra)
        self.groups.update(extra)
        self.analysis_groups.update({scope: f"Analysis_{name}" for scope, name in self.analysis_groups.items()
                                     if f"Analysis_{name}" in extra})

    def prepare_trajectory(self):
        if not self.source:
            raise ValueError("生产阶段缺少包含全体系坐标的 XTC 或 TRR。")
        inputs = ["-s", self.relative(self.tpr), "-n", self.index_path.name]
        self.command("trjconv", *inputs, "-f", self.relative(self.source), "-o", "centered.xtc",
                     "-pbc", "nojump", "-center", "-ur", "compact", stdin="Protein\nSystem\n",
                     step=("校正周期边界", "消除跨周期跳跃，并居中受体蛋白。"))
        self.command("trjconv", *inputs, "-f", "centered.xtc", "-o", "continuous.xtc",
                     "-fit", "rot+trans", "-pbc", "none", stdin="Backbone\nSystem\n",
                     step=("对齐受体骨架", "将所有原子和受体骨架统一对齐到生产起始结构。"))
        (self.work / "centered.xtc").unlink()

    def group(self, scope):
        if self.invalid_manual and scope in {"a", "b", "c", "ab", "ligand"}:
            raise ValueError(str(self.invalid_manual))
        name = self.analysis_groups[scope]
        if name not in self.groups:
            raise ValueError(f"生产拓扑缺少 {COMPLEX_SCOPES[scope][0]}组。")
        return name

    @property
    def indexed_trajectory(self):
        return ["-s", self.relative(self.tpr), "-f", self.trajectory_file, "-n", self.index_path.name]

    def structure(self, key):
        indexed = self.indexed_trajectory
        output = f"{key}.xvg"
        if key == "rmsf_complex_ligand":
            self.ligand_rmsf(key, "MOL")
            return
        if key in COMPLEX_TARGETS:
            metric, scope = COMPLEX_TARGETS[key]
            group = self.group(scope)
            if metric == "rmsd":
                self.command("rms", *indexed, "-fit", "rot+trans", "-tu", "ns", "-o", output,
                             stdin=f"Backbone\n{group}\n")
                self.simple_metric(key, "时间 (ns)", "RMSD (nm)")
            elif metric == "gyrate":
                self.command("gyrate", *indexed, "-o", output, stdin=f"{group}\n")
                self.simple_metric(key, TIME_PS, "Rg (nm)")
            elif metric == "rmsf":
                if scope == "ligand":
                    self.ligand_rmsf(key, group)
                else:
                    self.residue_rmsf(key, group)
            return
        if key.startswith("hbond"):
            left, right = {
                "hbond_ab": ("a", "b"), "hbond_ligand": ("protein", "ligand"), "hbond": ("protein", "protein"),
            }[key]
            index_name = f"{key}.ndx"
            self.command("hbond", *indexed, "-num", output, "-o", index_name,
                         stdin=f"{self.group(left)}\n{self.group(right)}\n")
            self.simple_metric(key, TIME_PS, "氢键数")
            if (self.work / index_name).is_file():
                self.files[index_name] = self.options[key].title + "索引"
        elif key == "distance_ab":
            self.chain_distance(indexed, self.group("a"), self.group("b"))
        elif key.startswith("distance_"):
            scope = key.split("_")[1]
            self.command("pairdist", *indexed, "-o", output, "-type", "min",
                         stdin=(f'group "{self.group(scope)}" and mass > 2.2\n'
                                f'group "{self.group("ligand")}" and mass > 2.2\n'))
            self.simple_metric(key, TIME_PS, "最小重原子距离 (nm)")
        else:
            super().structure(key)

    def residue_rmsf(self, key, group):
        output = f"{key}.xvg"
        self.command("rmsf", *self.indexed_trajectory, "-nofit", "-res", "-o", output, stdin=f"{group}\n")
        rows = xvg(self.work / output)[1]

        selected = self.actual_group(key, group)
        numbers = self.groups.get(selected) or read_ndx(self.index_path, {selected}).get(selected, ())
        if any(number not in self.records for number in numbers):
            raise ValueError("逐残基 RMSF 的分组包含未解析的原子。")
        residues = {self.records[number].residue: number for number in sorted(numbers)}
        if len(rows) != len(residues):
            raise ValueError("RMSF 输出残基数与分组索引不一致。")
        complete = key == "rmsf_complex"
        table = []
        for index, (row, number) in enumerate(zip(rows, residues.values(), strict=True), 1):
            atom = self.records[number]
            values = (index, row[1], atom.chain or atom.molecule_type, f"{atom.number}{atom.insertion}", atom.name)
            if complete:
                component = "蛋白" if number in self.groups["Protein"] else "配体" if number in self.groups["MOL"] else "结构离子"
                values += (component,)
            table.append(values)
        columns = ("链或分子", "原始残基号", "残基名称", "组分") if complete else ("链", "原始残基号", "残基名称")
        self.metric(key, "拓扑残基序号", "RMSF (nm)", table, extra=columns)
        if complete:
            self.results[key]["residue_components"] = True

    def ligand_rmsf(self, key, group):
        atoms = sorted(self.groups[group] & self.ligand_labels.keys())
        if not atoms:
            raise ValueError("配体分析组没有重原子。")
        name = group + "_Heavy"
        if name not in self.groups:
            append_ndx(self.index_path, {name: atoms})
            self.groups[name] = set(atoms)
        output = f"{key}.xvg"
        arguments = (*self.indexed_trajectory, "-nofit", "-o", output)
        stdin = f"{name}\n"
        edits = self.workflow.data.get("command_edits", {}).get("analysis", {})
        effective, effective_input = apply_edit(arguments, stdin, edits.get(key))
        selected = self.actual_group(key, name, stdin=effective_input)
        if selected != name:
            atoms = read_ndx(self.index_path, {selected}).get(selected, ())
            if not atoms or any(number not in self.ligand_labels for number in atoms):
                raise ValueError("配体原子 RMSF 的分组须包含配体重原子。")
        _, flags = arguments_by_flag(effective)
        signature = (tuple(atoms), tuple(sorted((flag, tuple(values)) for flag, values in flags.items() if flag != "-o")))
        if signature in self.ligand_rmsf_inputs:
            return
        self.command("rmsf", *arguments, stdin=stdin)
        rows = xvg(self.work / output)[1]
        if len(rows) != len(atoms):
            raise ValueError("配体 RMSF 输出与配体重原子数不一致。")
        title = "配体子集 RMSF · 重原子" if set(atoms) != self.ligand_labels.keys() else None
        self.metric(key, "拓扑原子号", "RMSF (nm)",
                    ((number, row[1], self.ligand_labels[number]) for row, number in zip(rows, atoms, strict=True)),
                    title=title, extra=("原子名",))
        self.ligand_rmsf_inputs.add(signature)

    def sasa(self, keys):
        selectors, valid = [], []
        for key in keys:
            try:
                if key == "sasa_hydrophobic":
                    selector = f'group "Protein" and resname {HYDROPHOBIC}'
                elif key.startswith("sasa_hydrophilic_"):
                    selector = f'group "{self.group(key[-1])}" and resname {HYDROPHILIC}'
                else:
                    selector = f'group "{self.group(COMPLEX_TARGETS[key][1])}"'
                valid.append(key)
                if key != "sasa_complex":
                    selectors.append(f'"{key}" {selector}')
            except (ValueError, KeyError) as error:
                self.issue(self.options[key].title, error)
        if not valid:
            return
        output = "sasa-series.xvg"
        flags, stdin = sasa_selection_input("SOLU", selectors)
        self.command("sasa", *self.indexed_trajectory, "-o", output, *flags, stdin=stdin)
        labels, rows = xvg(self.work / output)
        for key in valid:
            column = labels.get("Total", 1) if key == "sasa_complex" else labels[key]
            points = [(row[0], row[column]) for row in rows]
            with (self.work / f"{key}.xvg").open("w", encoding="utf-8") as stream:
                stream.write('@ xaxis label "Time (ps)"\n@ yaxis label "SASA (nm^2)"\n')
                stream.writelines(f"{time} {area}\n" for time, area in points)
            self.metric(key, TIME_PS, "SASA (nm²)", points)
        self.files[output] = "完整复合体 SASA 原始输出"
