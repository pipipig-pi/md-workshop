CHAIN_DISTANCE_TITLE = "A/B 链质心距离"
CUSTOM_DISTANCE_TITLE = "自定义选区距离"


GUIDES = {
    "rmsd": ("RMSD", (
        "RMSD（均方根偏差）衡量每一帧中选定原子整体偏离参考构象的程度。计算前对齐结构，去除整体平移和转动。",
        "横轴是模拟时间，纵轴以 nm 为单位。曲线上升表示相对于参考构象的偏离增大；平台表示该时段的偏离幅度在一定范围内波动。",
        "配体 RMSD 以受体骨架对齐，可观察配体在结合位点的位姿变化。比较不同图时，先看参考构象、拟合原子和计算范围是否一致。",
    )),
    "rmsf": ("RMSF", (
        "RMSF（均方根波动）衡量残基或原子在整段轨迹中围绕平均位置波动的幅度，单位为 nm。",
        "横轴为蛋白残基或配体重原子的编号。尖峰表示这些位置更灵活，可结合残基名称判断尖峰是否位于末端、环区或界面。",
        "完整复合体分开画蛋白残基和配体重原子，原始残基编号与原子名称可在 CSV 中查看。",
    )),
    "gyrate": ("回旋半径（RG）", (
        "回旋半径是原子到所选分组质心的质量加权均方根距离，可用来观察结构整体有多紧凑。",
        "横轴是时间，纵轴是 nm。对同一个分组，数值增大表示质量分布更分散。大小不同的链应分别看各自随时间的变化。",
    )),
    "sasa": ("SASA", (
        "溶剂可及表面积（SASA）用一个半径通常为 0.14 nm 的探针模拟水分子在分子表面滚动，计算探针能接触的面积。",
        "横轴是时间，纵轴是 nm²。曲线上升表示所选部位在该时段更暴露；面积变小常见于局部折叠、界面形成或配体被包埋。",
        "蛋白-配体报告先算完整复合物的表面，再取出 A 链、配体等对象贡献的面积，因此其他链和配体会挡住部分表面。纯蛋白报告以全蛋白为表面。",
        "亲水和疏水 SASA 按选定残基类别统计其暴露面积，可结合总面积和接触距离一起看。",
    )),
    "hbond": ("氢键", (
        "统计每一帧满足距离和角度条件的氢键。横轴是时间，纵轴是当帧的氢键数。",
        "链间、蛋白与配体、蛋白与水之间的氢键反映不同对象之间的极性接触。即使总数相同，参与的原子也可能互换，可查配套索引定位。",
    )),
    "distance": ("距离", (
        "横轴是时间，纵轴是 nm。A/B 质心距离观察两条链整体靠近或远离；链到配体的最小重原子距离观察最近的接触。",
        "最小距离的变化可能来自不同原子对的切换。查看图名确认距离定义，再结合配体 RMSD 或氢键曲线判断发生了什么。",
    )),
    "dssp": ("DSSP 二级结构", (
        "DSSP 根据主链几何和氢键模式，给每一帧中的蛋白残基分配二级结构。",
        "横轴是时间，纵轴是对应类型的计数。某类残基数持续变化时，可查看逐帧记录定位是哪些残基发生了变化。",
        "链断点标记残基序列的结构间断，可见于链边界或缺失残基区域，应与螺旋、β 链等类型分开读。",
    )),
    "ramachandran": ("拉氏图", (
        "拉氏图显示蛋白主链的 φ 和 ψ 二面角。横纵轴均以度为单位，每个点是一对角度。",
        "常见聚集区对应 α 螺旋、β 构象等。孤立点可进一步检查残基类型和轨迹帧，甘氨酸和脯氨酸的角度分布也有各自特点。",
    )),
    "energy": ("能量与体系指标", (
        "横轴为时间。势能反映构型和相互作用，动能与原子运动有关，总能量是两者之和。能量单位为 kJ/mol。",
        "温度（K）、压力（bar）和体积（nm³）反映体系状态。瞬时压力常有较大波动，可按时间段看平均水平和趋势。",
        "势能包含整个体系的相互作用。判断结合行为时，应结合配体位姿、氢键、距离等结构结果。",
    )),
    "other": ("其他分析", (
        "独立 FEL 工具以所选 RMSD 和总回旋半径（RG）为坐标，使用 GROMACS SHAM 根据构象出现频率估算相对自由能，单位为 kJ/mol。",
    )),
}

DSSP_LABELS = {
    "loops": "环区",
    "breaks": "链断点",
    "bends": "弯曲",
    "turns": "转角",
    r"pp\sii\n-helices": "PPII 螺旋",
    r"\xp\f{}-helices": "π 螺旋",
    r"3\s10\n-helices": "3₁₀ 螺旋",
    r"\xb\f{}-strands": "β 链",
    r"\xb\f{}-bridges": "β 桥",
    r"\xa\f{}-helices": "α 螺旋",
    "ppii-helices": "PPII 螺旋",
    "pi-helices": "π 螺旋",
    "310-helices": "3₁₀ 螺旋",
    "beta-strands": "β 链",
    "beta-bridges": "β 桥",
    "alpha-helices": "α 螺旋",
}

ENERGY_KEYS = {"potential", "volume", "kinetic", "temperature", "pressure", "total_energy"}
SCOPES = {"a", "b", "c", "ab", "protein", "ligand", "complex"}


def dssp_label(legend):
    return DSSP_LABELS.get(legend.strip().casefold(), legend.strip())


def metric_metadata(key, trace, *, ligand):
    category = key.split("_", 1)[0]
    if category not in GUIDES:
        category = "energy" if key in ENERGY_KEYS else "other"
    title = trace["title"]
    if category == "dssp":
        title = "DSSP · " + dssp_label(title.removeprefix("DSSP · "))

    subject = key.rsplit("_", 1)[-1]
    if key == "gyrate" or key == "sasa":
        subject = "protein"
    if key == "hbond":
        subject = "protein"
    if category == "distance" and key != "distance_ab":
        subject = key.split("_")[1]
    scope = subject if subject in SCOPES else key

    note = ""
    if category == "rmsd":
        if ligand or key == "rmsd":
            note = "参考：生产模拟起始结构。拟合：蛋白骨架。"
        else:
            note = "参考：能量最小化结构。拟合：与计算范围相同的原子组。"
    elif key == "rmsf_complex" and trace.get("residue_components"):
        note = "按拓扑残基汇总，表中标明蛋白、配体和结构离子等组分。"
    elif category == "rmsf":
        note = "按配体重原子统计。" if trace["x"] == "拓扑原子号" else "按蛋白残基统计。"
    elif category == "sasa":
        note = "计算表面：" + ("完整复合体。" if ligand else "全蛋白。")
    elif key == "hbond_solvent":
        note = "从含水生产轨迹统计，默认选区为全蛋白和水分子。"
    elif category == "dssp" and title.endswith("链断点"):
        note = "此图记录结构间断标记。"
    return {"category": category, "title": title, "scope": scope, "note": note}
