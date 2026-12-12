# GROMACS 动力学工坊

**md-workshop** 是面向 Windows 的中文分子动力学工作台。它把 GROMACS 的结构准备、模拟运行、断点续跑和轨迹分析集中到一个桌面界面中，同时保留每个阶段实际使用的输入文件、参数、命令和日志，方便复核与复现。

[使用手册](GROMACS%20%E5%8A%A8%E5%8A%9B%E5%AD%A6%E5%B7%A5%E5%9D%8A%20v1.0%20%E4%BD%BF%E7%94%A8%E6%89%8B%E5%86%8C.docx) · [详细功能与参数说明](app/README.md)

Windows 用户请到 Releases → Assets 下载 Windows ZIP，解压后双击 md-workshop.exe
## 支持的体系

| 体系 | 支持的结构输入 |
| --- | --- |
| **蛋白–蛋白** | PDB 或单模型 AlphaFold 3 CIF，可选择蛋白链。 |
| **蛋白–配体** | 含非共价小分子的复合物 PDB 或 AlphaFold 3 CIF，也可导入同一坐标系下的受体 PDB 和配体 PDB／MOL2。 |
| **蛋白–蛋白–配体–离子** | 可选择并保留结构中的单原子离子，例如与 ATP 配位的 Mg²⁺，再设置溶液中额外加入的盐浓度。 |

## 主要功能

- **准备结构与拓扑**。选链、导出 PDB、检查缺失原子，并提供 SPDBV 辅助修复。小分子参数化支持内置 **Open Babel＋Sobtop**，也支持使用另行配置的 **AmberTools＋ParmEd** 环境进行 GAFF2／AM1-BCC 参数化。
- **自动运行模拟**。生成拓扑、建盒、加水及加离子，依次运行能量最小化、NVT、NPT 和生产模拟。可在界面编辑 MDP 和支持修改的命令参数，并查看每个阶段实际使用的参数。
- **暂停、续跑与延长模拟**。保存 GROMACS 检查点后，可重新打开原项目继续运行。生产结束后，也可以从末态检查点增加生产时长。
- **轨迹分析与导出**。支持全蛋白、分链、配体及复合物的 RMSD、RMSF、回旋半径（Rg）和 SASA，并提供氢键、距离、DSSP、拉氏图和体系能量等分析。可生成 HTML 报告并导出 PNG、CSV、XVG，以及多帧 PDB 或 MP4 轨迹动画。
- **FEL 自由能景观**。用 RMSD 和 Rg 调用 `gmx sham`，在工作台预览同一份自由能网格生成的 2D 热图和 3D 曲面。
- **Windows MM/PBSA**。调用内置 Git Bash 和 APBS 进行结合能估算。可以设置受体、结合伙伴、分析时间段和结构离子的归属，并记录结构离子使用的 PB 半径及来源。

## 快速开始

1. 在 Windows 上取得完整工作台目录。如果使用压缩包，先解压，并将 `md-workshop.exe`、`app/` 和 `tools/` 保持在同一层目录。
2. 双击 `md-workshop.exe`。工作台优先识别内置 **GROMACS 2025.4 CUDA**，也可以在界面选择已有的 GROMACS 安装。运行设备可选 CPU、自动或 NVIDIA GPU。
3. 第一次使用可点击 **「载入溶菌酶实例」**。使用自己的数据时，先选择体系和结构文件，再设置输出位置、模拟参数与分析选项。
4. 点击 **「开始模拟」**。运行结束后，在工作台打开分析报告，或单独运行选中的轨迹分析、FEL、MM/PBSA 与动画导出。

续跑时，打开含 `project.json` 的原项目目录。请将该阶段的 `.tpr`、`.cpt`、轨迹和能量文件一同保留，供 GROMACS 验证后续写。 [续跑与参数说明](app/README.md#续跑与结果)

## 输出目录

| 目录 | 主要内容 |
| --- | --- |
| `1-input/` | 归档的输入结构和项目 MDP |
| `2-setup/` | 拓扑、建盒、溶剂化和加离子文件 |
| `3-em/`、`4-nvt/`、`5-npt/` | 能量最小化和两段平衡 |
| `6-md/` | 生产模拟的 TPR、轨迹、能量和检查点 |
| `7-analysis/` | 轨迹分析数据和 HTML 报告 |
| `8-mmpbsa/`、`9-animation/`、`10-fel/` | 按需生成的 MM/PBSA、动画和 FEL 结果 |

项目根目录的 `project.json` 保存项目设置，`workflow.log` 记录流程。每次重跑的分析结果使用独立的编号目录，便于查看不同轮次。

## 随包组件

完整目录包含 GROMACS、Python/Tk、PyMOL、Open Babel、Sobtop、SPDBV、Git Bash、APBS、FEL 绘图库和 FFmpeg 等组件。组件信息见[工作台详细说明](app/README.md)、[内置 Git Bash 来源](tools/git/SOURCE.txt)和 [FEL 绘图库来源及许可证](tools/FEL/THIRD-PARTY.md)。
