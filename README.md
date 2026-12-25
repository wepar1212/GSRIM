# GSRIM

开发与复现：先读 [更新日志](CHANGELOG.md)，再按 [文档目录](docs/README.md) 定位资料。

**公开源码快照说明：** 本仓库同步当前研究源码、回归测试、模型参数及技术说明，不是正式发行包。外部数据、原始实验附件、本地运行结果和工作区交接记录不随源码分发；文档中 `results/`、`data/` 下的本地证据链接供原研究工作区溯源，公开检出中可能不可用。可选数据请按 [数据安装说明](data/README.md) 从原提供方获取。

当前源码为 **0.5.0-research / 引擎 Revision 14**，仍在研究阶段。H 到 Og 的 13,924 个离子与单元素靶组合均做过数值检查。直接数据只覆盖部分组合及能区，全元素高精度目标尚未达到。详见 [Revision 14 主离子轨迹与偏差诊断](docs/PRECISION_R14_2026-12-23.md)、[Revision 13 精度复核](docs/PRECISION_R13_2026-12-21.md)、[低能、散射与化合物验证](docs/PRECISION_R12_2026-12-21.md)、[按离子与能量选择模型](docs/PRECISION_R11_2026-12-21.md)、[新数据源与物理验证](docs/PRECISION_R10_2026-12-21.md) 和 [Revision 9 外机验收](docs/PRECISION_2026-12-21.md)。上一份完成收尾的版本见 [0.4 记录](docs/RELEASE_0_4_2026-11-01.md)。

Revision 14 保留输运物理与默认配置。运行前可勾选主离子记录或使用 `run --primary-diagnostics --checkpoint <新路径>`。用 `observe --checkpoint <路径> --kind depth` 离线检查注入深度，用 `transmission`、`reflection` 检查出射能谱。见[参数与复现](docs/PRECISION_R14_2026-12-23.md)和[氮离子诊断图](results/precision-r14-20261223/analysis/profiles.png)。

Revision 13 为重离子主粒子增加碰撞概率积分，修复人为拆层引起的额外散射。复现主对照用 `run --stopping solid-local --transport optical --scattering table --flight stratified`。另可使用 `--refine-stopping` 检查插值收敛。低速 H/He 的 `solid-friction` 是附加试验。两种电子阻止候选都未达到精度要求，默认配置保留。见[本机离线报告](results/precision-r13-20261221/index.html)。

Revision 12 新增低速与化合物阻止修正和重离子远程散射。显式使用 `run --stopping solid-response --transport screened --scattering table --flight stratified`。高精度化合物计算建议再加 `--refine-stopping`。可在[本机交互报告](results/precision-r12-20261221/index.html)对照不同能区的误差，并打开[复现工程](results/precision-r12-20261221/projects/)。极低能留出评分和 ³He 在 UO₂ 的实验剖面有改善，部分射程和外机回归退步，默认模型保留。

Revision 11 可根据离子种类、靶元素和当前能量组合两种电子阻止模型，核散射按元素对和相互作用势能分段。可在[桌面设置](docs/NATIVE_DESKTOP.md)中独立选择。本机已安装可选数据表，其他环境参见 [安装与校验](data/README.md)。在命令行复现氮注入的试验配置时，使用 `run --stopping solid-adaptive --scattering adaptive --transport condensed-bohr --flight stratified`。可另加 `--refine-stopping` 加密网格。查看[本机离线报告](results/precision-r11-20261221/index.html)或[交互式模型选择器](results/precision-r11-20261221/selector.html)。

桌面复现 Revision 9 实验配置时，选择“固体阻止拟合（试验）”“多重散射与能损涨落”和“分层抽样（试验）”。命令行对应 `run --stopping solid-fit --transport condensed-bohr --flight stratified`。默认保留 auto/iaea、逐碰撞与指数间距。原生桌面及命令行从源码启动，旧发行包未随本轮重建。

**基于 CUDA 的离子输运与反冲级联蒙特卡洛模拟系统**

GSRIM 使用 GPU 并行跟踪离子进入材料后的减速、偏转、碰撞和反冲级联，提供中英文原生桌面界面，用于设置多层靶材、运行模拟、查看分布并导出结果。

![GSRIM 原生桌面控制面板](docs/images/desktop.png)

## 主要功能

- **离子与多层靶材设置**：选择入射元素、质量、能量和角度；配置层厚、密度、元素组成与原子配比。
- **逐元素参数建议**覆盖 H～Og 共 118 种元素。Np～Og 使用指定同位素质量和占位能量，真实材料参数需另行核对。
- **GPU 输运与反冲级联**：基于二体碰撞近似，支持仅离子输运或反冲级联两种模式。
- **多种阻止与散射方式**：ZBL 势散射、LS/BV 电子阻止、可选 NIST/IAEA 数据表，以及查表和数值求积。
- **科学图表**：停止分布、能量沉积、位移事件、横向分布、逃逸能谱与入射轨迹；射程图显示平均射程、展宽、偏度和峰度。
- **运行管理**：进度与批次统计、暂停、继续、停止、NPZ 断点和项目保存。
- **数据输出**：高分辨率 PNG/BMP、SVG/PDF 矢量图、高清复制、科学文本、JSON/CSV、可选逐历史记录，以及外部参考表独立查看；全部图表采用统一样式。

## 快速开始

### 运行环境

- Windows 10/11，64 位 Python **3.12**。
- 支持 CUDA 12 的 NVIDIA GPU，以及兼容的 NVIDIA 驱动。
- 桌面界面使用 Qt Widgets，直接运行，无需浏览器或 WebView。

依赖文件包含 CuPy、CUDA Runtime 与 NVRTC。正常使用源码版无需另外安装完整 CUDA 开发工具包；显卡驱动需要由使用者安装。

### 安装并启动

在 PowerShell 中执行：

```powershell
git clone https://github.com/wepar1212/GSRIM.git
cd GSRIM
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-desktop.txt
.\.venv\Scripts\python.exe -m gsrim.desktop
```

安装完成后，双击根目录的 **GSRIM-Standalone.cmd** 启动当前源码。源码更新后重新打开即可使用，无需每次打包。`dist/` 中的独立分发版是单独构建的快照，不会自动随源码更新。首次计算需要编译 CUDA 内核并准备散射表，后续会复用缓存。

### 完成第一次模拟

1. 启动后保留默认的 He → Si 工况，或自行设置离子与靶材。
2. 选择入射历史数、随机种子、阻止模型和散射方式。
3. 点击“保存输入并开始计算”，在结果页查看曲线与摘要。
4. 使用“保存图表”或“导出结果文件夹”保存结果；每次导出建立独立目录。

右上角可以切换中文 / English，当前输入与运行状态保留。

## 计算流程

![计算流程：离子与靶材输入 → 材料校验与物理数据准备 → CUDA 并行入射历史 → 飞行与电子减速 → 核散射与反冲级联 → 停止与表面逃逸 → 统计汇总与图表导出](docs/images/computation-flow.png)

系统以静态非晶平面分层靶为对象。ZBL 描述原子间的屏蔽排斥；LS/BV 或适用的数据表描述电子减速；蒙特卡洛抽样决定碰撞距离和几何；CUDA 同时处理许多独立入射历史。

输出中的位移数表示位移产生事件；图中四项射程统计取自停止在靶内的原始入射离子终点。

## 数据与结果

不安装外部数据也可以完成默认模拟：自动模式会在缺少适用数据时使用解析阻止模型。需要使用 NIST/IAEA 数据时，按 [数据说明](data/README.md)放置文件。

结果中记录实际采用的阻止来源。results/ 保存运行记录、断点与缓存；文本和图片通过结果页导出。常见输出包括：

| 输出 | 内容 |
| --- | --- |
| `RANGE.txt` | 入射离子与停止反冲的深度分布 |
| `IONIZ.txt`、`PHONON.txt` | 电子与晶格能量沉积 |
| `DISPLACEMENTS.txt` | 位移产生事件分布 |
| `BACKSCAT.txt`、`TRANSMIT.txt`、`SPUTTER.txt` | 背散射、透射与溅射能谱 |
| `project.json`、`result.json`、`profiles.csv` | 输入、结果快照与分箱数据 |

## 文档

- [文档总目录](docs/README.md)：全部项目 Markdown 的分类、当前性与阅读顺序。
- [更新日志与交接记录](CHANGELOG.md)：当前进度、验证证据、待办与后续维护格式。
- [精度第一阶段报告](docs/PRECISION_PHASE1_2026-11-01.md) / [电子阻止数据链](docs/STOPPING_DATA.md)：Revision 5 的实现、数据核验与原生对比。
- [0.3 版更新与验收](docs/RELEASE_0_3_2026-11-01.md) / [文献留出与数值修正](docs/STOPPING_VALIDATION.md) / [库外实验基准](docs/BENCHMARK_EVIDENCE_2026-11-01.md)。
- [0.4版记录](docs/RELEASE_0_4_2026-11-01.md) / [试验选源策略](docs/STOPPING_POLICY.md) / [0.4实验基准](docs/BENCHMARK_V04_2026-11-01.md) / [SRIM补跑清单](docs/SRIM_BENCHMARK_REQUEST_2026-11-01.md)。
- [全模式图表与论文导出](docs/PUBLICATION_PLOTS.md)：统一颜色与布局、矢量文件、300 DPI 位图和高清复制。
- [通俗原理说明](docs/基于%20CUDA%20的离子输运与反冲级联蒙特卡洛模拟系统设计与实现.md)：从粒子进入材料讲起，解释 LS、BV、ZBL、蒙特卡洛和 CUDA。
- [架构与数学原理](docs/项目架构与原理说明.md)：完整计算链、公式和 CPU/CUDA 分工。
- [桌面使用与输出](docs/NATIVE_DESKTOP.md)：控制面板、图表、断点和导出。
- [MCP 接口](docs/MCP.md)：把 GSRIM 暴露给支持 MCP 的智能体，在对话中构建、运行和导出模拟。
- [元素参数来源](docs/ELEMENT_DEFAULTS.md) / [参数表](docs/element-defaults.csv)。
- [外部阻止数据](data/README.md)与[本地独立包构建](build/README-DESKTOP.md)。

## 开发与测试

```powershell
# CPU、参数、输出与接口回归
.\.venv\Scripts\python.exe -B run_tests.py

# 包含 CUDA 与小规模输运的回归
.\.venv\Scripts\python.exe -B run_tests.py --gpu
```

测试使用临时目录，不覆盖应用断点。CPU 测试可只安装 `requirements.txt`；完整模拟使用 NVIDIA GPU。可选网页入口 `python -m gsrim.server` 继续保留。

## 许可证

项目源码采用 [MIT License](LICENSE)。依赖组件与数据来源说明见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。
