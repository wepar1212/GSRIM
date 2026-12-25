# GSRIM 文档总目录

> 公开源码快照仅包含技术说明、源码和测试。目录还保留原研究工作区的历史索引；`results/`、外部 `data/`、本地交接说明及调研附件不随仓库分发，相关链接仅供本地溯源。

2026-12-23 整理。11 月 2 日的 68 份资料基础上新增六份精度与诊断报告和 5 份冻结输入副本，现共 **79 份**（当前 24、验收 12、研究 23、历史/评审/外部附件 20）。依赖环境与分发包的第三方文档不纳入项目维护。原有资料和历史副本保留。

## 先按目的选择阅读顺序

最新进度见 [Revision 14 主离子轨迹与偏差诊断](PRECISION_R14_2026-12-23.md)、[Revision 13 碰撞概率积分与低能数据复审](PRECISION_R13_2026-12-21.md)、[Revision 12 低能、重离子与化合物](PRECISION_R12_2026-12-21.md)、[Revision 11 自适应模型与实测](PRECISION_R11_2026-12-21.md)、[Revision 10 数据升级与实测](PRECISION_R10_2026-12-21.md)、[全元素精度检查与外机验收](PRECISION_2026-12-21.md) 和 [更新日志](../CHANGELOG.md)。[外机结果](../data/srim-trim-34/) 已按逐条记录核对，27 例常规、7 例需限制用途，本机不自行启动 SRIM。当前源码 0.5.0-research / Revision 14 仍未最终收尾，0.4 记录保留为历史。

外机最终依据：[SRIM完整参数表：34组、每组10000个入射离子](SRIM_REMOTE_BATCH_2026-11-01.md)，取代此前每组1000的临时安排。

| 目的 | 阅读顺序 |
|---|---|
| 其他 Agent 继续开发 | [更新日志](../CHANGELOG.md) → [AGENTS](../AGENTS.md) / [最新诊断](PRECISION_R14_2026-12-23.md) → 对应专题 |
| 继续精度工程 | [轨迹与测量对照](PRECISION_R14_2026-12-23.md) → [R13 指标、限制与复现](PRECISION_R13_2026-12-21.md) → [Revision 12](PRECISION_R12_2026-12-21.md) → [Revision 11 自适应模型](PRECISION_R11_2026-12-21.md) → [Revision 10 数据升级](PRECISION_R10_2026-12-21.md) → [Revision 9 基线](PRECISION_2026-12-21.md) → [0.5电子物理](ELECTRONIC_PHYSICS_V05.md) / [0.5基准](BENCHMARK_V05_2026-11-01.md) → [0.4历史基线](RELEASE_0_4_2026-11-01.md) / [已消耗保留集](BENCHMARK_V04_2026-11-01.md) → [长期路线](../SRIM_TRIM_综合调研_2026-10-29/精度提升路线图_面向通用离子与晶体.md) |
| 看科研用户使用反馈 | [独立上下文代理的科研使用评审](../results/independent-researcher-review-20261101/research-user-review.md)：实际算例、导出/图表、8条建议及最低验收；未操作桌面，不是独立实验认证 |
| 使用模拟器 | [项目 README](../README.md) → [原生桌面](NATIVE_DESKTOP.md) → [元素参数](ELEMENT_DEFAULTS.md) / [外部数据](../data/README.md) |
| 理解与修改代码 | [通俗原理](基于%20CUDA%20的离子输运与反冲级联蒙特卡洛模拟系统设计与实现.md) → [架构/公式](项目架构与原理说明.md) → [物理边界](SRIM_EQUIVALENCE.md) |
| 研究项目、论文、应用与算法 | [综合调研入口](../SRIM_TRIM_综合调研_2026-10-29/README.md) → 核心阅读路线与注释书目；需要更早线索再读旧 research |

## 每类文档维护什么

| 类别 | 用途与维护方式 |
|---|---|
| 当前说明 | 描述当前使用方法和代码行为；有变更时更新相关专题 |
| 阶段验收快照 | 固定输入、版本、数字及限制；后续结果追加更新日志或新阶段报告 |
| 历史研究快照 | 保存当时文献、假设与建议；用状态注记连接当前进度，不改写为实现事实 |
| 历史附件/发布副本 | 保留原始结果/旧 checkout；用于复现，不能作为当前源码入口 |

文档相互冲突时，先核对实际代码、输入、数据版本和原始结果，再修正文档。当前行为查专题，完成进度查根目录更新日志，文献建议查相应检索日期；旧日志数字不自动变成最新测试结果。

## 当前说明（24 份）

| 文档 | 内容与状态 |
|---|---|
| [AGENTS.md](../AGENTS.md) | Agent 首读：接手顺序、工作边界、验证与日志维护规则。 |
| [docs/AGENT_HANDOFF_2026-11-02.md](AGENT_HANDOFF_2026-11-02.md) | 11 月接收路径、疑点及工作边界。逐条验收结果见 12 月报告。 |
| [build/README-DESKTOP.md](../build/README-DESKTOP.md) | 本地打包、独立包验证与发布边界。 |
| [CHANGELOG.md](../CHANGELOG.md) | 统一进度入口：当前基线、证据、下一步、历史更新和追加模板。 |
| [docs/CHECKPOINT_0_4.md](CHECKPOINT_0_4.md) | 0.4暂停时状态与恢复入口；顶部注明后续已收尾，不将暂停事实误作当前状态。 |
| [data/README.md](../data/README.md) | 可选外部阻止数据的来源、放置位置、核验和再现约定。 |
| [docs/ELEMENT_DEFAULTS.md](ELEMENT_DEFAULTS.md) | 逐元素能量建议的文献、假设、缺失值与编辑行为。 |
| [docs/ELECTRONIC_PHYSICS_V05.md](ELECTRONIC_PHYSICS_V05.md) | 0.5相对论Bethe研究入口、60点NIST反例、默认链保持与来源边界跳变；不能推广为默认精度提升。 |
| [docs/MCP.md](MCP.md) | GSRIM 的 MCP 工具、配置示例、调用流程与原生窗口接口。 |
| [docs/NATIVE_DESKTOP.md](NATIVE_DESKTOP.md) | 原生 Qt 使用、试验输运选项、科学输出及 Revision 12 断点。 |
| [docs/PUBLICATION_PLOTS.md](PUBLICATION_PLOTS.md) | 全部10模式统一样式、颜色、高清复制、SVG/PDF、DPI与107预览及PDF实渲染。 |
| [docs/PLOT_STYLE_V05.md](PLOT_STYLE_V05.md) | 0.5全图字号/图例/层次深化、97项覆盖、147预览引用及真实PDF/SVG渲染；最终主代理实看仍待完成。 |
| [docs/README.md](README.md) | 本清单：所有项目 Markdown 的用途、状态及阅读顺序。 |
| [docs/SRIM_EQUIVALENCE.md](SRIM_EQUIVALENCE.md) | GSRIM 与 SRIM 的关系、明确未实现的物理与比较边界。 |
| [docs/SRIM_BENCHMARK_REQUEST_2026-11-01.md](SRIM_BENCHMARK_REQUEST_2026-11-01.md) | 旧28配置补跑计划；现由34×10000外机清单取代，旧本机自动运行安排不适用，保留原文。 |
| [docs/SRIM_REMOTE_BATCH_2026-11-01.md](SRIM_REMOTE_BATCH_2026-11-01.md) | 用户外机最终参数表：34工况、每组10000离子，全部材料/质量/结合参数与需返回输出。 |
| [docs/STOPPING_DATA.md](STOPPING_DATA.md) | 数据身份、来源/指纹/积分及覆盖边界，Revision 7可选策略；用户460张SRIM对照图包审计与使用限制。 |
| [docs/STOPPING_POLICY.md](STOPPING_POLICY.md) | 显式quality-aware试验规则、哈希绑定、嵌套验证、回退与未改善域。 |
| [docs/STOPPING_VALIDATION.md](STOPPING_VALIDATION.md) | DOI/ref整组留出、公平样本、来源分类、解析积分及数值/覆盖失败域。 |
| [docs/基于 CUDA 的离子输运与反冲级联蒙特卡洛模拟系统设计与实现.md](基于%20CUDA%20的离子输运与反冲级联蒙特卡洛模拟系统设计与实现.md) | 入门长文：用直观过程解释 LS/BV/ZBL、BCA 和 CUDA；不是最新验收记录。 |
| [docs/项目架构与原理说明.md](项目架构与原理说明.md) | 计算链、公式、CPU/CUDA 分工与 Revision 6～7 推导，后续输运改动见精度报告。 |
| [README.md](../README.md) | 项目介绍、环境、安装、运行与开发命令。 |
| [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md) | 第三方组件、数据、科学来源及许可边界；保留专门说明。 |
| [工作空间导览.md](../工作空间导览.md) | 本机目录和源码启动导航（Git 忽略），不能代替可迁移的交接日志。 |

## 阶段验收快照（12 份）

| 文档 | 内容与状态 |
|---|---|
| [docs/BENCHMARK_EVIDENCE_2026-11-01.md](BENCHMARK_EVIDENCE_2026-11-01.md) | 库外文献基准快照：7篇/19工况/559点，来源核验深度、测量依赖、单位与误差。 |
| [docs/BENCHMARK_V04_2026-11-01.md](BENCHMARK_V04_2026-11-01.md) | 0.4一次冻结评分：4篇47值，标准/挑战分开；全未覆写、来源限制与已消耗状态。 |
| [docs/BENCHMARK_V05_2026-11-01.md](BENCHMARK_V05_2026-11-01.md) | 0.5基准协议与分区开发诊断，3474折、低能证据缺口、Li标定进展；新独立保留点为0，不是0.5完整发布验收。 |
| [docs/PRECISION_PHASE1_2026-11-01.md](PRECISION_PHASE1_2026-11-01.md) | 固定验收快照：输入、167 项测试、8/26/4 组检查及未完成项；后续进度追加日志。 |
| [docs/PRECISION_R14_2026-12-23.md](PRECISION_R14_2026-12-23.md) | Revision 14 的逐主离子诊断、轨迹不变性、稀有散射与测量选择检验。 |
| [docs/PRECISION_R13_2026-12-21.md](PRECISION_R13_2026-12-21.md) | Revision 13 的多轮评审、低能阻止、跨层散射、实验和外机对照。 |
| [docs/PRECISION_R12_2026-12-21.md](PRECISION_R12_2026-12-21.md) | Revision 12 的低能阻止、化合物响应、重离子散射积分、实测与外机对照。 |
| [docs/PRECISION_R11_2026-12-21.md](PRECISION_R11_2026-12-21.md) | Revision 11 的能量相关权重、核势分段、网格加密、分组验证与实测回归。 |
| [docs/PRECISION_R10_2026-12-21.md](PRECISION_R10_2026-12-21.md) | Revision 10 的 NLH、DPASS、低能数据、全元素扫描、交叉验证、注入实验与双种子对照。 |
| [docs/PRECISION_2026-12-21.md](PRECISION_2026-12-21.md) | Revision 9 的精度目标、34 组原生验收、模型变化、元素矩阵、实验和数值门槛。 |
| [docs/RELEASE_0_3_2026-11-01.md](RELEASE_0_3_2026-11-01.md) | 0.3.0 / Revision 6 验收快照：模型/数值、文献基准、所有图表与194项GPU回归。 |
| [docs/RELEASE_0_4_2026-11-01.md](RELEASE_0_4_2026-11-01.md) | 0.4/Revision 7：试验策略、214项回归、6×2完整分布、事件预算失败与补测、精度局限。 |

## 历史研究与设计资料（23 份）

| 文档 | 内容与状态 |
|---|---|
| [research/electronic-stopping/brief.md](../research/electronic-stopping/brief.md) | 早期研究问题、范围与假设；旧实现描述保留为历史。 |
| [research/electronic-stopping/findings/F1.md](../research/electronic-stopping/findings/F1.md) | 早期摘录：低能电子阻止与 LS 之外的模型。 |
| [research/electronic-stopping/findings/F2.md](../research/electronic-stopping/findings/F2.md) | 早期摘录：Bragg 峰、介电与 LDA。 |
| [research/electronic-stopping/findings/F3.md](../research/electronic-stopping/findings/F3.md) | 早期摘录：公开阻止数据库、覆盖与来源线索。 |
| [research/electronic-stopping/findings/F4.md](../research/electronic-stopping/findings/F4.md) | 早期摘录：开源 BCA 的阻止模型实现。 |
| [research/electronic-stopping/findings/F5.md](../research/electronic-stopping/findings/F5.md) | 早期摘录：当时筛选的近期阻止研究。 |
| [research/electronic-stopping/findings/F6.md](../research/electronic-stopping/findings/F6.md) | 早期摘录：Bethe 与高能阻止。 |
| [research/electronic-stopping/README.md](../research/electronic-stopping/README.md) | 2026-09-15 旧研究的日期、角色和文件导航。 |
| [research/electronic-stopping/REPORT.md](../research/electronic-stopping/REPORT.md) | 早期综合判断与模型建议；未在本次重新核验外部结论。 |
| [SRIM_TRIM_综合调研_2026-10-29/01_全景综述.md](../SRIM_TRIM_综合调研_2026-10-29/01_全景综述.md) | 术语、发展、能力与误差范围；历史调研，不是当前实现清单。 |
| [SRIM_TRIM_综合调研_2026-10-29/02_已有项目与集成路线.md](../SRIM_TRIM_综合调研_2026-10-29/02_已有项目与集成路线.md) | 项目/内核/界面/数据库对照及当时仓库状态。 |
| [SRIM_TRIM_综合调研_2026-10-29/03_物理模型与算法详解.md](../SRIM_TRIM_综合调研_2026-10-29/03_物理模型与算法详解.md) | 散射、阻止、级联、损伤、晶体/动态扩展等算法研究。 |
| [SRIM_TRIM_综合调研_2026-10-29/04_验证体系与已知局限.md](../SRIM_TRIM_综合调研_2026-10-29/04_验证体系与已知局限.md) | 验证层次、QC/FC 争议、基准矩阵与误差指标。 |
| [SRIM_TRIM_综合调研_2026-10-29/05_通用集成平台设计建议.md](../SRIM_TRIM_综合调研_2026-10-29/05_通用集成平台设计建议.md) | 平台模块、统一输入/输出、适配器与阶段规划。 |
| [SRIM_TRIM_综合调研_2026-10-29/06_公开原文/README.md](../SRIM_TRIM_综合调研_2026-10-29/06_公开原文/README.md) | 已下载原文附件清单、阅读边界与下载状态。 |
| [SRIM_TRIM_综合调研_2026-10-29/07_文献索引/核心来源索引.md](../SRIM_TRIM_综合调研_2026-10-29/07_文献索引/核心来源索引.md) | 101 条核心来源的注释书目与引用编号；保存原始引用关系。 |
| [SRIM_TRIM_综合调研_2026-10-29/08_扩展数据库/README.md](../SRIM_TRIM_综合调研_2026-10-29/08_扩展数据库/README.md) | 下载的 IAEA 2026-09 数据包说明；该包尚未成为当前引擎输入。 |
| [SRIM_TRIM_综合调研_2026-10-29/09_检索记录与复现/README.md](../SRIM_TRIM_综合调研_2026-10-29/09_检索记录与复现/README.md) | 检索、仓库状态、下载/校验与复现材料入口。 |
| [SRIM_TRIM_综合调研_2026-10-29/09_检索记录与复现/检索方法与范围.md](../SRIM_TRIM_综合调研_2026-10-29/09_检索记录与复现/检索方法与范围.md) | 当时检索式、纳入标准与尚未覆盖的范围。 |
| [SRIM_TRIM_综合调研_2026-10-29/README.md](../SRIM_TRIM_综合调研_2026-10-29/README.md) | 综合资料库入口、离线阅读页、资料规模与使用边界。 |
| [SRIM_TRIM_综合调研_2026-10-29/应用需求地图.md](../SRIM_TRIM_综合调研_2026-10-29/应用需求地图.md) | 多领域应用、对应模型与可验证量。 |
| [SRIM_TRIM_综合调研_2026-10-29/核心阅读路线.md](../SRIM_TRIM_综合调研_2026-10-29/核心阅读路线.md) | 核心原文阅读路线与设计结论的证据矩阵。 |
| [SRIM_TRIM_综合调研_2026-10-29/精度提升路线图_面向通用离子与晶体.md](../SRIM_TRIM_综合调研_2026-10-29/精度提升路线图_面向通用离子与晶体.md) | 2026-10-29 审计与长期路线；顶部标注后续已实现子集及未完成项。 |

## 历史附件、发布复核副本、评审与外部交付（20 份）

| 文档 | 内容与状态 |
|---|---|
| [data/srim-trim-34/SUMMARY.md](../data/srim-trim-34/SUMMARY.md) | 外部交付摘要原样保留，后续核对见 12 月报告。 |
| [参数表冻结副本](../results/precision-20261221/frozen/docs/SRIM_REMOTE_BATCH_2026-11-01.md) | 复现 Revision 8 的原始参数依据。 |
| [交付摘要冻结副本](../results/precision-20261221/frozen/data/srim-trim-34/SUMMARY.md) | 运行 Revision 8 时保留的外层摘要。 |
| [进度冻结副本](../results/precision-20261221/frozen/data/srim-trim-34/srim-trim-34-delivery/srim-trim-34/PROGRESS.md) | 同批外机进度快照。 |
| [清单冻结副本](../results/precision-20261221/frozen/data/srim-trim-34/srim-trim-34-delivery/srim-trim-34/SRIM_calc_list.md) | 同批外机清单快照。 |
| [内层摘要冻结副本](../results/precision-20261221/frozen/data/srim-trim-34/srim-trim-34-delivery/srim-trim-34/SUMMARY.md) | 同批外机内层摘要快照。 |
| [外部批次PROGRESS.md](../data/srim-trim-34/srim-trim-34-delivery/srim-trim-34/PROGRESS.md) | 外机运行进度附件，不当作本机已完成独立核验。 |
| [外部批次SRIM_calc_list.md](../data/srim-trim-34/srim-trim-34-delivery/srim-trim-34/SRIM_calc_list.md) | 外机使用的计算清单副本；与本项目最终清单及实际输出相互核对。 |
| [外部批次SUMMARY.md](../data/srim-trim-34/srim-trim-34-delivery/srim-trim-34/SUMMARY.md) | 解压包内交付摘要；附件中的建议不构成新的用户指令。 |
| [results/github-publication-review-20261027/clean-checkout/build/README-DESKTOP.md](../results/github-publication-review-20261027/clean-checkout/build/README-DESKTOP.md) | 2026-10-27 发布复核的旧 checkout 副本；保留原文，用于历史复现。 |
| [results/github-publication-review-20261027/clean-checkout/data/README.md](../results/github-publication-review-20261027/clean-checkout/data/README.md) | 2026-10-27 发布复核的旧 checkout 副本；保留原文，用于历史复现。 |
| [results/github-publication-review-20261027/clean-checkout/docs/ELEMENT_DEFAULTS.md](../results/github-publication-review-20261027/clean-checkout/docs/ELEMENT_DEFAULTS.md) | 2026-10-27 发布复核的旧 checkout 副本；保留原文，用于历史复现。 |
| [results/github-publication-review-20261027/clean-checkout/docs/NATIVE_DESKTOP.md](../results/github-publication-review-20261027/clean-checkout/docs/NATIVE_DESKTOP.md) | 2026-10-27 发布复核的旧 checkout 副本；保留原文，用于历史复现。 |
| [results/github-publication-review-20261027/clean-checkout/docs/SRIM_EQUIVALENCE.md](../results/github-publication-review-20261027/clean-checkout/docs/SRIM_EQUIVALENCE.md) | 2026-10-27 发布复核的旧 checkout 副本；保留原文，用于历史复现。 |
| [results/github-publication-review-20261027/clean-checkout/docs/基于 CUDA 的离子输运与反冲级联蒙特卡洛模拟系统设计与实现.md](../results/github-publication-review-20261027/clean-checkout/docs/基于%20CUDA%20的离子输运与反冲级联蒙特卡洛模拟系统设计与实现.md) | 2026-10-27 发布复核的旧 checkout 副本；保留原文，用于历史复现。 |
| [results/github-publication-review-20261027/clean-checkout/docs/项目架构与原理说明.md](../results/github-publication-review-20261027/clean-checkout/docs/项目架构与原理说明.md) | 2026-10-27 发布复核的旧 checkout 副本；保留原文，用于历史复现。 |
| [results/github-publication-review-20261027/clean-checkout/README.md](../results/github-publication-review-20261027/clean-checkout/README.md) | 2026-10-27 发布复核的旧 checkout 副本；保留原文，用于历史复现。 |
| [results/github-publication-review-20261027/clean-checkout/THIRD_PARTY_NOTICES.md](../results/github-publication-review-20261027/clean-checkout/THIRD_PARTY_NOTICES.md) | 2026-10-27 发布复核的旧 checkout 副本；保留原文，用于历史复现。 |
| [results/precision-phase1-20261101/第一阶段交付报告.md](../results/precision-phase1-20261101/第一阶段交付报告.md) | 阶段交付附件副本；保持原样，维护入口使用 docs 下的阶段报告与根日志。 |
| [results/independent-researcher-review-20261101/research-user-review.md](../results/independent-researcher-review-20261101/research-user-review.md) | 独立上下文代理扮演科研用户，B/Si实际运行/复跑/导出/离屏图表评审；原始意见快照，未改模型、未测桌面或新增物理精度验证。 |

## 后续如何维护

1. 新一轮工作把范围、完成项、原始证据、验证、遗留项与下一步写入 [CHANGELOG.md](../CHANGELOG.md)。专题变化写在对应文档；不要把全部长文粘进更新日志。
2. 新建、重命名或改变文档角色时同步本清单。历史发布/结果副本保留原内容；旧研究的当前性通过入口或顶部注记表达。
3. 从根目录执行文档检查；它会清点文档、检查本清单是否完整以及本地文件/锚点链接。外部网页有效性与科学结论不由该检查认证。

```powershell
.\.venv\Scripts\python.exe -X utf8 -B build\check_markdown_docs.py --output results\documentation-audit-20261101\validation.json
```

本次整理的原始清单、研究正文保留检查、链接检查及历史副本哈希核对保存于 [文档审计目录](../results/documentation-audit-20261101/)。`results/` 为本机附件，需单独备份；不随普通 Git 克隆恢复。

历史附件已知问题：2026-10-27 发布复核副本的 README 引用 `docs/images/desktop.png`，该截图在那份旧 checkout 中缺失。检查工具单列报告该问题；当前项目文档没有对应的坏链接，旧副本保持原样。
