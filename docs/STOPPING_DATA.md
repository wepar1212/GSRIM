# 电子阻止本领数据链：实现、约定与边界

> Revision 13 增加 `solid-local` 与 `solid-friction`。二者使用核对过来源的直接表副本，原始汇编和旧权重均保留。前者分开处理 IAEA 低能约束和 NIST 曲线，后者沿用原有 NIST 接续并限制 H/He 低速摩擦迁移的适用范围。原始标签评分、冷启动隔离和材料修订见[精度复核](PRECISION_R13_2026-12-21.md)。

> Revision 12 的 `solid-response` 对固体轻离子与化合物加入能量和组成相关修正。重离子单质靶沿用 R11。仅对固定汇编中 H/GaN 的 Ag2001 做单位推断，保留原文件。低于 1 keV/u 的误差仍大。[分组检验、单位与适用域](PRECISION_R12_2026-12-21.md)。

> Revision 11 的 `solid-adaptive` 根据入射粒子、靶元素和当前能量每 u 选择 BV 与 DPASS 的校正曲线。混合靶先逐元素计算，再按原子份额求和。保持 H/He 的 NIST 直接表优先，单独的 IAEA 原始资料按节点支持文献数约束。可用 `physics.refine_stopping=true` 把曲线节点和区间边缘加入输运网格。详见[方法与验证](PRECISION_R11_2026-12-21.md)。

> Revision 10 的固体低能拼接、隔离文献、DPASS 和残差模型见[新数据源与定量验证](PRECISION_R10_2026-12-21.md)。默认链保留，三种新电子阻止模型须显式选择。

> 2026-12-21 更新至 Revision 9。原有优先级保留。补入 32 张经核验的 STAR 表，增加显式 `solid-fit` 选项。模型、实际命中节点、表外误差、复现脚本与失败案例见 [全元素精度报告](PRECISION_2026-12-21.md)。以下为各阶段实现记录。

2026-11-01，当前物理引擎修订号 7（0.4.0）；本专题起于修订号5的数据链，修订号6增加积分与来源门禁。目标是让通用离子输运使用可核查的数据，避免来源、材料、物相或单位错误直接进入 GPU；本阶段没有实现晶体沟道或新的低能重离子阻止理论。

## 实际选择顺序

`auto` 和历史名称 `iaea` 使用同一数据优先级：

1. H/He：实际成分与物相匹配的 NIST 材料专用电子阻止表。
2. IAEA：离子、实际材料成分、物相匹配的直接材料实验汇编。
3. 化合物缺少直接数据时，尝试各元素实验数据的 Bragg 加和，仅在共有有效能区使用。
4. 其余区域使用记录在输出中的解析近似。显式选择 LS/BV 时，不使用外部表。

同名材料不意味着同一晶型或微观结构。当前成分匹配不会解决这些差别。对聚合物不按相同 C/H 比例自动互换；明确指定的材料身份也必须与实际计量比一致。

0.4显式选择 `quality-aware` 时，在适用IAEA直接材料分支内使用预先冻结的离线策略；默认 `auto`/`iaea` 不变。缺失、损坏、失配或证据不足的策略保留原链并标记 `unassessed`，不会因缺证据强制改为BV。项目可指定 `physics.stopping_policy`，不指定时查找 `data/stopping/stopping_policy.json`；数据/源码哈希不兼容即不采用策略。规则与局限见 [STOPPING_POLICY.md](STOPPING_POLICY.md)。

## NIST 身份核验

数值列可解析不等于文件正确。载入时核对正文中的入射粒子标题及材料全名；文件名错误、正文不匹配、表单或错误页面均不作为有效材料表。

本次发现旧 `PSTAR_209_SiO2.html` / `ASTAR_209_SiO2.html` 的正文实际为尼龙。旧的部分 PVC、聚乙烯等文件也存在标签错误；另一些只有空表。旧文件保留，但不参与选择。

已从官网选项重新解析编号：SiO₂=245、水液体=276、水蒸气=277、尼龙=209、PVC=232、聚乙烯=221、聚丙烯=225、聚苯乙烯=226、Mylar=222，并取得 H/He 共 18 份经正文核验的表。获取工具保存 URL、提交参数、时间和 SHA256；数据文件不随源代码分发。

NIST `STOP(e)` 单位 MeV·cm²/g，转换到 eV/Å：乘实际密度，再乘 0.01。投影射程 `RANGE(p)` 与 CSDA `RANGE(c)` 分开读取，不混用。H/He 同位素按相同 E/m 使用参考曲线，这仍是一项近似，不能代替电荷态模型。

## IAEA 观测保留与汇总

载入时保留物相、文献标识、同位素、年份、DOI、引文、原始误差文字和可解析的百分比误差。数值与单位必须来自同一表示；不会把原始数值配上另一列的转换后单位。

同一物相内，按文献标识与同位素分组。同一实验的重复能点先在对数阻止本领上取中位数，再对各实验的有效区间作对数插值；能点上按实验等权取对数中位数。至少两个不同能点才能构成实验插值，总网格至少四点。孤立观测仍属于接受的原始记录，但不单独构成输运曲线。

这是一种公开、保守的汇总基线，没有被证明是最优评估曲线。不明文献身份不被当成独立实验。报告误差不自动转化成独立逆方差权重，避免忽视系统误差和实验内相关性。实验间对数离散度只是描述量，**不是置信区间**；单实验覆盖区的离散度可能为零，也不表示没有不确定度。

有效区间取实验支持区间的并集，内部空缺也回退到解析模型。不同物相不会直接混合；有明确物相时优先使用它，只有缺少该物相时才允许使用来源标为未知物相的数据，并在元数据中保留 `unspecified`。固体不会借用明确的气体或液体实验。

质量阻止本领先采用已知参考密度或 1 g/cm³ 的内部单位约定，再按项目实际密度转换；1 g/cm³ 不是对未知材料密度的猜测。线性阻止数据缺少参考密度时不猜测转换。密度缩放假设质量阻止本领不变，不能描述所有密度相关电子结构变化。

## 结果、续算与验证入口

每个输运粒子种类、每层分别记录 `stopping_provenance`，包括实际来源、物相、文献、有效能区、数据文件/曲线哈希以及表内和回退网格节点数。节点数来自对数能量网格，不能解释为轨迹覆盖率、能损覆盖率或预测可信度。

实际能量表、Se 表、路径积分表和来源元数据共同产生 `stopping_signature`。已有历史与新的签名不一致时拒绝续算；旧修订号结果不能混入修订号7的新计算。默认自动保存位置为 `results/revision-7/`。

参考工况现覆盖 H/He→Si、Al、Cu、W，10/100/1000 keV，加上 Si 的 50 keV，共 26 组。下载表不存在时退回历史五组近似参考值。`validate --stopping` 明确选择要测试的电子模型；报告实际来源与文件哈希，比较运行使用独立临时检查点。

```powershell
.\.venv\Scripts\python.exe -B run_tests.py --gpu
.\.venv\Scripts\python.exe -B -m gsrim.cli validate --ion He --target W --energy 10 --stopping auto --ions 4096 --output results\he-w-reference.json
.\.venv\Scripts\python.exe -B build\benchmark_stopping_pipeline.py --ions 1024 --output results\stopping-benchmark.json
```

NIST 与自动模式可能共享电子阻止来源，因此这是模型一致性检查。原生 TRIM 对比检验与该软件的接近程度。两者都不等于独立实验验证，尤其不能将包含大量逃逸离子的理论射程与仅对注入离子计算的均值强制拟合。

## 仍然需要解决

- 实验留出验证、系统误差建模、可信度分级和材料专用曲线评估。
- 表数据与解析模型交界处的连续性、默认 320 点网格的数值收敛；现可用 `physics.stopping_grid_nodes`（64～8192）及网格扫描检查。当前采用支持区间掩码选择，GPU 网格插值会在相邻节点间过渡，不能宣称严格的连续物理拼接或精确界面定位。
- 低能重离子/反冲缺数据、化学与绝缘体效应、电荷交换及涨落；本阶段没有建立新理论。
- 显式晶格、热振动、沟道/退沟道、多体碰撞和与 MD 的切换；只有物相字段不会产生晶体物理。
- 动态靶、级联缺陷存活与退火，以及独立实验注入分布的验证矩阵。

## 用户补充的SRIM实验对照图包（2026-11-01审计）

目录：[SRIM_Experimental_Stopping_Powers](../data/stopping/extracted/SRIM_Experimental_Stopping_Powers/)。这批资料可用于历史来源回查、冲突定位和人工比图，**尚未产生新的数值实验记录，也没有接入生产或0.4保留集**。

### 清点与完整性

共464个文件：460张GIF、2个RTF帮助、1个README和1个tar.gz。每张GIF为1023×1099像素，五个子目录各92张，460个不同图片哈希。压缩包内463个普通文件与已解压文件全部逐字节匹配；460张图也全部与本机 `D:/SRIM/SRIMPICS` 对应副本匹配。它们是已存在但此前未系统审计的资料，不是460组新增独立实验。

| 子目录 | 数量 | 实际用途与边界 |
|---|---:|---|
| STOP01 | 92 | H入射、按靶元素原子序数分图；可含H/D同位素点，不能忽略质量 |
| STOP02 | 92 | He入射、按靶元素分图；有些图仅理论曲线、实验0点 |
| STOP03 | 92 | Li入射、按靶元素分图；是扩充来源线索的候选入口 |
| STOP-IONS | 92 | 按入射元素汇总多靶，图上可标Normalized Tgt；上图不是各靶原始阻止值 |
| STOP-TGTS | 92 | 按靶元素汇总多入射离子，可标Normalized Ion；不能当单一离子的原始曲线 |

目录README称来源为SRIM-2013 Professional；已抽查图片的黑线实际标注 **STOP-2011**、日期Apr.27,2011。安装包版本、图内理论版本、各实验发表年份分别记录，不能将其写成2026新实验或新的TRIM2013运行结果。

完整清单和SHA256见 [inventory.json](../results/data-audit-20261101-srim-plots/inventory.json)；审计脚本 [audit_srim_plot_archive.py](../build/audit_srim_plot_archive.py) 只读取文件/压缩包、核对哈希和选定CSV来源，不解包、拟合或导入数值。

### 已实际看过的五张图

以下数字是人工读取图内标签，不是对460张图完成了自动数据提取；不同图会重复展示同一文献。图中Mean Error是对SRIM的偏差摘要，不能作为我们的误差、逐点测量不确定度或置信区间。

| 文件 | 图内内容 | 对当前工作的价值 |
|---|---|---|
| [STOP01/STOP0170.gif](../data/stopping/extracted/SRIM_Experimental_Stopping_Powers/STOP01/STOP0170.gif) | H/Yb，4组29点；1972、1980、1984、1989来源，1972一组明显偏低 | 对照旧库Si1972争议的开发线索；年份初步对应不代替原始文献身份/校准核查，不能据图直接删除数据 |
| [STOP02/STOP0221.gif](../data/stopping/extracted/SRIM_Experimental_Stopping_Powers/STOP02/STOP0221.gif) | He/Sc，Data Sets=0 (0pts)，只有黑色理论曲线 | 不能拿作实验基准；只是该旧图无点，不表示现在不存在实验。已暴露2026参考库另有Cat2026六点 |
| [STOP01/STOP0114.gif](../data/stopping/extracted/SRIM_Experimental_Stopping_Powers/STOP01/STOP0114.gif) | H/Si，19组204点，含H/D；低能来源分歧清晰 | 适合来源分组、同位素和低能系统差异核查，不能把图和同文献CSV重复算两份独立实验 |
| [STOP-IONS/STOP18xx.gif](../data/stopping/extracted/SRIM_Experimental_Stopping_Powers/STOP-IONS/STOP18xx.gif) | Ar/多靶，上图Normalized Tgt=Cu(29)；上图97组506点，下图66组258点 | 可筛离子/材料异常，不能将归一化纵坐标当Ar/Si原始阻止；上下图统计不能直接相加 |
| [STOP-TGTS/STOPxx14.gif](../data/stopping/extracted/SRIM_Experimental_Stopping_Powers/STOP-TGTS/STOPxx14.gif) | 多离子/Si，上图Normalized Ion=Al(13)，103组1022点 | 可优先寻找重离子/Si文献，不能据Al归一化线直接生成其他离子的Se表 |

旧生产CSV的H/Yb有Kn1980六点、Si1984十六点、Si1972十六点；2026-09参考导出保留前两篇并有Cat2026五点和模型SRIM2013，但该筛选未检出Si1972。缺失原因未核实，不能据此推断论文错误、撤回或提供者为何移除。图内点数和CSV也并不相同；去重必须回到原论文/同位素/单位，而非只看年份。

### 如何转为可用的证据

1. 先从图中找文献、离子/靶及异常能区，回查完整原文、相态、标定和核阻止修正。图中的历史Ref Num不自动等同IAEA ref_id或DOI。
2. 优先取得原表或作者数值；确需数字化时，区分实验符号与黑色理论曲线，保留像素、坐标标定、图/颜色/论文分组、读图误差与人工复核。文字标记可能重叠；部分比值点位于显示边界，不能把裁切后的边界坐标当真实比值。
3. 横轴为keV/amu，不能当总keV；纵轴所示停止截面按每10¹⁵ atoms/cm²的约定读取，不是eV/Å。需要真实粒子质量、靶数密度及原文阻止量定义才能换算。已抽查图横轴从1keV/u开始，不能弥补更低能弱区。
4. 重离子汇总上图依赖SRIM归一化；必须恢复对应真实离子/靶和归一化定义，不能把归一化点或SRIM理论线伪装为原始实验。下图是Experiment/Theory比值，同样不是直接Se。
5. 和现有CSV按整篇来源、材料/物相、同位素、能点去重后，按未来版本的预先冻结协议使用。现有生产CSV、策略和已消耗0.4保留集保持原样；这批阻止图不代替完整植入分布、晶体沟道或最终缺陷实验。

本地help25.rtf已明确解释按Cu靶或Al离子归一化。[SRIM官方图表说明](https://www.srim.org/PlotCit.htm)和[STOP-2011图表入口](https://www.srim.org/SRIM/SRIMPICS/STOPPLOTS.htm)也说明实验点、理论线、文献颜色和比值图的用途。本次在线检索取得说明摘要，直接打开PlotCit页面超时；主要文件证据来自本地原图/帮助，不宣称取得对应论文全文。

官方来源：[IAEA 实验电子阻止数据库](https://www-nds.iaea.org/stopping/)、[NIST STAR 方法与量的定义](https://physics.nist.gov/PhysRefData/Star/Text/programs.html)、[PSTAR 材料入口](https://physics.nist.gov/PhysRefData/Star/Text/PSTAR-t.html)、[ASTAR 材料入口](https://physics.nist.gov/PhysRefData/Star/Text/ASTAR-t.html)。本次实际结果见 [第一阶段报告](PRECISION_PHASE1_2026-11-01.md)。

## 0.3 版新增的身份门禁与验证

新版下载 CSV 可同时包含实验和模型生成值。`classify_source` 隔离明确来源标签或已识别参考编号中的 SRIM/MSTAR/DPASS/ESPNN/SLPA/TDDFT/ICRU 等计算、评估记录并保留计数；未命中规则的旧记录标为 `provider-unspecified`，不自动认证为实验。基准另用逐论文白名单核验来源。P10 探测混合气不按化学式 P₁₀ 解析；C60 等单元素计数标签也不会自动替代普通纯元素，显式材料身份需另核对。

分段积分已从梯形法修正为与 log-log Se 节点一致的幂律解析积分；GPU 反解仍是分段线性，边界与模型误差仍在。DOI/ref 连通文献组留出、同样本评分、来源哈希和已知失败域详见 [留出验证](STOPPING_VALIDATION.md) 与 [库外基准](BENCHMARK_EVIDENCE_2026-11-01.md)。出版物平衡候选未改善，不在生产启用。新资料库仍是隔离的验证输入，未覆盖当前冻结生产 CSV。
