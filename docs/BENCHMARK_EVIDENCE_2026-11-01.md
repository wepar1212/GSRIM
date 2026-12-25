# 0.3 版准确度 Benchmark：权威来源、库外实验与适用边界

核验日期：2026-11-01。软件 `0.3.0-research`，物理引擎 Revision 6。这里评价的是**电子阻止本领子模型**，由模型在实验能量处直接求值；完整离子射程、展宽、反射、缺陷和晶体输运另需专门验证。运行目录与原始数字见 [benchmark 结果](../results/release-0.3-20261101/benchmark/)。

## 1. 本轮做了什么

- 网上核验 IAEA 官方数据库、NIST 方法说明及论文的原出版机构/作者机构记录；保存可取得的原始网页、PDF、URL、获取时间与 SHA256。没有用二手综述替代计分数据。
- 将 IAEA 新下载中的模型曲线与未知来源行分开；只用逐篇审核的白名单文献作本轮实验对照。未覆盖的论文不能因为未被黑名单命中就被自动视为可信实验。
- 冻结原有生产 CSV，在新版本数据库中选择整篇文献身份未进入冻结库的观测；逐点排查规范化重复数据。没有用这些新观测重新拟合预测曲线。
- 得到 7 个新增文献标识、19 个离子/材料/物相工况、559 个观测；其中 6 篇的原出版/作者机构元数据得到核对，另一篇 Tor2026 目前只取得 IAEA 归属与方法记录，单独注明核验深度。

## 2. 一个必须拦截的数据问题：新包混合了模型与观测

IAEA 首页说明主要汇编电子阻止实验，并说明核阻止已扣除或可忽略；官网版本显示为 2026-09。首页下载入口实际取得的 CSV 同时带有大量第三方模型行，不能将整个文件作为实验库装载或据此验证相同模型。[IAEA 官方说明与下载](https://www-nds.iaea.org/stopping/)。

本次 CSV 共 **274,092 行**；明确模型/评估来源 **208,803 行**，剩余 **65,289 行**仅标作提供者未明确分类。剩余计数与网页公布的 65,269 个实验点并不完全相等，本轮没有强行将其解释成全部实验。

| 明确模型/评估标识 | CSV 行数 |
|---|---:|
| CasP6.0 | 41 |
| DPASS21.06 | 1,085 |
| ESPNN | 1,972 |
| ICRU49 | 151 |
| MELFGOS2009(l) | 70 |
| MELFGOS2014 | 36 |
| MSTAR2003 | 1,997 |
| SLPA-LM | 112 |
| SLPA2023 | 26 |
| SLPA2025a | 33 |
| SLPA2025b | 66 |
| SRIM2013 | 203,025 |
| TDDFT-Correa2018 | 7 |
| TDDFT-Penn2025(l) | 65 |
| TDDFT-Yao2019(l) | 42 |
| TILDA-V(g) | 37 |
| rtTDDFT-Mao2024 | 26 |
| rtTDDFT-Zhao2024 | 12 |

原来调研附件名包含 experimental，但内容不是纯实验。下载包保留在隔离目录，没有覆盖生产 `data/stopping/extracted/StoppingPower.csv`。本轮从官方入口重新下载并确认其 CSV 与此前归档 CSV 的哈希相同；来源记录见 [retrieval-manifest.json](../results/release-0.3-20261101/benchmark/retrieval-manifest.json)。

- 冻结训练 CSV SHA256：`9a4dbcb9374d68b4045ff28ed569e754dbe258c7fcb5c23a041aabe27fb2feed`。
- 新版参考 CSV SHA256：`dacc1c57e39a8187129d9b6593e5aa91276ca317a7f0c7530869446347f9af0c`。

## 3. 计分文献与阅读深度

数值观测均来自 IAEA 归属到对应文献的行，保留原始单位、物相、技术、设施、误差文字及 CSV 行号。这里没有声称取得所有原始探测器数据或独立重做了论文的数据反演。

| 标识 | 原始来源 | 进入计分的材料/方法 | 核验深度与限制 |
|---|---|---|
| Cam2023 | [Camaiani 等，NIMB 542 (2023)](https://doi.org/10.1016/j.nimb.2023.07.001)，[作者机构 PDF 记录](https://flore.unifi.it/retrieve/0ea2e01c-da7d-4213-abdc-663c5c019c9b/1-s2.0-S0168583X23003087-main.pdf) | Li/Al/Ti 在 CF₄ 气体中的能损剖面反卷积 | 核对机构记录/检索片段及 IAEA 归属；本地 PDF 获取遇到证书链/403，未声称全文核读 |
| Tor2026 | [IAEA 对 Torresi 等的归属记录](https://www-nds.iaea.org/stopping/)，[DOI](https://doi.org/10.1016/j.nimb.2026.166276) | C 在 He 气体；厚靶逆运动学/间接方法 | 原出版社全文未取得，仅提供者归属与方法；另报剔除此文献后的六篇得分 |
| Pon2025 | [Ponomareva 等，PRB 112, 014313](https://journals.aps.org/prb/abstract/10.1103/vq33-8h15)，[作者机构正式 PDF](https://aaltodoc.aalto.fi/bitstreams/4563dea2-ced2-43cb-ba5b-6ab1d653c810/download) | H/He 在 Fe；反散射及 ToF-LEIS | 已获取并核读方法相关章节。部分值以 Cu 为参考，并用 SIMNRA/TRBS、ZBL 与氧贡献处理反演；并非完全无模型依赖的绝对测量。Eurofer97 项未计分 |
| Cat2026 | [Catarino 等，NIMB 572, 166005](https://www.sciencedirect.com/science/article/pii/S0168583X26000066) | H/He 在 Sc/Gd/Yb；块样品反散射谱法 | 核对原出版社摘要及 IAEA 归属；完整反演参数/相关误差未全部重做 |
| Val2026 | [Valdivia 等，Applied Physics A 132, 619](https://doi.org/10.1007/s00339-026-09807-5)，[作者机构记录](https://researchportal.ulisboa.pt/en/publications/electronic-stopping-cross-sections-of-rhodium-for-protons-and-det/) | H 在 Rh；透射法 | 核对作者机构原始出版记录与提供者实验技术；全文未取得 |
| Mts2026 | [Mtshali 等，Radiation Physics and Chemistry 246, 113975](https://www.sciencedirect.com/science/article/abs/pii/S0969806X26003853) | H/W、He/Cr/Mo/Pt/W；前向散射及反散射 | 核对原出版社摘要、能区与 IAEA 技术；摘要不代替全部实验参数复核 |
| Pir2026 | [Pires 等，NIMB 575, 166114](https://www.sciencedirect.com/science/article/pii/S0168583X26001151) | He 在 Au 薄膜；两种几何下的反散射峰宽 | 原出版社说明统计/系统误差处理；IAEA 行报告范围 3.5%–6.5%，不把平均误差当每点独立高斯标准差 |

“库外”指冻结生产 CSV 未包含该 ref 或规范化 DOI，不等于数据反演与所有历史模型都无关。新文献作者可能使用参考靶、核散射模型、SRIM 密度或输运反演；这些方法依赖不能通过排除 DOI 自动消除。NIST 表也源于历史实验评估，不能将 NIST 自身与其派生输出的接近视为独立实验证据。其低能拟合、高能修正、射程定义和估计不确定度参见 [NIST 官方方法](https://physics.nist.gov/PhysRefData/Star/Text/programs.html)。

## 4. 入选、排除与防泄漏门禁

1. 逐篇白名单选择；ref 和去掉 DOI URL 前缀、大小写、首尾空白后的 DOI 均不得出现在冻结 CSV。
2. 在同一离子、精确材料名、规范化物相中比较 E/m 与质量阻止；两者相对容差 10⁻⁸ 的重复观测剔除。该检查发现 **0 个重复匹配**。无法排除没有记录的重印、改名材料或共享原始测量。
3. 必须核实材料身份与可表示成分。排除 Eurofer97 68 点、Isobutane 26 点和 P10 26 点。P10 是命名混合气，不能因为字符串像化学式就当纯 P；不能凭别名猜配比。
4. 原始数值与单位成对选择；能量统一到参考质量轴，观测与预测比较质量阻止。使用 1 g/cm³ 作为单位参考密度，会在比值中抵消，不是在给气体或固体设真实密度。
5. 不跨明确物相借数据，不用表外外推伪造“实验支持”。生产 auto 回退与直接 IAEA 支持区分开记录。

未入白名单的其余行不参与本次得分；它们既可能是其他真实实验，也可能是模型、修正点或未知归属。没有将它们判为错误数据。

## 5. 实测得分：电子阻止子模型

先对每篇文献计算所有入选点的绝对相对误差中位数，再对文献等权平均。它不是所有点的统一 MAPE，也不是置信区间或完整输运误差；每篇内部多个点仍可能有相关系统误差。模型直接在观测能量处求值，GPU 的 320 点表和路径积分误差未混进这项指标。

| 模型/数据子集 | 文献数 | 每篇中位绝对相对误差的等权平均 |
|---|---:|---:|
| 当前生产 auto | 7 | 6.672% |
| BV 解析回退 | 7 | 11.138% |
| 纯 LS（含高能的诊断对照） | 7 | 145.789% |
| auto，剔除仅 IAEA 归属的 Tor2026 | 6 | 7.095% |
| BV，同一六篇子集 | 6 | 12.305% |

纯 LS 高能分支本来就不是生产推荐，因此 145% 不能被宣传为“所有场景提高若干倍”。只使用冻结 IAEA 直接曲线另有四篇可评分文献、约 3.905% 的子集指标，覆盖和样本不同，不能拿来直接宣称优于七篇 auto。完整直接表支持比例保存在 JSON。

| 工况 | 点数 | E/m 范围 keV/u | auto 中位绝对相对误差 | BV | LS |
|---|---:|---:|---:|---:|---:|
| Cam2023：Al→CF4（gas） | 28 | 0.718–1.24e+03 | 14.56% | 14.56% | 12.90% |
| Cam2023：Li→CF4（gas） | 27 | 0.277–805 | 19.21% | 19.21% | 45.87% |
| Cam2023：Ti→CF4（gas） | 38 | 0.639–1.16e+03 | 9.83% | 9.83% | 8.00% |
| Cat2026：H→Gd（solid） | 4 | 838–2.1e+03 | 2.37% | 1.16% | 605.45% |
| Cat2026：H→Sc（solid） | 4 | 792–1.8e+03 | 9.10% | 9.37% | 948.33% |
| Cat2026：H→Yb（solid） | 5 | 701–2.1e+03 | 43.39% | 4.14% | 519.00% |
| Cat2026：He→Gd（solid） | 5 | 188–525 | 7.83% | 29.78% | 19.54% |
| Cat2026：He→Sc（solid） | 6 | 126–450 | 36.01% | 36.01% | 20.57% |
| Cat2026：He→Yb（solid） | 6 | 166–525 | 8.09% | 25.05% | 22.27% |
| Mts2026：H→W（solid） | 40 | 550–3e+03 | 3.42% | 17.05% | 708.81% |
| Mts2026：He→Cr（solid） | 30 | 138–500 | 3.41% | 27.50% | 43.33% |
| Mts2026：He→Mo（solid） | 30 | 138–500 | 2.93% | 27.25% | 21.38% |
| Mts2026：He→Pt（solid） | 30 | 138–500 | 3.92% | 11.93% | 15.12% |
| Mts2026：He→W（solid） | 40 | 138–750 | 7.44% | 16.06% | 19.75% |
| Pir2026：He→Au（solid） | 110 | 124–1.3e+03 | 1.84% | 4.09% | 85.08% |
| Pon2025：H→Fe（solid） | 71 | 6.2–2.5e+03 | 5.44% | 4.16% | 21.50% |
| Pon2025：He→Fe（solid） | 28 | 0.907–1.49e+03 | 5.17% | 17.46% | 23.81% |
| Tor2026：C→He（gas） | 24 | 82.8–3.19e+03 | 4.14% | 4.14% | 117.36% |
| Val2026：H→Rh（solid） | 33 | 376–2.09e+03 | 9.08% | 9.08% | 689.97% |

最差工况不能被总体平均掩盖：H→Yb 的 auto 偏差中位约 43.39%，而同点 BV 约 4.14%；He→Sc 约 36.01%。这提示旧材料曲线/解析模型在某些材料需要重新评估，但不足以据单篇实验永久改换全局优先级或调一个系数。

## 6. 按能区报告：低能证据仍不足

以下只是报告分箱，不是对所有离子共同宣称的物理适用边界。每格仍按该能区出现的文献等权计算。

| E/m 分箱 | 点数 | 文献数 | auto | BV | LS |
|---|---:|---:|---:|---:|---:|
| <1 keV/u | 4 | 2 | 34.51% | 20.62% | 20.62% |
| 1-25 keV/u | 40 | 2 | 22.79% | 26.06% | 26.04% |
| 25-250 keV/u | 153 | 6 | 5.61% | 17.51% | 15.82% |
| >=250 keV/u | 362 | 7 | 6.19% | 8.45% | 268.32% |

低于 1 keV/u 只有两篇四点，不能构成广泛低能验证。新文献中的非 H/He 入射只含 Li、C、Al、Ti，主要是气体靶；缺少低能 Fe、Au、U 等重离子与反冲的库外实验。该缺口需要后续专门取得实验，不能用旧库内部留出或第三方模型曲线补成“已独立验证”。

## 7. 与完整软件准确度/数值精确度的关系

- 本报告衡量电子阻止预测与新实验文献中归属观测的偏差。完整仿真还有核散射、自由程、边界、级联、能损涨落与统计定义，不能把 6.672% 写成“GSRIM 总误差”。
- 文献留出属于数据/模型检验；数值积分解析基准、网格收敛和 GPU/CPU 一致性属于数值精确度，需要独立报告。主代理另运行本轮数值回归。
- 原生 TRIM 对比另存 [release 根目录 native-comparison.json](../results/release-0.3-20261101/native-comparison.json)。这是软件间对比，不是实验真值；生产新版的全部 GPU 测试和原生算例由主代理统一验收。
- 晶体沟道、位移存活、退火、溅射产额和高剂量动态演化没有被此 stopping benchmark 验证。

## 8. 复现与文件清单

```powershell
.\.venv\Scripts\python.exe -X utf8 -B build\benchmark_release_accuracy.py --training-csv data\stopping\extracted\StoppingPower.csv --reference-csv results\release-0.3-20261101\benchmark\raw\StoppingPower-2026-09.csv --output results\release-0.3-20261101\benchmark
.\.venv\Scripts\python.exe -X utf8 -B -m unittest discover -s tests -p test_release_benchmark.py -v
```

- [accuracy.json](../results/release-0.3-20261101/benchmark/accuracy.json)：版本、引擎、训练/参考/源码哈希、来源分类、逐工况/文献/能区指标、实际选用来源与限制。
- [selected-observations.csv](../results/release-0.3-20261101/benchmark/selected-observations.csv)：559 个入选的原始字段；数值来自 IAEA 归属观测。
- [predictions.csv](../results/release-0.3-20261101/benchmark/predictions.csv)：每点预测、误差、原 CSV 行号、原始百分比误差文字；未支持的直接 IAEA 预测留空。
- [retrieval-manifest.json](../results/release-0.3-20261101/benchmark/retrieval-manifest.json)：官方入口下载核对、网页/PDF URL、取得时间、哈希与失败原因。
- `raw/`：独立隔离的新 CSV、官方实时下载 ZIP、官网/NIST 网页与可取得的 Pon2025 PDF/文本。全文只保留于本地研究附件，不将数据/PDF随源码重新分发。
- `tests/test_release_benchmark.py`：三项回归涵盖 DOI 别名整篇排除、规范化重复点、P10 等未核实成分的门禁、数值/单位成对使用与评估后缓存恢复。

根目录更新日志与文档索引由主代理整合。阶段结果用于今后回归时须保留当时的 CSV 与源码哈希；若数据或代码变化，重新运行并生成新记录，不能照抄本报告数字。
