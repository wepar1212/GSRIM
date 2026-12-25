# 0.5 图表排版与可读性深化

2026-11-01。本轮修改共享 Qt 绘图器；桌面、参考图、PNG/BMP/SVG/PDF 与高清复制共用改进后的排版。统一配色、原生矢量导出、300 DPI 和高清复制是 0.3 已有能力，详见 [既有图表说明](PUBLICATION_PLOTS.md)，不计为本轮新增功能。

## 实际改进

| 原有问题 | 本轮结果 |
|---|---|
| 小窗口将整图与文字等比例缩小；长纵轴标题进一步减字号 | 480×360 起保持刻度/图例至少 10 px、轴标题 11 px；长纵轴单位按实际空间换行，保持文字完整 |
| 标题高度固定，图例只按单行宽度排列 | 使用实际字体度量计算标题与图例高度；密集图例分成 2～3 列，大图长标签换行，布局随可用空间调整 |
| 射程统计采用大块底板和等权重文本 | 轻标签、突出数值、细分隔线；依据文字真实宽度选择四列或两列，数值与原单位原样保留 |
| 第七条及之后的曲线变虚线，但对应图例仍为实线 | 调色板重复时以不同线型辅助区分；数据线和对应图例共用同一线型生成器 |
| 每条线的填充可能覆盖先画的弱曲线 | 所有低透明度填充先绘制，再绘制全部曲线，使弱曲线保持清晰 |
| 外框、刻度与网格的权重相近 | 主坐标轴清晰，顶部/右侧边框变轻，减少网格干扰；刻度数量按绘图区尺寸调整；使用真正的负号并消除负零 |

保留原有六色及入射离子/靶元素的颜色身份；保留原始阶梯分箱、数据、归一化、统计数值和边界位置，不默认平滑分布。仅调整显示所需的坐标范围、刻度密度和留白。部分统计、诊断与轨迹截断等必要说明持续可见，未向客户图表增加来源、哈希、审计或研发元数据。

小窗口遇到密集长图例时使用明确的省略号，桌面悬停可查看完整标签；默认 2400×1700 论文导出保留压力样例的全部长标签。480×360 的紧凑图不能承诺容纳任意数量、任意长度的全部标签；论文排版应使用较宽图幅并按最终栏宽复核。

## 全模式与新旧对照

证据目录为 [results/release-0.5-20261101/visuals/](../results/release-0.5-20261101/visuals/)。它是本机结果附件，普通 Git 克隆不能恢复；生产源码仍位于 `gsrim/`。

- [新旧对照图](../results/release-0.5-20261101/visuals/after/before-after-comparison.png)：相同真实快照、相同十曲线显示样例、相同 480×360 图幅。`baseline-code/` 保存修改前实际绘图器，`before/` 保留 107 份旧预览。
- [全部十模式联系表](../results/release-0.5-20261101/visuals/after/all-modes-contact-sheet.png)：range、ionization、phonons、displacements、transfer、lateral、backscattered、transmitted、sputtered、tracks。
- [覆盖矩阵](../results/release-0.5-20261101/visuals/after/coverage-matrix.json)：97 项记录、147 个预览文件引用，包括全部十模式×中英×PNG/SVG/PDF、仅入射分布、部分/诊断、参考有图/缺图、未运行空态、全部模式 480×360，以及十曲线长标签显示样例。
- [版式核验](../results/release-0.5-20261101/visuals/after/layout-audit.json)：26 项实际绘制几何记录，含全部模式中英小窗口及三种尺寸长标签样例；标题、绘图区、统计、图例、轴标题和注释边界均位于画布内。
- [导出核验](../results/release-0.5-20261101/visuals/after/export-validation.json)：24 份 SVG 均保留文字与路径，未嵌入整图位图；记录实际 Poppler 渲染器路径。上述检查是工程与版式验证，不是独立物理精度证明。

继续复用既有的 128 历史 He 50 keV→SiO₂/Si 真实快照，未重跑 GPU。输入 SHA256 为 `fb1fb03c1e19011cb596ab0fbe5719f365ba41c15405f36195538ce5eee460ae`。多元素压力图、部分与诊断图均明确标为显示 fixture，不伪装成新增仿真或实验。

## 实际查看与测试

实际查看了十模式联系表、中英完整射程图、小窗口及十曲线长标签新旧对照。中英 PDF 均用 Poppler 真正栅格化，SVG 均用 Qt SVG 渲染器真正栅格化，再查看生成的 PNG；相关文件在 `after/stress/pdf-rendered-{en,zh}.png` 与 `svg-rendered-{en,zh}.png`，不是只检查文件头或文件存在。实看期间发现并修复了小窗口注释越界、长纵轴单位裁切及密集图例占用过多绘图区的问题。

[专项测试日志](../results/release-0.5-20261101/visuals/tests-plots.log)保存本轮 10 项通过结果：原有 6 项出版导出合同和新增 4 项可读性回归。其中小窗口测试覆盖十模式×中英×完成/暂停/诊断共 60 种组合；另检查长标签、最小字号、输入不变，以及 SVG 中相同颜色的数据线与图例确实使用相同虚线。

复现本轮新版预览与对照：

```powershell
.\.venv\Scripts\python.exe -B build/render_publication_previews.py `
  --snapshot results/release-0.3-20261101/plots/demo-snapshot.json `
  --out results/release-0.5-20261101/visuals/after `
  --reference results/release-0.3-20261101/plots/reference-source-files `
  --baseline-renderer results/release-0.5-20261101/visuals/baseline-code/native_plot.py `
  --comparison-before results/release-0.5-20261101/visuals/before
.\.venv\Scripts\python.exe -B -m unittest discover -s tests -p '*plot*.py' -v
```

未进行原生桌面窗口的人工交互验收；本轮使用与桌面相同的离屏 Qt 绘图器并保留原有桌面保存/复制回归。不同系统字体替代、期刊最终栏宽以及更多极端标签仍应按实际使用复核；没有新增字体或第三方依赖。
