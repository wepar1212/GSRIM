# 全模式科学图表与论文导出

2026-11-01，0.3 系列图表更新。全部图表由同一个 Qt 渲染器绘制，桌面显示、参考图、保存、复制和命令行导出共用样式。这里描述显示与文件输出，不表示物理精度已经通过论文或实验认证。

## 覆盖范围与统一风格

覆盖 `PLOT_NAMES` 全部 10 模式：入射离子/反冲分布、电离、晶格能量、位移事件、累计反冲转移能量、横向分布、背散射能谱、透射能谱、溅射能谱、轨迹。也覆盖参考文件可提供的图表、参考缺图空态、未运行空态、部分结果及诊断结果。

- 白底、深墨色文字/坐标轴、轻灰网格和边界虚线；去掉旧红色外框。
- 共享蓝/橙/青/紫/金/浅蓝配色。入射离子固定蓝色，总反冲固定橙色；靶元素依项目中稳定元素顺序分配颜色，在深度分布和位移图中保持一致。轨迹按记录编号循环配色。
- 图例、单位、科学计数倍率、四项射程统计和说明文字采用共同的字号/留白规则。英文采用 Arial，中文采用微软雅黑并有离屏字体加载。
- 原始分箱画成阶梯，不平滑，不修改归一化或伪造新点；填充降低不透明度，使多条曲线可同时阅读。
- 诊断/部分统计提示持续保留在图内，参考图标明 Reference，参考空位不改称为 GSRIM 位移事件。
- 轨迹按实际存储片段的坐标范围显示；点数上限可能只保存历史的前段，图内明确标注。空能谱显示“未记录到计数”，不暗示出现了逃逸粒子。

桌面原有的窗口 G 图标也使用共享蓝色。现有其他按钮主要是文字按钮，本次没有新增无关图标或重构整个控制面板。

## 保存、复制与导出

结果页“保存图表”支持：

| 格式 | 用途与实现 |
|---|---|
| SVG | 原生矢量，保留文字/曲线路径；适合插入文档或继续编辑 |
| PDF | 原生单页矢量，按导出像素/DPI 设置物理页面尺寸 |
| PNG | 默认 2400×1700、300 DPI，写入分辨率元数据 |
| BMP | 保留位图兼容输出 |

“复制高清图”把当前图表以 2400×1700、300 DPI 的 QImage 复制到剪贴板。Office 等接收程序可能自行缩放或忽略 DPI；需检查粘贴后的最终尺寸与文字大小。矢量文件在缩放时更适合保持线条与字清晰。

导出结果文件夹现在同时写 `plot.png` 和 `plot.svg`。它仍只允许导出当前有效模拟，参考数据和诊断结果不会因此变成当前模拟的科学结果。单独保存/复制诊断图保留图内诊断提示。

默认图幅约 203.2×143.9 mm，适合作为较宽论文图的基础。排版到单栏或特定期刊时，仍应根据最终栏宽检查文字大小、线宽、说明文字与期刊要求；本软件没有保证所有投稿模板都能直接使用同一尺寸。

## 命令行与复现

```powershell
# 与桌面共用的高分辨率 PNG
.\.venv\Scripts\python.exe -m gsrim.plot_export --snapshot results\run\result.json --out results\figures\range.png --mode range --language en --width 2400 --height 1700 --dpi 300

# 原生 SVG / PDF；模式名来自 output.py::PLOT_NAMES
.\.venv\Scripts\python.exe -m gsrim.plot_export --snapshot results\run\result.json --out results\figures\energy.svg --mode ionization --language en
.\.venv\Scripts\python.exe -m gsrim.plot_export --snapshot results\run\result.json --out results\figures\tracks.pdf --mode tracks --language en

# 分布中仅显示入射离子，避免反冲数量大时掩盖入射分布
.\.venv\Scripts\python.exe -m gsrim.plot_export --snapshot results\run\result.json --out results\figures\ions.svg --mode range --ions-only --language en
```

`--ions-only` 只适用于 range，并持续保留部分/诊断等状态说明。导出尺寸要求为整数、至少 480×360，不超过 6000 万像素，DPI 在 72～1200。

## 本次实测与显示检查

预览目录：`results/release-0.3-20261101/plots/`，属于本机结果附件，不随普通 Git 克隆恢复。

- `demo-snapshot.json`：真实的 128 离子、He 50 keV→SiO₂/Si 两层级联；完成 128，失败 0，最大能量账本误差约 2.95×10⁻¹⁰ eV。该算例用于检查图表，不能当成独立实验准确性验证。
- 全部 10 模式×中英×PNG/SVG/PDF，加仅入射分布、各模式部分/诊断显示 fixture、参考和空态，共 63 项覆盖记录、107 份预览文件。
- `coverage-matrix.json` 记录具体覆盖；`export-validation.json` 记录真实快照哈希、原生参考文件哈希和 SVG 结构核验。SVG 含可编辑 `<text>` / `<path>`，没有把整图嵌入为位图。
- `all-modes-contact-sheet.png` 用于横向检查统一性；完整图保留在单独文件中。
- 部分与诊断 preview 明确是从真实快照改变显示状态的 fixture，没有伪装成新的计算。参考缺少数据的模式展示缺图空态，不捏造参考曲线。

重复生成预览：

```powershell
.\.venv\Scripts\python.exe -B build\render_publication_previews.py --snapshot results\release-0.3-20261101\plots\demo-snapshot.json --out results\release-0.3-20261101\plots --reference D:\SRIM-MCP\runs\746e96817b88
.\.venv\Scripts\python.exe -B -m unittest discover -s tests -p test_publication_plots.py -v
```

原生参考路径为本机算例，应换成实际可用目录；复制后的参考附件也可作为来源。专项测试涵盖全模式中英矢量输出、原始数据不变、DPI/PDF、诊断提示、跨图元素颜色、桌面保存/剪贴板及隐藏物理字段往返保留。后续整体验收见根目录 [更新日志](../CHANGELOG.md)。
