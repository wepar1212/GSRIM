# GSRIM MCP 接口

> 当前接口专题文档。进度、版本和后续任务以 [统一更新日志](../CHANGELOG.md) 为入口；特定客户端配置是示例，换客户端或工作区时须重新核对。原生 GSRIM 工具与外部 SRIM MCP 服务是两个独立接口。

GSRIM 通过 `gsrim.mcp_server` 模块把自己暴露成一个 **MCP（Model Context Protocol）服务**：
标准输入/输出上的 JSON-RPC 2.0（每行一条 JSON），不依赖任何额外的第三方包，
任何支持 MCP 的智能体客户端（DeepSeek Harness、Claude Code、Codex 等）都可以直接连接。

它把 GSRIM 已有的能力分成四组工具：

| 分组 | 工具 | 作用 |
| --- | --- | --- |
| 发现 | `gsrim_info` | 版本、引擎修订号、GPU/CUDA 状态、阻止数据来源 |
| 发现 | `gsrim_list_materials` | 内置材料预设（Si、SiO2、GaAs、W、Kapton…）与元素表 |
| 发现 | `gsrim_get_element` | 单元素原子数据与位移/晶格/表面能建议值及来源说明 |
| 发现 | `gsrim_list_validation_targets` | NIST/ICRU 投影射程验证靶表 |
| 设置 | `gsrim_build_project` | 用简洁参数组装并校验完整模拟工程 |
| 设置 | `gsrim_validate_project` | 校验已有工程 JSON（对象或文件） |
| 设置 | `gsrim_stopping` | 快速查询电子阻止本领 Se(E)，不跑模拟 |
| 执行 | `gsrim_run_simulation` | 在 GPU 上运行工程（可同步等待或后台运行） |
| 执行 | `gsrim_simulation_status` | 运行状态、进度、批次耗时、错误 |
| 执行 | `gsrim_control` | 暂停 / 继续 / 取消当前运行 |
| 执行 | `gsrim_get_result` | 读取统计、能量账本、深度分布、逃逸能谱、横向分布 |
| 执行 | `gsrim_export` | 导出完整结果包（`project.json`、`result.json`、`profiles.csv`、`plot.png`、各 `*.txt`） |
| 图表 | `gsrim_plot` | 用软件自带的科学绘图代码把最近一次结果渲染为 PNG（离屏，不弹窗口；`ions_only` 可只看入射离子） |
| 验证 | `gsrim_validate_range` | 与 NIST/ICRU 参考射程对比 |
| 验证 | `gsrim_convergence` | 检查 impact scale 或电子阻止网格分辨率的数值敏感性 |
| 原生窗口 | `gsrim_gui_open` | 定位（必要时启动）GSRIM 桌面窗口并读取当前输入值 |
| 原生窗口 | `gsrim_gui_state` | 读取窗口里的离子、能量、运行参数、状态栏、进度条与当前标签页 |
| 原生窗口 | `gsrim_gui_set` | 通过无障碍接口写入窗口输入值（如 `"ion": "He"`） |
| 原生窗口 | `gsrim_gui_run` | 通过 `InvokePattern` 按下“保存输入并开始计算”并等待结束 |
| 原生窗口 | `gsrim_gui_capture` | 用 `PrintWindow` 截取窗口 PNG（不抢前台） |

所有工具返回都会原样带上引擎警告：**GSRIM 是研究模型，不是经过验证的 SRIM 替代品**；
`diagnostic_only=true` 的结果只能用于诊断，不能当作最终结果。

## 启动与自检

服务端不需要任何参数：

```powershell
cd D:\GSRIM
.\.venv\Scripts\python.exe -m gsrim.mcp_server
```

协议只走 stdout；诊断日志走 stderr；收到 EOF（客户端关闭管道）时进程会取消仍在运行的模拟并退出。
第一次调用 `gsrim_info` 或 `gsrim_run_simulation` 时会初始化 CUDA，可能需要几秒。

CPU 回归测试（含本接口的协议与只读工具测试，不需要 GPU）：

```powershell
.\.venv\Scripts\python.exe -B run_tests.py
```

## 在 DeepSeek Harness（DSH）中配置

DSH 通过 `@deepseek-ai/dsh-mcp-client` 插件连接外部 MCP 服务，每个服务是一条配置项。
在桌面 profile 的用户补丁层 `%USERPROFILE%\.dsh\profiles\desktop\cordis.patch.yml`
（与已有 `rea-mcp` 相同的文件格式）追加：

```yaml
- insert:
    - id: gsrim-mcp
      name: "@deepseek-ai/dsh-mcp-client"
      config:
        serverName: gsrim
        transport: stdio
        command: D:\GSRIM\.venv\Scripts\python.exe
        args:
          - -m
          - gsrim.mcp_server
        cwd: D:\GSRIM
        env:
          PYTHONPATH: D:\GSRIM
          PYTHONIOENCODING: utf-8
          GSRIM_RESULTS_DIR: D:\GSRIM\results\mcp
        toolCallTimeoutMs: 600000
```

要点：

- `serverName: gsrim` 决定工具在模型侧的名字：`mcp__gsrim__gsrim_run_simulation` 等。
- `cwd` + `PYTHONPATH` 保证 `python -m gsrim.mcp_server` 能找到工程中的 `gsrim` 包；
  `command` 使用工程自带的虚拟环境 Python。
- `GSRIM_RESULTS_DIR` 把 MCP 引擎默认断点隔离到 `results/mcp/`。未指定输出环境或检查点时，核心引擎默认用 `results/revision-14/autosave.npz`，原生桌面另建 `results/native/run-时间戳/`。
- Revision 14 支持在工程 `run` 中设置 `primary_diagnostics: true`，默认关闭。导出指定 `include_history: true`，如给出 `files` 列表须包含 `ION_HISTORY.txt`，才能同时导出 `primary.csv`。可用[命令行观察工具](PRECISION_R14_2026-12-23.md)分析启用记录的完整检查点。
- Revision 13 在工程中增加 `physics.transport="optical"` 及 `physics.stopping="solid-local"`、`"solid-friction"`。查询电子阻止时用后两者之一作为 `model`。前者约束低速曲线，后者对固体 H/He 增加摩擦系数迁移。物理适用范围与回退见[复核记录](PRECISION_R13_2026-12-21.md)。
- Revision 12 支持 `physics.stopping="solid-response"` 和 `physics.transport="screened"`。查询电子阻止时使用 `model="solid-response"`。前者按固体组分与能量选模，后者为重离子主粒子增加远程散射，H/He 保留 condensed-bohr。详见[实测与限制](PRECISION_R12_2026-12-21.md)。
- Revision 11 支持 `physics.stopping="solid-adaptive"` 和 `physics.scattering="adaptive"`。仅查询阻止时使用 `model="solid-adaptive"`。项目 `physics.refine_stopping=true` 可在原 `stopping_grid_nodes` 网格上加密，最多 8,192 节点。详见[模型选择与验证](PRECISION_R11_2026-12-21.md)。
- Revision 10 增加 `physics.scattering="nlh"` 和 `physics.stopping` 的三项选择 `solid-merge`、`solid-dpass`、`solid-calibrated`。查询电子阻止时也可将 `model` 设为对应名称。数据来源和适用域见[精度核验](PRECISION_R10_2026-12-21.md)。
- Revision 9 构建项目时，`physics` 接受 `{"stopping":"solid-fit","transport":"condensed-bohr","flight":"stratified"}`。阻止查询可用 `model="solid-fit"`。H～Og 均可设置，完整的实验覆盖仍待验证。见 [模型与限制](PRECISION_2026-12-21.md)。
- `toolCallTimeoutMs` 放大到 10 分钟：统计量较大的运行或验证任务会超过默认 60 秒。
- 保存后 DSH 会热重载 profile 补丁（无需重启应用）。新工具在后续模型请求中生效。
- DSH 的 MCP SDK 会先用 `server/discover` 探测 2026 协议；本服务对该方法返回
  `-32601 Method not found`，客户端会自动回退到 2025 版 `initialize` 握手，
  因此兼容当前 DSH 与旧版客户端。

其他 MCP 客户端按各自的「stdio server」配置填写同样的 `command`、`args`、`cwd`、`env` 即可。

## 典型工作流

1. `gsrim_info` 确认 GPU 与数据可用；
2. `gsrim_build_project` 生成工程（离子、1–8 层材料、运行参数）；
3. `gsrim_run_simulation` 运行（`wait=true` 小规模等待完成，`wait=false` 后台运行后轮询
   `gsrim_simulation_status`）；
4. `gsrim_get_result` 读取统计与分布，`gsrim_export` 写出结果文件；
5. 需要物理检查时用 `gsrim_validate_range`、`gsrim_convergence`。

`gsrim_build_project` 的最小示例参数：

```json
{
  "name": "He in Si",
  "ion": {"symbol": "He", "energy_kev": 50, "angle_deg": 0},
  "layers": [{"compound": "Si", "thickness_a": 20000}],
  "run": {"ions": 4096, "bins": 200, "mode": "cascades"}
}
```

约束与默认值来自 `gsrim/project.py::validate`：1–8 层、每层 1–8 种元素、
入射能量 0.01 keV–25 MeV/u、角度 0–89.9°、`ions` 上限 1,000,000、`bins` 20–2000、
`cutoff_ev` 0.1–100 eV、`impact_scale` 0.5–2 等。违反约束时工具返回明确的 `isError` 文本。

## 原生窗口控制（不抢鼠标、不抢键盘）

`gsrim_gui_*` 让智能体读取和填写已经打开的 GSRIM 桌面窗口，全部通过 Windows
**UI Automation（无障碍接口）**完成：

- 读取：`ValuePattern`、`RangeValuePattern`、`SelectionItemPattern`；
- 写入：`ValuePattern.SetValue`（QLineEdit 与可编辑 QComboBox 都支持）；
- 按钮：`InvokePattern.Invoke`（“保存输入并开始计算”）；
- 截图：`PrintWindow`（窗口在后台也能截，不把窗口拉到前台）。

它**不调用** `SetCursorPos` / `mouse_event` / `SendKeys`：光标不移动、不注入按键、不改键盘焦点，
所以用户可以在智能体填表的同时继续用鼠标和键盘做别的事。窗口若被最小化，只用
`SW_SHOWNOACTIVATE` 恢复显示，不抢活动窗口。示例：

```json
{"name": "gsrim_gui_set", "arguments": {"fields": {"ion": "He", "energy_kev": 20}}}
```

限制：仅 Windows（GSRIM 桌面的支持平台）；需要窗口已打开（`gsrim_gui_open` 会按需启动）；
`gsrim_gui_set` 只覆盖离子/能量/运行参数等输入框，不修改靶材表格内容。

## 协议实现说明

- **传输**：stdio，换行分隔 JSON（MCP stdio transport），无 Content-Length 头。
- **协议版本**：支持 `2025-11-25`、`2025-06-18`、`2025-03-26`、`2024-11-05`、`2024-10-07`；
  `initialize` 原样回显客户端给出的受支持版本。
- **能力**：只声明 `tools`；`resources/list` 与 `prompts/list` 返回空列表。
- **错误语义**：协议层错误用 JSON-RPC `error`（未知方法 `-32601`、未知工具 `-32602`、
  解析失败 `-32700`）；工具业务失败用 `result.isError = true` + 文本说明，
  不会让服务进程崩溃。
- **并发**：单个服务进程同一时刻只允许一个模拟；再次提交正在运行的任务会得到明确错误。
  长时间运行建议 `wait=false` + 轮询，避免占满工具调用超时。
- **导出**：`gsrim_export` 每次都创建新的时间戳目录，绝不覆盖旧结果。

## 代码与测试

- 实现：`gsrim/mcp_server.py`（MCP 工具）、`gsrim/plot_export.py`（离屏调用
  `gsrim.native_plot.ScientificPlot` 生成 PNG）、`gsrim/gui_bridge.py` + `gsrim/gui_uia.ps1`
  （Windows UI Automation 桥，供 `gsrim_gui_*` 使用）
- 测试：`tests/test_mcp_server.py`（协议握手、工具列表、纯 CPU 工具、`python -m` 入口）
- GPU 冒烟验证：按上面的配置在 DSH 中调用 `mcp__gsrim__gsrim_run_simulation`，
  或用任意 MCP 客户端依次调用 `gsrim_info` → `gsrim_build_project` →
  `gsrim_run_simulation`（`ions` 取 64 左右即可在数秒内完成）。

## 0.3 版数值收敛参数

`gsrim_convergence` 新增 `parameter="stopping-grid"` 和 `nodes=[160,320,640,1280]`；默认仍检查 impact scale。各运行使用独立检查点，报告相对最细网格的差异；这不是实验误差。项目 `physics.stopping_grid_nodes` 可指定整数 64～8192，默认 320，桌面加载/保存保留此值。外部快照绘图共用新版统一渲染器，SVG/PDF 与 DPI 使用方法见 [图表导出](PUBLICATION_PLOTS.md)。

## 0.4 试验选源与材料字段

构建项目及阻止查询接受 `quality-aware`；项目可用 `physics.stopping_policy` 指向兼容离线策略。层构建/查询保留 `phase` 和 `stopping_target`，查询返回 `stopping_provenance`，不能把气体默认查询成固体。默认auto不变，缺策略时保留原链；详见 [策略](STOPPING_POLICY.md)。CLI同样支持 `run/validate --stopping quality-aware --stopping-policy <path>`。
