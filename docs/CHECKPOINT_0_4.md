# 0.4 开发暂停检查点

> 后续状态（2026-11-01晚）：已按预约恢复并完成0.4收尾，见 [版本报告](RELEASE_0_4_2026-11-01.md)。下文保留暂停时事实；六例最终分布已完成，H/Yb 2MeV原预算失败及提高预算后的补测均已归档。保留集仍只评分一次。

2026-11-01：用户要求额度重置后再继续；当前停止新研究/计算。源码0.4.0-research、引擎7，尚未作为正式版本收尾；最近完整交付为0.3。默认auto/iaea不变，quality-aware仅显式试验模式。

统一状态：[checkpoint.json](../results/release-0.4-20261101/checkpoint.json)。214项GPU测试全部通过；policy与代码已锁，新保留集已正式评分一次，不得重跑充盲测或按结果回调本版策略。标准He/UO2三篇33点auto/quality均13.356%；特殊碳膜14点均7.241%，没有改善证据。Nested总体7.8276%→7.7958%，最低能区变差，不能替换默认。

恢复时先读统一检查点、physics/checkpoint.json、benchmark/checkpoint.json；这些状态优先于尚未补最终分数的专题文档。盲结果在benchmark/acceptance/；锁为policy-lock.json；策略为physics/stopping-policy.json，已复制到data/stopping/stopping_policy.json。

剩余：核对已保存分数/哈希，执行六工况完整分布比较（均值/展宽/分位数/KS/W1/逃逸），补0.4报告及文档索引，验证来源和旧文件保留。新原生H/Yb运行均已完成，输入清单native-profile-manifest.json；未执行完整分布脚本，不得写成已通过。

```powershell
.\.venv\Scripts\python.exe -B build\benchmark_transport_v04.py --manifest results\release-0.4-20261101\native-profile-manifest.json --policy results\release-0.4-20261101\physics\stopping-policy.json --output results\release-0.4-20261101\transport-distributions.json
```

Li SIMS公开数据候选10.17632/92tgdmn45y.1尚待核验，不回填本版盲验收。不要从头重做已完成研究；保留全部未提交工作。
