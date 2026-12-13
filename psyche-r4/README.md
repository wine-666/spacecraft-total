# 整器工程包 · R4 / S2 / V5.2

2026 年 12 月 13 日　CubeSet 灵神星任务。此目录保留任务原始相对路径、总体参数、两轮力学增补、外部接口和复算所需的项目代码。上级目录包含[返回舱组独立方案](../return-capsule/README.md)。

## 按用途读取

|目的|首选资料|可复核文件|
|---|---|---|
|快速掌握任务|[总体报告](02_CubeSet航天器总体设计报告.md) · [项目优势](03_项目优势与证据.md)|[任务状态](tasks/psyche_sampling_concept/mission_timeline/results/mission.json) · [分段总览，下载后用浏览器打开](tasks/psyche_sampling_concept/mission_timeline/results/index.html)|
|核对整器数据|[详细参数](01_整器详细设计参数报告.md)|[总体输入 YAML](tasks/psyche_sampling_concept/inputs/baseline.yaml) · [CubeSet 原生报告](tasks/psyche_sampling_concept/outputs/baseline.md) · [预算 JSON](tasks/psyche_sampling_concept/outputs/baseline.json)|
|查模型名称和用途|[模型与组件手册](04_模型与组件手册.md) · [350 条组件索引](组件索引.csv)|[18 份 STEP 几何核验](STEP核验.csv) · [开舱总装](tasks/psyche_sampling_concept/mechanics_R4/cruise_open_bus.step)|
|核对结构|[展开态和内部结构](tasks/psyche_sampling_concept/mechanics_R4/力学仿真与建模优化报告.md) · [收拢态和翼包](tasks/psyche_sampling_concept/launch_modes_R4/发射收拢态模态复核.md)|[展开算例](tasks/psyche_sampling_concept/mechanics_R4/cases.csv) · [收拢算例](tasks/psyche_sampling_concept/launch_modes_R4/cases.csv) · [局部翼包](tasks/psyche_sampling_concept/launch_modes_R4/panels.csv)|
|接入轨道|[R4 发给轨道组的接口](tasks/psyche_sampling_concept/orbit_handoff_R4/README.md) · [V5.2 回传说明](tasks/psyche_sampling_concept/轨道组致总体_R4首轮交接_V5.2_部分解/R4轨道组回传_V5.2_部分解/reply/R20_direct_2031_1000_01/notes.md)|[合并结果](tasks/psyche_sampling_concept/mission_merge_v5_2/mission_candidate.json) · [补接方法](tasks/psyche_sampling_concept/mission_timeline/README.md)|
|接入采矿|[装置说明](tasks/psyche_sampling_concept/inputs/s2/灵神星S2采样方案详细说明.md) · [S2 回传](tasks/psyche_sampling_concept/inputs/s2/sampling_response.yaml)|[安装图](tasks/psyche_sampling_concept/inputs/s2/mount.svg) · [分段功率](tasks/psyche_sampling_concept/inputs/s2/power.csv) · [P1 整合装配](tasks/psyche_sampling_concept/outputs/cad/sampling_transfer.step)|
|复算和交接|[接口、假设与命令](05_仿真接口与复算.md) · [依赖版本](requirements.txt)|[SHA-256 清单](SHA256SUMS.txt) · [校验工具](verify_files.py)|

## 读数边界

1. **任务质量与能源**　分离 2085.336 kg，1000 天去程交接 1558.728 kg，剩余氙 18.728 kg。使用 V5.2 候选和任务回放。原生基线的脉冲转移、850 天预算和 1555 kg 是较早的定容对照。时间轴中空值表示未交付，不能作零处理。
2. **返回器**　去程随行 265 kg，加 5 kg 样品后离面 270 kg。带样舱分配 55 kg 已包含在内。独立返回舱方案约 62 kg，包络已按 [1090 mm 变更](tasks/psyche_sampling_concept/返回舱预留空间变更请求.md)调整，质量差约 7 kg 未消除。继续用矩形占位。
3. **模型选择**　冻结外形按发射、巡航、锚定、释放后四态使用。开舱模型和内部承力件为独立候选。按 STEP 中的 mm 查看。350 条为多份装配树的索引记录，包含相同零件在不同状态的重复出现。
4. **结构结果**　发射固定底截面整体模型最低 19.87 Hz，假设弹性接口为 15.66 Hz。翼板局部弯曲可能更低。巡航展开模型为 0.1971 Hz。工况、约束和柔性范围各不相同。运载器及其频率要求尚未确定。
5. **历史材料**　轨道交接包中的原始 PDF、S2 组原始假设及早期集成核查用于追溯。当前总体已采用 S2 并预留 P1 贯穿路线，几何可达不代表通过密封、污染控制或输运试验。

直接查看 Markdown、CSV 或 STEP 无需配置 Python。复算请先保留下载副本，并在本目录执行 `python verify_files.py`。
