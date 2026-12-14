# 灵神星采样航天器 · spacecraft-total

主航天器抵达灵神星后以四足锚定，S2 采选装置分六轮采集和富集矿料。独立返回器携带 5 kg 净样离面，样品舱直接再入地球大气层并在地面回收。主平台留驻灵神星。当前工作处于概念设计和分段验证阶段。

**从 [R4 整器工程包](psyche-r4/README.md) 开始。** 可[下载整个仓库 ZIP](https://github.com/wine-666/spacecraft-total/archive/refs/heads/main.zip)后解压到较短路径，保留目录结构。

|需要查什么|入口|
|---|---|
|任务架构、系统选型、质量和能量|[总体设计报告](psyche-r4/02_CubeSet航天器总体设计报告.md) · [详细设计参数](psyche-r4/01_整器详细设计参数报告.md) · [项目优势与依据](psyche-r4/03_项目优势与证据.md)|
|模型名称、功能和位置|[18 份 STEP 和逐件说明](psyche-r4/04_模型与组件手册.md) · [组件索引 CSV](psyche-r4/组件索引.csv)|
|从哪里看实物布局|[开舱总装 STEP](psyche-r4/tasks/psyche_sampling_concept/mechanics_R4/cruise_open_bus.step) · [锚定作业 STEP](psyche-r4/tasks/psyche_sampling_concept/outputs/cad/attached_work.step)|
|仿真软件、输入、假设和复算|[仿真与复算](psyche-r4/05_仿真接口与复算.md) · [发射态模态](psyche-r4/tasks/psyche_sampling_concept/launch_modes_R4/发射收拢态模态复核.md) · [巡航态模态](psyche-r4/tasks/psyche_sampling_concept/mechanics_R4/力学仿真与建模优化报告.md)|
|采样装置 v3|[采矿流程与模型](Sampling_v3/README.md) · [采样方式比选](Sampling_v3/采样方式比选.md) · [工作阶段功耗计算](Sampling_v3/工作阶段功耗计算原理.md)|
|轨道与采矿对接|[轨道候选和阶段边界](psyche-r4/tasks/psyche_sampling_concept/mission_merge_v5_2/总体收拢报告.md) · [S2 采选详细说明](psyche-r4/tasks/psyche_sampling_concept/inputs/s2/灵神星S2采样方案详细说明.md) · [原理图](S2采选装置工作原理图.png)|
|轨道设计组|[去程轨迹、着陆与返航试算、代码及复算说明](orbit-design/README.md)|
|再入回收专业组|[返回舱设计、代码与计算数据](return-capsule/README.md)|

## 协作时先核对两项差异

- **返回质量**　总体已采用 1090 × 1090 × 735 mm 的再入舱安装包络。返回舱组文档中 Ø0.9 × 0.65 m 对应早期预留。总体分配的带样舱为 55 kg，专业组方案约 62 kg，仍差约 7 kg。若运输器 125 kg 与工质 90 kg 不变，离面约 277 kg，超出总体 270 kg 控制量。尚未批准调整，计算仍用 R4。
- **任务进度**　当前连续接入到灵神星星心距 10 万 km，第一处缺口是捕获。下降、采矿排程、返航与再入有独立研究，尚未构成一次连续飞行仿真。
