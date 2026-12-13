# 灵神星任务级仿真与阶段对接

2026-12-13　CubeSet　总体 R4 / R20　轨道组 V5.2 部分解

从[任务总览](results/index.html)查看当前结果。**已接入上面级分离至灵神星星心距 10 万 km 的去程候选。** 首个未接入的阶段为捕获。地面发射、上面级注入、具体窗口与运力尚未验证。任务状态 partial，保留原总体和全部专业组原件。

## 本轮检查结果

|检查项|结果|使用范围|
|---|---|---|
|去程|1000 天，2085.336 → 1558.728 kg，母线需求 52.64 MWh|轨道组 GMAT 输出的分段回放，未重跑轨道优化|
|交接|余氙 18.728 kg，化推 20 kg，返程工质 90 kg|15 kg 保护量单列。未知残余暂按 0 kg 筛查，剩余至多 3.728 kg 可分配|
|电推|主机累计 17214.2 h，连续 17000 h。返航独立试算累计 9008.9 h，连续 8400 h|不同发动机分别累计。寿命和维护制度待设备组确认|
|下降|赤道控制序列独立复算需 94.659 kg，缺 74.659 kg|假设已抵达勘察轨道，捕获消耗未计|
|采矿|每轮处理 4.05 kg。六轮后净样 5 kg，余料 19.3 kg|保持采矿装置和 270 kg 离面质量不变，平台带转接件留驻|
|返航|800 天试算耗氙 55.119 kg，正照推力段扣除 5% 门槛最少余 23.79 W|离面至日心轨迹尚未接入。独立电池与太阳翼装机、再入回收均待核|

**本轮新增的电量约束**　触地 2500 Wh，锚定 30 分钟、450 W 且无发电，锚定结束约 2263 Wh。在现有 14 kbps 排程及 800 Wh 底线下，锚定后到末圈结束，赤道额外常开负载的上限约 73.07 W，南纬 25° 约 12.65 W。两者均用逐段电池积分和二分求界。南纬方案加 10 W 后最低 840.53 Wh，加 20 W 后最低 687.47 Wh。若锚保持、保温及其他未入账负载合计达 20 W，需调整作业排程、增加触地电量或分时用电。

上述上限仅适用于该次作业与下传，不可用作长期待机额定值。赤道的原等待筛查在 2035-04-22 跌破底线。南纬作业结束至日心返航起点相距约 624.57 天，内含离面转移，当前未取得该期间的连续数据。未确认实站联络。

## 运行方法

在 cubesat_mvp 根目录及项目 Python 环境下执行

```powershell
python scripts/cli.py mission-psyche-timeline
python -m unittest discover -s tests -p "test_psyche*.py" -v
```

默认读取 [inputs.json](inputs.json)，仅在本目录 results 中写结果。修改场景时复制 inputs.json，使用独立结果目录，例如

```powershell
python scripts/cli.py mission-psyche-timeline --input tasks/psyche_sampling_concept/mission_timeline/trial.json --output tasks/psyche_sampling_concept/mission_timeline/trial_results
```

输入的 separation_wh 是分离时可用电量，本轮假设满电 3500 Wh。screen_touchdown_wh 与 screen_extra_load_w 只改变两处场址的独立试算。unusable_xe_kg_for_screen 从 3.728 kg 中扣除。platform_engine_limits 可填写主机的连续及累计寿命小时数，未提供时保持 null，已知超限在 mission.json 的 engine_checks 中标为 false。此项只评估设备需求，不自行重排推力。

去程用正时长区间起点处功率和推力，跳过重复时刻。功率为离散采样近似，按电池充放电效率 0.90 / 0.95 及可用容量限幅。原轨迹按太阳翼正照，无地球遮挡、定期维护与详细姿态机动。首尾 3500 Wh 是这一条件下的推算值。翼法向不代表本体姿态。独立返回器电池未知，保留空值。

## 如何补接轨道组数据

1. 当前被接入的算例固定为 R20_direct_2031_1000_01。将 [capture.template.json](capture.template.json) 复制成 capture.json。模板已写入本轮[捕获入口](results/capture_input.json)，其余 null 须按实际数据补齐。若改过分离电量或去程，使用最新入口。新去程解需先按 R4 重做去程映射和来源核验。
2. 在输入副本中把 phases.capture 改成字符串 "capture.json"，路径以输入文件所在目录为准，也可直接填阶段对象。后续按相同方法分别提供阶段文件。原始 R4 CSV 须将前后相邻采样整理为区间并补齐下面的状态字段。不能用 screen 或 limit 附件充当已连通解。
3. 按运行方法生成独立结果。mission.json 中状态 missing 的 requested_input 给出下一段入口，blocked 表示前序尚未接入。源文件散列、阶段数据、质量、电量或时序不符会终止运行，命令报错时不要把上次结果当成本次输出。
4. 主序为 capture → descent → anchor → sampling → wait → ascent → return_cruise → earth_approach。随后 entry → recovery 与 flyby 独立并行。所有段回放后状态为 interfaces_replayed，仍需轨道、硬件、热控、测控与回收专业验证。仿真按回传状态记账，未实现轨迹寻优、动力学残差验证或真实再入大气传播。

### 阶段文件字段

|字段|约定|
|---|---|
|case_id、phase|保持算例一致，阶段名与 phases 的键一致|
|incoming|上一段终点。epoch_tdb 使用无时区 ISO 时间，frame 统一为 Sun/J2000Ec，rv 依次为三维位置 km 和三维速度 km/s。另含 mass_kg、usable_wh。分离段此处使用分离前母体值|
|intervals|有序正时长区间。区间起点继承上一终点，end_tdb、end_rv、end_mass_kg 为本区间终点。边界比较容差为每轴 1 m、1 mm/s、质量 0.00001 kg、电量 0.01 Wh。此为数据对齐容差，不代表导航精度|
|engine、thrust_n|off 搭配零矢量，或 xe、chemical、return_ep、return_chemical。以矢量模长按 FΔt/(g₀Isp) 计耗。化推应填用于计耗的轴向总推力等效矢量，不能直接填扣除偏轴损失的法向分量。比冲沿用 R4。返回器 90 kg 目前按总工质记账，分罐能力仍待核|
|bus_w、gen_w、event|区间恒定的整器总负载、可用发电功率及动作。每次开关、功率、姿态或动作变化应分段。可选 array_normal 是终点翼法向单位矢量，attitude_q 是终点单位四元数，约定本体系到上述惯性系、标量在前|
|end_wh|整段末可用电量，与从入口逐区间积分的结果核对|
|anchor、sampling|anchor 文件需 anchored 为 true。sampling 的 event 与 R4 integrated_cycle.csv 动作名称及持续时间对齐，母线功率含接收端。每轮末一次性记入矿物和样品。圈间可用 idle，六轮后 tx 需 contact 为 true，附 kbps，累计至少 180 Mbit|
|ascent、entry|独立载具在分离时另给 independent_battery，含 capacity_wh（可用容量）、reserve_wh、start_wh、charge_eff、discharge_eff。假设分离瞬间无冲量，非零冲量须先等效为有限时长区间并核对轨迹。平台电量不转给返回器|
|recovery|需 recovered 为 true 并核对净样 5 kg。当前仅能登记专业组回传的回收确认|

### 结果文件

- [主线与阶段状态](results/mission.json) 和 [阶段简表](results/stages.csv) 记录已接入状态。留驻平台在 ascent.retained_platform，舱器分离两支分别保留父节点。
- [去程区间](results/outbound.csv) 和 [开停机表](results/engines.csv) 记录轨道、推力、功率及寿命。区间表的状态为起点值，end_ 前缀为区间末值，终点六维状态见 JSON。
- [独立试算](results/isolated.json)、[赤道电量](results/eq0_screen.csv)、[南纬电量](results/S25_screen.csv)、[逐轮采矿](results/cycles_screen.csv)、[常开负载](results/load_screen.csv)、[日心返航](results/return_screen.csv) 与主线隔离。超限后的记录仅为数学延拓。

