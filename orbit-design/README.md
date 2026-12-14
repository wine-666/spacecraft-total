# 轨道设计组 · 灵神星采样任务

**中期进度　R4 / V5.2，分段验证。** 目前优先研究 1000 天直达方案。已从地球上面级分离连续算到距灵神星中心 10 万 km 的交接点。下一步要从这里进入勘察轨道。所有方案的 recommended 均为 0，尚无全程可行解。

[方案比较表](results/solutions.csv) · [详细计算与限制](results/R20_direct_2031_1000_01/notes.md) · [总体接口](../psyche-r4/tasks/psyche_sampling_concept/orbit_handoff_R4/README.md) · [返回舱组](../return-capsule/README.md)

## 为什么优先算 1000 天

在相同的日心初筛模型下，850 天候选扣除 15 kg 保留量后缺氙 18.83 kg，累计开机占比 88%，超过 85% 的限制。1000 天和 1200 天候选分别余 4.62 和 4.31 kg。多飞 200 天没有明显节省氙，但可以减少开机时间占比。火星借力的现有初值未收敛，其他机会仍可继续搜索。

![去程黄道面投影与太阳翼发电](01_去程与供电.png)

## 哪些结果可以直接复核

|阶段|当前结果和适用范围|数据入口|
|---|---|---|
|地球出发至远距离交接|2031-11-04 分离，2034-07-31 交接。GMAT 加入多体引力和光压并调整终点后，质量由 2085.34 降至 1558.73 kg，耗氙 526.61 kg，保留后余 3.73 kg。最长连续开机约 708 天，寿命待核。|[轨迹、推力与质量](results/R20_direct_2031_1000_01/outbound.csv) · [姿态和供电](results/R20_direct_2031_1000_01/attitude.csv)|
|整器下降|假设已到达星心距 411 × 125 km 椭圆轨道，当前控制方案试算需要 94.66 kg 化学推进剂，现有 20 kg。差额不等于必须增装量。|[下降](results/R20_direct_2031_1000_01/descent_limit.csv) · [中止初筛](results/R20_direct_2031_1000_01/abort_screen.csv)|
|采选与等待|假设下传 14 kbps，赤道与南纬 25° 完成六轮作业及下传分别约 58.7 和 46.2 小时。待核实际地形和通信排班。|[赤道](results/R20_direct_2031_1000_01/site_screen.csv) · [南纬](results/R20_direct_2031_1000_01/south_screen.csv) · [等待](results/R20_direct_2031_1000_01/wait_screen.csv)|
|独立返航|假设已离面，从星心距 5000 km 起算，800 天候选巡航耗氙约 55.12 kg。沿用 R4 离面 270 kg、带样舱 55 kg，未代入返回舱组约 62 kg 的设计。|[返回](results/R20_direct_2031_1000_01/return_screen.csv) · [再入界面](results/R20_direct_2031_1000_01/capsule_screen.csv) · [运输器](results/R20_direct_2031_1000_01/carrier_screen.csv)|

![独立下降试算，虚线以上超出现有装填量](02_下降末段耗剂.png)

文件名含 screen 或 limit 的数据均为独立试算。请勿把不同起点的结果直接拼接。总体联算请看[主表](results/R20_direct_2031_1000_01/orbit_response.yaml)、[补充表](results/R20_direct_2031_1000_01/supplement.yaml)和[分段预算](results/R20_direct_2031_1000_01/phase_budget.csv)。轨迹历元用 TDB，日期换算和坐标系见详细计算说明。

## 怎样复核

在仓库根目录执行 `python orbit-design/check.py`。只需 Python 3.9 以上，无需专业软件。脚本读取已发布的去程表，检查采样间隔、开机供电及占比，用推力和比冲积分核对质量差。它不重新求解轨迹。

### 重新计算

请在仓库副本的 [code/V52](code/V52/) 目录运行，保留同级依赖目录和仓库中的 psyche-r4。脚本会覆盖同名中间量，生成的回传表位于 code/V52/reply，已发布结果保存在 results。建议使用短路径。V2 至 V5 提供星历、初值和传播辅助程序。

1. 原计算环境为 Python 3.12、NumPy 2.2.4、CasADi 3.7.2、PyYAML 和 Matplotlib。先用 `python base.py` 检查 R4 输入校验和。保留原始文件换行符。
2. 用 Python 依次运行 search.py、windows.py 做航时及窗口搜索。已有 NPZ 供复核，重新优化可能受初值影响。
3. 使用 GMAT R2026a，配置兼容的 gmatpy 并将 GMAT_HOME 设为包含 bin 的安装根目录绝对路径。依次运行 physical.py、escape.py 生成传播记录，再运行 experiments.py、returnleg.py。
4. 在相同目录用 MATLAB R2025b 运行 verify.m 复算独立下降。随后用 Python 依次运行 stop.py、base.py、deliver.py、surface.py、south.py、home.py、extra.py、plot.py。中文图表使用微软雅黑。部分脚本读取上一步生成的文件。
