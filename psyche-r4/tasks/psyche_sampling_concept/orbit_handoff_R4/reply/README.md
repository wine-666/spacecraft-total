# 回传目录填写说明

本目录是空模板。轨道组在副本中填写，只需将填好的 reply 目录压缩回传。无需安装 CubeSet。请保留输入包原件以便追溯。

## 先列算例，再提交推荐解

1. 在 [solutions.csv](solutions.csv) 中每个窗口、航线、目标航时组合占一行。case 为唯一标识，例如 R20_direct_2030_850_01，baseline_case 可填 R20。route 填 direct 或 Mars_gravity_assist。window_utc 写 UTC 起止，target_days 写目标天数，实际航时填主表。
2. status 填 feasible、partial 或 infeasible，分别表示本解内已评估约束满足、部分求得、已知不可行。recommended 用 1 或 0。请标出一个建议总体采用的完整解；若没有完整可行解，可全部标 0，指出最接近的方案和缺口。无解或部分解在 limiting_constraint、gap_with_unit 和 comment 中给出限制项、带单位差额、发生时段和建议。没有计算的组合不要标为不可行。
3. 复制 case_template，改用 case 标识作为文件夹名，在 result_dir 中写目录相对路径。推荐解交完整目录，其余可行备选至少交核心结果和差异。仅有筛查结论的组合可只列汇总行。保持历史模板版本 interface_version 为 v1，在 provider_revision 写 R4、解标识和求解版本。
4. 每个解的附件相对于该解目录定位，文件名可改，路径同步更新。时间字符串建议加引号，数字字段只填数值，未定值保留 null 或 CSV 空单元格，在 notes.md 说明。不要用零表示未知。回传时可略去未填模板和未用的空文件。

## 推荐解交付清单

| 文件 | 应填内容 |
|---|---|
| [orbit_response.yaml](case_template/orbit_response.yaml) | 原 v1 结果表。按本解回填标量、状态和附件路径。allowed_separation_mass_kg 为运载允许值。propellant_by_stage_kg 采用 surface_departure、return_cruise、carrier_flyby 三项实耗。 |
| [supplement.yaml](case_template/supplement.yaml) | 本解实际分离质量、去程装填分账、历元、触地与等待电量、返回器独立能力需求。若已有同等结果，可在 notes.md 给出对应路径与列名。 |
| outbound.csv | 分离至交会的星历和推力、功率、质量及工质史。已在主表让两项指向同一文件，拆分时请更新对应路径。 |
| approach.csv、abort.csv | 接近至触地及中止至安全状态。重试另附表，不叠加各分支耗剂。 |
| site_windows.csv | 实际站点光照、地球方向、遮挡与联络窗口，覆盖触地、锚定、作业、下传及等窗。 |
| return.csv、carrier.csv、capsule.csv | 分别从离面至分离、分离至运输器安全飞越、分离至样品舱穿越 120 km。 |
| phase_budget.csv | 每阶段、每种工质独立记账。相同阶段的总质量以及增载、交出量仅计一次，分罐用量求和。列出标称与中止的分叉点。 |
| [notes.md](case_template/notes.md) | 模型、单位、时标与变换、缺项、解的差异、收敛与独立复核、可复算输入及其他附件索引。 |

## 回传前核对

- 主表的去程实耗只计分离至交会的机载耗氙，已执行修正计一次。交会后耗氙、余量、不可用残余、其他未用装填与去程实耗之和应等于实际装氙。标称与中止单独核对。实际装填超过预算时同时报告增量和对分离质量的影响。
- 实际分离质量按整器干质量、装氙、近表面化推装填与返程工质相加，和运载允许质量分开填。R20 原始干质量 1430 kg 含未装样返回器硬件及转接。若更改硬件，列新干质量并解释变化。
- 返程离面质量含样品。90 kg 为全部返程工质预算，含未分罐的随行储备。三段实耗加剩余应等于返程装填。分离后两器质量之和应与分离前一致，额外抛弃或分离消耗单列。
- 逐段回传单机电推开关、质量、日距、发电及载荷。TDB 主时标，发射和再入另交 UTC。巡航输出间隔不超过 24 h，近星及飞越 60 s，末降及中止 0.1 s，事件前后加点。参考输入包的 interfaces/orbit/README.md 获取列定义。
- 仅归档本轮求解结果，避免将参考时序当成实算文件。没有满足条件的完整解时请直接返回约束缺口和已有结果。
