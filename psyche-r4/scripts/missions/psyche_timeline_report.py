"""Self-contained timeline and battery plots for the local replay."""
from html import escape

from scripts.missions.psyche_timeline import CONFIG


def chart(site, ledger):
    end = ledger[-1]['end_s']
    def y(wh):
        return 207-180*wh/3500
    points = [f'65,{y(site["start_wh"]):.2f}'] + [
        f'{65+765*r["end_s"]/end:.2f},{y(r["available_wh"]):.2f}' for r in ledger]
    marks = ''.join(f'<text x="56" y="{y(v)+4}" text-anchor="end">{v}</text>'
                    f'<path d="M65 {y(v)}h765" stroke="{"#c34425" if v==800 else "#d8e1e6"}" '
                    'stroke-dasharray="5 4"/>' for v in (0, 800, 2000, 3500))
    xaxis = ''.join(f'<text x="{65+i*153}" y="229" text-anchor="middle">'
                    f'{i*end/18000:.1f}</text>' for i in range(6))
    return f"""<svg viewBox="0 0 865 250" role="img" aria-label="自触地起的电池可用电量">
    <text x="65" y="14">可用电量 / Wh</text>{marks}{xaxis}
    <polyline points="{' '.join(points)}" stroke="#06796e" stroke-width="2" fill="none"/>
    <text x="830" y="246" text-anchor="end">触地后小时</text></svg>"""


def render(m, screens, ledgers):
    ob, hand = m['outbound'], m['capture_input']
    xe = m['remaining_xe_above_reserves_kg']
    first = [CONFIG[k] for k, v in m['phases'].items() if v['status']=='missing']
    title = '仍缺阶段数据' if first else '接口已回放，待物理验证'
    labels = {'missing':'待补算', 'blocked':'等待上游', 'replayed':'已回放'}
    stage_rows = ''
    for key, r in m['phases'].items():
        end = r['end']
        fields = (f"<td>{escape(end['epoch_tdb'])}</td><td>{end['mass_kg']:.3f}</td>"
                  f"<td>{end['usable_wh']:.1f}</td>" if end else '<td>—</td>'*3)
        stage_rows += (f"<tr><td>{CONFIG[key]} <small>{key}</small></td>"
                       f"<td>{labels[r['status']]}</td>{fields}</tr>")
    sections = ''
    for site in screens['sites']:
        name = '赤道' if site['site']=='eq0' else '南纬 25°'
        maximum = site['max_constant_extra_w']
        extra = f'{maximum:.2f} W' if maximum is not None else '原排程已越限'
        lines = ''.join(f"<tr><td>{x['additional_w']} W</td><td>{x['minimum_wh']:.1f}</td>"
                        f"<td>{x['reserve_margin_wh']:+.1f}</td><td>"
                        + ('满足' if x['feasible'] else f"<strong>{x['first_breach_h']:.2f} h 首次越限</strong>")
                        + '</td></tr>' for x in site['load_sweep'])
        sections += f"""<details open><summary>{name}　·　作业及下传 {site['work_and_tx_h']:.3f} h</summary>
        <p>触地 {site['start_wh']:.0f} Wh，锚定完成 {site['anchor_end_wh']:.1f} Wh。
        图中锚定后附加 {site['added_after_anchor_w']:.1f} W，最低 {site['energy']['minimum_wh']:.1f} Wh。
        红色虚线标出 800 Wh 底线。</p>
        {chart(site, ledgers[site['site']])}
        <p>保持排程时，锚定后额外常开负载上界约 <b>{extra}</b>。下表各档均从原始负载增加。</p>
        <table><tr><th>附加功率</th><th>最低 Wh</th><th>余量 Wh</th><th>结果</th></tr>{lines}</table>
        <p>作业结束到日心返航起点相隔 {site['gap_to_heliocentric_start_days']:.2f} 天，含未解的离面转移。
        原待机筛查最差每圈净电量 {site['standby_only_reference_wh_per_rotation']:+.0f} Wh。</p></details>"""
    home, low = screens['return_arc'], screens['descent']
    def hours(segment, key):
        return segment['engine'][key]/3600
    return f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
    <meta name="viewport" content="width=device-width,initial-scale=1">
    <title>灵神星采样 · 全任务状态</title>
    <style>
    *{{box-sizing:border-box}}body{{background:#edf2f4;margin:0;color:#163244;font:16px/1.7 "Microsoft YaHei",sans-serif}}
    main{{max-width:1040px;margin:auto;padding:28px 18px}}header,section{{border-radius:14px;padding:24px 30px;margin-bottom:18px;background:white}}
    header{{background:#103044;color:white}}header small{{color:#9cddd0;letter-spacing:2px}}h1,h2{{margin:.3em 0}}h1{{font-size:1.75em}}
    .cards{{display:flex;gap:22px;flex-wrap:wrap}}.cards div{{flex:1;min-width:155px;border-top:1px solid #446575;padding-top:10px}}
    .cards b{{display:block;font-size:1.55em}}section b,summary{{color:#006d62}}strong{{color:#b74021}}p{{margin:.65em 0}}
    small{{color:#527185}}table{{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:.91em}}
    td,th{{padding:7px 10px;text-align:right;border-bottom:1px solid #dde7eb}}td:first-child,th:first-child{{text-align:left}}
    th{{background:#f0f5f7}}details{{padding:15px 0;border-top:1px solid #c7d8de}}summary{{cursor:pointer;font-weight:bold}}
    svg{{width:100%;font:13px sans-serif;fill:#355364}}.scroll{{overflow:auto}}@media(max-width:620px){{section,header{{padding:16px}}table{{white-space:nowrap}}}}
    </style><main><header><small>CUBESET　/　PSYCHE　·　R4 × V5.2</small>
    <h1>灵神星采样任务　·　{title}</h1>
    <p>去程候选从 {ob['start_tdb'][:10]} 至 {ob['end_tdb'][:10]}，远距交接在灵神星星心 10 万 km 处。所有时标为 TDB。</p>
    <div class="cards"><div>交接质量<b>{hand['mass_kg']:.3f} kg</b></div>
    <div>交接氙余量<b>{hand['xe_kg']:.3f} kg</b></div><div>扣预留后至多<b>{xe:.3f} kg</b></div>
    <div>主电推最长连续<b>{hours(ob,'longest_s'):,.0f} h</b></div></div></header>
    <section><h2>01　主线状态</h2><p>去程累计开机 {hours(ob,'on_s'):,.2f} h，负载耗电约 {ob['demand_wh']/1e6:.2f} MWh。
    按给定正照时序和分离电量 {ob['start_usable_wh']:.0f} Wh 计算，交接时 {hand['usable_wh']:.0f} Wh。
    尚未核实遮挡、维护、设备寿命和实际运力。</p>
    <div class="scroll"><table><tr><th>阶段末状态</th><th>进度</th><th>时刻 TDB</th><th>质量 kg</th><th>电量 Wh</th></tr>
    <tr><td>远距交接</td><td>候选回放</td><td>{ob['end_tdb']}</td><td>{hand['mass_kg']:.3f}</td>
    <td>{hand['usable_wh']:.1f}</td></tr>{stage_rows}</table></div>
    <p><small>空项代表未知。平台在返回器离面后留驻。再入与运输器飞越并行，两者均从舱器分离前状态出发。</small></p></section>
    <section><h2>02　独立下降与两地作业试算</h2>
    <p>赤道下降旧轨迹需化推 {low['used_kg']:.2f} kg，<strong>缺 {low['missing_kg']:.2f} kg</strong>。
    下列图表从假定触地状态开始，含 30 分钟锚定，未将两地作业接到下降轨迹。可点击场址展开或收起。</p>
    {sections}<p><small>两场址均按 6 轮、净样 5 kg 和几何可见时下传。待机参考仅含平台，不含附加负载和返回器保温。</small></p></section>
    <section><h2>03　独立返航试算</h2><p>离面控制质量 270 kg。日心段按 {home['mass_start_kg']:.3f} kg 起算，
    800 天后剩 {home['mass_end_kg']:.3f} kg。返回电推累计 {hours(home,'on_s'):,.1f} h，最长连续 {hours(home,'longest_s'):,.0f} h。
    正照开机时扣除 5% 发电要求后最小余量 {home['thrust_power_margin_w']:.1f} W。</p>
    <p>独立电池、离面轨迹和地球接近段仍须核对。供方地球二体重启试算的再入速度约
    {screens['earth_restart']['entry_speed_km_s']:.3f} km/s，尚未验证地面回收。</p></section></main></html>"""

