"""CubeSet Psyche R4 time-domain replay. V5.2 screens never become flight inputs."""
import argparse
import json
import math
import sys
from datetime import timedelta
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.missions.merge_psyche_orbit import (
    TASK, CASE, digest, epoch, read, rows, save_csv, vector,
)
from scripts.missions.psyche_power_validation import replay
from scripts.missions.psyche_timeline_report import render
from scripts.missions.psyche_timeline import (
    CONFIG, battery, boundary, energy, engine, extend, fire, mining, near, number, require,
)

WORK = TASK/'mission_timeline'
RV = 'x_km y_km z_km vx_km_s vy_km_s vz_km_s'


def write(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False)+'\n',
                    encoding='utf-8')


def load_case():
    base = TASK/'mission_merge_v5_2'
    for item in rows(base/'source_sha256.csv'):
        require(digest(ROOT/item['path']) == item['sha256'], 'changed input: '+item['path'])
    main = json.loads(read(base/'mission_candidate.json'))
    screens = json.loads(read(base/'screens_only.json'))
    require(main['case_id'] == CASE and main['status'] == 'partial' and
            screens['status'] == 'disconnected_screens_only', 'wrong source')
    src = TASK/'orbit_handoff_R4/interfaces/orbit'
    r4 = yaml.safe_load(read(src/'orbit_inputs.yaml'))
    approach = r4['approach']
    a = approach['abort']
    ctx = dict(case=CASE, mission=main['mission_constraints'], cruise=r4['cruise'],
               min_gen_w=r4['power']['full_thrust_min_generation_w'],
               chemical_isp_s=approach['isp_s'], return_isp=r4['independent_return_R']['isp_s'],
               max_chemical_n=a['available_thruster_count']*a['unit_thrust_allocation_n'],
               surface=r4['surface_R'], cycle=rows(src/'integrated_cycle.csv'))
    s = ctx['surface']
    ctx['battery'] = battery(s['usable_wh'], s['minimum_usable_wh'], s['charge_eff'], s['discharge_eff'])
    return main, screens, ctx


def cruise(c, home, main, ctx, initial_wh):
    """Positive-duration left endpoints. Short repeated stamps mark switches."""
    track = rows(c/('return_screen.csv' if home else 'outbound.csv'))
    normals = None if home else rows(c/'attitude.csv')
    thrust = .03 if home else ctx['cruise']['thrust_n']
    isp = ctx['return_isp']['return_cruise'] if home else ctx['cruise']['isp_s']
    life = engine()
    first = epoch(track[0])
    mass0 = float(track[0]['mass_kg'])
    intervals, trace = [], []
    solar = demand = 0.
    peak, min_margin = 0., math.inf
    for i, row in enumerate(track):
        require(row['case'] == CASE and row['origin'] == 'Sun' and row['frame'] == 'J2000Ec',
                'trajectory origin, frame or case')
        if normals:
            a = normals[i]
            require(a['tdb'] == row['epoch_tdb'], 'attitude epoch')
            normal = vector(a, 'nx ny nz')
            near(math.hypot(*normal), 1.)
        else:
            normal = [None]*3
        now = epoch(row)
        total = (now-first).total_seconds()
        m = float(row['mass_kg'])
        near(mass0-m, life['throughput_kg'], 1e-5)
        near(float(row['cum_used_kg']), life['throughput_kg'], 1e-5)
        if i == len(track)-1:
            break
        nxt = track[i+1]
        dt = (epoch(nxt)-now).total_seconds()
        require(0 <= dt <= 86400.001, 'time order')
        if not dt:
            continue
        bus, pv = vector(row, 'p_bus_total_w p_gen_w')
        f = math.hypot(*vector(row, 'tx_n ty_n tz_n'))
        on = f > 1e-9
        near(f, thrust if on else 0.)
        near(float(row['p_engine_w']), (500 if home else 2500) if on else 0.)
        near(bus, float(row['p_engine_w'])+(150 if home else 400))
        if on:
            min_margin = min(min_margin, pv-1.05*bus)
        peak = max(peak, bus)
        fire(life, dt, f if on else 0., isp)
        solar += pv*dt/3600
        demand += bus*dt/3600
        if not intervals or intervals[-1]['thrusting'] != on:
            intervals.append(dict(start_tdb=row['epoch_tdb'], thrusting=on, duration_h=0.,
                                  initial_kg=m, generated_wh=0., demand_wh=0.))
        block = intervals[-1]
        block.update(end_tdb=nxt['epoch_tdb'], final_kg=float(nxt['mass_kg']))
        block['duration_h'] += dt/3600
        block['generated_wh'] += pv*dt/3600
        block['demand_wh'] += bus*dt/3600
        trace.append(dict(epoch_tdb=row['epoch_tdb'], dt_s=dt, mass_kg=m,
                          remaining_prop_kg=(m-main['mission_constraints']['carrier_dry_kg']
                              -main['mission_constraints']['loaded_capsule_kg'] if home else
                              main['departure']['xenon_loaded_kg']-float(row['cum_used_kg'])),
                          **{k: row[k] for k in (RV+' tx_n ty_n tz_n').split()},
                          nx=normal[0], ny=normal[1], nz=normal[2], gen_w=pv, bus_w=bus,
                          end_ep_h=life['on_s']/3600, end_usable_wh=None))
    require(min_margin >= 0, 'thrust energy constraint')
    # Short batches keep the numerical residual of the platform energy solver small.
    q = minimum = initial_wh
    if not home:
        require(ctx['battery']['floor_wh'] <= q <= ctx['battery']['battery_capacity_wh'],
                'initial platform energy')
        for start in range(0, len(trace), 96):
            part = trace[start:start+96]
            events = []
            t = 0.
            for i, x in enumerate(part):
                events.append((i, t, t+x['dt_s'], 'cruise', x['bus_w'], x['gen_w']))
                t += x['dt_s']
            records = []
            result = energy(events, ctx['battery'], q, records)
            minimum = min(minimum, result['minimum_wh'])
            q = result['end_wh']
            for r, p in zip(part, records, strict=True):
                r['end_usable_wh'] = p['available_wh']
        near(m, main['handoff_before_capture']['mass_kg'])
        near(life['on_s'], main['departure']['engine_on_time_s'], .01)
        near(mass0, main['separation']['mass_kg'])
        require(life['on_s']/total <= ctx['cruise']['max_duty_fraction'], 'duty limit')
        near(total/86400, main['outbound_candidate']['duration_days'])
    summary = dict(start_tdb=track[0]['epoch_tdb'], end_tdb=row['epoch_tdb'],
                   start_rv=vector(track[0], RV), end_rv=vector(row, RV), frame='Sun/J2000Ec',
                   end_array_normal=normal if normals else None, duration_h=total/3600,
                   mass_start_kg=mass0, mass_end_kg=m, engine=life, peak_w=peak,
                   start_usable_wh=initial_wh, min_usable_wh=minimum, end_usable_wh=q,
                   generated_wh=solar, demand_wh=demand, thrust_power_margin_w=min_margin,
                   duty=life['on_s']/total, intervals=intervals)
    return summary, trace


def surface_screen(c, case, ctx, start_wh, extra_w, home_epoch):
    s = ctx['surface']
    site = case['site']
    data = rows(c/('site_screen.csv' if site == 'eq0' else 'south_screen.csv'))
    begin = epoch(data[0])
    first = epoch(next(r for r in data if r['event'] != 'anchor'))
    end = first+timedelta(hours=case['work_and_tx_h'])
    changes, active = [], []
    for i, row in enumerate(data):
        t = epoch(row)
        until = epoch(data[i+1]) if i+1 < len(data) else end
        a, b = (t-begin).total_seconds(), (until-begin).total_seconds()
        require(0 < b-a <= 60.001, 'surface timing')
        event = row['event']
        load = float(row['p_bus_total_w'])+(extra_w if event != 'anchor' else 0)
        changes.append((i, a, b, event, load, float(row['p_gen_w'])))
        if event == '关阀确认' and (i+1 == len(data) or data[i+1]['event'] != event):
            active.append(i)
    ledger = []
    res = replay(changes, ctx['battery'], s['minimum_usable_wh'], start_wh, trace=ledger)
    if extra_w == 0 and start_wh == case['assumed_touchdown_wh']:
        near(res['minimum_wh'], case['min_wh'], .02)
        near(res['end_wh'], case['end_wh'], .02)
    amounts = dict(cycles=0, sample_kg=0., residue_kg=0.)
    cycles = []
    for i in active:
        mining(amounts, s)
        record = ledger[i]
        cycles.append(dict(site=site, end_tdb=(begin+timedelta(seconds=record['end_s'])).isoformat(),
                           available_wh=record['available_wh'], **amounts))
    near(amounts['sample_kg'], ctx['mission']['sample_kg'])
    near(amounts['residue_kg'], ctx['mission']['residue_kg'])
    first_wh = next(r['available_wh'] for r in reversed(ledger) if r['event']=='anchor')
    def screen(w):
        profile = ((n, a, b, event, load+(w-extra_w if event != 'anchor' else 0.), pv)
                   for n, a, b, event, load, pv in changes)
        return replay(profile, ctx['battery'], s['minimum_usable_wh'], start_wh)
    maximum = None
    if screen(0)['feasible']:
        lo, hi = 0., max(row[-1] for row in changes)+s['usable_wh']
        for _ in range(24):
            mid = (lo+hi)/2
            if screen(mid)['feasible']:
                lo = mid
            else:
                hi = mid
        maximum = lo
    stress = [dict(additional_w=w, **screen(w)) for w in (0, 10, 20, 50)]
    result = dict(site=site, start_tdb=begin.isoformat(), end_tdb=end.isoformat(),
                  anchor_end_wh=first_wh, start_wh=start_wh, added_after_anchor_w=extra_w,
                  max_constant_extra_w=maximum, load_sweep=stress,
                  work_and_tx_h=case['work_and_tx_h'], energy=res, scheduled_cycles=cycles,
                  gap_to_heliocentric_start_days=(home_epoch-end).total_seconds()/86400,
                  standby_only_reference_wh_per_rotation=case['standby_worst_wh_per_rotation'],
                  standby_only_reference_breach_tdb=case['standby_below_floor_tdb'])
    return result, ledger


def run(settings, out):
    main, screens, ctx = load_case()
    c = TASK/main['source']
    require(settings['case_id'] == CASE, 'wrong case')
    ctx['unusable_kg'] = number(settings['unusable_xe_kg_for_screen'])
    require(0 <= ctx['unusable_kg'] <= main['xe_above_reserve_kg'], 'unusable xenon budget')
    arc, trace = cruise(c, False, main, ctx, number(settings['separation_wh']))
    home, rtrace = cruise(c, True, main, ctx, None)
    h = screens['independent_return']
    near(home['mass_start_kg'], h['start_kg'])
    near(home['mass_end_kg'], h['pre_release_kg'])
    m = main['mass_components_kg']
    handoff = dict(epoch_tdb=arc['end_tdb'], rv=arc['end_rv'], frame=arc['frame'],
                   vehicle='stack', config='远距交接', mass_kg=arc['mass_end_kg'],
                   xe_kg=main['xe_total_at_handoff_kg'], chemical_kg=m['near_surface_propellant'],
                   return_prop_kg=m['return_propellant'], sample_kg=0., residue_kg=0., cycles=0,
                   usable_wh=arc['end_usable_wh'], battery=ctx['battery'],
                   array_normal=arc['end_array_normal'], attitude_q=None, engines={'xe':arc['engine']})
    near(sum(m.values())-arc['engine']['throughput_kg'], handoff['mass_kg'], 1e-5)
    phases = extend(handoff, settings['phases'], ctx)
    start = number(settings['screen_touchdown_wh'])
    extra = number(settings['screen_extra_load_w'])
    require(extra >= 0 and 0 <= start <= ctx['surface']['usable_wh'], 'surface screen settings')
    sites, logs = [], {}
    for case in screens['surface']:
        site, ledger = surface_screen(c, case, ctx, start, extra, epoch({'epoch_tdb':home['start_tdb']}))
        sites.append(site)
        logs[case['site']] = ledger
    checks = {}
    for key, field in [('continuous_h','longest_s'), ('cumulative_h','on_s')]:
        limit = settings['platform_engine_limits'][key]
        observed = max([arc['engine'][field]] + [
            p['end']['engines']['xe'][field] for p in phases.values()
            if p['end'] and 'xe' in p['end']['engines']])/3600
        if limit is not None:
            require(number(limit) > 0, 'engine rating')
        checks[key] = dict(required_h=observed, limit_h=limit,
                           within_limit=None if limit is None else observed <= limit)
    result = dict(case_id=CASE, time_scale='TDB', freeze=False, settings=settings,
                  status='partial' if any(not p['end'] for p in phases.values()) else 'interfaces_replayed',
                  launch_window=None, launcher_capacity_kg=None, outbound=arc,
                  capture_input=handoff, phases=phases, engine_checks=checks,
                  remaining_xe_above_reserves_kg=main['xe_above_reserve_kg']-ctx['unusable_kg'],
                  source_sha256={k:digest(TASK/'mission_merge_v5_2'/k) for k in
                                 ('mission_candidate.json','screens_only.json','source_sha256.csv')})
    isolated = dict(status='screens_only', descent=screens['descent'], sites=sites,
                    return_arc=home, earth_restart=h)
    out.mkdir(parents=True, exist_ok=True)
    write(out/'mission.json', result)
    write(out/'isolated.json', isolated)
    write(out/'capture_input.json', boundary(handoff))
    save_csv(out/'outbound.csv', trace)
    save_csv(out/'return_screen.csv', rtrace)
    for key, data in logs.items():
        save_csv(out/f'{key}_screen.csv', data)
    save_csv(out/'load_screen.csv', [dict(site=s['site'], **r)
                                    for s in sites for r in s['load_sweep']])
    save_csv(out/'cycles_screen.csv', [r for s in sites for r in s['scheduled_cycles']])
    save_csv(out/'engines.csv', [dict(segment=label, **r) for label, segment in
                                [('outbound',arc),('return_screen',home)] for r in segment['intervals']])
    save_csv(out/'stages.csv', [dict(phase=k, config=p['end']['config'] if p['end'] else CONFIG[k], status=p['status'],
              **{key:(p['end'] or {}).get(key) for key in ('vehicle','epoch_tdb','mass_kg','xe_kg',
                  'chemical_kg','return_prop_kg','usable_wh','sample_kg','residue_kg')})
              for k,p in {'outbound':dict(status='candidate',end=handoff), **phases}.items()])
    (out/'index.html').write_text(render(result, isolated, logs), encoding='utf-8')
    return result, isolated


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=WORK/'inputs.json')
    parser.add_argument('--output', type=Path, default=WORK/'results')
    args = parser.parse_args()
    settings = json.loads(read(args.input))
    for phase, value in settings['phases'].items():
        if isinstance(value, str):
            settings['phases'][phase] = json.loads(read(args.input.parent/value))
    result, screens = run(settings, args.output)
    print(result['status'], args.output)

