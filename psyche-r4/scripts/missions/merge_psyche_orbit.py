"""Reconcile the R4 spacecraft with the V5.2 partial delivery. Run as a module."""
import csv
import hashlib
import json
import math
from copy import deepcopy
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import yaml
from scipy.integrate import solve_ivp

from scripts.missions.run_psyche_overall import overall_budgets, phased_mass

TASK = Path(__file__).resolve().parents[2] / 'tasks/psyche_sampling_concept'
CASE = 'R20_direct_2031_1000_01'
DELIVERY = '轨道组致总体_R4首轮交接_V5.2_部分解'
G0 = 9.80665
DAY = 86400


def read(path):
    return path.read_text(encoding='utf-8-sig')


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def save_csv(path, data):
    with path.open('w', encoding='utf-8-sig', newline='') as stream:
        w = csv.DictWriter(stream, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def same(x, y, tol=1e-6):
    check(abs(float(x) - float(y)) <= tol, f'{x} != {y} (tol {tol})')


def epoch(row):
    return datetime.fromisoformat(row['epoch_tdb'])


def vector(r, keys):
    return [float(r[k]) for k in keys.split()]


def replay_outbound(c, r4, response, departure):
    track, attitude = rows(c/'outbound.csv'), rows(c/'attitude.csv')
    check(len(track) == len(attitude), 'attitude row count')
    cruise, power = r4['cruise'], r4['power']
    start = epoch(track[0])
    check(start == datetime.fromisoformat(departure['separation_tdb']), 'separation')
    check(epoch(track[-1]) == datetime.fromisoformat(departure['rendezvous_tdb']), 'handoff')
    total = (epoch(track[-1])-start).total_seconds()
    same(total, DAY * response['duration_days'])
    windows = []
    normal, stressed = [], []
    calculated = 0
    max_error = 0
    for i, (r, a) in enumerate(zip(track, attitude)):
        check(r['case'] == CASE and r['origin'] == 'Sun' and r['frame'] == 'J2000Ec'
              and r['epoch_tdb'] == a['tdb'], 'case, frame or time misalignment')
        t = epoch(r)
        force = math.hypot(*vector(r, 'tx_n ty_n tz_n'))
        on = force > 1e-8
        same(force, cruise['thrust_n'] if on else 0)
        same(r['p_engine_w'], cruise['engine_bus_w'] if on else 0)
        same(r['p_bus_total_w'], float(r['p_engine_w']) + cruise['platform_w'])
        gen = power['normal_1au_w']/float(r['r_sun_au'])**2
        stress = gen * .98**((t-start).total_seconds()/DAY/365.25)*math.cos(math.radians(10))
        same(gen, r['p_gen_w'], .01)
        same(stress, a['stress_w'], .01)
        if on:
            normal.append(gen)
            stressed.append(stress)
        same(r['mass_kg'], departure['separation_mass_kg']-float(r['cum_used_kg']))
        max_error = max(max_error, abs(calculated-float(r['cum_used_kg'])))
        if i == len(track)-1:
            break
        nxt = track[i+1]
        dt = (epoch(nxt)-t).total_seconds()
        check(0 <= dt <= DAY+.001, 'non-monotone or missing trajectory samples')
        if not dt:
            continue
        calculated += dt*force/(G0*cruise['isp_s'])
        if not windows or windows[-1]['on'] != on:
            windows.append(dict(on=on, start_tdb=r['epoch_tdb'], duration_s=0,
                                start_kg=float(r['mass_kg'])))
        w = windows[-1]
        w['duration_s'] += dt
        w.update(end_tdb=nxt['epoch_tdb'], end_kg=float(nxt['mass_kg']))
    for w in windows:
        w['duration_s'] = round(w['duration_s'], 3)
        w['duration_h'] = w['duration_s']/3600
        w['used_kg'] = round(w['start_kg']-w['end_kg'], 8)
    burns = [w['duration_s'] for w in windows if w['on']]
    gaps = [w['duration_s'] for w in windows[1:-1] if not w['on']]
    same(sum(burns), departure['engine_on_time_s'], .01)
    same(calculated, response['cruise_consumption_excluding_reserve_kg'], .00001)
    same(max_error, 0, .00001)
    same(min(normal), departure['minimum_generation_while_thrusting_w'], .01)
    same(max(float(r['r_sun_au']) for r in track), response['peak_sun_distance_au'])
    state = vector(track[-1], 'x_km y_km z_km vx_km_s vy_km_s vz_km_s')
    for val, expected in zip(state, response['arrival_state_km_and_km_s'], strict=True):
        same(val, expected)
    # A continuous arc longer than 30 days proves the upper bound is attained.
    check(max(burns) >= 30*DAY, 'recompute sliding window maximum for shorter arcs')
    threshold = power['full_thrust_min_generation_w']
    check(sum(burns)/total <= cruise['max_duty_fraction'] and min(stressed) >= threshold,
          'sampled power or whole-flight duty constraint')
    return dict(samples=len(track), integrated_xe_kg=calculated, max_trace_error_kg=max_error,
                starts=len(burns), on_h=sum(burns)/3600, longest_h=max(burns)/3600,
                shortest_restart_gap_h=min(gaps)/3600, duty=sum(burns)/total,
                rolling_30d_peak=1., min_generation_w=min(normal), stress_min_w=min(stressed),
                stress_headroom_w=min(stressed)-threshold, continuous_rating_h=None,
                lifetime_rating_h=None, scheduled_shutdown_rule=None), windows


def descent(path, m0, r4):
    """Independent DOP853 propagation of the supplied equatorial control sequence."""
    controls = np.loadtxt(path, delimiter=',', skiprows=1)
    mu, radius = 1.601e9, 111000.
    w = 2*math.pi/(r4['surface_R']['rotation_h']*3600)
    spec = r4['approach']
    ve = G0*spec['isp_s']*math.cos(math.radians(spec['abort']['thrust_axis_offset_deg']))
    chem = r4['starting_cases']['R']['near_prop_kg']
    t, peak, limit = 0., 0., {}
    x = [411000., 0., controls[0, 3], m0, 0.]

    def depleted(_, z):
        return z[3] - (m0-chem)

    def step(seconds, command):
        nonlocal x, t, peak
        def dynamics(_, z):
            r, vr, vt, m, theta = z
            fr, ft = command(z)
            return [vr, vt*vt/r-mu/r**2+fr/m, -vr*vt/r+ft/m, -math.hypot(fr, ft)/ve, vt/r]
        sol = solve_ivp(dynamics, (0., seconds), x, method='DOP853', rtol=1e-11,
                        atol=1e-10, max_step=5, events=depleted)
        check(sol.success, sol.message)
        if sol.t_events[0].size and not limit:
            r, vr, vt, _, _ = sol.y_events[0][0]
            limit.update(time_s=t+sol.t_events[0][0], altitude_m=r-radius, radial_m_s=vr,
                         inertial_tangent_m_s=vt, surface_relative_tangent_m_s=vt-w*radius)
        peak = max(peak, max(math.hypot(*command(z)) for z in sol.y.T))
        x = sol.y[:, -1]
        t += seconds

    for row in controls:
        step(row[0], lambda z, f=row[5:7]*m0/1600: f)
    u = x[1]
    for dt, acc in [((x[0]-radius-.5)/(-u), 0.), (-1/u, u*u)]:
        def terminal(z):
            r, vr, vt, m, _ = z
            return m*(mu/r**2-vt*vt/r+acc), m*2*vr*vt/r
        step(dt, terminal)
    same(x[0], radius, .02)
    same(x[1], 0., .001)
    same(x[2], radius*w, .1)
    # Conditional electrical bound: approach peak held constant from a full battery.
    s = r4['surface_R']
    load = r4['power']['mode_peak_w']['approach']
    return dict(assumed_start_mass_kg=m0, duration_s=t, used_kg=m0-x[3],
                missing_kg=m0-x[3]-chem, peak_n=peak, exhaustion=limit,
                shadow_end_wh=s['usable_wh']-load*t/3600/s['discharge_eff'],
                min_constant_gen_for_2500wh_w=load-(s['usable_wh']-2500)*s['discharge_eff']*3600/t)


def trades(r4, mass, days, trial):
    """Unchanged equivalent delta-v only. No implicit launcher or tank approval."""
    a, c = r4['approach'], r4['cruise']
    b = a['abort']
    thrust = b['available_thruster_count']*b['unit_thrust_allocation_n']*math.cos(
        math.radians(b['thrust_axis_offset_deg']))
    accel = max(a['gravity_test_m_s2']) + b['outward_net_acceleration_m_s2']
    m = mass['after_cruise']
    k = mass['cruise_propellant_consumed']/m
    fixed = mass['dry_including_sampling_package'] + mass['return_propellant_carried_outbound']
    held = m-fixed-mass['near_surface_propellant_allocation']
    limits, data = [], []
    for xe in (c['reserve_kg'], held, 20., 25.):
        base = fixed+xe
        tank = (c['loaded_xenon_screen_kg']-xe)/k-base
        abort = thrust/accel-base
        duty = days*DAY*c['max_duty_fraction']*c['mdot_kg_s']/k-base
        cap = min(tank, abort, duty)
        limits.append(dict(handoff_xe_kg=xe, cap_tank_kg=tank, cap_abort_kg=abort,
                           cap_duty_kg=duty, combined_chemical_cap_kg=cap,
                           increase_vs_R20_kg=cap-mass['near_surface_propellant_allocation'],
                           separation_at_cap_kg=(base+cap)*(1+k)))
        for kg in (20, 40, 50, 60, 70, 80, trial['used_kg'], 100):
            end = base+kg
            burn = k*end
            data.append(dict(handoff_xe_kg=xe, chemical_kg=kg, handoff_total_kg=end,
                             separation_kg=end+burn, xe_load_kg=xe+burn,
                             tank_margin_kg=c['loaded_xenon_screen_kg']-xe-burn,
                             duty=burn/c['mdot_kg_s']/DAY/days,
                             abort_margin_n=thrust-end*accel,
                             scaled_descent_kg=trial['used_kg']*end/m,
                             scaled_peak_margin_n=thrust-trial['peak_n']*end/m,
                             min_dry_cut_for_three_limits_kg=max(0, kg-cap),
                             dry_cut_for_fixed_separation_kg=max(0, end-m)))
    return limits, data


def surface(file, s, cycle, wait):
    """Replay the supplied event schedule, including the final partial minute."""
    trace = rows(file)
    site = trace[0]['site_id']
    spin = s['rotation_h']*3600
    first = epoch(next(r for r in trace if r['event'] != 'anchor'))
    rotations = math.ceil((epoch(trace[-1])-first).total_seconds()/spin)
    end = first+timedelta(seconds=rotations*spin)
    initial = q = low = float(trace[0]['usable_wh'])
    active_wh = tx = 0.
    changes = []
    cycles = 0
    previous = ''
    for i, r in enumerate(trace):
        t = epoch(r)
        dt = ((epoch(trace[i+1]) if i+1 < len(trace) else end)-t).total_seconds()
        check(0 < dt <= 60.001, 'surface cadence')
        same(q, r['usable_wh'], .02)
        load = float(r['p_bus_total_w'])
        event = r['event']
        if event not in ('idle', 'anchor', 'tx'):
            phase = round((t-first).total_seconds(), 3) % spin
            phase = round(phase, 3) % round(spin, 3)
            if phase > spin-.001:
                phase = 0.
            seg = next(z for z in cycle if float(z['end_s']) > phase+.0001)
            check(event == seg['event'], 'S2 action mismatch')
            same(load, seg['bus_w'])
            active_wh += load*dt/3600
            if event == cycle[0]['event'] and previous != event:
                cycles += 1
        if event == 'tx':
            check(float(r['earth_el_deg']) >= s['minimum_earth_elevation_deg']-.0001,
                  'visibility threshold')
            tx += dt
        previous = event
        net = float(r['p_gen_w'])-load
        change = net*dt/3600*(s['charge_eff'] if net >= 0 else 1/s['discharge_eff'])
        changes.append(change)
        q = min(s['usable_wh'], q+change)
        low = min(low, q)
    same(cycles, s['cycles'])
    same(active_wh, s['reference_operating_wh'], .01)
    check(tx*s['reference_downlink_kbps']/1000 >= s['batch_mbit'], 'downlink duration')
    # Backward minimum stored energy that preserves this particular event schedule.
    floor = required = s['minimum_usable_wh']
    for change in reversed(changes):
        required = max(floor, required-change)
        check(required <= s['usable_wh'], 'schedule exceeds storage')
    lat = {'eq0': 0, 'S25': -25}[site]
    waiting = next(z for z in wait if float(z['lat_deg']) == lat and
                   float(z['factor']) == s['reference_recharge_factor'])
    return dict(site=site, assumed_touchdown_wh=initial, first_window_tdb=first.isoformat(),
                active_wh=active_wh, cycles=cycles, work_and_tx_h=rotations*s['rotation_h'],
                min_wh=low, end_wh=q, power_floor_margin_wh=low-floor,
                required_touchdown_same_plan_wh=required, contact_confirmed=None,
                standby_worst_wh_per_rotation=float(waiting['worst_balance_wh']),
                standby_below_floor_tdb=waiting['first_below_800_tdb'] or None)


def return_screen(c, r4):
    spec = r4['independent_return_R']
    track = rows(c/'return_screen.csv')
    cap = rows(c/'capsule_screen.csv')
    carrier = rows(c/'carrier_screen.csv')
    before, after = float(track[-1]['mass_kg']), float(carrier[0]['mass_kg'])
    capsule = float(cap[0]['mass_kg'])
    same(capsule, spec['entry_capsule_with_sample_kg'])
    start = spec['mass_departure_kg']-spec['propellant_kg']['surface_departure']
    same(track[0]['mass_kg'], start)
    same(track[-1]['cum_used_kg'], start-before)
    dv = math.dist(vector(cap[0], 'vx_km_s vy_km_s vz_km_s'),
                   vector(carrier[0], 'vx_km_s vy_km_s vz_km_s'))*1000
    same(dv, spec['delta_v_m_s']['carrier_flyby'])
    same(after, (before-capsule)*math.exp(-dv/(G0*spec['isp_s']['carrier_flyby'])))
    left = after-spec['carrier_dry_kg']
    v = vector(cap[-1], 'vx_km_s vy_km_s vz_km_s')
    r = vector(cap[-1], 'x_km y_km z_km')
    speed = math.hypot(*v)
    gamma = math.degrees(math.asin(sum(x*y for x, y in zip(r,v))/(speed*math.hypot(*r))))
    thrusting = [z for z in track if float(z['p_engine_w']) > 0]
    area = max(float(z['p_bus_total_w'])*1.05*float(z['r_sun_au'])**2
               for z in thrusting)/(r4['power']['normal_1au_w']/r4['power']['solar_area_m2'])
    return dict(start_tdb=track[0]['epoch_tdb'], start_kg=start, used_kg=start-before,
                pre_release_kg=before, post_release_kg=before-capsule, diversion_kg=before-capsule-after,
                left_kg=left, above_reserve_kg=left-spec['propellant_kg']['held_reserve'],
                entry_tdb=cap[-1]['epoch_tdb'], entry_speed_km_s=speed, gamma_deg=gamma,
                min_normal_area_m2=area, peak_bus_w=max(float(z['p_bus_total_w']) for z in track))


def merge(task=TASK):
    src = task/'orbit_handoff_R4/interfaces/orbit'
    reply = task/DELIVERY/'R4轨道组回传_V5.2_部分解/reply'
    c = reply/CASE
    controls = reply/'reproduce/轨道设计/V52/low1600_1.csv'
    cfg = yaml.safe_load(read(task/'inputs/baseline.yaml'))
    old = json.loads(read(task/'outputs/baseline.json'))
    check(old['inputs'] == cfg, 'CubeSet output and current input differ')
    r4 = yaml.safe_load(read(src/'orbit_inputs.yaml'))
    supplement = yaml.safe_load(read(c/'supplement.yaml'))
    response = yaml.safe_load(read(c/'orbit_response.yaml'))
    check(digest(src/'orbit_inputs.yaml') == supplement['orbit_inputs_sha256'], 'wrong R4 input')
    solutions = rows(reply/'solutions.csv')
    check(supplement['case_id'] == CASE and supplement['baseline_revision'] == 'R4' and
          [z['status'] for z in solutions if z['case'] == CASE] == ['partial'] and
          all(z['recommended'] == '0' for z in solutions), 'review revised delivery')
    phase, = rows(c/'phase_budget.csv')
    check(phase['case'] == CASE and phase['phase'] == 'outbound', 'unexpected phase')
    ob, dep = response['outbound'], supplement['departure']
    t = cfg['transfer']
    for i, j in [('thrust_n','thrust_n'),('specific_impulse_s','specific_impulse_s'),
                 ('full_thrust_electrical_w','input_power_w')]:
        same(ob[i], t[j])
    same(dep['near_surface_chemical_loaded_kg'], t['near_surface_propellant_allocation_kg'])
    same(dep['xenon_loaded_kg'], old['mass_kg']['cruise_propellant_at_separation'])
    same(dep['separation_mass_kg'], old['mass_kg']['separation'])
    same(dep['xenon_reserve_kg'], t['remaining_cruise_propellant_kg'])
    same(dep['xenon_reserve_kg'], ob['recommended_reserve_kg'])
    same(old['sample_return']['vehicle_mass_at_surface_departure_kg'],
         r4['independent_return_R']['mass_departure_kg'])
    trace, windows = replay_outbound(c, r4, ob, dep)
    use = ob['cruise_consumption_excluding_reserve_kg']
    xe = dep['xenon_loaded_kg']-use
    free = xe-dep['xenon_reserve_kg']
    check(free >= 0, 'R4 reserve violated')
    # CubeSet expects total end inventory here. Keep the protected reserve separate.
    candidate = deepcopy(cfg)
    candidate['transfer'].update(external_cruise_consumption_kg=use,
                                 remaining_cruise_propellant_kg=xe)
    candidate['transfer']['cruise_sizing']['planning_duration_days'] = ob['duration_days']
    budget = overall_budgets(candidate, old['transfer'], old['sample_return'])
    mass = budget['mass_kg']
    stages = phased_mass(candidate, mass, old['solar_wing_detail'], old['sample_return'])
    for key, val in [('m_start_kg', mass['separation']), ('m_end_kg', mass['after_cruise']),
                     ('used_kg', use), ('remaining_kg', xe), ('reserve_kg', dep['xenon_reserve_kg']),
                     ('dv_m_s', budget['propulsion']['required_delta_v_m_s']),
                     ('on_time_s', dep['engine_on_time_s']), ('duty_fraction', trace['duty']),
                     ('peak_bus_w', budget['power']['modes']['cruise_thrust']['peak_load_w'])]:
        same(phase[key], val)
    for name in ('separation','after_cruise'):
        same(stages[name]['mass_residual_kg'], 0)
    heat = budget['thermal']['hot_case_screen']
    thermal_margin = heat['heat_rejection_capacity_w']-heat['modes']['cruise_thrust']['heat_w']*(
        1+t['cruise_sizing']['minimum_heat_rejection_margin_fraction'])
    trial = descent(controls, mass['after_cruise'], r4)
    limits, grid = trades(r4, mass, ob['duration_days'], trial)
    cycle = rows(src/'integrated_cycle.csv')
    wait = rows(c/'wait_screen.csv')
    sites = [surface(c/file, r4['surface_R'], cycle, wait)
             for file in ('site_screen.csv','south_screen.csv')]
    home = return_screen(c, r4)
    s2 = r4['surface_R']
    sample = sum(s2['net_delivery_kg'])
    collected = s2['cycles']*cfg['sampling_interface']['feed_per_cycle_kg']
    same(sample, cfg['sample_return']['sample_kg'])
    same(collected-sample, cfg['sampling_interface']['residue_kg'])
    ret = old['sample_return']
    same(ret['vehicle_mass_carried_outbound_kg']+sample, ret['vehicle_mass_at_surface_departure_kg'])
    same(mass['dry_including_sampling_package'], r4['starting_cases']['R']['dry_kg'])
    same(mass['return_propellant_carried_outbound'], r4['starting_cases']['R']['return_prop_kg'])
    controls_kg = dict(dry_including_return_mount_and_growth=mass['dry_including_sampling_package'],
                       return_propellant=mass['return_propellant_carried_outbound'],
                       near_surface_propellant=mass['near_surface_propellant_allocation'],
                       xe_at_separation=dep['xenon_loaded_kg'])
    same(sum(controls_kg.values()), mass['separation'])
    contract = dict(anchored_platform_remains=True, delivery=ret['destination'],
                    cycles=s2['cycles'], collected_kg=collected, sample_kg=sample,
                    residue_kg=collected-sample, carrier_dry_kg=ret['carrier_dry_kg'],
                    loaded_capsule_kg=ret['loaded_capsule_kg'], mount_stays_kg=ret['platform_mount_kg'],
                    carried_excluding_mount_kg=ret['vehicle_mass_carried_outbound_kg'],
                    return_departure_kg=ret['vehicle_mass_at_surface_departure_kg'],
                    held_return_reserve_kg=ret['propellant_kg']['held_reserve'])
    handoff = dict(case_id=CASE, status='partial', freeze=False, solutions=len(solutions),
                   recommended_count=0, source=str(c.relative_to(task).as_posix()),
                   baseline='R4', mass_components_kg=controls_kg, mission_constraints=contract,
                   capsule_envelope_mm=cfg['sample_return']['capsule_size_mm'],
                   return_envelope_mm=cfg['sample_return']['vehicle_size_mm'],
                   sampling=cfg['sampling_interface'], time_scale='TDB',
                   target_relative_position_goal_km=[80000, 0, -60000],
                   target_relative_velocity_goal_km_s=[0, 0, 0],
                   departure=dep, outbound_candidate=ob, frame=response['position_frame_and_origin'],
                   separation=stages['separation'], handoff_before_capture=stages['after_cruise'],
                   xe_total_at_handoff_kg=xe, xe_above_reserve_kg=free,
                   ideal_max_delta_v_above_reserve_m_s=-G0*t['specific_impulse_s']*math.log1p(
                       -free/mass['after_cruise']), equivalent_dv_m_s=float(phase['dv_m_s']),
                   heat_rejection_headroom_w=thermal_margin, trace=trace,
                   capture=None, descent=None, surface=None, independent_return=None)
    screening = dict(status='disconnected_screens_only', descent=trial, chemical_limits=limits,
                     surface=sites, independent_return=home)
    inputs = [task/'inputs/baseline.yaml', task/'outputs/baseline.json', src/'orbit_inputs.yaml',
              src/'integrated_cycle.csv', reply/'solutions.csv', controls,
              task/DELIVERY/'00_致总体同学_交接说明.txt', *sorted(c.glob('*.csv')),
              *sorted(c.glob('*.yaml')), c/'notes.md', Path(__file__).resolve()]
    manifest = [dict(path=p.relative_to(task.parents[1]).as_posix(), sha256=digest(p)) for p in inputs]
    out = task/'mission_merge_v5_2'
    out.mkdir(exist_ok=True)
    # Re-run requests are sensitivity points, never approved spacecraft changes.
    requests = [dict(case='R'+str(z['chemical_kg']), status='fixed_input' if z['chemical_kg']==20
                     else 'sensitivity_only', chemical_kg=z['chemical_kg'],
                     initial_guess_separation_kg=z['separation_kg'],
                     initial_guess_xe_kg=z['xe_load_kg'], target_xe_at_handoff_kg=xe,
                     protected_xe_kg=dep['xenon_reserve_kg'], return_departure_kg=contract['return_departure_kg'],
                     xenon_screen_kg=r4['cruise']['loaded_xenon_screen_kg'])
                for z in grid if abs(z['handoff_xe_kg']-xe)<1e-6 and z['chemical_kg'] in (20,40,50)]
    save_csv(out/'orbit_rerun_cases.csv', requests)
    for name, obj in [('mission_candidate', handoff), ('screens_only', screening)]:
        (out/f'{name}.json').write_text(json.dumps(obj, indent=2, ensure_ascii=False,
                                                  allow_nan=False)+'\n', encoding='utf-8')
    for name, data in [('engine_intervals', windows), ('chemical_trade', grid),
                       ('limits', limits), ('source_sha256', manifest)]:
        save_csv(out/f'{name}.csv', data)
    return handoff, screening


if __name__ == '__main__':
    main, screens = merge()
    print(main['case_id'], main['status'], main['handoff_before_capture'])
    print(json.dumps(screens, indent=2))

