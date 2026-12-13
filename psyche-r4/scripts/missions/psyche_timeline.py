"""Time, mass, power and engine-life accounting at Psyche mission interfaces."""
import math
from copy import deepcopy
from datetime import datetime

from scripts.missions.psyche_power_validation import replay

G0 = 9.80665
# The two Earth branches have the same parent, not each other.
CHAIN = ('capture', 'descent', 'anchor', 'sampling', 'wait', 'ascent',
         'return_cruise', 'earth_approach')
TAILS = (('entry', 'recovery'), ('flyby',))
CONFIG = dict(capture='勘察', descent='整器着陆', anchor='四足锚定',
              sampling='装样完成', wait='待离面', ascent='独立返回器',
              return_cruise='返航巡航', earth_approach='舱器分离前',
              entry='再入界面', recovery='地面回收', flyby='运输器飞越')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(x):
    require(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x),
            f'invalid number {x!r}')
    return x


def near(a, b, tol=1e-6):
    require(abs(number(a)-number(b)) <= tol, f'interface mismatch: {a} vs {b}')


def vec(values, n):
    require(isinstance(values, list) and len(values) == n, f'expected {n}-vector')
    return list(map(number, values))


def instant(t):
    v = datetime.fromisoformat(t)
    require(v.tzinfo is None, 'expect TDB without UTC suffix')
    return v


def engine():
    return dict(on_s=0., continuous_s=0., longest_s=0., starts=0, impulse_ns=0., throughput_kg=0.)


def fire(life, dt, thrust, isp):
    if thrust == 0:
        life['continuous_s'] = 0.
        return 0.
    require(thrust > 0 and isp > 0 and dt > 0, 'engine parameters')
    used = thrust*dt/(G0*isp)
    life['starts'] += int(life['continuous_s'] == 0)
    life['continuous_s'] += dt
    life['longest_s'] = max(life['longest_s'], life['continuous_s'])
    life['on_s'] += dt
    life['impulse_ns'] += thrust*dt
    life['throughput_kg'] += used
    return used


def battery(capacity, reserve, ec, ed):
    require(0 <= number(reserve) < number(capacity) and
            0 < number(ec) <= 1 and 0 < number(ed) <= 1, 'battery parameters')
    return dict(battery_capacity_wh=capacity, usable_discharge_fraction=1.,
                battery_charge_efficiency=ec, battery_discharge_efficiency=ed,
                floor_wh=reserve)


def energy(profile, model, initial, trace=None):
    result = replay(profile, model, model['floor_wh'], number(initial), trace=trace)
    require(result['feasible'], f"battery constraint at {result['first_breach_h']} h")
    return result


def mining(amounts, s):
    i = amounts['cycles']
    require(i < s['cycles'], 'too many cycles')
    sample = s['net_delivery_kg'][i]
    amounts['sample_kg'] += sample
    amounts['residue_kg'] += s['ore_per_cycle_kg']-sample
    amounts['cycles'] += 1


def boundary(state):
    return {k: deepcopy(state[k]) for k in ('epoch_tdb', 'frame', 'rv', 'mass_kg', 'usable_wh')}


def validate_boundary(state, given):
    require(given['frame'] == state['frame'], 'transform both endpoints to the same frame')
    require(instant(given['epoch_tdb']) == instant(state['epoch_tdb']), 'time gap')
    for i, (a, b) in enumerate(zip(vec(given['rv'], 6), state['rv'])):
        near(a, b, .001 if i < 3 else 1e-6)
    near(given['mass_kg'], state['mass_kg'], 1e-5)
    near(given['usable_wh'], state['usable_wh'], .01)


def split(parent, phase, spec, ctx):
    """Zero-impulse separation; each new powered vehicle needs its own battery."""
    s = deepcopy(parent)
    m = ctx['mission']
    detached = None
    if phase == 'ascent':
        near(parent['sample_kg'], m['sample_kg'])
        near(parent['residue_kg'], m['residue_kg'])
        near(parent['return_prop_kg']+m['carrier_dry_kg']+m['loaded_capsule_kg'],
             m['return_departure_kg'])
        detached = deepcopy(parent)
        detached.update(config='锚定留驻', vehicle='platform', sample_kg=0.,
                        mass_kg=parent['mass_kg']-m['return_departure_kg'], return_prop_kg=0.)
        s.update(vehicle='return_vehicle', mass_kg=m['return_departure_kg'], residue_kg=0.,
                 xe_kg=0., chemical_kg=0., engines={}, config='离面前')
    elif phase in ('entry', 'flyby'):
        s.update(vehicle='capsule' if phase == 'entry' else 'carrier')
        if phase == 'entry':
            s.update(mass_kg=m['loaded_capsule_kg'], return_prop_kg=0., engines={})
        else:
            s.update(mass_kg=parent['mass_kg']-m['loaded_capsule_kg'], sample_kg=0.)
        near(parent['mass_kg'], m['loaded_capsule_kg']+m['carrier_dry_kg']+parent['return_prop_kg'])
    if phase in ('entry', 'ascent'):
        b = spec['independent_battery']
        s['battery'] = battery(b['capacity_wh'], b['reserve_wh'], b['charge_eff'], b['discharge_eff'])
        s['usable_wh'] = number(b['start_wh'])
        require(s['battery']['floor_wh'] <= s['usable_wh'] <= b['capacity_wh'], 'release charge')
        s['array_normal'] = None
    require(s['mass_kg'] > 0 and (not detached or detached['mass_kg'] > 0), 'negative split')
    return s, detached


def propagate(parent, phase, spec, ctx):
    """Replay interval controls and supplier states, without assuming a new orbit solution."""
    require(spec['case_id'] == ctx['case'] and spec['phase'] == phase, 'case or phase')
    validate_boundary(parent, spec['incoming'])
    s, detached = split(parent, phase, spec, ctx)
    init = boundary(s)
    t0 = t = instant(s['epoch_tdb'])
    profile = []
    surface = ctx['surface']
    step = 0
    active = 0.
    sent = 0.
    require(spec['intervals'], 'empty interval series')
    for i, r in enumerate(spec['intervals']):
        end = instant(r['end_tdb'])
        dt = (end-t).total_seconds()
        require(dt > 0, 'nonpositive duration')
        bus, pv = number(r['bus_w']), number(r['gen_w'])
        force = math.hypot(*vec(r['thrust_n'], 3))
        require(bus > 0 and pv >= 0, 'invalid bus or generation')
        mode = r['engine']
        require((mode == 'off') == (force == 0), 'thrust flag')
        for key, life in s['engines'].items():
            if key != mode:
                life['continuous_s'] = 0.
        if mode != 'off':
            if phase in ('capture', 'descent'):
                require(mode in ('xe', 'chemical'), 'platform engine')
                if mode == 'xe':
                    c = ctx['cruise']
                    near(force, c['thrust_n'])
                    require(pv >= ctx['min_gen_w'] and bus >= c['engine_bus_w']+c['platform_w'],
                            'full thrust power')
                    isp = c['isp_s']
                else:
                    require(force <= ctx['max_chemical_n']+1e-6, 'chemical thrust')
                    isp = ctx['chemical_isp_s']
                tank = mode+'_kg'
            else:
                require(phase in ('ascent', 'return_cruise', 'earth_approach', 'flyby')
                        and mode in ('return_ep', 'return_chemical'), 'return engine')
                isp = ctx['return_isp']['return_cruise' if mode == 'return_ep' else
                                        ('carrier_flyby' if phase == 'flyby' else 'surface_departure')]
                tank = 'return_prop_kg'
            used = fire(s['engines'].setdefault(mode, engine()), dt, force, isp)
            s[tank] -= used
            s['mass_kg'] -= used
            reserve = {'xe_kg': ctx['cruise']['reserve_kg']+ctx['unusable_kg'],
                       'chemical_kg': 0., 'return_prop_kg': ctx['mission']['held_return_reserve_kg']}
            require(s[tank] >= reserve[tank]-1e-7, f'{tank} reserve exceeded')
        event = r['event']
        if phase == 'sampling':
            if event in ('idle', 'tx'):
                require(step == 0 and active == 0, 'interrupted sampling')
                if event == 'tx':
                    require(s['cycles'] == surface['cycles'] and r['contact'] is True,
                            'missing downlink window')
                    require(bus >= surface['downlink_bus_w'] and number(r['kbps']) > 0, 'link')
                    sent += r['kbps']*dt/1000
            else:
                action = ctx['cycle'][step]
                require(event == action['event'] and bus >= float(action['bus_w']), 'S2 action')
                active += dt
                length = float(action['end_s'])-float(action['start_s'])
                require(active <= length+1e-5, 'S2 duration')
                if abs(active-length) <= 1e-5:
                    active = 0.
                    step = (step+1) % len(ctx['cycle'])
                    if step == 0:
                        mining(s, surface)
                        s['mass_kg'] += surface['ore_per_cycle_kg']
        profile.append((i, (t-t0).total_seconds(), (end-t0).total_seconds(), event, bus, pv))
        s.update(epoch_tdb=r['end_tdb'], rv=vec(r['end_rv'], 6),
                 array_normal=r.get('array_normal'), attitude_q=r.get('attitude_q'))
        for key, n in [('array_normal', 3), ('attitude_q', 4)]:
            if s[key] is not None:
                near(math.hypot(*vec(s[key], n)), 1., 1e-5)
        near(s['mass_kg'], r['end_mass_kg'], 1e-5)
        t = end
    if phase == 'anchor':
        require(spec['anchored'] is True, 'anchor confirmation')
    if phase == 'sampling':
        require(step == active == 0 and s['cycles'] == surface['cycles'] and
                sent >= surface['batch_mbit']-1e-6, 'incomplete sampling or downlink')
    if phase == 'recovery':
        require(spec['recovered'] is True, 'unconfirmed recovery')
        near(s['sample_kg'], ctx['mission']['sample_kg'])
    result = energy(profile, s['battery'], s['usable_wh'])
    near(result['end_wh'], spec['end_wh'], .01)
    s.update(usable_wh=result['end_wh'], config=CONFIG[phase])
    return dict(initial=init, end=s, duration_h=(t-t0).total_seconds()/3600,
                energy=result, retained_platform=detached, downlink_mbit=sent)


def extend(handoff, supplied, ctx):
    phases = {}
    require(set(supplied) <= set(CONFIG), 'unknown phase')
    def branch(parent, sequence):
        for name in sequence:
            if parent is None:
                phases[name] = dict(status='blocked', end=None)
            elif supplied.get(name) is None:
                phases[name] = dict(status='missing', end=None, requested_input=boundary(parent))
            else:
                result = propagate(parent, name, supplied[name], ctx)
                phases[name] = dict(status='replayed', **result)
            parent = phases[name]['end']
        return parent
    fork = branch(handoff, CHAIN)
    for tail in TAILS:
        branch(fork, tail)
    return phases

