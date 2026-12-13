"""Synthetic interface fixtures never enter the flight data directory."""
import json
import unittest
from copy import deepcopy
from datetime import timedelta
from tempfile import TemporaryDirectory
from pathlib import Path

from scripts.missions.psyche_timeline import (
    CHAIN, boundary, extend, fire, engine, instant, propagate, split,
)
from scripts.missions.run_psyche_timeline import WORK, load_case, read, run


@unittest.skipUnless((WORK/'inputs.json').exists(), 'local mission input required')
class MissionTimelineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _, _, cls.ctx = load_case()
        cls.ctx['unusable_kg'] = 0.
        with TemporaryDirectory() as tmp:
            cls.m, cls.isolated = run(json.loads(read(WORK/'inputs.json')), Path(tmp))
        cls.initial = cls.m['capture_input']

    def fixture(self, parent, phase, events=None):
        start = instant(parent['epoch_tdb'])
        spec = dict(case_id=self.ctx['case'], phase=phase, incoming=boundary(parent),
                    anchored=True, recovered=True, intervals=[], independent_battery=dict(
                        capacity_wh=500, reserve_wh=80, start_wh=400, charge_eff=.9, discharge_eff=.95))
        s, _ = split(parent, phase, spec, self.ctx)
        spec['end_wh'] = s['usable_wh']
        mass = s['mass_kg']
        for event, duration, power in events or [('idle', 30, 500)]:
            start += timedelta(seconds=duration)
            if event == '关阀确认':
                mass += self.ctx['surface']['ore_per_cycle_kg']
            spec['intervals'].append(dict(end_tdb=start.isoformat(), end_rv=parent['rv'],
                event=event, bus_w=power, gen_w=power, thrust_n=[0,0,0], engine='off',
                end_mass_kg=mass, contact=True, kbps=10))
        return spec

    def test_main_is_partial(self):
        self.assertEqual(self.m['phases']['capture']['status'], 'missing')
        self.assertTrue(all(p['end'] is None for p in self.m['phases'].values()))
        self.assertAlmostEqual(self.initial['mass_kg'], 1558.72809655)
        self.assertAlmostEqual(self.initial['engines']['xe']['longest_s']/3600, 17000)
        self.assertIsNone(self.isolated['return_arc']['end_usable_wh'])
        self.assertAlmostEqual(self.isolated['return_arc']['engine']['longest_s']/3600, 8400)
        eq, south = self.isolated['sites']
        self.assertGreater(eq['max_constant_extra_w'], 70)
        self.assertAlmostEqual(south['max_constant_extra_w'], 12.647, places=2)
        self.assertFalse(south['load_sweep'][2]['feasible'])

    def test_full_synthetic_topology(self):
        schedule = [(a['event'], float(a['end_s'])-float(a['start_s']), float(a['bus_w']))
                    for a in self.ctx['cycle']]*6 + [('tx', 18000, 600)]
        parent = self.initial
        specs = {}
        for k in (*CHAIN, 'entry', 'recovery', 'flyby'):
            if k == 'flyby':
                parent = fork
            specs[k] = self.fixture(parent, k, schedule if k == 'sampling' else None)
            parent = propagate(parent, k, specs[k], self.ctx)['end']
            if k == 'earth_approach':
                fork = parent
        phases = extend(self.initial, specs, self.ctx)
        self.assertAlmostEqual(phases['ascent']['end']['mass_kg'], 270)
        self.assertAlmostEqual(phases['ascent']['retained_platform']['mass_kg']+270,
                               self.initial['mass_kg']+24.3)
        self.assertAlmostEqual(phases['entry']['end']['mass_kg']+phases['flyby']['end']['mass_kg'], 270)
        self.assertAlmostEqual(phases['recovery']['end']['sample_kg'], 5)
        self.assertEqual(phases['flyby']['end']['sample_kg'], 0)
        self.assertEqual(phases['entry']['end']['usable_wh'], 400)
        self.assertEqual(self.initial['cycles'], 0)
        specs['descent'] = None
        self.assertEqual(extend(self.initial, specs, self.ctx)['flyby']['status'], 'blocked')

    def test_boundary_and_budget_failures(self):
        base = self.fixture(self.initial, 'capture')
        for key, value in [('rv',[0]*6), ('mass_kg',1555), ('usable_wh',2500),
                           ('epoch_tdb','2034-08-01'), ('frame','Earth/J2000Ec')]:
            case = deepcopy(base)
            case['incoming'][key] = value
            with self.assertRaises(ValueError):
                propagate(self.initial, 'capture', case, self.ctx)
        case = self.fixture(self.initial, 'capture', [('idle', 36000, 850)])
        case['intervals'][0]['gen_w'] = 0
        with self.assertRaisesRegex(ValueError, 'battery'):
            propagate(self.initial, 'capture', case, self.ctx)
        case['intervals'][0].update(engine='chemical', thrust_n=[500,0,0])
        with self.assertRaisesRegex(ValueError, 'reserve'):
            propagate(self.initial, 'capture', case, self.ctx)
        case = self.fixture(self.initial, 'sampling', [('tx', 20000, 600)])
        with self.assertRaisesRegex(ValueError, 'downlink'):
            propagate(self.initial, 'sampling', case, self.ctx)

    def test_thrust_propagates(self):
        base = self.fixture(self.initial, 'capture', [('arc', 3600, 2900)])
        used = fire(engine(), 3600, .15, 1800)
        r = base['intervals'][0]
        r.update(engine='xe', thrust_n=[.15,0,0], end_mass_kg=self.initial['mass_kg']-used)
        with self.assertRaisesRegex(ValueError, 'power'):
            propagate(self.initial, 'capture', base, self.ctx)
        r['gen_w'] = 3500
        end = propagate(self.initial, 'capture', base, self.ctx)['end']
        self.assertAlmostEqual(end['xe_kg'], self.initial['xe_kg']-used)
        self.assertEqual(end['engines']['xe']['starts'], 4)

