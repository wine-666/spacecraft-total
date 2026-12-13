"""Regression checks for the R4 / V5.2 partial delivery."""
import json
import unittest

from scripts.missions.merge_psyche_orbit import TASK, read, rows


class OrbitMergeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = TASK/'mission_merge_v5_2'
        if not (cls.root/'mission_candidate.json').exists():
            raise unittest.SkipTest('V5.2 local delivery is not installed')
        cls.main = json.loads(read(cls.root/'mission_candidate.json'))
        cls.screens = json.loads(read(cls.root/'screens_only.json'))

    def test_partial(self):
        self.assertFalse(self.main['freeze'])
        for k in ['capture', 'descent', 'surface', 'independent_return']:
            self.assertIsNone(self.main[k])
        self.assertEqual(self.main['capsule_envelope_mm'], [1090, 1090, 735])
        self.assertEqual(self.main['mission_constraints']['return_departure_kg'], 270)

    def test_xenon_accounting(self):
        self.assertAlmostEqual(self.main['separation']['mass_kg'], 2085.336021)
        self.assertAlmostEqual(self.main['handoff_before_capture']['mass_kg'], 1558.72809655)
        self.assertAlmostEqual(self.main['xe_above_reserve_kg'], 3.72809655)
        self.assertLess(self.main['trace']['max_trace_error_kg'], 1e-5)

    def test_duty_and_limits(self):
        from scripts.missions.merge_psyche_orbit import trades
        import yaml
        r4 = yaml.safe_load(read(TASK/'orbit_handoff_R4/interfaces/orbit/orbit_inputs.yaml'))
        m = dict(after_cruise=1558.728096551, cruise_propellant_consumed=526.607924449,
                 dry_including_sampling_package=1430, return_propellant_carried_outbound=90,
                 near_surface_propellant_allocation=20)
        caps, _ = trades(r4, m, 1000, self.screens['descent'])
        self.assertAlmostEqual(caps[1]['combined_chemical_cap_kg'], 54.8206773, 5)
        self.assertGreater(caps[1]['combined_chemical_cap_kg'], caps[2]['combined_chemical_cap_kg'])
        self.assertEqual(self.main['trace']['longest_h'], 17000)
        self.assertIsNone(self.main['trace']['continuous_rating_h'])
        self.assertEqual([r['case'] for r in rows(self.root/'orbit_rerun_cases.csv')], ['R20','R40','R50'])

    def test_screens(self):
        self.assertAlmostEqual(self.screens['descent']['used_kg'], 94.65941679, 5)
        self.assertLess(self.screens['descent']['shadow_end_wh'], 800)
        for site in self.screens['surface']:
            self.assertEqual(site['cycles'], 6)
            self.assertAlmostEqual(site['active_wh'], 6814.65, 3)
            self.assertGreater(site['min_wh'], 800)
        self.assertAlmostEqual(self.screens['independent_return']['left_kg'], 12.8815114, 5)

