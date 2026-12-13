"""R4 deployed engineering model invariants and solver-result checks."""
import csv
import json
import unittest

import numpy as np

from scripts.missions.run_psyche_modal import (
    TASK, OUT, gauss_shape, ledger, sections, setup, read,
)


@unittest.skipUnless((TASK/'modal_screen.yaml').exists(), 'requires local R4 study inputs')
class PsycheModalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base, cls.candidate, cls.a = setup()

    def test_mass_condensation(self):
        for phase in ('departure', 'handoff'):
            pts, report = ledger(self.base, self.candidate, phase)
            self.assertEqual(len(pts), 6)
            self.assertAlmostEqual(sum(m for m, _ in pts)+180, report['total_mass_kg'])
            self.assertGreater(np.linalg.eigvalsh(report['hub_inertia_kg_m2']).min(), 0)

    def test_same_wing_mass(self):
        for bias in (0, self.a['inboard_redistribution']):
            s = sections(self.a,bias,self.a['face_fraction_of_panel_mass'],.1)
            self.assertAlmostEqual(25*(s['IN']['kg_m2']+s['OUT']['kg_m2']),90)
            self.assertAlmostEqual(s['INSEAM']['EI_nm2'], .1*s['IN']['EI_nm2'])
            self.assertGreaterEqual(s['IN']['E_pa'],s['OUT']['E_pa'])

    def test_shape_function_partition(self):
        self.assertTrue(np.allclose(gauss_shape().sum(axis=1),1))

    @unittest.skipUnless((OUT/'cases.csv').exists(), 'requires CalculiX outputs')
    def test_equilibrium_and_mesh(self):
        data = {r['case']:r for r in csv.DictReader(read(OUT/'cases.csv').splitlines())}
        for row in data.values():
            if row['phase']=='fixed':
                for field in ('force_error_pct','moment_error_pct'):
                    self.assertLess(abs(float(row[field])),.5)
            else:
                self.assertEqual(int(row['rigid_modes']),6)
                self.assertGreater(float(row['f1_hz']),10*float(row['max_rigid_abs_hz']))
        n = max(self.a['mesh_levels'])
        for key in ('uniform','inboard'):
            row = data[f'{key}_{n}']
            self.assertGreater(float(row['mac_centerline']),.995)
            self.assertLess(abs(float(row['change_pct'])),2.)
        check=json.loads(read(OUT/'benchmark.json'))
        self.assertLess(abs(check['frequency_error_pct']),1.)
        self.assertLess(abs(check['deflection_error_pct']),1.)

    @unittest.skipUnless((OUT/'geometry.json').exists(), 'requires candidate CAD')
    def test_contacts_and_budgets(self):
        geo=json.loads(read(OUT/'geometry.json'))
        self.assertFalse(geo['overlaps'])
        self.assertEqual(len(geo['interfaces']),44)
        self.assertTrue(all(r['gap_mm']<1e-4 for r in geo['interfaces']))
        self.assertTrue(all(model['valid'] for model in geo['models'].values()))
        self.assertGreater(geo['remainder_excluding_fasteners_kg'],0)
        _,model = ledger(self.base,self.candidate,'integrated',geo)
        self.assertAlmostEqual(model['total_mass_kg'],self.candidate['separation']['mass_kg'])

    @unittest.skipUnless((OUT/'audit.json').exists(), 'requires mass audit')
    def test_physical_modal_norms(self):
        audit=json.loads(read(OUT/'audit.json'))
        for item in audit.values():
            self.assertLess(item['modal_gram_error'],1e-3)
            if 'relative_linear_momentum' in item:
                self.assertLess(max(item['relative_linear_momentum'],item['relative_angular_momentum']),1e-3)

