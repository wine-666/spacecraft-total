"""Power validation regression checks for the Psyche command's working baseline."""
import json
import unittest
from pathlib import Path

from scripts.missions.psyche_power_validation import physical_checks, replay


class PowerVerificationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = Path(__file__).resolve().parents[1] / "tasks/psyche_sampling_concept"
        cls.state = json.loads((folder / "outputs/baseline.json").read_text(encoding="utf-8"))
        cls.audit = cls.state["power_verification"]

    def test_event_energy(self):
        platform = dict(battery_capacity_wh=100, usable_discharge_fraction=1,
                        battery_charge_efficiency=.9, battery_discharge_efficiency=.8)
        events = [(1, 0, 3600, "charge", 0, 100), (1, 3600, 7200, "load", 100, 0)]
        result = replay(events, platform, 20, 55)
        self.assertAlmostEqual(result["curtailed_wh"], 50)
        self.assertAlmostEqual(result["unmet_wh"], 20)
        self.assertAlmostEqual(result["first_breach_h"], 1.64)
        self.assertFalse(result["feasible"])
        limited = replay(events, platform, 20, 55, charge_limit=10, discharge_limit=5)
        self.assertAlmostEqual(limited["end_wh"], 57.75)
        self.assertAlmostEqual(limited["unmet_wh"], 95)
        self.assertFalse(limited["feasible"])

    def test_budget_closure(self):
        a = physical_checks(self.state)
        self.assertTrue(a["mass_and_impulse_closure"])
        self.assertGreater(a["post_release_dv_margin_m_s"], 0)
        self.assertAlmostEqual(a["required_cruise_w"], 3045)
        self.assertAlmostEqual(a["downlink_margin_w"], 0)
        self.assertGreater(a["cruise_above_requirement_w"], 0)
        self.assertLess(a["stress_net_w"], 0)
        self.assertAlmostEqual(self.audit["transfer_margin_w"], 0)
        self.assertEqual(self.audit["status"], "conditional")

    def test_reference(self):
        a = self.audit
        self.assertEqual(a["reference_cases_checked"], 8)
        ref = a["reference"]
        self.assertTrue(ref["feasible"])
        self.assertAlmostEqual(ref["residual_wh"], 0)
        self.assertAlmostEqual(ref["minimum_wh"], 813.24, places=2)
        self.assertAlmostEqual(ref["peak_discharge_bus_w"], 608.83, places=2)
        self.assertAlmostEqual(a["active_batch_wh"], 6814.65)
        self.assertGreater(a["minimum_start_wh"], .99*a["usable_wh"])
        self.assertLess(a["maximum_unbudgeted_constant_w"], 1)

    def test_replan_does_not_hide_overload(self):
        cases = self.audit["sensitivity"]
        self.assertLess(cases["standby"]["transfer_margin_w"], 0)
        self.assertLess(cases["initial"]["fixed"]["minimum_wh"], self.audit["reserve_wh"])
        self.assertIsNone(cases["short"]["alternatives"]["conservative_pointing"]["hours"])
        self.assertGreater(cases["degraded"]["fixed"]["unmet_wh"], 0)
        alt = cases["buffer"]["alternatives"]["conservative_pointing"]
        self.assertGreater(alt["hours"], self.audit["reference_h"])
        self.assertGreater(alt["min_wh"], 1000)
        self.assertEqual(alt["actions"].count("sample"), 6)


if __name__ == "__main__":
    unittest.main()

