"""Regression checks against the working Psyche model and latest CLI outputs.

Run scripts/cli.py mission-psyche-overall first, then use unittest discovery.
"""
from copy import deepcopy
import csv
import json
from pathlib import Path
import unittest

import yaml

from scripts.missions.psyche_sampling_integration import read_sampling
from scripts.missions.psyche_sample_return import estimate_sample_return

TASK = Path(__file__).resolve().parents[1] / "tasks/psyche_sampling_concept"
OUTPUT = TASK / "outputs"


class SamplingIntegration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.state = json.loads((OUTPUT / "baseline.json").read_text(encoding="utf-8"))
        cls.inputs = yaml.safe_load((TASK / "inputs/baseline.yaml").read_text(encoding="utf-8"))

    def test_inputs_and_handoff(self):
        self.assertEqual(self.state["inputs"], self.inputs)
        spec = self.inputs["overall_integration"]["s2"]
        source = TASK / "inputs" / spec["source"]
        s2 = read_sampling(self.inputs, source)
        self.assertEqual(s2["inventory"][-1]["residue_kg"], 19.3)
        self.assertAlmostEqual(s2["profile_batch_wh"], 6814.65)
        self.assertEqual(max(r["bus_w"] for r in s2["profile"]), 1070)
        self.assertEqual(max(r["bus_w"] for r in s2["profile"] if r["start_s"] >= 5400), 450)
        for change in ("power", "material"):
            bad = deepcopy(self.inputs)
            if change == "power":
                bad["overall_integration"]["s2"]["receiver_power_allocation_w"] += 1
            else:
                bad["sampling_interface"]["residue_kg"] = 0
            with self.assertRaises(ValueError):
                read_sampling(bad, source)

    def test_mass(self):
        mass = self.state["mass_kg"]
        self.assertAlmostEqual(sum(mass["dry_allocations_kg"].values()), 1430)
        self.assertAlmostEqual(mass["loaded_return_attached"] - mass["after_cruise"], 24.3)
        self.assertAlmostEqual(mass["loaded_return_attached"] - mass["platform_after_return_release"],
                               self.state["sample_return"]["vehicle_mass_at_surface_departure_kg"])
        for i, row in enumerate(self.state["sampling_s2"]["inventory"], 1):
            self.assertAlmostEqual(row["ore_kg"], i * 4.05)
            self.assertAlmostEqual(row["residue_kg"] + row["loaded_kg"], row["ore_kg"])
        for stage in self.state["overall_integration"]["mass_stages"].values():
            self.assertAlmostEqual(stage["mass_residual_kg"], 0)

    def test_return_control(self):
        vehicle = self.state["sample_return"]
        self.assertAlmostEqual(vehicle["vehicle_mass_at_surface_departure_kg"], 270)
        self.assertAlmostEqual(vehicle["vehicle_mass_carried_outbound_kg"], 265)
        self.assertAlmostEqual(vehicle["loaded_capsule_kg"], 55)
        self.assertAlmostEqual(sum(vehicle["propellant_kg"].values()), 90)
        self.assertAlmostEqual(vehicle["propellant_kg"]["held_reserve"], 4.14847, places=5)
        spec = deepcopy(self.inputs["sample_return"])
        spec["surface_departure_control_mass_kg"] = 260
        with self.assertRaisesRegex(ValueError, "before reserves"):
            estimate_sample_return(spec, self.state["transfer"], self.inputs["platform"])
        del spec["surface_departure_control_mass_kg"]
        spec["vehicle_hardware_excluding_capsule_kg"] = 95
        old = estimate_sample_return(spec, self.state["transfer"], self.inputs["platform"])
        self.assertAlmostEqual(old["vehicle_mass_at_surface_departure_kg"], 219.931233, places=5)

    def test_tank_joint(self):
        supports = self.state["equipment_supports"]
        self.assertEqual(supports["cases"]["box_10mm"]["screening_status"], "infeasible_joint_target")
        target = supports["joint_design"]["tank"]["target_joint_stiffness_n_mm"]
        socket = self.state["tank_end_connection"]
        chosen = next(c for c in socket["candidates"] if c["wall_mm"] == socket["selected_wall_mm"])
        self.assertGreaterEqual(chosen["combined_stiffness_n_mm"], target)
        self.assertIsNotNone(socket["selected_bolt_count"])

    def test_anchors(self):
        anchors = self.state["sampling_s2"]["anchoring"]
        self.assertEqual(anchors["capacity_status"], "unverified")
        self.assertEqual(anchors["cases"], 648)
        self.assertEqual(anchors["lost_foot"]["cases"], 2592)
        self.assertGreater(anchors["lost_foot"]["factored_pull_n"], 0)
        self.assertEqual(anchors["lost_foot"]["response"], "stop_sampling")
        with (OUTPUT / "anchor_reactions.csv").open(encoding="utf-8-sig") as f:
            reactions = list(csv.DictReader(f))
        self.assertEqual(len(reactions), 4 * anchors["cases"])
        self.assertAlmostEqual(max(float(r["shear_no_friction_n"]) for r in reactions) * anchors["factor"],
                               anchors["required_shear_no_friction_n"])
        self.assertLess(anchors["release_idle"]["force_balance_residual_n"], 1e-6)

    def test_four_configurations(self):
        import cadquery as cq

        layout = self.state["layout"]
        self.assertEqual(len(layout), 4)
        for name, row in layout.items():
            with self.subTest(name=name):
                model = cq.importers.importStep(str(OUTPUT / "cad" / row["step"])).val()
                self.assertTrue(model.isValid())
                shapes = [s.BoundingBox() for s in model.Solids()]
                anchors = [b for b in shapes if b.zmin < -2200]
                anchored = name in ("attached_work", "anchored_after_release")
                self.assertEqual(len(anchors), 4 if anchored else 0)
                self.assertTrue(all(abs(b.zmax + 2090) < .001 for b in anchors))
                samples = [b for b in shapes if b.zmax <= -1299.999 and b.xmin > -441 and b.xmax < 441]
                self.assertEqual(len(samples), 37)
                self.assertAlmostEqual(min(b.zmin for b in samples),
                                       -2150 if name == "attached_work" else -1770, places=3)
                self.assertEqual(any(b.zmax > 2600 for b in shapes), name != "anchored_after_release")
                self.assertFalse(row["positive_volume_envelope_overlaps"])
        route = self.state["sampling_s2"]["route"]
        self.assertGreaterEqual(min(route["clearance_mm"].values()),
                                self.inputs["overall_integration"]["s2"]["minimum_clearance_mm"])
        transfer = cq.importers.importStep(str(OUTPUT / "cad/sampling_transfer.step")).val()
        self.assertTrue(transfer.isValid())

    def test_schedule(self):
        result = self.state["surface_schedule"]
        for plan in result["plans"]:
            self.assertEqual(plan["status"], "scheduled")
            self.assertGreaterEqual(plan["minimum_usable_wh"], result["required_battery_reserve_wh"])
            self.assertEqual(sum(r["action"] == "sample" for r in plan["sequence"]), 6)


if __name__ == "__main__":
    unittest.main()

