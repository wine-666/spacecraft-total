"""Check that the return assembly contains only the reserved outer volume."""
import unittest
from pathlib import Path

import cadquery as cq
import yaml


CAD = Path(__file__).resolve().parents[1] / "tasks/psyche_sampling_concept/outputs/cad"


def read(name):
    return cq.importers.importStep(str(CAD / (name + ".step"))).val()


class ReturnEnvelopes(unittest.TestCase):
    def assert_box(self, shape, size, center):
        self.assertTrue(shape.isValid())
        self.assertEqual(len(shape.Solids()), 1)
        self.assertEqual(len(shape.Faces()), 6)
        self.assertTrue(all(face.geomType() == "PLANE" for face in shape.Faces()))
        b = shape.BoundingBox()
        for actual, expected in zip((b.xlen, b.ylen, b.zlen, *b.center.toTuple()), (*size, *center)):
            self.assertAlmostEqual(actual, expected, places=3)

    def test_reservations(self):
        cfg = yaml.safe_load((CAD.parents[1] / "inputs/baseline.yaml").read_text(encoding="utf-8"))
        spec = cfg["sample_return"]
        self.assertEqual(spec["surface_departure_control_mass_kg"], 270)
        self.assertEqual(spec["capsule_size_mm"], [1090, 1090, 735])
        self.assertEqual(spec["vehicle_size_mm"], [1300, 1400, 1250])
        self.assert_box(read("entry_capsule"), spec["capsule_size_mm"], (0, 0, 367.5))
        self.assert_box(read("return_carrier"), (1300, 1400, 515), (0, 0, 257.5))
        self.assert_box(read("sample_return_vehicle"), spec["vehicle_size_mm"], (0, -1050, 2025))

    def test_installed_states_and_clearance(self):
        for state in ("launch_stowed", "cruise_deployed", "attached_work", "anchored_after_release"):
            with self.subTest(state=state):
                shape = read(state)
                if state == "launch_stowed":
                    b = shape.BoundingBox()
                    for actual, expected in zip((b.xlen, b.ylen, b.zlen), (3747, 5000, 4420)):
                        self.assertAlmostEqual(actual, expected, places=3)
                solids = shape.Solids()
                stack = [s for s in solids if s.BoundingBox().ymax < -349.999
                         and s.BoundingBox().zmin >= 1399.999]
                if state == "anchored_after_release":
                    self.assertEqual(stack, [])
                    continue
                self.assertEqual(len(stack), 1)
                self.assert_box(stack[0], (1300, 1400, 1250), (0, -1050, 2025))
                dish = cq.Compound.makeCompound([s for s in solids if s.BoundingBox().ymin > 49.999
                                                 and s.BoundingBox().zmin >= 1299.999])
                self.assertAlmostEqual(stack[0].distance(dish), 400, places=3)
