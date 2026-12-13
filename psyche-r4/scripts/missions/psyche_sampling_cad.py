"""Static envelope checks in bus coordinates, millimetres. No soil strength is implied."""
import math

import cadquery as cq


def anchor_support(center, height, anchored, config):
    """Foot datum is the contact plane. The pilot volume below it reserves ground engagement."""
    x, y, mid = center
    base = mid - height / 2
    def cylinder(radius, z, length):
        return cq.Solid.makeCylinder(radius, length, (x, y, base + z))

    parts = [cylinder(150, 0, 24), cylinder(77, height - 30, 30)]
    if anchored:
        length = (height - 54) / 2
        parts.extend([cylinder(45, 24, length), cylinder(60, 24 + length, length)])
        parts.append(cylinder(config["anchor_zone_diameter_mm"] / 2,
                              -config["anchor_zone_depth_mm"], config["anchor_zone_depth_mm"]))
    else:
        parts.append(cylinder(60, 24, height - 54))
    return cq.Compound.makeCompound(parts)


def build_geometry(data, source):
    cfg = data["overall_integration"]["s2"]
    interface = data["sampling_interface"]
    mount = -data["platform"]["bus_size_mm"][2] / 2
    p, end = (cq.Vector(*cfg[key]) for key in ("p1_mm", "receiver_mm"))
    if p.toTuple() != (310, -205, mount):
        raise ValueError("S2 mount or P1 differs from the delivered transform.")
    ret = data["sample_return"]
    outer = cfg["conduit_envelope_mm"] / 2
    bore = cfg["conduit_clear_mm"] / 2
    if (end.z != -mount + ret["mount_height_mm"] or
            abs(end.x) + outer > ret["vehicle_size_mm"][0] / 2 or
            abs(end.y - ret["mount_y_mm"]) + outer > ret["vehicle_size_mm"][1] / 2):
        raise ValueError("Receiver outside return interface.")
    models = {}
    for mode in ("stowed", "working", "sweep"):
        shape = cq.importers.importStep(str(source / (mode + ".step"))).val().translate((0, 0, mount))
        width, depth, height = interface["stowed_size_mm" if mode == "stowed" else "work_envelope_mm"]
        box = shape.BoundingBox()
        if (not shape.isValid() or max(abs(box.xmin), abs(box.xmax)) > width / 2 + 1e-4 or
                max(abs(box.ymin), abs(box.ymax)) > depth / 2 + 1e-4 or
                box.zmax > mount + 1e-4 or box.zmin < mount - height - 1e-4):
            raise ValueError("S2 shape exceeds its allocation: " + mode)
        models[mode] = shape
    # Continuous S bend, tangent to both vertical interfaces. Sweep the outer clearance
    # solid separately from the hollow concept tube so objects inside the bore also fail.
    delta = cq.Vector(end.x - p.x, end.y - p.y, 0)
    radius = cfg["elbow_radius_mm"]
    h = cfg["horizontal_z_mm"] - p.z
    dz, run = end.z - p.z, delta.Length
    if not (0 < bore < outer < radius < min(h, dz - h, run / 2)):
        raise ValueError("Invalid conduit or bend geometry.")
    vertical = cq.Vector(0, 0, 1)
    local = cq.Plane(p, delta.normalized(), delta.cross(vertical).normalized())
    arc = radius / math.sqrt(2)
    spine = (cq.Workplane(local).moveTo(0, 0).lineTo(0, h - radius)
             .threePointArc((radius - arc, h - radius + arc), (radius, h))
             .lineTo(run - radius, h)
             .threePointArc((run - radius + arc, h + radius - arc), (run, h + radius))
             .lineTo(run, dz).wire())
    def sweep(r):
        return cq.Workplane("XY", origin=p).circle(r).sweep(spine).val()

    envelope = sweep(outer)
    tube = envelope.cut(sweep(bore))
    if not tube.isValid() or abs(tube.Volume() / (math.pi * (outer**2 - bore**2)) - spine.val().Length()) > .01:
        raise ValueError("Invalid swept transfer tube.")
    models.update(tube=tube, envelope=envelope, length_mm=spine.val().Length())
    return models


def check_route(models, directory, data, state):
    cfg = data["overall_integration"]["s2"]
    assembly = cq.Assembly(name="S2_integration")
    clearance = {}
    files = ["internal_equipment", "cruise_tank_envelope", "equipment_support_rails", "tank_end_connections"]
    for name in files:
        path = directory / (name + ".step")
        if not path.exists():
            raise RuntimeError("Missing S2 clearance check input: " + name)
        part = cq.importers.importStep(str(path)).val()
        clearance[name] = models["envelope"].distance(part)
        if name == "internal_equipment":
            assembly.add(part, name=name, color=cq.Color(0.45, 0.58, 0.73, 0.35))
    if min(clearance.values()) < cfg["minimum_clearance_mm"]:
        raise ValueError(f"Transfer route interferes with reserved equipment: {clearance}")
    assembly.add(models["tube"], name="P1_transfer", color=cq.Color(0.95, 0.49, 0.10))
    assembly.add(models["working"], name="S2")
    assembly.export(str(directory / "sampling_transfer.step"))
    state["sampling_s2"]["route"] = {
        "length_mm": models["length_mm"], "clearance_mm": clearance,
        "conduit_centroid_mm": list(models["tube"].Center().toTuple()),
        "scope": "static envelope to proposed receiver face only; sealing, drive and transfer not verified",
    }

