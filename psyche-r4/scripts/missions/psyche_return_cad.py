"""Export space allocations only. No return hardware or internal layout is implied."""
import cadquery as cq

from scripts.missions.psyche_sample_return import return_mount_geometry


def export_return_envelopes(platform, spec, directory):
    size, center = return_mount_geometry(platform, spec)["sample_return_vehicle"]
    capsule = spec["capsule_size_mm"]
    if not all(0 < part <= total for part, total in zip(capsule, size, strict=True)) or capsule[2] >= size[2]:
        raise ValueError("Invalid capsule allocation within the return vehicle.")

    # Only the whole vehicle box belongs in the spacecraft assembly. Local
    # boxes are independent references, never overlapping mass components.
    vehicle = cq.Workplane("XY").box(*size).translate(center)
    cq.exporters.export(vehicle, str(directory / "sample_return_vehicle.step"))
    remaining = (size[0], size[1], size[2] - capsule[2])
    for name, dimensions in (("entry_capsule", capsule), ("return_carrier", remaining)):
        box = cq.Workplane("XY").box(*dimensions, centered=(True, True, False))
        cq.exporters.export(box, str(directory / f"{name}.step"))
