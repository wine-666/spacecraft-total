"""Concept CAD for the prime-focus X-band reflector."""

import math

from spacecraft_design.engineering.telecom_antenna import LIGHT_SPEED_M_S


def reflector_dimensions(spec):
    geometry = spec["reflector_geometry"]
    diameter = 1000 * spec["dish_diameter_m"]
    focal_length = diameter * geometry["focal_ratio"]
    if diameter <= 0 or focal_length <= 0 or geometry["reflector_thickness_mm"] <= 0:
        raise ValueError("Reflector diameter, focal length and thickness must be positive.")
    depth = diameter**2 / (16 * focal_length)
    if focal_length <= depth + geometry["feed_length_mm"] / 2:
        raise ValueError("Prime-focus feed envelope must clear the reflector rim.")
    wavelength = LIGHT_SPEED_M_S / (spec["frequency_ghz"] * 1e6)
    return {
        "aperture_diameter_mm": diameter, "focal_length_mm": focal_length, "dish_depth_mm": depth,
        "wavelength_mm": wavelength, "frequency_ghz": spec["frequency_ghz"], "focal_ratio": geometry["focal_ratio"],
        "nominal_gain_dbi": 10 * math.log10(spec["aperture_efficiency"] * (math.pi * diameter / wavelength)**2),
    }


def reflector_cad(spec, dimensions, stowed):
    import cadquery as cq

    settings = spec["reflector_geometry"]
    radius = dimensions["aperture_diameter_mm"] / 2
    focus = dimensions["focal_length_mm"]
    height = settings["pedestal_height_mm"]
    thickness = settings["reflector_thickness_mm"]
    feed_length = settings["feed_length_mm"]
    feed_radius = settings["feed_diameter_mm"] / 2
    if not 0 < thickness < height or feed_radius <= 0 or feed_length <= 0:
        raise ValueError("Invalid antenna concept component dimensions.")
    profile = [(radius * i / 24, height + (radius * i / 24)**2 / (4 * focus)) for i in range(25)]
    front = (cq.Workplane("XZ").moveTo(*profile[0]).spline(profile[1:], includeCurrent=True)
             .lineTo(profile[-1][0], profile[-1][1] - thickness))
    reflector = (front.spline([(r, z - thickness) for r, z in profile[-2::-1]], includeCurrent=True)
                 .close().revolve(360, (0, 0), (0, 1)).val())
    pedestal = cq.Solid.makeCylinder(170, height - thickness + 1)
    if stowed:
        feed = cq.Solid.makeCylinder(feed_radius, feed_length, cq.Vector(0, 0, height))
        parts = [reflector, pedestal, feed]
    else:
        feed = cq.Solid.makeCylinder(feed_radius, feed_length, cq.Vector(0, 0, height + focus - feed_length / 2))
        parts = [reflector, pedestal, feed]
        for index in range(3):
            angle = 2 * math.pi * index / 3
            x, y = math.cos(angle), math.sin(angle)
            rim_radius = radius * 0.94
            bottom = cq.Vector(rim_radius * x, rim_radius * y, height + rim_radius**2 / (4 * focus))
            top = cq.Vector(feed_radius * x, feed_radius * y, height + focus)
            leg = top - bottom
            parts.append(cq.Solid.makeCylinder(14, leg.Length, bottom, leg))
    group = cq.Compound.makeCompound(parts)
    if not group.isValid():
        raise RuntimeError("Invalid high-gain reflector concept geometry.")
    return group
