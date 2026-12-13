"""Standalone equatorial terminal descent screen. No changes to R4 or V5.2."""
import csv
import json
import math
from pathlib import Path

import numpy as np
import yaml
from scipy.integrate import solve_ivp

OUT = Path(__file__).resolve().parent
TASK = OUT.parent
cfg = yaml.safe_load((TASK/'orbit_handoff_R4/interfaces/orbit/orbit_inputs.yaml').read_text(encoding='utf-8-sig'))
main = json.loads((TASK/'mission_merge_v5_2/mission_candidate.json').read_text(encoding='utf-8-sig'))
R, MU = 111000., 1.601e9
W = 2*math.pi/(cfg['surface_R']['rotation_h']*3600)
M = main['handoff_before_capture']['mass_kg']  # conservative fixed mass for the isolated screen
CHEM = main['mass_components_kg']['near_surface_propellant']
AB = cfg['approach']['abort']
VE = 9.80665*AB['specific_impulse_s']*math.cos(math.radians(AB['thrust_axis_offset_deg']))
LIMIT = AB['available_thruster_count']*AB['unit_thrust_allocation_n']*math.cos(math.radians(AB['thrust_axis_offset_deg']))
HOLD = cfg['approach']['abort_hold_sensitivity_kg']
A, V_END = .2, -.1


def simulate(height, lateral):
    # Free fall conserves specific angular momentum. Positive radial velocity is outward.
    r0 = R+height
    h0 = r0*(W*r0+lateral)
    def ignition(t, z):
        return z[0]-R-(z[1]**2-V_END**2)/(2*A)
    ignition.terminal = True
    def coast(t, z):
        r, v, theta = z
        return v, h0*h0/r**3-MU/r**2, h0/r**2
    free = solve_ivp(coast, [0, 500], [r0, 0, 0], events=ignition,
                     max_step=.25, dense_output=True, rtol=1e-11, atol=1e-10)
    if not free.t_events[0].size:
        raise ValueError('No braking transition')
    ri, vi, theta = free.y[:, -1]
    ti = free.t[-1]
    duration = (V_END-vi)/A
    # Constant tangential acceleration brings the surface-relative velocity to zero.
    at = (W*R**2-h0)/(ri*duration+vi*duration**2/2+A*duration**3/6)
    def command(t, r, vt):
        return A+MU/r**2-vt**2/r, at
    def powered(t, z):
        r, v, vt, mass, angle = z
        fr, ft = command(t,r,vt)
        return v, vt*vt/r-MU/r**2+fr, ft-v*vt/r, -mass*math.hypot(fr,ft)/VE, vt/r
    burn = solve_ivp(powered, [0, duration], [ri,vi,h0/ri,M,theta],
                     max_step=.05, dense_output=True, rtol=1e-11, atol=1e-10)
    r, vr, vt, mass, angle = burn.y[:, -1]
    if not burn.success or abs(r-R)>.001 or abs(vr-V_END)>1e-6 or abs(vt-W*R)>1e-6:
        raise ValueError('terminal state mismatch')
    trace = []
    for t in np.linspace(0,ti,math.ceil(ti/.1)+1)[:-1]:
        x, v, phi = free.sol(t)
        trace.append([t,x-R,v,h0/x-W*x,0.,M,0.,math.degrees(phi-W*t)])
    for t in np.linspace(0,duration,math.ceil(duration/.05)+1):
        x, v, u, m, phi = burn.sol(t)
        force = m*math.hypot(*command(t,x,u))
        trace.append([ti+t,x-R,v,u-W*x,force,m,M-m,math.degrees(phi-W*(ti+t))])
    peak = max(row[4] for row in trace)
    used = M-mass
    end = ti+duration
    wh = end/3600*cfg['power']['mode_peak_w']['approach']/cfg['surface_R']['discharge_eff']
    result = dict(entry_height_m=height, initial_relative_tangent_m_s=lateral, initial_mass_kg=M,
                  ignition_s=ti, ignition_altitude_m=ri-R, ignition_radial_m_s=vi, duration_s=end,
                  end_radial_m_s=vr, end_relative_tangent_m_s=vt-W*R, peak_effective_n=peak,
                  thrust_limit_n=LIMIT, dv_equivalent_m_s=VE*math.log(M/mass),
                  used_kg=used, remaining_kg=CHEM-used, after_5kg_hold_kg=CHEM-used-HOLD,
                  shadow_draw_wh=wh, within_screen=bool(peak<=LIMIT and used+HOLD<=CHEM))
    return result, trace


if __name__ == '__main__':
    nominal, log = simulate(1000,0)
    cases = [simulate(h, v)[0] for h in [500,800,1000,1200,1500] for v in [0,2,5,10,20]]
    with (OUT/'terminal_trace.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w = csv.writer(f)
        w.writerow(['time_s','altitude_m','radial_m_s','tangential_relative_local_rotation_m_s',
                    'effective_force_n','math_mass_kg','chem_used_kg','longitude_drift_deg'])
        w.writerows(log)
    with (OUT/'sensitivity.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(nominal))
        w.writeheader()
        w.writerows(cases)
    print(json.dumps(nominal,indent=2))
    for c in cases:
        if c['entry_height_m']==1000 or c['initial_relative_tangent_m_s']==0:
            print(*(c[k] for k in ['entry_height_m','initial_relative_tangent_m_s','used_kg','peak_effective_n','within_screen']))
    print('circular relative speed', math.sqrt(MU/(R+1000))-W*(R+1000))

