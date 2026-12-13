from pathlib import Path
import json,shutil
p=Path(__file__).resolve().parents[1]
s=p/'src/capsule5.py';archive=p/'src/capsule5_old_thermal_snapshot.py'
if not archive.exists():shutil.copy2(s,archive)
t=s.read_text('utf-8')
if 'POWER_STRATEGY=None' not in t:
 t=t.replace('G0=old.G0;SIGMA=old.SIGMA;', 'POWER_STRATEGY=None\nBATTERY_STRATEGY=None\nG0=old.G0;SIGMA=old.SIGMA;')
 a="    bat=battery(E,b,'R08a')"
 z="    power_detail=None\n    if POWER_STRATEGY is not None:\n        power_detail=POWER_STRATEGY(area,active,recover)\n        cold=power_detail['space_loss_at_floor_W'];hactive=power_detail['space_heater_upper_W'];hrecover=power_detail['ground_heater_W'];E=power_detail['load_energy_upper_Wh']\n    bat=(BATTERY_STRATEGY or battery)(E,b,'R08a')"
 assert a in t;t=t.replace(a,z)
 t=t.replace("return b,dict(D_m=D,overall_height_reference_m", "return b,dict(power_detail=power_detail,D_m=D,overall_height_reference_m")
 s.write_text(t,encoding='utf-8')
print('callbacks added; legacy snapshot retained')