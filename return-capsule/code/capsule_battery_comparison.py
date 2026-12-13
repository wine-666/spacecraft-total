"""Capsule battery comparison. Conditional cell/equipment envelope, NOT qualification.
Units: SI internally except named Wh, h, degC. No cold/hot ground climate cases.
"""
import capsule5 as c
from pathlib import Path
import math,json,csv,hashlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
OUT=c.OUT;ROOT=c.ROOT
SOURCES={
 'cell_manufacturer_archived':'https://datasheet.datasheetarchive.com/originals/crawler/eaglepicher.com/792f97be44b10d1aafdb8acc2ee67770.pdf',
 'JPL_primary_study':'https://www.nasa.gov/wp-content/uploads/2024/01/development-and-evaluation-of-licf-x-primary-batteries-fordeep-space-missions.pdf',
 'EPS_reference_conflicting_limits':'https://www.satnow.com/products/satellite-electrical-power-systems/ibeos/135-1275-e28-200',
 'space_battery_heritage':'https://science.nasa.gov/wp-content/uploads/2023/09/Energy_Storage_Tech_Report_FINAL.pdf'}
# Preserve existing 0..40C discharge operating envelope, NOT arbitrary20C regulation.
# 0C cell curves exist, but exact new pack rate/T/life matrix has not been qualified.
FLOOR=273.15;GROUND=288.15;UPPER=313.15
YEARS=[850/365.25+y for y in (2.,3.,4.)] # +surface waiting and prelaunch storage still open
LIFE=max(YEARS)
CELL_AH=14. # Deliberately below the manufacturer 0C/2A curve at2.0V cutoff (visual reading).
PRIMARY_LIFE=LIFE; PRIMARY_CAPACITY= CELL_AH

def power(area,active,recover):
 loss=c.CFG['MLI_effective_epsilon']*c.SIGMA*area*(FLOOR**4-3.**4)
 heat=max(loss-(active-2.),0.)
 # At/below0C every passive path to15C surroundings adds heat. Thus no low-T heater
 # in this nominal ground boundary. This is NOT a statement about hot soak or real sky.
 return dict(space_loss_at_floor_W=loss,space_heater_upper_W=heat,ground_heater_W=0.,load_energy_upper_Wh=(active+heat)*4+recover*20,space_h=4.,ground_h=20.,temperature_floor_C=0.,ground_air_ground_and_effective_surroundings_C=15.,nominal_ground_boundary_assumed=True,initial_temperature_C=20.,scope='cold electrical sizing only; one isothermal interior, inherited vacuum MLI epsilon. Atmosphere, thermal bridges, reentry heat soak and local temperatures not validated')

def primary_geometry(ns,np_):
 n=ns*np_;pitch=.0333+.002
 # Cell-level arrangement, rather than converting energy to an arbitrary box volume.
 candidates=[]
 for nx in range(1,n+1):
  ny=math.ceil(n/nx)
  W=nx*pitch+.006;L=ny*pitch+.006;H=.05488+.020
  shell=2*(W*L+W*H+L*H)*.001*2700
  holders=2*max(W*L-n*math.pi*.0333**2/4,0)*.0015*1800
  tabs=n*.030*.008*.0002*8900
  wire=(2*(W+L))*.4e-6*8960
  # Geometric power board and package envelope; actual isolation/fuse parts pending.
  board=.06*.04*.0016*1850+.04*.025*.004*2700
  cellmass=n*.085
  geo=shell+holders+tabs+wire+board
  overhead=max(geo,cellmass/3.) # JPL75%cell/25%overhead analogy; not cell Wh/kg=pack Wh/kg
  candidates.append(dict(box_m=[W,L,H],cells=n,grid=[nx,ny,1],cell_mass_kg=cellmass,case_kg=shell,holders_kg=holders,tabs_and_wire_kg=tabs+wire,board_envelope_kg=board,geometric_overhead_kg=geo,overhead_budget_kg=overhead,mass_kg=cellmass+overhead))
 return min(candidates,key=lambda a:abs(math.log(a['box_m'][0]/a['box_m'][1]))+.2*a['box_m'][0]*a['box_m'][1])

def primary(E,b,id):
 #9S:18V cutoff..30.6V open circuit fits the narrower published14..32V E28 reference.
 ns=9;vmin=ns*2.;vmax=ns*3.4
 storage=(1-.01)**PRIMARY_LIFE #1%/yr catalogue analogy, not multi-year irradiation qualification
 # Existing70%DOD/80%capacity retention retained; extra storage term explicitly separate.
 # The80% now means non-storage degradation allowance, not a second asserted measurement.
 usable_per_string=ns*2.*PRIMARY_CAPACITY*.7*.8*.95*storage
 np_=max(1,math.ceil(E/usable_per_string));g=primary_geometry(ns,np_)
 b.add(id,'LCF129 reference primary battery,9S strings with explicit packaging',g['mass_kg'],'custom','D+B: integer cells, conservative2V energy bound,0C curve capacity,storage,DOD,packaging','', 'Cell family researched for space application; commercial LCF129 is NOT deep-space-qualified. Candidate only; isolation, pulse loads and full current/temperature/aging data pending',ns*np_)
 return dict(chemistry='Li/CFx primary reference',strings=np_,series_cells=ns,total_cells=ns*np_,nominal_Wh=ns*np_*2.5*16.,conservative_initial_energy_Wh=ns*np_*2.*PRIMARY_CAPACITY,required_load_Wh=E,usable_Wh=np_*usable_per_string,mass_kg=g['mass_kg'],volume_m3=math.prod(g['box_m']),physical_box_m=g['box_m'],geometry=g,nominal_voltage_V=ns*2.5,voltage_min_V=vmin,voltage_max_V=vmax,continuous_current_A=4*np_,capacity_screen_Ah=PRIMARY_CAPACITY,capacity_source='manufacturer0C/2A curve:14Ah chosen below visual2V cutoff; low-rate transfer is a conditional envelope, not matched test',catalog_self_discharge_per_year=.01,storage_years=PRIMARY_LIFE,storage_retention=storage,other_capacity_retention=.8,DOD=.7,discharge_efficiency=.95,rate_temperature_life_qualified=False)

ORIGPACK=c.packing

def primary_packing(cap,chute_mass):
 # Exact cell pack dimensions replace old arbitrary volumetric battery shape.
 R=cap['bay_D_m']/2;H=cap['bay_H_m'];can=cap['container'];cr=can['D_m']/2+.012;ch=can['H_m']+.008
 VP=chute_mass/c.CFG['chute_pack_density_kg_m3'];best=None
 bx0,by0,bh=cap['battery']['physical_box_m']
 for w in np.arange(.16,2*R,.02):
  for L in np.arange(.18,2*R,.02):
   hp=VP/(w*L)
   if hp+.060>H:continue
   for xc in np.arange(-R/2,-.019,.01):
    if math.hypot(abs(xc)+w/2,L/2)>R:continue
    edge=xc+w/2+.010;canx=max(edge+cr,cr)
    if canx+cr>R:continue
    for bw,bl in [(bx0,by0),(by0,bx0)]:
     bx=max(edge+bw/2,canx)
     if math.hypot(bx+bw/2,bl/2)>R or ch+.020+bh>H:continue
     result=dict(chute_box_m=[float(w),float(L),float(hp)],chute_center_m=[float(xc),0.,float(hp/2)],container_center_m=[float(canx),0.,float(ch/2)],container_outer_radius_m=cr,battery_box_m=[bw,bl,bh],battery_center_m=[float(bx),0.,ch+.020+bh/2],OBC_reference_box_m=[.215,.175,.040],OBC_center_m=[float(xc),0.,hp+.040],model='explicit9S cell-grid primary pack; geometric clearances, NOT assembly/harness/thermal clearance verification')
     score=max(hp+.060,ch+.020+bh)
     if best is None or score<best[0]:best=(score,result)
 return None if best is None else best[1]

def configured(kind):
 c.POWER_STRATEGY=power;c.BATTERY_STRATEGY=primary if kind=='primary' else None
 c.packing=primary_packing if kind=='primary' else ORIGPACK

def search(kind):
 configured(kind);good=[];rows=[]
 # Existing diameter search range, not a hard mass or size target.
 for D in np.arange(.85,1.401,.01):
  b,cap,entry=c.evaluate(float(D))
  fit=cap['new_packing'] is not None
  row=dict(kind=kind,D_m=float(D),height_m=cap['overall_height_reference_m'],loaded_mass_kg=cap['loaded_mass_kg'],battery_mass_kg=cap['battery']['mass_kg'],battery_usable_Wh=cap['battery']['usable_Wh'],required_Wh=cap['battery']['required_load_Wh'],packing=fit,entry_reference_screen=cap['thermal_reference_screen'])
  rows.append(row)
  if fit and cap['thermal_reference_screen']:good.append((cap['loaded_mass_kg'],b,cap,entry))
 if not good:return dict(kind=kind,status='No screened candidate in finite geometry grid',grid=rows)
 _,b,cap,en=min(good,key=lambda x:x[0])
 cap['overall_status']='conditional battery/component/packing reference, NOT selected final capsule'
 return dict(kind=kind,capsule=cap,budget_rows=b.rows,entry_cases=en,grid=rows)

def thermal_trace(result,G,chem_ratio,dt):
 cp=result['capsule'];A=cp['total_area_m2'];rad=c.CFG['MLI_effective_epsilon']*c.SIGMA*A
 # Only explicit aluminium structures provide lumped inertia. All other heat capacities
 # ignored => faster temperature excursions; lumped coupling itself remains unverified.
 aluminium=sum(x['nominal_kg'] for x in result['budget_rows'] if x['id'] in ['R01','R02','R05','R06'])
 C=aluminium*900.
 qactive=cp['active_W']-2.;qground=cp['recovery_W']-.1
 t=[];hist=[];energy_errors=[];y0=[293.15,0.,0.,0.]
 for mode,dur,p,q,Ts,gg in [('space',4*3600,cp['active_W'],qactive,3.,0.),('ground15',20*3600,cp['recovery_W'],qground,GROUND,G)]:
  def rhs(_,y):
   T=y[0];loss=rad*(T**4-Ts**4)+gg*(T-Ts)
   elecloss=p*(1/.95-1);chem=p/.95*chem_ratio
   # Smoothly engage heater below existing minimum0C. Gain is solver regularization,
   # not a physical thermostat selected for flight. Selected candidates stay above0C.
   heat=max(0.,min(100.,(FLOOR-T)*100.))
   net=q+elecloss+chem+heat-loss
   return [net/C,heat,net,loss]
  sol=solve_ivp(rhs,[0,dur],y0,rtol=2e-9,atol=[1e-6,1e-3,1e-3,1e-3],max_step=dt,dense_output=True)
  ts=np.linspace(0,dur,int(dur/60)+1);ys=sol.sol(ts)
  energy_errors.append(float(abs(C*(ys[0,-1]-y0[0])-(ys[2,-1]-y0[2]))))
  offset=0 if mode=='space' else 4*3600
  for ti,T,E in zip(ts,ys[0],ys[1]):hist.append(dict(t_h=float((ti+offset)/3600),mode=mode,T_C=float(T-273.15),heater_energy_Wh=float(E/3600)))
  y0=sol.y[:,-1]
 Tvals=[x['T_C'] for x in hist]
 return dict(kind=result['kind'],G_ground_W_K=G,battery_heat_to_electric_ratio=chem_ratio,min_C=min(Tvals),max_C=max(Tvals),end_C=Tvals[-1],heater_Wh=y0[1]/3600,thermal_inertia_J_K=C,energy_balance_max_abs_J=max(energy_errors),within_0_40C=0<=min(Tvals) and max(Tvals)<=40,history=hist)

def main():
 results=[search(x) for x in ['rechargeable','primary']]
 thermal=[]
 for result in results:
  if 'capsule' not in result:continue
  cp=result['capsule'];A=cp['total_area_m2'];rad=c.CFG['MLI_effective_epsilon']*c.SIGMA*A
  q=cp['recovery_W']-.1+cp['recovery_W']*(1/.95-1)
  ratios=[0.] if result['kind']=='rechargeable' else [0.,45/55]
  cp['ground_conductance_requirements']=[]
  for ratio in ratios:
   hot=q+cp['recovery_W']/.95*ratio
   req=max((hot-rad*(UPPER**4-GROUND**4))/(UPPER-GROUND),0.)
   cp['ground_conductance_requirements'].append(dict(battery_heat_to_electric_ratio=ratio,minimum_nonradiative_G_W_K_for_40C_steady_limit=req,meaning='required interface, not achieved conductance.45/55 is JPL developmental-cell sensitivity, not LCF129 property'))
   for G in [.05,.1,.25,.5,1.,2.,5.]:
    tr=thermal_trace(result,G,ratio,300.);history=tr.pop('history')
    if G==.5:
     fn=f"capsule_{result['kind']}_thermal_ratio{ratio:.3f}_G0p5.csv"
     with (OUT/fn).open('w',encoding='utf-8-sig',newline='') as f:
      w=csv.DictWriter(f,fieldnames=list(history[0]));w.writeheader();w.writerows(history)
    thermal.append(tr)
  battery=cp['battery'];battery['active_max_current_per_string_A']=(cp['active_W']+cp['heater_active_W'])/.95/(battery.get('voltage_min_V',8*2.7)*battery['strings'])
  battery['unbudgeted_pulse_energy_headroom_Wh']=battery['usable_Wh']-battery['required_load_Wh']
 sensitivity=[]
 for life in YEARS:
  for ah in [12.,14.,16.]:
   global PRIMARY_LIFE,PRIMARY_CAPACITY
   PRIMARY_LIFE=life;PRIMARY_CAPACITY=ah
   refresult=results[1]
   if 'capsule' in refresult:
    bill=c.Bill('sensitivity');b=primary(refresult['capsule']['battery']['required_load_Wh'],bill,'B')
    sensitivity.append(dict(min_total_life_year=life,capacity_Ah=ah,strings=b['strings'],mass_kg=b['mass_kg'],usable_Wh=b['usable_Wh'],scope='capacity sensitivity,12/16Ah are not verified at new mission operating points; no geometry rerun'))
 PRIMARY_LIFE=LIFE;PRIMARY_CAPACITY=CELL_AH
 checks=[]
 for result in results:
  if 'capsule' not in result:continue
  cap=result['capsule'];b=cap['battery'];r1=thermal_trace(result,.5,0.,300.);r2=thermal_trace(result,.5,0.,150.)
  checks.extend([dict(name=result['kind']+'_mass_identity',pass_=abs(sum(x['allocated_kg'] for x in result['budget_rows'])+5-cap['loaded_mass_kg'])<1e-8),dict(name=result['kind']+'_energy_sufficient',pass_=b['usable_Wh']>=b['required_load_Wh']),dict(name=result['kind']+'_time_step',pass_=abs(r1['end_C']-r2['end_C'])<1e-4),dict(name=result['kind']+'_thermal_energy_balance',pass_=r1['energy_balance_max_abs_J']<.01),dict(name=result['kind']+'_all_pack_coordinates_present',pass_=cap['new_packing'] is not None)])
 pb=results[1]['capsule']['battery']
 checks.extend([dict(name='primary_EPS_narrower_input_limit',pass_=pb['voltage_min_V']>=14 and pb['voltage_max_V']<=32),dict(name='primary_cell_current_below_catalogue_max',pass_=pb['active_max_current_per_string_A']<4)])
 payload=dict(status='conditional comparison, no final choice or integrated spacecraft mass',sources=SOURCES,scope=dict(ground_cases_C=[15],cold_hot_ground_cases_run=False,autonomy_h=24.,minimum_total_life_years=YEARS,surface_wait_and_prelaunch_years=None,nominal_ground_effective_radiative_temperature_C=15.,floor_C=0.,upper_operating_reference_C=40.,entry_hot_soak_modeled=False,actual_G_and_local_temperatures_verified=False),results=results,thermal_scenarios=thermal,capacity_life_sensitivity=sensitivity,checks=checks)
 (OUT/'capsule_battery_comparison.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf-8')
 with (OUT/'capsule_battery_grid.csv').open('w',encoding='utf-8-sig',newline='') as f:
  rows=[row for x in results for row in x['grid']];w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 with (OUT/'capsule_ground_conductance_sensitivity.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(thermal[0]));w.writeheader();w.writerows(thermal)
 for x in results:
  cap=x.get('capsule',{});print(x['kind'], 'D',cap.get('D_m'),'loaded',cap.get('loaded_mass_kg'),'battery',cap.get('battery'),flush=True)
 print('checks',sum(x['pass_'] for x in checks),'/',len(checks),flush=True)
 if not all(x['pass_'] for x in checks):raise RuntimeError('Comparison numerical checks failed')
if __name__=='__main__':main()