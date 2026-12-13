"""5kg capsule component/packing study; reference TPS, not flight qualification."""
from pathlib import Path
import sys,json,math,csv
sys.dont_write_bytecode=True
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs'
REFERENCE=Path(r'D:\大四上\航天器总体设计\独立返回器设计\联立修正设计_20261213\inputs\reference_snapshot')
sys.path.insert(0,str(REFERENCE/'src'));import integrated_budget as old
POWER_STRATEGY=None
BATTERY_STRATEGY=None
G0=old.G0;SIGMA=old.SIGMA;AL=old.AL;EAL=old.EAL;NU=old.NU;ALLOW=old.ALLOW
Bill=old.Bill;frame=old.frame;plate=old.plate;harness=old.harness;battery=old.battery
CFG=old.CFG.copy();SAMPLE=5.
# Original capsule24h, materials, 5/20%growth and reference components retained.
MU=3.98600435507e14;RE=6371000.
VE=max(x['entry_speed_patched_reference_m_s'] for x in json.loads((OUT/'EP_reference_summary.json').read_text('utf-8')))

def container(bulk_density,load_g):
    # H/D=1 is an exposed geometric candidate; dimensions follow volume requirement.
    # Conservative interpretation: 30% of total internal volume stays empty.
    V=SAMPLE/bulk_density/(1-.30);D=(4*V/math.pi)**(1/3);h=D;r=D/2
    E=68.9e9;nu=.33;allow=276e6/2;p=101325
    # External pressure is the governing cylinder check on empty pre-launch container.
    # Ideal long-cylinder formula: imperfections, joints and material qualification remain open.
    tb=D*(2*p*(1-nu**2)/(2*E))**(1/3)
    ti=p*r/allow
    ts=(SAMPLE*load_g*G0)/(2*math.pi*r*allow)
    tw=math.ceil(max(tb,ti,ts,.001)*10000)/10000
    tl=math.ceil(max(.001,r*math.sqrt(1.24*p/allow))*10000)/10000
    shell=2700*(2*math.pi*r*h*tw+2*math.pi*r*r*tl)
    flange=2700*2*math.pi*((r+.012)**2-r*r)*.004
    bolts=8*(math.pi*.004**2/4*.020+math.pi*.007**2/4*.004)*8000
    seal=2*2*math.pi*r*math.pi*.002**2/4*1800
    return dict(bulk_density_kg_m3=bulk_density,internal_volume_m3=V,material_bulk_volume_m3=SAMPLE/bulk_density,empty_internal_volume_fraction=.30,D_m=D,H_m=h,wall_m=tw,lid_m=tl,shell_kg=shell,flange_kg=flange,bolts_kg=bolts,seals_kg=seal,nominal_kg=shell+flange+bolts+seal,growth_kg=.2*(shell+flange+bolts+seal),load_g=load_g)

def atmosphere(h):
    # US76 hydrostatic layers through 84.852 km geopotential. Above 86 km a
    # disclosed log-linear surrogate between US76 endpoint densities, not US76 full thermosphere.
    h=max(float(h),0.);z=RE*h/(RE+h); T=288.15;p=101325.;R=287.05287
    heights=[0,11000,20000,32000,47000,51000,71000,84852]
    lapse=[-.0065,0,.001,.0028,0,-.0028,-.002]
    if h>=86000:return math.exp(np.interp(h,[86000,120000],[math.log(6.95788e-6),math.log(2.222e-8)]))
    for k,L in enumerate(lapse):
        dz=max(0,min(z,heights[k+1])-heights[k]);Tn=T+L*dz
        p*=math.exp(-G0*dz/R/T) if L==0 else (Tn/T)**(-G0/R/L)
        T=Tn
        if z<=heights[k+1]:break
    return p/(R*T)

def entry(mass,D,gamma_deg,step=1.):
    # Nonrotating spherical Earth, zero lift, constant Cd from published reference ballistic coefficient.
    CD=41.5/(52.6*math.pi*.406**2); A=math.pi*D**2/4;rn=.28125*D
    def rhs(t,y):
        h,v,g,Q=y;r=RE+h;rho=atmosphere(h)
        drag=.5*rho*v*v*CD*A/mass
        return [v*math.sin(g),-drag-MU/r**2*math.sin(g),(v/r-MU/(v*r*r))*math.cos(g),1.7415e-4*math.sqrt(rho/rn)*v**3]
    def end(t,y):return y[0]-4000
    end.terminal=True;end.direction=-1
    def skip(t,y):return y[0]-125000
    skip.terminal=True;skip.direction=1
    sol=solve_ivp(rhs,[0,2500],[120000,VE,math.radians(gamma_deg),0],rtol=1e-8,atol=[.001,1e-5,1e-10,.1],max_step=step,events=[end,skip],dense_output=True)
    t=np.linspace(0,sol.t[-1],max(800,int(sol.t[-1]*4)));h,v,g,Q=sol.sol(t)
    rho=np.array([atmosphere(x) for x in h]);dyn=.5*rho*v*v;decel=dyn*CD*A/mass/G0;heat=1.7415e-4*np.sqrt(rho/rn)*v**3
    result=dict(mass_kg=mass,D_m=D,gamma_deg=gamma_deg,Cd=CD,beta_kg_m2=mass/(CD*A),entry_speed_m_s=VE,peak_deceleration_g=float(max(decel)),peak_dynamic_pressure_Pa=float(max(dyn)),peak_convective_heat_W_cm2=float(max(heat)/1e4),integrated_convective_heat_kJ_cm2=float(Q[-1]/1e7),end_time_s=float(t[-1]),end_h_m=float(h[-1]),end_speed_m_s=float(v[-1]),status='reached_4km' if len(sol.t_events[0]) else 'skip_or_timeout')
    result['reference_convective_envelope_only']=(result['peak_convective_heat_W_cm2']<=1200 and result['integrated_convective_heat_kJ_cm2']<=36.5 and result['peak_dynamic_pressure_Pa']<=.5*101325)
    data=[dict(t_s=float(ti),altitude_m=float(hi),speed_m_s=float(vi),gamma_deg=float(math.degrees(gi)),dynamic_pressure_Pa=float(qi),convective_heat_W_cm2=float(qh/1e4),integrated_heat_kJ_cm2=float(qe/1e7),deceleration_g=float(ai)) for ti,hi,vi,gi,qi,qh,qe,ai in zip(t,h,v,g,dyn,heat,Q,decel)]
    return result,data

def capsule(D,load_g=60.,heat_scale=1.):
    b=Bill('再入舱');can=container(CFG['sample_bulk_density_kg_m3'],load_g)
    fore=.619*(D/.812)**2;r=D/2;ra=.5207*r;ha=(r-ra)/math.tan(math.pi/6)
    aft=math.pi*(r+ra)*math.hypot(ha,r-ra)+math.pi*ra**2;area=fore+aft
    b.add('R01','Sealed sample container, integral flanges/bolts/seals',can['nominal_kg'],'custom','D: volume, pressure, ideal external-pressure buckling, lid bending','aluminium','5kg LOADED CAPACITY; container candidate does not include sample or mounts')
    b.add('R03','PICA front heatshield reference layer',fore*CFG['capsule_reference_front_thickness_m']*CFG['capsule_front_density_kg_m3'],'custom','B+C+D: heritage thickness x own area x material density','front_tps','Reference-based mass only; radiation/ablation/bondline not qualified')
    b.add('R04','SLA561V back thermal reference layer',aft*CFG['capsule_reference_back_thickness_m']*CFG['capsule_back_density_kg_m3'],'custom','B+C+D: heritage back thickness x own area x density','back_tps','No new afterbody CFD or material response solution')
    b.add('R04b','TPS bond adhesive film',area*CFG['adhesive_areal_kg_m2'],'catalog','B+D: HT424 0.660kg/m2 film x bond area','adhesive','Actual bond system/material compatibility and cure remain open')
    b.add('R07a','Independent controller',.95,'catalog','B: GR712RC reference','obc','LEO reference is not deep-space or reentry qualification')
    b.add('R07b','Independent IMU',.055,'catalog','B: STIM300 reference','gnc','Actual radiation and vibration capability not verified')
    b.add('R07c','Barometric trigger transducer',.23,'custom','B: same-function mission component reference','prop_components','Not a selected final pressure-range part')
    b.add('R07d','UHF recovery beacon',.195,'catalog','B: current EnduroSat mass195g','beacon','Reference8W Tx ELECTRICAL,1.2W idle')
    b.add('R08b','Capsule power switching/conversion',.140,'catalog','B: E28-200 reference','eps','Selected voltage partition is conceptual, qualification open')
    b.add('R09','Parachute package reference component',CFG['parachute_reference_kg'],'custom','B: historical Stardust mission-plan SRC parachute budget','chute','Not actual measured flight mass; no re-sized canopy or opening dynamics qualification')
    b.add('R10','Two release actuators',2*.030,'catalog','B: TiNi P5 pin puller x2','pin','Conservative added actuators may overlap historical chute-package scope',2)
    b.add('R12','Capsule harness/connectors',harness(9,D*.65),'custom','C+D: nine device routes, copper/PTFE/shell/contact geometric volumes','','Device pinout/gauge/thermal-entry routing still preliminary')
    # Two passive UHF quarter-wave elements, stems and feed support by geometry.
    rod=2*(299792458/435e6/4)*math.pi*.001**2/4*8960
    mounts=2*(.025*.025*.003*AL)+2*D*.018
    b.add('R07e','UHF antenna elements/mounts/feed',rod+mounts,'custom','D: quarter wavelength copper rods + aluminium mounts + reference feed mass','','No Earth-location receiver service or antenna-pattern validation')
    # Independent electronics remain active4h; after descent IMU/barometer off,
    # OBC and EPS remain continuously on; beacon is Rx plus1s/min Tx.
    active=4.8+2+.9+8+2.5
    recover=4.8+2.5+1.2+(8-1.2)*CFG['beacon_tx_fraction']
    # Battery minimum discharge0C; use20C lumped regulated interior reference for sizing.
    cold=CFG['MLI_effective_epsilon']*SIGMA*area*293.15**4*heat_scale
    hactive=max(cold-(active-2.),0);hrecover=max(cold-(recover-.1),0)
    E=(active+hactive)*CFG['capsule_active_h']+(recover+hrecover)*CFG['capsule_recovery_h']
    power_detail=None
    if POWER_STRATEGY is not None:
        power_detail=POWER_STRATEGY(area,active,recover)
        cold=power_detail['space_loss_at_floor_W'];hactive=power_detail['space_heater_upper_W'];hrecover=power_detail['ground_heater_W'];E=power_detail['load_energy_upper_Wh']
    bat=(BATTERY_STRATEGY or battery)(E,b,'R08a')
    # Blankets/thermal strips distinct from ablation layers. Cruise protective covers stay attached.
    b.add('R04c','Cruise/interior MLI blanket',area*CFG['MLI_areal_kg_m2'],'custom','B+D: reference areal mass x own area','mli','MLI location/entry compatibility and thermal bridges remain open')
    heater_area=max(hactive,hrecover)/CFG['heater_surface_loading_W_m2']
    b.add('R08c','Heater foil and film',max(heater_area,.002)*(.000125*1420+.000025*8400),'custom','C+D: heat-loss power -> heater area -> foil/film geometry','','Film thickness/material densities are fabrication reference assumptions')
    b.add('X01c','Service/capsule cup-cone, capsule side',3*.450,'catalog','B: NEA9103CC flyaway side x3','separation','Service side owns other0.930kg each',3)
    # Iterate mass-dependent structural components independently of propellant sizing.
    inner_est=b.total()+SAMPLE
    for it in range(30):
        F=inner_est*load_g*G0
        fr=frame(F,.60*D,6)
        internal=fr[0]+2*math.pi*.35*D*fr[3]*AL
        samplemount=frame((can['nominal_kg']*1.2+SAMPLE)*load_g*G0,.10,3)[0]
        # Curved shell membrane and ideal spherical buckling, knockdown0.2 for screening.
        # This is not a flat-plate replacement and does not prove sphere-cone global stability.
        p_ref=50000.;rn=.28125*D
        tmem=p_ref*rn/(2*ALLOW)
        tbuck=rn*math.sqrt(p_ref*2/(.2*2*EAL/math.sqrt(3*(1-NU**2))))
        tskin=math.ceil(max(.001,tmem,tbuck)*10000)/10000
        skin=area*tskin*AL
        baseA=math.pi*(.23*D)**2;deck_t=plate(F/max(baseA,1e-3),.18,.18/200)
        deck=baseA*deck_t*AL
        flange=2*math.pi*.35*D*(.012*.004)*AL
        bolts=24*(math.pi*.005**2/4*.025+math.pi*.009**2/4*.004)*8000
        # Landing energy absorber: reference crush plateau; face plates/skids separately counted.
        Eland=.5*inner_est*5**2;stress=130*6894.757293;V=Eland/(stress*.70)
        crush=V*49.66;foot=inner_est*50*G0/stress
        face=2*foot*.001*AL
        skids=frame(inner_est*50*G0,.08,3)[0]
        structural=[('R02','Sample brackets',samplemount,'D: three short members, sample+container load'),('R05','Curved heatshield/backing skins',skin,'D: curved-shell membrane + ideal buckling screening, minimum1mm'),('R06','Six-spoke frame, deck, flange, bolts',internal+deck+flange+bolts,'D: stress/Euler/local buckling; deck bending and explicit fasteners'),('R11','Landing crush core, face plates and skids',crush+face+skids,'D: impact energy/crush plateau,70%stroke,50g controlled-crush reference')]
        mass_new=b.total()+SAMPLE+1.2*sum(x[2] for x in structural)
        if abs(mass_new-inner_est)/mass_new<1e-5:break
        inner_est=.5*(inner_est+mass_new)
    for id,name,m,method in structural:b.add(id,name,m,'custom',method,'buffer' if id=='R11' else 'aluminium','Joint eccentricity/thermal material limits/impact peak not fully modeled')
    loaded=b.total()+SAMPLE
    # Capacity derives from reported reference parachute performance; do not scale mass down.
    cdch=2*50*G0/(atmosphere(1288)*4.5**2*(math.pi*7.3**2/4))
    dneed=math.sqrt(8*loaded*G0/(math.pi*atmosphere(1288)*cdch*25))
    # Conservative central cylindrical bay at minimum rear cross-section, stacked items.
    bayD=.5207*D-.04;bayH=.40*D;bayA=math.pi*max(bayD,0)**2/4
    stack=can['H_m']+.030+.020+(bat['volume_m3']+CFG['parachute_reference_kg']/CFG['chute_pack_density_kg_m3'])/max(bayA,1e-6)
    fit=bayD>=math.hypot(.215,.175)+.02 and stack<=bayH
    return b,dict(power_detail=power_detail,D_m=D,overall_height_reference_m=.674*D,fore_area_m2=fore,aft_area_m2=aft,total_area_m2=area,loaded_mass_kg=loaded,container=can,battery=bat,active_W=active,recovery_W=recover,cold_loss_W=cold,heater_active_W=hactive,heater_recovery_W=hrecover,structure_g=load_g,skin_m=tskin,main_parachute_required_D_m=dneed,main_parachute_reference_D_m=7.3,equivalent_parachute_Cd=cdch,bay_D_m=bayD,bay_H_m=bayH,stack_proxy_m=stack,envelope_proxy_pass=fit,posture='released with inherited spin; actual spin stability/attitude not solved')


def packing(cap,chute_mass):
 R=cap['bay_D_m']/2;H=cap['bay_H_m'];can=cap['container'];cr=can['D_m']/2+.012;ch=can['H_m']+.008
 VB=cap['battery']['volume_m3'];VP=chute_mass/CFG['chute_pack_density_kg_m3'];best=None
 for w in np.arange(.16,2*R,.02):
  for L in np.arange(.18,2*R,.02):
   hp=VP/(w*L)
   if hp+.060>H:continue
   for xc in np.arange(-R/2,-.019,.01):
    if math.hypot(abs(xc)+w/2,L/2)>R:continue
    xright=xc+w/2+.010
    canx=max(xright+cr,cr)
    if canx+cr>R:continue
    for bw,bl in [(.15,.25),(.175,.215),(.20,.20),(.15,.275),(.175,.25)]:
     bx=max(xright+bw/2,canx)
     if math.hypot(bx+bw/2,bl/2)>R:continue
     hb=VB/(bw*bl)
     if ch+.020+hb>H:continue
     result=dict(chute_box_m=[float(w),float(L),float(hp)],chute_center_m=[float(xc),0,float(hp/2)],container_center_m=[float(canx),0,float(ch/2)],container_outer_radius_m=cr,battery_box_m=[bw,bl,hb],battery_center_m=[float(bx),0,ch+.020+hb/2],OBC_reference_box_m=[.215,.175,.040],OBC_center_m=[float(xc),0,hp+.020+.020],model='volumetric custom battery/soft chute pack, rigid container; reference OBC; harness/thermal openings and detailed cell/manufacturing layout pending')
     score=max(hp+.060,ch+.020+hb)
     if best is None or score<best[0]:best=(score,result)
 return None if best is None else best[1]

def evaluate(D):
 old.CFG.update(CFG);chute=4.194
 for k in range(20):
  CFG['parachute_reference_kg']=chute
  b,c=capsule(float(D),60.)
  # Retain entire historical package at minimum. Additional area-scaled budget is a
  # disclosed heritage analogy, not a new canopy/line qualification or mass saving.
  new=4.194*max(1.,(c['main_parachute_required_D_m']/7.3)**2)
  if abs(new-chute)<1e-5:break
  chute=.5*(chute+new)
 env=[entry(c['loaded_mass_kg'],D,g,2.)[0] for g in [-6.,-8.2,-10.]]
 loads=math.ceil(max(50.,max(e['peak_deceleration_g'] for e in env)))
 b,c=capsule(float(D),loads);pk=packing(c,chute)
 thermal=all(e['status']=='reached_4km' and e['peak_convective_heat_W_cm2']*1.2<=1200 and e['integrated_convective_heat_kJ_cm2']*1.2<=36.5 and e['peak_dynamic_pressure_Pa']<=.5*101325 for e in env)
 c.update(new_sample_kg=5.,parachute_mass_budget_kg=chute,new_packing=pk,entry_reference_velocity_m_s=VE,thermal_reference_screen=thermal,status='reference component/packing candidate, not flight-qualified entry design')
 return b,c,env

def main():
 rows=[];good=[]
 for D in np.arange(.85,1.401,.01):
  b,c,e=evaluate(float(D));fit=c['new_packing'] is not None
  rows.append(dict(D_m=float(D),height_m=c['overall_height_reference_m'],loaded_kg=c['loaded_mass_kg'],dry_kg=b.total(),packing=fit,thermal_reference=c['thermal_reference_screen'],can_volume_L=c['container']['internal_volume_m3']*1000,chute_D_m=c['main_parachute_required_D_m'],chute_budget_kg=c['parachute_mass_budget_kg']))
  if fit and c['thermal_reference_screen']:good.append((b.total(),b,c,e))
 with (OUT/'capsule5_candidates.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 if not good:raise RuntimeError('No5kg capsule in evaluated geometry/packing range; cannot force target55kg')
 _,b,c,e=min(good,key=lambda x:x[0]);x=dict(capsule=c,rows=b.rows,entry_cases=e,source='Old approved component methods with explicit5kg change and new physical packing search; TPS and chute heritage assumptions remain conditional.')
 (OUT/'capsule5_reference.json').write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
 print(json.dumps(c,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
