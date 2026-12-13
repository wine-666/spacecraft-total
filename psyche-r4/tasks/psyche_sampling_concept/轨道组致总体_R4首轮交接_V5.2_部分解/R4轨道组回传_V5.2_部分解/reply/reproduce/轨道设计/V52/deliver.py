from base import *
check()
def tab(name):return np.loadtxt(name+'.txt')
c=np.loadtxt('dailycontrol.csv',delimiter=',');d=tab('daily');ee=tab('earth_track');rows=[];angles=[]
def add(t,x,v,evt,dist=None):
 r=norm(x[:3])/AU;E=np.array(earth(t)).flatten()[:3]-x[:3];P=2500 if norm(v) else 0
 rows.append([case,stamp(t),'Sun','J2000Ec',*x[:6],r,norm(E)/AU if dist is None else dist,*v,P,400+P,33480.6/r**2,x[6],'Xe',mass-x[6],evt])
 def angle(a,b):return degrees(acos(np.clip(a@b/norm(a)/norm(b),-1,1)))
 angles.append([stamp(t),*(-x[:3]/norm(x[:3])),angle(-x[:3],E),angle(v,E) if P else '',angle(-x[:3],v) if P else '',rows[-1][17]*.98**((t-t0)/365.25)*cos(pi/18)])
for i,x in enumerate(ee):add(t0+round((x[0]-ee[0,0])*D)/D,x[1:8],np.zeros(3),'separation' if i==0 else 'escape',norm(x[8:11])/AU)
for i,a in enumerate(c):
 for j in [0,1]:add(a[1+j],d[i+j,1:],a[10:13],['begin','end'][j])
write(dst/'outbound.csv',head,rows)
write(dst/'attitude.csv','tdb,nx,ny,nz,sun_earth_deg,thrust_earth_deg,sun_thrust_deg,stress_w',angles)
on=(c[:,13]>.1);burn=sum((c[:,2]-c[:,1])*on)*D;used=mass-d[-1,7];assert abs(used-burn*.15/(1800*g0))<.001
minimum=min(r[17] for r in rows if r[15]);stress=min(a[-1] for r,a in zip(rows,angles) if r[15]);peak=max(r[10] for r in rows)
print(t0,utc(t0),stamp(t1),used,530.336021-used,burn/D,burn/D/10,minimum,stress,peak)
print('off',[(round(a-t0,4),round(b-a,5)) for a,b,v in arcs(z) if norm(v)==0])
print('DLA',degrees(asin((.39777716*z['launch'][1]+.91748206*z['launch'][2])/norm(z['launch']))))
def save(file,y):
 (dst/file).write_text(yaml.safe_dump(y,allow_unicode=True,sort_keys=False),encoding='utf-8')
s=yaml.safe_load(read(tp/'supplement.yaml'));s['case_id']=case
assert hashlib.sha256((interface/'orbit_inputs.yaml').read_bytes()).hexdigest()==s['orbit_inputs_sha256']
s['departure'].update(separation_mass_kg=mass,xenon_loaded_kg=545.336021,xenon_reserve_kg=15,near_surface_chemical_loaded_kg=20,engine_on_time_s=float(burn),minimum_generation_while_thrusting_w=float(minimum),separation_tdb=stamp(t0),rendezvous_tdb=stamp(t1),separation_utc=utc(t0))
s['files']={k:v if k=='phase_budget' else None for k,v in s['files'].items()};save('supplement.yaml',s)
y=yaml.safe_load(read(tp/'orbit_response.yaml'));y.update(provider_revision='R4 '+case+' V5.2 partial',model_and_ephemeris='GMAT R2026a + JPL Horizons. See notes.md',time_scale_and_epoch='TDB, '+stamp(t0),position_frame_and_origin='Sun MJ2000Ec')
y['attachments'].update(earth_sun_and_site_window_file=None,return_trajectory_file=None)
y['outbound'].update(c3_km2_s2=43.16,duration_days=1000,cruise_consumption_excluding_reserve_kg=float(used),recommended_reserve_kg=15,thrust_n=.15,specific_impulse_s=1800,full_thrust_electrical_w=2500,peak_sun_distance_au=float(peak),arrival_state_km_and_km_s=d[-1,1:7].tolist())
y['site_and_approach']['propellant_allocation_kg']=20
save('orbit_response.yaml',y)
write(dst/'phase_budget.csv',read(tp/'phase_budget.csv').strip(),[[case,'common','stack','outbound',stamp(t0),stamp(t1),mass,d[-1,7],0,0,'Xe',used,545.336021-used,15,'',1800*g0*log(mass/d[-1,7]),burn,burn/(1000*D),2900,'','post-rendezvous not closed']])
sol=[[case,'R20','direct',utc(t0),1000,'partial',0,case,'捕获和整器下降未闭合','椭圆下降对照缺74.66 kg','GMAT 10万km交接，单点非窗口。后续不得按实飞处理']]
for L in [850,1000,1200]:
 for cap in [43,50,60]:
  tag=f'd{L}_{cap}';a=np.load(tag+'.npz');xe=mass-a['x'][6,-1]*1000
  sol.append([tag,'R20','direct',utc(a['T'][0]),L,'infeasible' if xe>530.336021 else 'partial',0,'','去程氙超限' if xe>530.336021 else '未核多体与着陆',f'氙余 {530.336021-xe:.3f} kg',f'日心筛选 5000km，C3={norm(a["launch"])**2:.3f}，耗氙{xe:.3f} kg，开机{100*xe*1800*g0/.15/D/L:.3f}%'])
for i in list(csv.reader(open(dst/'mars_screen.csv',encoding='utf-8-sig')))[1:]:
 sol.append(['mars'+i[1],'R20','Mars_gravity_assist',i[2],i[1],'partial',0,'','低推力未收敛',f'拼接参考失配{float(i[5]):.2f} km/s','网格筛查，不能认定不可行'])
for i in list(csv.reader(open(dst/'window_scan.csv',encoding='utf-8-sig')))[1:]:
 sol.append(['day'+i[0][:10].replace('-',''),'R20','direct',i[0],1000,'partial' if float(i[2])>=0 else 'infeasible',0,'','单日氙筛选',f'氙余{float(i[2]):.3f} kg','60段日心候选，不代表连续窗口'])
write(reply/'solutions.csv',read(src/'reply/solutions.csv').strip(),sol)


