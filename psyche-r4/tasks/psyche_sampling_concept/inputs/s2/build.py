from pathlib import Path
import cadquery as q,numpy as np,csv,yaml
from itertools import combinations
D=Path(__file__).resolve().parent
def table(f,head,rows):
 with (D/f).open('w',encoding='utf-8-sig',newline='') as h:
  w=csv.writer(h);w.writerow(head.split());w.writerows(rows)
def box(x,y,z,a,b,c):return q.Workplane().box(a,b,c).translate((x,y,z)).val()
def cyl(x,y,z,r,l,axis=(0,0,1)):return q.Solid.makeCylinder(r,l,q.Vector(x,y,z),q.Vector(*axis))
def save(f,l):
 s=q.Compound.makeCompound(l);s.exportStep(str(D/(f+'.step')))
 t=q.importers.importStep(str(D/(f+'.step'))).val()
 assert t.isValid()
 b=t.BoundingBox();print(f,len(t.Solids()),b.xlen,b.ylen,b.zlen)
def model(f,x,y,z):
 a={}
 def add(k,s):a[k]=s
 for i in [-1,1]:
  s=box(0,i*435,-15,880,50,30)
  for j in [-1,1]:s=s.cut(cyl(j*395,i*435,-31,5.5,32))
  add('beam'+str(i),s)
  add('side'+str(i),box(i*425,0,-15,30,820,30))
  add('track'+str(i),box([-365,117][(i+1)//2],0,-45,26,820,30))
  add('bridge'+str(i),box(-124,y+i*37,-75,560,22,30))
  add('plug'+str(i),cyl(i*100,390,-15,10,20,(0,1,0)))
 add('slide',box(x+68,y,-100,92,100,20))
 for i in range(3):
  h=84-i*17
  add('mast'+str(i),box(x+68,y,-249+i*(-z-470)*(-.5),h,h,278).cut(box(x+68,y,-249+i*(z+470)*.5,h-7,h-7,280)))
 add('bucket',box(x+68,y,z+41,136,120,82).cut(box(x+68,y,z+33,138,100,60)))
 for i in [0,132]:add('gate'+str(i),box(x+i+2,y,z+33,4,99,59))
 add('feed',box(243,0,-410,114,132,120).cut(box(243,0,-437,116,100,60)))
 add('screen',box(322,0,-410,44,132,120))
 add('drum',cyl(386,-48,-422,40,96,(0,1,0)))
 for j in [-1,1]:
  add('shaft'+str(j),cyl(386,48 if j==1 else -90,-422,9,42,(0,1,0)))
  add('bearing'+str(j),box(386,80*j,-226,40,20,392).cut(cyl(386,80*j-12,-422,10,24,(0,1,0))))
  add('duct'+str(j),box(386,j*105,-350,50,30,80))
 for k,u,v,w,b,c in [('tail',265,0,360,270,0),('product',-205,0,100,125,0)]:
  add(k,box(310,u,-30-(w+20)/2,220 if k=='tail' else 180,b+20,w+20).cut(box(310,u,-30-(w+20)/2,200 if k=='tail' else 160,b,w)))
 add('drive',box(287,-350,-105,206,100,150))
 add('dock',box(243,0,-190,110,120,320))
 add('port',cyl(310,-205,-30,34,30))
 add('controller',box(310,-305,-307,180,160,140))
 add('splitter',box(386,0,-337,60,180,70).cut(box(386,80,-337,41,21,72)).cut(box(386,-80,-337,41,21,72)))
 add('product_link',box(386,-129,-350,50,18,80))
 add('lift',box(386,-176,-237.5,26,76,175))
 add('support',box(322,0,-190,44,100,320))
 add('deck',box(277,0,-24,266,820,12).cut(cyl(310,-205,-31,35,14)))
 for k,v in combinations(a,2):
  p,r=a[k],a[v]
  if p.distance(r)<1e-6 and p.intersect(r).Volume()>1e-4: raise ValueError((k,v))
 save(f,list(a.values()))
model('stowed',50,0,-470)
model('working',-400,-250,-850)
save('sweep',[box(-107,0,-470,586,620,760),box(-124,0,-75,560,596,30),box(386,0,-422,80,96,80)])


parts=[
('主框及安装座',10,0,0,-15),('XY桥架和电机',10,-124,0,-65),('升降驱动和套筒',9,118,0,-245),('铲斗及闸板',4,118,0,-429),('缓冲推板与罩',5,243,0,-300),('分级给料',4,322,0,-360),('磁鼓及屏蔽',7,386,0,-390),('分流与输送',5,386,-20,-300),('尾仓与压板',6,310,265,-220),('精仓及交接阀',4,310,-205,-80),('控制与传感',5,310,-305,-307),('电源线束',4,287,-350,-105),('锁紧防尘热控',5,0,0,-110)]
table('mass.csv','分项 kg X_mm Y_mm Z_mm',parts)
def inertia(p):
 m=np.array([a[1] for a in p]);r=np.array([a[2:] for a in p]);g=m@r/m.sum()
 I=sum(w*(v@v*np.eye(3)-np.outer(v,v)) for w,v in zip(m,(r-g)/1000))
 return g.round(3).tolist(),I.round(4).tolist()
g,I=inertia(parts)
print(g,I)
m=sum(a[1] for a in parts)
modes=[('自检解锁',300,130),('取料与分选',478,365),('瞬态含启动',2,720),('清料核量',600,260),('隔离待转',180,100),('装舱',780,85),('关阀确认',120,65)]
rows=[];t=0
for i in [0]+[1,2]*9+[3,4,5,6]:
 n,d,w=modes[i];rows.append([n,t,t+d,w,w+350,d*w/3600]);t+=d
assert t==6300
e=sum(r[-1] for r in rows[:-2]);print(e)
table('power.csv','事件 起始秒 结束秒 载荷W 整器W 载荷Wh',rows)
cases=[];picks=[]
for j in range(54):
 y=-250+100*((j//3)%6);z=-810-20*(j//18)
 x=50-150*(j%3)
 picks.append([j//9+1,j%9+1,x,x-150,y,z,300+j%9*480])
 for n,F,d in [('normal',[10,0,15],30),('jam',[30,0,35],.2)]:
  for u in (x,x-150):
   M=np.cross(np.array([u,y,z])/1000,F)
   cases.append([j+1,n,d,u,y,z,*F,*M.round(4).tolist()])
table('cuts.csv','轮 铲 X起 X止 Y Z 窗口起秒',picks)
table('loads.csv','铲序 工况 持续秒 X_mm Y_mm Z_mm Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm',cases)
def peak(n):return max((r for r in cases if r[1]==n),key=lambda r:np.linalg.norm(r[-3:]))
a,b=peak('normal'),peak('jam');print(a,b)
r=dict(interface_version='v1',provider_revision='S2-concept',attachments=dict(stowed_step='stowed.step',deployed_and_swept_volume_step=['working.step','sweep.step'],mounting_and_connector_drawing='mount.svg',load_time_history_and_cases='loads.csv',power_time_history_and_modes='power.csv'),
mechanical=dict(local_to_spacecraft_transform='R=I, t=[0,0,-1300] mm',mass_including_drive_and_collection_hardware_kg=m,included_items=[p[0] for p in parts],center_of_mass_mm=g,inertia_tensor_kg_m2=I,stowed_envelope_xyz_mm=[880,920,470],work_envelope_xyz_mm=[880,920,850],force_moment_reference_point_mm=[0,0,0],nominal_force_xyz_n=a[6:9],nominal_moment_xyz_nm=a[-3:],adverse_force_xyz_n=b[6:9],adverse_moment_xyz_nm=b[-3:],mass_basis='stowed dry lumped estimate; local CG inertia'),
power_and_timing=dict(supply_voltage_and_protection='28 V proposed, current limit and isolation',peak_power_w=720,peak_duration_s=2,cycle_energy_wh=round(e,4),cycle_duration_h=1.5,standby_power_w=0,transfer_payload_power_w=85,transfer_duration_h=.25),
sample_and_data=dict(collected_per_nominal_cycle_kg=1,demonstrated_container_capacity_kg=None,design_capacity_kg=2,retained_fraction_after_transfer=.9,storage_and_loading_sequence='设计说明.md §3',data_volume_mbit_per_batch=180,telemetry_protocol_and_failure_flags='CAN-FD proposed; JAM, LEAK, LOW_GRADE, FULL, TIMEOUT'))
(D/'sampling_response.yaml').write_text(yaml.safe_dump(r,allow_unicode=True,sort_keys=False),encoding='utf8')
mats=[]
for i in range(1,7):
 f=4.05*i; c=f*.25*.75/.7;s=min(5,.9*i);w=f-s
 mats.append([i,f,c,s,w,w/1.125,m+f])
assert w<19.44*1.125 and m<=85 and e<=600
table('material.csv','轮 累计原矿kg 理论精矿kg 累计装舱kg 留置kg 需求仓容L 含已装样总增载及设备kg',np.round(mats,4))

