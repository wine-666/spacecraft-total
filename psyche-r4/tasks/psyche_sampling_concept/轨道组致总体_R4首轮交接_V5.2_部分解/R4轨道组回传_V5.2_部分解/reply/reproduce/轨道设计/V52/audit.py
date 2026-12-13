from solve import *
import csv
def stamp(t):return (dt.datetime(2028,1,1)+dt.timedelta(days=float(t))).isoformat(timespec='milliseconds')
def arcs(z):
 t0,t1=z['T'];q=z['a'];h=(t1-t0)/q.shape[1];out=[]
 for i,u in enumerate(q.T):
  dur=h*np.clip(u[3],0,1)
  if dur<1e-5:dur=0
  if dur>h-1e-5:dur=h
  for l,v in [((h-dur)/2,np.zeros(3)),(dur,.15*u[:3]/norm(u[:3])),((h-dur)/2,np.zeros(3))]:
   if l<=0:continue
   t=out[-1][1] if out else t0
   if not norm(v) and out and not norm(out[-1][2]):out[-1][1]+=l
   else:out.append([t,t+l,v])
 return out
def audit(name,gmat=False):
 z=np.load(name+'.npz');out=arcs(z);init=z['x'][:,0].copy();rows=[];hist=[];burn=0;long=0;on=0;peak=0;gap=1e5;stress=1e5
 target=z['x'][:,-1].copy();target[:3]*=AU
 for n in [4,8]:
  f=prop(n);x=init.copy()
  for a,b,v in out:
   force=norm(v);u=np.r_[v,force];k=ceil(b-a);h=(b-a)/k
   if n==8:
    rows.append([1,a,b,*(x[:3]*AU),*x[3:6],x[6]*1000,*v,force,2.5,150,1800])
    if force:
     if not long:on+=1
     long+=b-a;peak=max(peak,long);burn+=b-a
    else:long=0
   for i in range(k+1):
    t=a+i*h
    if n==8:
     r=norm(x[:3]);e=np.array(earth(t)).flatten()[:3];gen=33480.6/r**2;hard=gen*.98**((t-z['T'][0])/365.25)*cos(radians(10))
     if force:gap=min(gap,gen-3045);stress=min(stress,hard-3045)
     hist.append([name,stamp(t),'Sun','J2000Ec',*x[:3]*AU,*x[3:6],r,norm(x[:3]-e/AU),*v,2500*bool(force),400+2500*bool(force),gen,x[6]*1000,'Xe',(init[6]-x[6])*1000,'start' if i==0 else 'end' if i==k else 'arc',hard])
    if i<k:x=np.array(f(x,u,h,1800)).flatten()
  x[:3]*=AU
  if n==4:old=x.copy()
 print(name,stamp(z['T'][0]),stamp(z['T'][1]),'fuel',(init[6]-x[6])*1000,'burn',burn,'starts',on,'long',peak,'power',gap,stress,'step',norm(x[:3]-old[:3]),'pos',norm(x[:3]-target[:3]),'vel',norm(x[3:6]-target[3:6])*1000,flush=True)
 with open(name+'.csv','w',newline='') as file:
  w=csv.writer(file);w.writerow('case epoch_tdb origin frame x_km y_km z_km vx_km_s vy_km_s vz_km_s r_sun_au r_earth_au tx_n ty_n tz_n p_engine_w p_bus_total_w p_gen_w mass_kg tank_id cum_used_kg event stress_w'.split());w.writerows(hist)
 if gmat:
  sys.path.insert(0,'../V4')
  from flight import cruise
  y=cruise(name,1,inputs=np.array(rows),area=100)[-1]
  print('GMAT',name,norm(y[:3]-target[:3]),norm(y[3:6]-target[3:6])*1e3,y[-1],flush=True)
if __name__=='__main__':
 for name in ['R20f900','M20f850','R20f850','R20f870','R100f900']:audit(name,'gmat' in sys.argv)

