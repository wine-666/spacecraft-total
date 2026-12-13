from base import *
pole=np.array([cos(radians(36))*cos(radians(-8)),sin(radians(36))*cos(radians(-8)),sin(radians(-8))])
T=4.196*3600;start=t1+60;end=np.load('ret800.npz')['T'][0]
def env(t):
 a=np.array(psy(t[None,:]))[:3].T;b=np.array(earth(t[None,:]))[:3].T-a
 return -a/norm(a)[:,None],b/norm(b)[:,None],33480.6/(norm(a)/AU)**2
days=np.arange(start,end,T/D)
sun,e,p=env(days);beta=np.arcsin(sun@pole)
print('range',np.degrees(beta).min(),np.degrees(beta).max(),len(days))
rows=[]
for lat in range(-80,81,5):
 l=radians(lat)
 light=T/pi*np.arccos(np.clip((sin(radians(15))-sin(l)*np.sin(beta))/(cos(l)*np.cos(beta)),-1,1))
 for f in [.4,.58]:
  balance=(light*(p*f-350)*.9-(T-light)*380/.95)/3600
  q=3500;idx=''
  for k,d in enumerate(balance):
   q=min(3500,q+(p[k]*f-350)*light[k]*.9/3600)-(T-light[k])*380/.95/3600
   if q<800:idx=stamp(days[k]);break
  rows.append([lat,f,light.min()/3600,balance.min(),idx])
  if lat in [-25,-10,0,10,20,30,45,60]:print(rows[-1])
write(dst/'wait_screen.csv','lat_deg,factor,min_light_h,worst_balance_wh,first_below_800_tdb',rows)
# representative southern operation, start at morning threshold
S,_,_=env(np.array([start]));s=S[0];p0=s-pole*(pole@s);p0/=norm(p0)
phi=radians(-25);a=-acos((sin(radians(15))-sin(phi)*(s@pole))/(cos(phi)*(p0@s)));u=p0*cos(a)+np.cross(pole,p0)*sin(a);v=np.cross(pole,u)
cycle=list(csv.DictReader(open(interface/'integrated_cycle.csv',encoding='utf-8-sig')))
assert abs(sum(float(c['bus_wh']) for c in cycle)*6-6814.65)<.01
secs=np.unique(np.r_[np.arange(-1800,40*T,60),[i*T+float(c['start_s']) for c in cycle for i in range(40)],[i*T+6300 for i in range(40)],40*T].round(4))
t=start+secs/D;S,E,G=env(t)
def body(b):
 a=secs*2*pi/T
 return np.column_stack([(b@u)*np.cos(a)+(b@v)*np.sin(a),(b@v)*np.cos(a)-(b@u)*np.sin(a),b@pole])
S,E=body(S),body(E)
idx=np.searchsorted(secs,np.arange(41)*T-.001)
def calc(rate,cap):
 res=[];q=cap;batches=0;sent=0
 for k in range(-1,40):
  lo=0 if k<0 else idx[k];hi=idx[k+1]
  for mode in (['anchor'] if k<0 else ['sample','idle'] if batches<6 else ['tx','idle']):
   trial=[];energy=q;data=sent
   for j in range(lo,hi):
    tm=secs[j]-k*T;dt=secs[j+1]-secs[j];se=S[j,0]*cos(phi)+S[j,2]*sin(phi);ee=E[j,0]*cos(phi)+E[j,2]*sin(phi);light=se>=sin(radians(15))-1e-10;vis=ee>=sin(radians(20))
    F=.4*light;P=350 if light else 380;act='idle'
    if mode=='anchor':P=450;F=0;act=mode
    elif mode=='sample' and tm<6299.999:
     c=next(c for c in cycle if float(c['end_s'])>tm+.0001)
     P=float(c['bus_w']);F=.15*light;act=c['event']
    elif mode=='tx' and vis and data<180:
     P=600;data=min(180,data+rate*dt/1000);act=mode
    gen=F*G[j];net=gen-P
    trial.append([case,'S25',stamp(t[j]),'body',*S[j],*E[j],degrees(asin(se)),degrees(asin(ee)),int(se<0),int(ee<0),'','',F,gen,P,energy,act])
    energy=min(3500,energy+dt/3600*net*(.9 if net>=0 else 1/.95))
    if energy<800:break
   if energy>=800:
    res+=trial;q=energy;sent=data;batches+=mode=='sample';break
  else:break
  if sent>=180:break
 print(rate,cap,batches,sent,(k+1)*4.196,min(r[-2] for r in res),q)
 if rate==14 and cap==2500:write(dst/'south_screen.csv',read(tp/'site_windows.csv').strip(),res)
for rate in [14,10]:
 for cap in [3500,2500]:calc(rate,cap)


