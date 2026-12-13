from base import *
from returnleg import patch,ri,GM
def rk(x,dt):
 def f(y):return np.r_[y[3:],-GM*y[:3]/norm(y[:3])**3]
 k=f(x);l=f(x+.5*dt*k);m=f(x+.5*dt*l);n=f(x+dt*m)
 return x+dt*(k+2*l+2*m+n)/6
def back(L):
 s=np.load('ret%d.npz'%L);t,spl=s['T'];x=s['x'][:,0].copy();f=prop(16)
 rows=[];M=249.32484132252532
 for a,b,u in arcs(s):
  k=ceil(b-a);dt=(b-a)/k
  for j in range(k+1):
   day=a+j*dt;r=norm(x[:3]);E=np.array(earth(day)).flatten();rs=norm(x[:3]*AU-E[:3]);P=500 if norm(u)>0 else 0
   rows.append([case,stamp(day),'Sun','J2000Ec',*x[:3]*AU,*x[3:6],r,rs/AU,*(u/5),P,P+150,334.806/r**2,x[6]*200,'returnXe',M-x[6]*200,'begin' if j==0 else 'end' if j==k else 'arc'])
   if j<k:x=np.array(f(x,np.r_[u,norm(u)],dt,1800)).flatten()
 X=np.array(patch(s['vi'])).flatten()
 err=norm(x[:3]*AU-E[:3]-X[:3]);used=M-x[6]*200
 area=max(i[16]*1.05/i[17] for i in rows);rmax=max(i[10] for i in rows)
 print(L,stamp(t),stamp(spl),used,err,area,rmax,used*1800*g0/.03/D,flush=True)
 if L!=800:return
 for i in rows:i[17]*=ceil(area)
 write(dst/'return_screen.csv',head,rows)
 # analytic patch with nominal approach geometry, no dispersion correction
 axis=X[3:]/norm(X[3:]);perp=X[:3]-axis*(axis@X[:3]);perp/=norm(perp)
 def arc(name,x,m,dt,N):
  seq=[]
  for j in range(N+1):
   if j%(60//dt)==0:
    day=spl+j*dt/D;sun=np.array(earth(day)).flatten()[:3]+x[:3]
    seq.append([case,stamp(day),'Earth','J2000Ec',*x,norm(sun)/AU,norm(x[:3])/AU,'','','','','','',m,'','','coast'])
   if j<N:x=rk(x,dt)
   if name=='carrier' and x[:3]@x[3:]>0:break
  if dt==30:
   seq[-1][-1]='entry' if name=='capsule' else 'last_sample'
   write(dst/(name+'_screen.csv'),head,seq)
  return [norm(x[:3])-6378.137,norm(x[3:]),degrees(asin(x[:3]@x[3:]/norm(x[:3])/norm(x[3:]))),*x]
 mc=x[6]*200-55
 burn=mc*(1-exp(-30/(320*g0)))
 print('release',X,'sep mass',mc,'burn',burn,'left',mc-burn-125,'entry time',utc(spl+2))
 for dt in (30,10):
  print(dt,'capsule',arc('capsule',X.copy(),55,dt,172800//dt))
  print(dt,'carrier',arc('carrier',X+np.r_[np.zeros(3),perp*.03],mc-burn,dt,190800//dt))
for L in [760,800,850]:back(L)

