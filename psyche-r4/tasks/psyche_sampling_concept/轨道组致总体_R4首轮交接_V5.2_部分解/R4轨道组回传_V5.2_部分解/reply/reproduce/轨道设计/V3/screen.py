import numpy as np,json,glob,datetime as dt
AU=149597870.7
mu=132712440041.27942
def states(name):
 s=json.load(open(glob.glob('../*/'+name+'_horizons.json')[0],encoding='utf8'))['result']
 return np.array([[float(x) for x in r.split(',')[2:8]] for r in s.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()])
E,M,P=map(states,['earth','mars','psyche'])
def norm(a):return np.linalg.norm(a,axis=-1)
def date(i):return str(dt.date(2028,1,1)+dt.timedelta(days=int(i)*5))
def lam(a,b,d):
 x,y=a[...,:3],b[...,:3]
 r,s=norm(x),norm(y)
 A=np.sign(np.cross(x,y)[...,2])*np.sqrt(r*s+(x*y).sum(-1))
 l,h=-6.,39.47
 for _ in range(39):
  z=(l+h)/2; w=np.sqrt(abs(z))
  C=np.where(z>0,1-np.cos(w),np.cosh(w)-1)/abs(z)
  S=np.where(z>0,w-np.sin(w),np.sinh(w)-w)/w**3
  Y=r+s+A*(z*S-1)/np.sqrt(C)
  t=(np.maximum(Y,0)/C)**1.5*S+A*np.sqrt(np.maximum(0,Y))
  ok=t<d*86400*np.sqrt(mu)
  l,h=np.where(ok,z,l),np.where(ok,h,z)
 g=A*np.sqrt(Y/mu)
 return (y-(1-Y/r)[...,None]*x)/g[...,None]-a[...,3:],((1-Y/s)[...,None]*y-x)/g[...,None]-b[...,3:]
def screen():
 out=[]
 for j in range(30,len(E)-65):
  i=np.arange(max(0,j-95),min(j-25,366))
  k=np.arange(j+65,min(j+200,len(E)))
  if not len(i):continue
  a,b=lam(E[i],M[j],(j-i)*5)
  c,d=lam(M[j],P[k],(k-j)*5)
  u,v=norm(b)[:,None],norm(c)
  ang=np.arccos(np.clip(b@c.T/u/v,-1,1))
  turn=2*np.arcsin(1/(1+3900*u*u/42828.38))
  err=np.hypot(u-v,u*np.maximum(ang-turn,0))
  score=norm(d)+err+2*np.maximum(norm(a)[:,None]-6.6,0)
  q,r=np.unravel_index(score.argmin(),score.shape)
  out.append([score[q,r],i[q],j,k[r],norm(a[q]),err[q,r],norm(d[r])])
 np.savetxt('grid.csv',out,delimiter=',',header='score,i,j,k,vinf,flyby_gap,match',comments='')
 chosen=[]
 for row in sorted(out):
  if all(abs(x-row[1])>35 for x in chosen):
   chosen.append(row[1]);print([round(float(x),3) for x in row],date(row[1]))
if __name__=='__main__':screen()
