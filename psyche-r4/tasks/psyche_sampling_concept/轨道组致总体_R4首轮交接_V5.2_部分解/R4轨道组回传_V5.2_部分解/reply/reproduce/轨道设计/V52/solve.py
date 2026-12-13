import sys,os
sys.path.insert(0,'../V3')
from reg import *
from pathlib import Path
from math import *
def seeds(L):
 i=np.arange(366);v,w=lam(E[i],P[i+L//5],L)
 ids=[]
 for j in np.argsort(norm(w)+2*np.maximum(norm(v)-6.57,0)):
  if all(abs(j-k)>42 for k in ids):ids.append(j)
  if len(ids)==4:break
 return [(j*5,E[j,3:]+v[j]) for j in ids]
def make(L,ma=False,N=36,sub=4,cap=43.16,strict=False,fix=False):
 o=ca.Opti();tau=o.variable();t=tau*100;mass=o.parameter();day=o.parameter()
 if fix:o.subject_to(t==day)
 else:o.subject_to(o.bounded(0,t,1826))
 if ma:
  mid=o.variable()*100;o.subject_to(o.bounded(110,mid-t,L-380));o.subject_to(mid<2635)
  tt=[t,mid,t+L];pp=[earth(t),mars(mid),psy(t+L)];ns=[N//3,N-N//3]
 else:tt=[t,t+L];pp=[earth(t),psy(t+L)];ns=[N]
 step=prop(sub);X=[];U=[];burn=0
 for j,n in enumerate(ns):
  x=o.variable(7,n+1);q=o.variable(4,n);X.append(x);U.append(q);h=(tt[j+1]-tt[j])/n
  A,B=pp[j:j+2];end=B[:3] if j<len(ns)-1 else B[:3]-5000*B[3:]/ca.norm_2(B[3:])
  o.subject_to(x[:3,0]==A[:3]/AU);o.subject_to(x[:3,-1]==end/AU)
  o.subject_to(o.bounded(.6,x[6,:],2.6));o.subject_to(ca.sum1(x[:3,:]**2)>.85**2)
  o.subject_to(x[6,0]==(mass/1000 if j==0 else X[0][6,-1]))
  o.subject_to(o.bounded(0,q[3,:],1));o.subject_to(q[3,0]==0);o.subject_to(q[3,-1]==0)
  o.subject_to(ca.sum1(q[:3,:]**2)==1)
  burn+=ca.sum2(q[3,:])*h
  z=x[:,:-1];f=step.map(n);I=ca.DM.ones(1,n)*1800;coast=(1-q[3,:])*h/2
  u=.15*ca.vertcat(q[:3,:],ca.DM.ones(1,n));zero=ca.DM.zeros(4,n)
  b=f(z,zero,coast,I);c=f(b,u,q[3,:]*h,I)
  o.subject_to(x[:,1:]==f(c,zero,coast,I))
  if strict:
   for r in (b,c):o.subject_to(ca.sum1(r[:3,:]**2)<=3.3158**2+15*(1-ca.tanh(1e4*q[3,:])))
 if ma:
  a=X[0][3:6,-1]-pp[1][3:];b=X[1][3:6,0]-pp[1][3:]
  o.subject_to(ca.sumsqr(a)==ca.sumsqr(b));o.subject_to(ca.sumsqr(a-b)*(1+4400*ca.sumsqr(a)/42828.38)**2<=4*ca.sumsqr(a))
 vin=X[0][3:6,0]-pp[0][3:];o.subject_to(ca.sumsqr(vin)<=cap)
 o.subject_to(X[-1][3:6,-1]==pp[-1][3:])
 o.minimize(burn/10)
 o.solver('ipopt',{'print_time':False,'expand':False},{'print_level':0,'max_iter':190,'tol':1e-8,'sb':'yes','bound_relax_factor':0.,'mu_strategy':'adaptive'})
 def do(m,init,name):
  o.set_value(mass,m)
  if isinstance(init,tuple):
   t0,v=init;y=np.r_[E[t0//5,:3]/AU,v,m/1000];x=[y];ff=prop(20)
   for i in range(N):x.append(np.array(ff(x[-1],np.zeros(4),L/N,1800)).flatten())
   xs=[np.array(x).T];qs=[np.tile(np.r_[0,1,0,.45][:,None],(1,N))]
  else:
   t0=init['T'][0];xs=[];qs=[]
   if ma:o.set_initial(mid,t0+(init['T'][1]-t0)*L/(init['T'][-1]-t0))
   for j,n in enumerate(ns):
    x=init['xy'[j]];u=init['ab'[j]]
    xs.append(np.array([np.interp(np.linspace(0,1,n+1),np.linspace(0,1,len(a)),a) for a in x]))
    q=u[:,np.minimum((np.arange(n)*u.shape[1]/n).astype(int),u.shape[1]-1)].copy()
    if 'pulse' not in init:
     q[3]=np.minimum(q[3]/.15,.99);q[0,norm(q[:3].T)<1e-7]=1;q[:3]/=norm(q[:3].T)
    qs.append(q)
  o.set_initial(t,t0);o.set_value(day,t0)
  for x,z,q,w in zip(X,xs,U,qs):o.set_initial(x,z);o.set_initial(q,w)
  try:r=o.solve()
  except RuntimeError:
   print(name,'fail',o.stats()['return_status'],flush=True);return
  d={'T':r.value(ca.vertcat(*tt)),'pulse':1,'launch':r.value(vin)}
  for j in range(len(ns)):d['xy'[j]]=r.value(X[j]);d['ab'[j]]=r.value(U[j])
  print(name,d['T'],round(m-d['xy'[len(ns)-1]][6,-1]*1000,3),round(norm(d['launch'])**2,3),flush=True)
  np.savez(name,**d);return d
 return do
if __name__=='__main__':
 for L in [850,1000,1200,1500,1800]:
  for ma in [False,True]:
   fun=make(L,ma)
   for k,z in enumerate([np.load('../V2/main.npz'),np.load('../V3/prime_fine.npz')] if ma else seeds(L)):
    for label,m in [('R',2018.191196),('M',1703.136172)]:
     fun(m,z,f'{label}{L}_{int(ma)}_{k}')

