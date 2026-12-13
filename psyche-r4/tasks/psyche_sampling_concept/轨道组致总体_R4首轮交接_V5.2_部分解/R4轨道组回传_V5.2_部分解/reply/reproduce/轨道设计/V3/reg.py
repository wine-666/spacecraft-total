from screen import *
import casadi as ca
def extend(a,key):
 s=json.load(open('../V2/'+key+'_ext.json'))['result']
 return np.vstack([a, np.array([[float(x) for x in row.split(',')[2:8]] for row in s.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()])[1:]])
E=extend(E,'earth');P=extend(P,'psyche')
def eph(a):
 fs=[ca.interpolant('ep','bspline',[np.arange(len(a))*5.],z) for z in a.T]
 return lambda t:ca.vertcat(*(f(t) for f in fs))
earth,mars,psy=map(eph,[E,M,P])
D=86400;g0=9.80665
def prop(n):
 x=ca.SX.sym('x',7);u=ca.SX.sym('u',4);t=ca.SX.sym('t');b=ca.SX.sym('b');h=t/n;y=x
 def f(x):
  r=x[:3];return ca.vertcat(x[3:6]*D/AU,-mu*D/AU**2*r/ca.norm_2(r)**3+u[:3]*D/(1e6*x[6]),-u[3]*D/(g0*b*1000))
 for _ in range(n):
  a=f(y);l=f(y+h*a/2);k=f(y+h*l/2);d=f(y+h*k)
  y=y+h*(a+2*l+2*k+d)/6
 return ca.Function('step',[x,u,t,b],[y])
def seed(loop=1,m=2400):
 s=dict(np.load('../V2/main.npz'))
 for key in 'xy':s[key][6]*=m/1000
 if loop:
  J=16*loop;dt=365.25*loop
  z=np.array(earth(np.linspace(s['T'][0]-dt,s['T'][0],J+1)[:-1].reshape(1,-1)))
  z[:3]/=AU;s['x']=np.column_stack([np.vstack([z,np.full(J,m/1000)]),s['x']]);s['a']=np.column_stack([np.zeros((4,J)),s['a']]);s['T'][0]-=dt
 return s
def solve(s,tag,model='H',area=75,m=2400,nsub=3,discrete=None,lim=110,margin=.93,factor=0):
 op=ca.Opti();tt=op.variable(3);T=tt*100;op.set_initial(tt,s['T']/100)
 op.subject_to(op.bounded(ca.DM([0,650,1950]),T,ca.DM([1826,2240,3920])))
 op.subject_to(op.bounded(200,T[1]-T[0],1350));op.subject_to(op.bounded(550,T[2]-T[1],2240));op.subject_to(T[2]-T[0]<=2739)
 A,B,C=earth(T[0]),mars(T[1]),psy(T[2]);step=prop(nsub);XX=[];UU=[];extra={}
 for j,(p,q,start,end) in enumerate([('x','a',A,B),('y','b',B,C)]):
  n=s[q].shape[1];X=op.variable(7,n+1);U=op.variable(4,n);XX.append(X);UU.append(U)
  op.set_initial(X,s[p]);op.set_initial(U,s[q]);h=(T[j+1]-T[j])/n
  op.subject_to(X[:3,0]==start[:3]/AU);op.subject_to(X[:3,-1]==(end[:3]-j*5000*end[3:]/ca.norm_2(end[3:]))/AU)
  op.subject_to(op.bounded(1.0,X[6,:],3.1))
  op.subject_to(ca.sum1(X[:3,:]**2)>=.85**2)
  op.subject_to(ca.sum1(U[:3,1:-1]**2)<=U[3,1:-1]**2)
  if discrete is None:
   isp,cap,ratio=(1650,.275,.062) if model=='H' else (3380,.236,.041)
   I=np.full(n,isp);op.subject_to(op.bounded(0,U[3,1:-1],cap*.88))
   for z in [X[:3,1:],X[:3,:-1]]:
    op.subject_to((U[3,:]/(.88*ratio*.92)+.75)*ca.sum1(z**2)<=.28*area*margin)
  else:
   watts,thrust,I=discrete[j].T
   op.subject_to(op.bounded(0,U[3,1:-1],ca.DM(thrust[1:-1]).T*.00088))
   extra['table'+q]=discrete[j]
  op.subject_to(U[:,0]==0);op.subject_to(U[:,-1]==0)
  op.subject_to(X[:,1:]==step.map(n)(X[:,:-1],U,ca.repmat(h,1,n),ca.DM(I).T))
 x,y=XX;op.subject_to(x[6,0]==m/1000);op.subject_to(y[6,0]==x[6,-1])
 launch=x[3:6,0]-A[3:];u=x[3:6,-1]-B[3:];v=y[3:6,0]-B[3:]
 op.subject_to(op.bounded(4,ca.sumsqr(launch),42))
 op.subject_to((.39777716*launch[1]+.91748206*launch[2])**2<=.25*ca.sumsqr(launch))
 op.subject_to(ca.sumsqr(u)==ca.sumsqr(v))
 op.subject_to(ca.sumsqr(u-v)*(1+4200*ca.sumsqr(u)/42828.38)**2<=4*ca.sumsqr(u))
 op.subject_to(y[3:6,-1]==C[3:]+.010*C[3:]/ca.norm_2(C[3:]))
 op.minimize(100*(m/1000-y[6,-1])+factor*(ca.sumsqr(x[:6,:]-s['x'][:6,:])+ca.sumsqr(y[:6,:]-s['y'][:6,:])+ca.sumsqr((T-s['T'])/10)))
 op.solver('ipopt',{'print_time':False},{'print_level':5,'max_iter':lim,'tol':2e-6,'bound_relax_factor':0.,'sb':'yes','mu_strategy':'adaptive'})
 try:r=op.solve()
 except RuntimeError:
  print(tag,op.stats()['return_status'],op.debug.value(T),flush=True);return
 a={k:r.value(w) for k,w in zip(['T','x','y','a','b','launch','u','v'],[T,x,y,*UU,launch,u,v])}
 a.update(extra);print(tag,a['T'],m-a['y'][6,-1]*1000,norm(a['launch'])**2,flush=True)
 np.savez(tag+'.npz',**a);return a
if __name__=='__main__':
 for i in [1,2,0]:
  s=solve(seed(i),'H'+str(i))
  if s:solve(s,'I'+str(i),'I')



