from flight import *
import casadi as ca
def sensitivity():
 x=ca.SX.sym('x',7);f=ca.SX.sym('f',3);h=ca.SX.sym('h');I=ca.SX.sym('I');y=x
 def fun(z):
  return ca.vertcat(z[3:6],-132712440041.27942*z[:3]/ca.norm_2(z[:3])**3+f/(1000*z[6]),-ca.sqrt(ca.sumsqr(f)+1e-20)/(9.80665*I))
 for i in range(10):
  a=fun(y);b=fun(y+h/20*a);c=fun(y+h/20*b);d=fun(y+h/10*c);y+=h*(a+2*b+2*c+d)/60
 return ca.Function('sens',[x,f,h,I],[ca.jacobian(y,x),ca.jacobian(y,f)])
def refine(leg,model='full',loops=8,area=75):
 data=C.copy();idx=np.where(data[:,0]==leg)[0]
 if leg==2:
  first=np.loadtxt('fix1.txt')[-1,-1];data[idx,9]+=first-data[idx[0],9]
 start=np.loadtxt('EarthOut.txt' if leg==1 else 'pass2.txt')[-1,1:7]
 target=np.loadtxt('MarsIn.txt')[-1,1:7] if leg==1 else np.loadtxt('../V3/prime_target.csv',delimiter=',')[-1,:6]
 jac=sensitivity()
 history=[]
 for step in range(loops):
  tag=('raw' if step==0 else 'fix')+str(leg)
  path=cruise(tag,leg,model,start,15,15 if leg==1 else 0,data,step=86400,area=area)
  err=target-path[-1,:6]
  val=[step,norm(err[:3]),norm(err[3:])*1000,path[0,6]-path[-1,6],*err]
  print('DELTA',leg,val,flush=True);history.append(val)
  np.savetxt('iter%d.csv'%leg,history,delimiter=',',header='iter,km,ms,xe_kg,dx,dy,dz,dvx,dvy,dvz',comments='')
  np.savetxt('control%d.csv'%leg,data[idx],delimiter=',')
  if val[1]<.25 and val[2]<.0001:break
  J=np.zeros((7,3*len(idx)));W=[]
  for j,i in enumerate(idx):
   row=data[i];u=row[10:13];r=norm(u);cap=.00088*row[15];h=(row[2]-row[1]-15*(j==0 or (leg==1 and j==len(idx)-1)))*D
   A,B=jac(path[j],u,h,row[16]);J=np.array(A)@J
   w=np.eye(3)*min(.015,cap/3)
   if r>.95*cap:w=w@(np.eye(3)-np.outer(u,u)/r**2)
   if j==0 or j==len(idx)-1:w*=0
   J[:,j*3:j*3+3]=np.array(B)@w;W.append(w)
  K=J[:6].copy();K[:3]/=1e7;err[:3]/=1e7
  changes=np.linalg.lstsq(K,err,rcond=1e-11)[0].reshape(-1,3)
  for j,i in enumerate(idx):
   row=data[i];u=row[10:13];cap=.00088*row[15];r=norm(u)
   u+=W[j]@changes[j]
   if r>.95*cap or norm(u)>cap:u*=min(cap,r if r>.95*cap else cap)/norm(u)
   row[13]=norm(u)
 return val
if __name__=='__main__':
 refine(1)
 from flyby import through
 through('pass1',7200);through('pass2',1800);refine(2)
