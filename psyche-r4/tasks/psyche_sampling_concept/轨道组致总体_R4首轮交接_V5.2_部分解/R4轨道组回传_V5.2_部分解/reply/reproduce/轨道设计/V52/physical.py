from audit import *
sys.path.insert(0,'../V4')
import engine as eng
from adjust import sensitivity
import near;near.sc=lambda x,t,m,cs:eng.sc(x,t,m,cs,100)
from near import run
from flight import cruise
z=np.load('d1000_43.npz');T=z['T'];L=z['launch'];gm=398600.4355;r=6778.137;u=L/norm(L);b=np.cross([0,0,1],u);b/=norm(b)
sn=1/(1+r*norm(L)**2/gm);cs=sqrt(1-sn*sn)
p=np.r_[r*(-sn*u+cs*b),sqrt(norm(L)**2+2*gm/r)*(cs*u+sn*b)]
m=2085.336021
a=run('Earth',p,T[0],m,15,tag='r4')
C=[]
for l,h,v in arcs(z):
 for i in range(ceil((h-l)/10)):
  C.append([1,l+i*10,min(h,l+(i+1)*10),*a,m,*v,norm(v),2.5,150,1800])
C=np.array(C);C=C[C[:,2]>T[0]+15].copy();C[0,1]=T[0]+15
Q=np.array(psy(T[-1])).flatten();Q[:3]+=100000*np.array([.8,0,-.6])
jac=sensitivity()
# allow slight increase of first full pulse by moving its leading edge
j0=next(i for i in range(len(C)) if C[i,13]>.1)
for k in range(12):
 path=cruise('real',1,'full',a,inputs=C,area=100,step=43200)
 err=Q-path[-1,:6]
 print('RESULT',k,norm(err[:3]),norm(err[3:])*1000,m-path[-1,6],flush=True)
 np.savetxt('realcontrol.csv',C,delimiter=',')
 if norm(err[:3])<.1 and norm(err[3:])<1e-7:break
 J=np.zeros((7,len(C)*3+1));W=[]
 for i,row in enumerate(C):
  h=(row[2]-row[1])*D;v=row[10:13];A,B=jac(path[i],v,h,1800);J=np.array(A)@J
  w=.005*(np.eye(3)-np.outer(v,v)/.15**2) if row[13]>.1 else np.zeros((3,3))
  W.append(w);J[:,3*i:3*i+3]=np.array(B)@w
  if i==j0-1:
   J[3:6,-1]=C[j0,10:13]*D/(1000*m);J[6,-1]=-.15*D/(1800*g0)
 K=J[:6];K[:3]/=1e7;err[:3]/=1e7;d=np.linalg.lstsq(K,err,rcond=1e-12)[0]
 print('SHIFT',d[-1],flush=True)
 dt1=np.clip(d[-1],-1,1)
 dt1=np.clip(dt1,-(C[j0,2]-C[j0,1])+.01,C[j0-1,2]-C[j0-1,1]-.01)
 C[j0-1,2]-=dt1;C[j0,1]-=dt1
 for i,w in enumerate(W):
  if C[i,13]>.1:
   v=C[i,10:13]+w@d[3*i:3*i+3];C[i,10:13]=v*.15/norm(v)


C=np.loadtxt('realcontrol.csv',delimiter=',')
def dense(fine):
 data=[]
 for row in C:
  for l,h in zip(*(lambda x:(x[:-1],x[1:]))(np.linspace(row[1],row[2],ceil((row[2]-row[1])/.999)+1))):
   y=row.copy();y[1:3]=l,h;data.append(y)
 for tag,step,area in [('daily',43200,100),('half',21600,100),('perturb',43200,99)]:
  s=cruise(tag,1,'full',a,inputs=np.array(data),area=area,step=step)
  print('CHECK',tag,norm(s[-1,:3]-Q[:3]),norm(s[-1,3:6]-Q[3:6])*1000,flush=True)
 np.savetxt('dailycontrol.csv',data,delimiter=',')
dense(True)
