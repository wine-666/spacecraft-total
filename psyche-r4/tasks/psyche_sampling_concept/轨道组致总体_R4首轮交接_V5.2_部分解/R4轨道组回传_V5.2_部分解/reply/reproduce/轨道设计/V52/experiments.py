from audit import *
root=Path('solve.py').read_text(encoding='utf-8-sig').split("if __name__")[0]
def change(s):
 ns={};exec(s,ns);return ns['make']
ret=change(root.replace('bounded(0,t,1826)','bounded(2500,t,3800)').replace('pp=[earth(t),psy(t+L)]','pp=[psy(t),earth(t+L)]').replace('end=B[:3] if j<len(ns)-1 else B[:3]-5000*B[3:]/ca.norm_2(B[3:])','end=B[:3]').replace('o.subject_to(ca.sumsqr(vin)<=cap)','o.subject_to(vin==0)').replace('X[-1][3:6,-1]==pp[-1][3:]','ca.sumsqr(X[-1][3:6,-1]-pp[-1][3:])<=cap').replace('E[t0//5','P[t0//5').replace("bounded(.6,x","bounded(.25,x"))
for L in (600,850,1000,1200):
 i=np.arange(500,760);v,w=lam(P[i],E[i+L//5],L);ids=[]
 fun=ret(L,N=50,sub=5,cap=7.5**2)
 for j in np.argsort(norm(v)+2*np.maximum(norm(w)-7.5,0)):
  if all(abs(j-k)>42 for k in ids):ids.append(j)
  if len(ids)==5:break
 for j in ids:
  s=fun(249.324841*5,(i[j]*5,P[i[j],3:]+v[j]),'back%d_%d'%(L,j))
  if s:print('ret',s['T'],249.324841-s['x'][6,-1]*200,norm(s['x'][3:6,-1]-np.array(earth(s['T'][1])).flatten()[3:]),flush=True)

