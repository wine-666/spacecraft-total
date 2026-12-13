from base import *
rows=[]
for L in (850,1000,1200):
 best=(1e8,)
 for j in range(30,min(530,366+(L-310)//5),2):
  i=np.arange(max(0,j-(L-310)//5),min(366,j-23))
  if not len(i):continue
  k=i+L//5
  a,b=lam(E[i],M[j],5*(j-i));c,d=lam(M[j],P[k],5*(k-j))
  u,v=norm(b),norm(c)
  ang=np.arccos(np.clip(np.sum(b*c,axis=1)/u/v,-1,1));limit=2*np.arcsin(1/(1+4400*u*u/42828.38))
  err=np.hypot(u-v,u*np.maximum(ang-limit,0));score=norm(d)+err;score[norm(a)>sqrt(43.16)]=1e8
  q=np.argmin(score)
  if score[q]<best[0]:best=(score[q],L,utc(i[q]*5),utc(j*5),norm(a[q])**2,err[q],norm(d[q]))
 rows.append(best)
print(rows,flush=True)
write(dst/'mars_screen.csv','score_kms,days,departure_utc,mars_utc,C3,flyby_mismatch_kms,arrival_mismatch_kms',rows)
fun=make(1000,N=60,sub=6,fix=True);rows=[]
for t in range(1393,1416):
 a=dict(z);a['T']=np.array([t,t+1000]);s=fun(mass,a,'win'+str(t))
 if s:
  used=mass-s['x'][6,-1]*1000
  rows.append([utc(t),used,530.336021-used,norm(s['launch'])**2])
write(dst/'window_scan.csv','utc,xe_kg,spare_kg,C3',rows)

