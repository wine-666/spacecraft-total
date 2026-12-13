from audit import *
m=2085.336021
for L in (850,1000,1200):
 for ma in [False,True]:
  f=make(L,ma,N=36)
  for k,s in enumerate([np.load('../V2/main.npz'),np.load('../V3/prime_fine.npz')] if ma else seeds(L)):
   f(m,s,'s%d_%d_%d'%(L,ma,k))
 for cap in [43.16,50,60]:
  f=make(L,N=120,sub=8,cap=cap)
  tag='d%d_%d'%(L,cap)
  z=np.load('../V5/R100f'+str(850 if L==850 else 900)+'.npz')
  if f(m,z,tag):audit(tag)

