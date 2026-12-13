from audit import *
# Independent illustrative entry geometry. Two-body Earth patch at separation.
GM=398600.4355;ri=6498.137
def patch(v):
 speed=ca.norm_2(v);d=v/speed
 z=ca.cross(d,ca.DM([0,0,1]));z=z/ca.norm_2(z)
 A=GM/speed**2;h=ri*ca.sqrt(speed**2+2*GM/ri)*cos(radians(8))
 e=ca.sqrt(1+(h*speed/GM)**2);sn=1/e;cs=ca.sqrt(1-sn**2)
 p=sn*d+cs*z;q=cs*d-sn*z
 H=-ca.acosh((ri/A+1)/e);M=e*ca.sinh(H)-H-2*D*speed/A
 H=ca.asinh(M/e)
 for i in range(8):H-=(e*ca.sinh(H)-H-M)/(e*ca.cosh(H)-1)
 return ca.vertcat(A*((e-ca.cosh(H))*p+ca.sqrt(e*e-1)*ca.sinh(H)*q),speed*(-ca.sinh(H)*p+ca.sqrt(e*e-1)*ca.cosh(H)*q)/(e*ca.cosh(H)-1))
src=Path('experiments.py').read_text(encoding='utf-8-sig').split('for L in (600')[0]
src=src.replace("ns={}","ns={'patch':patch}").replace('exec(s,ns)',"""exec(s.replace('pp=[psy(t),earth(t+L)]','vi=o.variable(3);o.set_initial(vi,[1.86,6.73,-2.01]);o.subject_to(o.bounded(16,ca.sumsqr(vi),56.25));pp=[psy(t)+ca.DM([5000,0,0,0,0,0]),earth(t+L)+patch(vi)]').replace('ca.sumsqr(X[-1][3:6,-1]-pp[-1][3:])<=cap','X[-1][3:6,-1]==pp[-1][3:]').replace('o.subject_to(q[3,0]==0)','o.subject_to(q[3,0]==1)').replace("'pulse':1","'pulse':1,'vi':r.value(vi)"),ns)""")
exec(src)
if __name__=='__main__':
 for L in [800,850,760]:
  f=ret(L,N=80,sub=8)
  z=f(249.32484132252532*5,np.load('back850_106.npz'),'ret'+str(L))
  if z:print(z['vi'],249.32484132252532-z['x'][6,-1]*200,z['a'][3].round(2))

