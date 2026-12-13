from engine import *
def unit(x):return x/norm(x)
u,v=s['u'],s['v'];mu=42828.38;V=norm(u)
turn=2*np.arcsin(norm(u-v)/2/V)
rp=mu/V**2*(1/np.sin(turn/2)-1)
mars=np.r_[unit(u-v)*rp,unit(u+v)*np.sqrt(V**2+2*mu/rp)]
# choose Earth perigee plane containing the asymptote and its transverse direction
L=s['launch'];dirs=unit(L);B=unit(np.cross([0,0,1],dirs));r=6578.137;gm=398600.4355
sn=1/(1+r*norm(L)**2/gm);cs=np.sqrt(1-sn**2)
earth=np.r_[r*(-sn*dirs+cs*B),np.sqrt(norm(L)**2+2*gm/r)*(cs*dirs+sn*B)]
def run(kind,x,t,m,days,model='full',step=1800,tag=''):
 cs='Ares' if kind=='Mars' else 'Terra';name=tag+kind+('In' if days<0 else 'Out')
 cmd=sc(x,t,m,cs)+fm(kind,model,step)+report(name)+'BeginMissionSequence;\n'
 last=0
 for j in [0,60,300,900,1800,3600,7200,14400,28800,43200,86400,2*D,4*D,7*D,10*D,abs(days)*D]:
  if j>abs(days)*D:break
  if j>last:cmd+=advance(np.sign(days)*(j-last)/D)
  cmd+=line(cs)+line()
  last=j
 execute(name,cmd)
 return np.loadtxt(name+'.txt')[-1,1:7]
if __name__=='__main__':
 print('design',mars,earth,rp)
 for kind,x,t,m,days in [('Earth',earth,T[0],2400,15),('Mars',mars,T[1],C[22,9],-15),('Mars',mars,T[1],C[22,9],15)]:
  print(kind,run(kind,x,t,m,days))
