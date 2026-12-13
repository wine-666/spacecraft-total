from base import *
d=np.loadtxt('replay1558.csv',delimiter=',')
j=np.argmax(d[:,4]<=1558.728096551-20)
write(dst/'descent_limit.csv','s,r_m,vr_ms,vt_ms,mass_kg,theta_rad,Fr_N,Ft_N',np.vstack([d[:j:100],d[j-1:j+1]]))
write(dst/'abort_screen.csv',read(Path('abort.csv')).splitlines()[0],list(csv.reader(open('abort.csv')))[1:])
# sensitivity from Earth-centered release state to hyperbolic periapsis
from returnleg import patch
q=np.array(patch(np.load('ret800.npz')['vi'])).flatten();r,v=q[:3],q[3:];u=v/norm(v);b=r-u*(r@u);b/=norm(b)
a=[]
for dv in [-.5,-.1,0,.1,.5,1,5,10,20,30]:
 w=v+dv*.001*b;h=norm(np.cross(r,w));energy=w@w/2-398600.4355/norm(r);e=sqrt(1+2*energy*h*h/398600.4355**2);rp=h*h/(398600.4355*(1+e))
 vv=sqrt(2*(energy+398600.4355/6498.137))
 a.append([dv,rp-6378.137,-degrees(acos(min(1,h/(vv*6498.137)))) if rp<=6498.137 else ''])
write(dst/'entry_screen.csv','delta_v_ms,mathematical_perigee_alt_km,descending_gamma_120_deg',a)
print(a)
# daily min including launch-to-approach distance
x=np.loadtxt('daily.txt');t=x[:,0]-x[0,0]+t0+15
print('mindist',min(norm(x[:,1:4]-np.array(psy(t[None,:]))[:3].T)))
for r in list(csv.reader(open(interface/'mass_cases.csv',encoding='utf-8-sig')))[1:]:
 print(r[0],float(r[6])-557.1,579.555-float(r[-1]))

