import numpy as np;from math import *;ve=220*9.80665
# Prescribed acceleration from feasible 1584.93 kg arc; replay at changed mass with same exhaust velocity
data=np.loadtxt('low1600_1.csv',delimiter=',',skiprows=1)
for m in [1558.728096551]:
 print('fixed acceleration',m,m*97.166/1600,np.max(data[:,-1])*m/1600)
# single vertical brake, commands in local normal direction
import csv
with open('abort.csv','w',newline='') as fp:
 out=csv.writer(fp);out.writerow('mass_kg g_ms2 engines t_s height_m v_ms mass_now_kg normal_N'.split())
 for m in [1558.728096551]:
  for g in [.06,.09,.111]:
   for engines in [1,2]:
    f=engines*300*cos(pi/12);flow=engines*300/ve
    t=0;z=2;v=-.25;mm=m;low=z
    for i in range(3001):
     active=i>=50;out.writerow([m,g,engines,t,z,v,mm,f*active])
     if z<=0 or v>=.5:break
     a=f*active/(mm-.005*flow*active)-g
     z+=v*.01+a*.00005;v+=a*.01;t+=.01;mm-=flow*active*.01;low=min(low,z)
    if g==.111:print(m,engines,low,t,m-mm,v)


