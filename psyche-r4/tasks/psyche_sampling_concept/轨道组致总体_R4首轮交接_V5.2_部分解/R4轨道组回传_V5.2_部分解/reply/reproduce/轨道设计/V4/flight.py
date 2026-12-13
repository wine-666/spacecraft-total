from engine import *
def cruise(name,leg,model='base',start=None,cut=0,endcut=0,inputs=C,step=43200,area=75):
 a=inputs[inputs[:,0]==leg].copy();a[0,1]+=cut;a[-1,2]-=endcut
 t0=a[0,1];x=a[0,3:9] if start is None else start
 text=sc(x,t0,a[0,9],area=area)+fm('Sun',model,step)+report(name)
 th=f"""BeginThrust {{Push}}
Start_Epoch = {utc(t0)}
Thrust_Vector_Coordinate_System = Helio
Thrust_Vector_Interpolation_Method = None
Mass_Flow_Rate_Interpolation_Method = None
ModelThrustAndMassRate
"""
 for row in a:
  th+=' '.join('%.16g'%v for v in [(row[1]-t0)*D,*row[10:13],row[13]/(9.80665*row[16])])+'\n'
 th+=f'{(a[-1,2]-t0)*D+10:.9f} 0 0 0 0\nEndThrust {{Push}}\n'
 Path(name+'.thf').write_text(th,encoding='ascii')
 text+=f"""Create ThrustSegment Push;
Push.MassSource = {{Xe}};
Create ThrustHistoryFile History;
History.AddThrustSegment = {{Push}};
History.FileName = './{name}.thf';
BeginMissionSequence;
BeginFileThrust History(Probe);
"""
 text+=line()
 for row in a:text+=advance(row[2]-row[1])+line()
 execute(name,text+'EndFileThrust History(Probe);\n')
 y=np.loadtxt(name+'.txt');assert len(y)==len(a)+1
 return y[:,1:]
if __name__=='__main__':
 for l in [1,2]:
  b=cruise('base'+str(l),l)
  a=np.vstack([C[C[:,0]==l,3:10],np.loadtxt('../V3/prime_target.csv',delimiter=',')[l-1]])
  print('delta',b[-1]-a[-1],(b-a)[:4])
