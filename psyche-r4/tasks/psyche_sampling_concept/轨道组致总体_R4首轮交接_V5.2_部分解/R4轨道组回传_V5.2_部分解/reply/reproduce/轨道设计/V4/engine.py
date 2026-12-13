import sys,os,numpy as np,datetime as dt
from pathlib import Path
home=Path(os.getenv("GMAT_HOME","D:/GMAT"))/"bin"
sys.path.insert(0,str(home))
import gmatpy as g
wd=os.getcwd(); os.chdir(home)
g.Setup(str(home/'gmat_startup_file.txt'))
os.chdir(wd);g.EchoLogFile()
C=np.loadtxt('../V3/prime_input.csv',delimiter=',',skiprows=1)
s=np.load('../V3/prime_fine.npz')
T=s['T'];D=86400;AU=149597870.7
norm=np.linalg.norm
def utc(t):
 d=dt.datetime(2028,1,1)+dt.timedelta(days=float(t),seconds=-69.184)
 return d.strftime('%d %b %Y %H:%M:%S.%f')[:-3]
def execute(name,script):
 path=name+'.script';Path(path).write_text(script,encoding='ascii')
 if not g.LoadScript('./'+path):raise RuntimeError('Load failed')
 if not g.RunScript():raise RuntimeError('Run failed')
def sc(x,t,m=2400,cs='Helio',area=75):
 head="""Create CoordinateSystem Helio;
Helio.Origin = Sun;
Helio.Axes = MJ2000Ec;
Create CoordinateSystem Ares;
Ares.Origin = Mars;
Ares.Axes = MJ2000Ec;
Create CoordinateSystem Terra;
Terra.Origin = Earth;
Terra.Axes = MJ2000Ec;
Create Spacecraft Probe;
Probe.DateFormat = UTCGregorian;
"""
 head+=f"Probe.Epoch = '{utc(t)}';\nProbe.CoordinateSystem = {cs};\nProbe.DisplayStateType = Cartesian;\n"
 for k,v in zip('X Y Z VX VY VZ'.split(),x):head+=f'Probe.{k} = {v:.16g};\n'
 return head+f"""Probe.DryMass = {m-600:.15g};
Probe.Tanks = {{Xe}};
Probe.Cr = 1.4;
Probe.SRPArea = {area};
Create ChemicalTank Xe;
Xe.FuelMass = 600;
Xe.Volume = 2;
Xe.PressureModel = PressureRegulated;
"""
def fm(kind='Sun',model='base',step=36000):
 planets=['Sun','Earth','Luna','Mars','Venus','Mercury','Jupiter','Saturn','Uranus','Neptune'] if model!='base' else [kind]
 text=f'Create ForceModel Dyn;\nDyn.CentralBody = {kind};\n'
 if kind!='Sun' and model!='base':
  planets.remove(kind);pot='Mars50c.cof' if kind=='Mars' else 'JGM2.cof'
  text+=f"""Dyn.PrimaryBodies = {{{kind}}};
Dyn.GravityField.{kind}.Degree = 8;
Dyn.GravityField.{kind}.Order = 8;
Dyn.GravityField.{kind}.PotentialFile = '{pot}';
"""
 return text+f"""Dyn.PointMasses = {{{', '.join(planets)}}};
Dyn.SRP = {'On' if model=='full' else 'Off'};
Dyn.RelativisticCorrection = Off;
Dyn.ErrorControl = RSSStep;
Create Propagator Arc;
Arc.FM = Dyn;
Arc.Type = PrinceDormand78;
Arc.InitialStepSize = 10;
Arc.Accuracy = 1e-12;
Arc.MinStep = 0;
Arc.MaxStep = {step};
Arc.MaxStepAttempts = 50;
"""
def report(name):
 return f"""Create ReportFile Rpt;
Rpt.Filename = './{name}.txt';
Rpt.Precision = 17;
Rpt.ColumnWidth = 28;
Rpt.WriteHeaders = false;
"""
def line(cs='Helio'):
 return 'Report Rpt Probe.A1ModJulian '+' '.join('Probe.'+cs+'.'+k for k in 'X Y Z VX VY VZ'.split())+' Probe.TotalMass;\n'
def advance(days):
 return 'Propagate '+('BackProp ' if days<0 else '')+f'Arc(Probe) {{Probe.ElapsedSecs = {days*D:.15f}}};\n'
if __name__=='__main__':
 execute('demo',sc(C[0,3:9],T[0])+fm()+report('demo')+'BeginMissionSequence;\n'+line()+advance(1)+line())
 print('DONE',list(Path('.').glob('*.txt')))
