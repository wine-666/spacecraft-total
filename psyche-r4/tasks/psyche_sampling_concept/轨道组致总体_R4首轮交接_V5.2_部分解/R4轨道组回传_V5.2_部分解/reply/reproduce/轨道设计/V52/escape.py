from base import *
sys.path.insert(0,'../V4')
from engine import execute,report,line
txt=read(Path('r4EarthOut.script')).split('BeginMissionSequence;')[0].replace('1800;','60;').replace('./r4EarthOut.txt','./e_unused.txt')
txt+=report('earth_track').replace('Rpt','OrbitLog')
txt+='OrbitLog.Add = {'+', '.join(line().strip(';\n').split()[2:]+line('Terra').strip(';\n').split()[3:6])+'};\nBeginMissionSequence;\nPropagate Arc(Probe) {Probe.ElapsedSecs = 1296000};\n'
execute('escape',txt)
x=np.loadtxt('earth_track.txt');print('BOUND',x.shape,x[-1,:8]-np.loadtxt('daily.txt')[0])

