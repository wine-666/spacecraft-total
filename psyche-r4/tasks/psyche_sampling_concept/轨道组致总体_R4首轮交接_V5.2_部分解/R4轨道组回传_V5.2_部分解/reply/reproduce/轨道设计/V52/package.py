from base import *
import zipfile,shutil
check()
out=list(csv.DictReader(open(dst/'outbound.csv',encoding='utf-8-sig')))
t=np.array([(dt.datetime.fromisoformat(l['epoch_tdb'])-dt.datetime(2028,1,1)).total_seconds() for l in out])
diff=np.diff(t);print('check',len(t),min(diff),max(diff),max(diff[:21606]))
assert min(diff)>=0 and max(diff)<=86400.001 and max(diff[:21606])<=60.001
m=np.array([float(l['mass_kg']) for l in out])
p=np.array([float(l['p_engine_w']) for l in out])
assert abs(m[0]-m[-1]-(diff@(p[:-1]/2500))*.15/(1800*g0))<1e-4
for f,key in [('orbit_response','attachments'),('supplement','files')]:
 for name in yaml.safe_load(read(dst/(f+'.yaml')))[key].values():
  if name:assert (dst/name).is_file()
for f in dst.glob('*.csv'):
 with open(f,encoding='utf-8-sig') as ff:
  r=csv.reader(ff);n=len(next(r));assert all(len(x)==n for x in r),f
r=reply/'reproduce'/'轨道设计'
for f in Path('.').iterdir():
 if f.is_file() and (f.suffix in ['.py','.npz','.m','.script','.thf','.log'] or f.name in ['low1600_1.csv','realcontrol.csv','dailycontrol.csv','daily.txt','half.txt','perturb.txt','r4EarthOut.txt']):
  (r/'V52').mkdir(exist_ok=True,parents=True);shutil.copyfile(f,r/'V52'/f.name)
for f in 'V3/screen.py V3/reg.py V3/prime_input.csv V3/prime_fine.npz V3/descent.csv V4/engine.py V4/flight.py V4/near.py V4/adjust.py V2/main.npz V2/earth_ext.json V2/psyche_ext.json 直达窗口筛选/earth_horizons.json 直达窗口筛选/psyche_horizons.json 返程目的地初筛/mars_horizons.json V5/R100f850.npz V5/R100f900.npz'.split():
 (r/f).parent.mkdir(exist_ok=True,parents=True);shutil.copyfile('../'+f,r/f)
(reply/'先读我.md').write_text('# R4 轨道组首轮回传　V5.2\n\n本轮提交部分解与限制项。请先看 [联算意见]('+case+'/notes.md) 和 [方案表](solutions.csv)。核心去程在 '+case+'。所有 recommended 为 0，尚无贯通全程的解。screen、limit 为独立条件试算。复算代码在 reproduce，保留原 R4 输入。',encoding='utf-8')
target=Path('../R4轨道组回传_V5.2_部分解.zip')
with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED) as z:
 for f in reply.rglob('*'):
  if f.is_file():z.write(f,f.as_posix())
with zipfile.ZipFile(target) as z:assert z.testzip() is None;print(len(z.namelist()),target.stat().st_size)

