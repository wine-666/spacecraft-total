from audit import *
import hashlib,yaml
src=Path('../../../psyche-r4/tasks/psyche_sampling_concept/orbit_handoff_R4')
interface=src/'interfaces/orbit'
case='R20_direct_2031_1000_01'
reply=Path('reply');dst=reply/case;dst.mkdir(parents=True,exist_ok=True)
tp=src/'reply/case_template'
def read(path):return path.read_text(encoding='utf-8-sig')
def check():
 for l in read(src/'SHA256SUMS.txt').splitlines():
  h,f=l.split('  ');assert hashlib.sha256((src/f).read_bytes()).hexdigest()==h
def write(path,head,rows):
 with open(path,'w',newline='',encoding='utf-8-sig') as file:
  w=csv.writer(file);w.writerow(head.split(','));w.writerows(rows)
def utc(t):return stamp(t-69.184/D)+'Z'
z=np.load('d1000_43.npz');t0,t1=z['T'];mass=2085.336021
head=read(tp/'outbound.csv').splitlines()[0]
if __name__=='__main__':check();print(head)

