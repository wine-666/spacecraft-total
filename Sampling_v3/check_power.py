from pathlib import Path
import csv
root=Path(__file__).resolve().parent
rows=list(csv.reader((root/'S2/power.csv').open(encoding='utf-8-sig')))[1:]
t=0
tot=[0.,0.]
for event,a,b,p,q,e in rows:
    a,b,p,q=map(int,(a,b,p,q))
    assert t==a<b and q==p+350 and abs(float(e)-p*(b-a)/3600)<1e-6
    t=b
    for i,w in enumerate((p,q)): tot[i]+=w*(b-a)/3600
    if t in (5400,6300): print(t,tot)
assert t==6300 and len(rows)==23
print('6 cycles Wh', [6*x for x in tot])
with (root/'分动作电量.csv').open('w',newline='',encoding='utf-8-sig') as f:
    out=csv.writer(f)
    out.writerow('事件 铲号 起始秒 结束秒 装置W 估计电流A_28V 装置Wh 整器W 整器Wh'.split())
    t=0
    def emit(name,n,d,p):
        global t
        out.writerow([name,n,t,t+d,p,round(p/28,4),round(p*d/3600,6),p+350,round((p+350)*d/3600,6)])
        t+=d
    for event,a,b,p,q,e in rows:
        if event=='取料与分选':
            n=(int(a)-300)//480+1
            for name,d in zip('定位 切削 回送 推料 分选 复位'.split(),[90,30,100,60,180,18]):
                emit(name,n,d,int(p))
        else: emit(event,n if event.startswith('瞬态') else '',int(b)-int(a),int(p))
        assert t==int(b)
