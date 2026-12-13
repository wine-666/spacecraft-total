from base import *
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'font.size':11})
fig,ax=plt.subplots(1,2,figsize=(12,5.8));fig.subplots_adjust(left=.085,right=.965,top=.76,bottom=.22,wspace=.32)
fig.text(.055,.91,'R4 轨道初筛     /     去程氙预算与整器下降',fontsize=19,color='#173650',weight='bold')
fig.text(.055,.835,'去程比较采用相同的日心模型。下降假设已经进入椭圆轨道，尚未计入捕获和中止。',color='#486278')
a=ax[0];vals=[]
for l in [850,1000,1200]:vals.append(530.336021-(mass-np.load(f'd{l}_43.npz')['x'][6,-1]*1000))
a.bar(['850 天','1,000 天','1,200 天'],vals,color=['#be512c','#037d76','#037d76'],width=.58)
for i,q in enumerate(vals):a.text(i,q+(1 if q>0 else -1.8),f'{q:+.2f} kg',ha='center')
a.axhline(0,color='#173650');a.set_ylim(-23,10);a.set_title('保留 15 kg 后可分配的氙',pad=12)
a=ax[1];d=np.loadtxt('replay1558.csv',delimiter=',');a.plot(d[:,0]/60,1558.728096551-d[:,4],lw=2.4,color='#037d76');a.axhline(20,ls='--',color='#be512c');a.text(130,23,'装填 20 kg',color='#be512c');a.set_xlim(169,183);a.set_ylim(0,105);a.set_xlabel('从椭圆远点出发后的分钟数');a.set_title('最后一段下降的累计耗剂（kg）',pad=12);a.text(175,94,'约 94.66 kg',color='#037d76')
for a in ax:a.spines[['top','right']].set_visible(False);a.grid(axis='y',alpha=.15)
fig.text(.055,.055,'GMAT 加入地球逃逸、多体引力和光压后，1,000 天候选的氙余量由 4.62 kg 降至 3.73 kg。',color='#486278')
fig.savefig(dst/'overview.png',dpi=150)

