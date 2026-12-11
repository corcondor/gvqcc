"""Optional figure for the README. Requires Matplotlib and Noto Sans CJK JP."""
import csv
import json
from pathlib import Path
from collections import Counter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter

plt.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.labelcolor':'#254058','xtick.color':'#43586d','ytick.color':'#43586d','text.color':'#163148','axes.titleweight':'bold','axes.titlecolor':'#163148'})
rows=list(csv.DictReader(open('results/orders_exact.csv')))[:220]
fig,(a,b)=plt.subplots(1,2,figsize=(13.3,5.7),facecolor='white')
fig.subplots_adjust(left=.074,right=.97,top=.76,bottom=.235,wspace=.285)
fig.text(.04,.91,'二進3桁と三進9桁をどう並べるか',size=20,weight='bold')
fig.text(.04,.84,'InvSqrt  ・  34量子ビット  ・  3,133,452 入力  ・  実効基数 2.710806',color='#52677a',size=12)
for ax in (a,b):
    ax.grid(axis='y',color='#dce4eb',lw=.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0,pad=6)
a.set_title('①  補正前の全220通り',loc='left',pad=12)
pos=lambda x:(int(x['linear_rot']),float(x['worst_ratio'])*100)
points=Counter(map(pos,rows))
for passes,col in ((True,'#028475'),(False,'#ce6836')):
    dots=[(x,y,23+9*v) for (x,y),v in points.items() if (y<=100)==passes]
    x,y,z=zip(*dots)
    a.scatter(x,y,s=z,c=col,alpha=.75,linewidth=0)
a.axhline(100,c='#445269',ls='--',lw=1)
a.set_ylim(93.5,105.6)
a.set_xlim(215.3,227)
a.set_xlabel('一次項の任意角回転数',labelpad=8)
a.set_ylabel('最大誤差 ／ 許容誤差（%）',labelpad=8)
for rad,xx,yy,label,col in [('223323333333',218.5,94.6,'223323333333','#007266'),('2333'*3,220.5,104.5,'2333 の反復','#bc5625')]:
    x,y=pos(next(r for r in rows if r['rad']==rad))
    a.scatter([x],[y],s=92,facecolors='none',edgecolors=col,lw=1.7)
    a.annotate(label,(x,y),(xx,yy),fontsize=10,color=col,arrowprops=dict(arrowstyle='-',color=col))
b.set_title('②  223323333333 に決定木を追加',loc='left',pad=12)
tree=json.loads(Path('results/order_plans.json').read_text())
x=[t['reserve'] for t in tree]
y=[t['estimated_raw_cost'] for t in tree]
b.plot(x,y,color='#4366a4',lw=1.45,marker='o',ms=4)
t=x.index(5.4)
b.scatter([x[t]],[y[t]],c='#007266',s=75,zorder=4)
b.annotate('目標 5.4、分岐は4区間',(x[t],y[t]),(.45,330270),fontsize=10,color='#007266',arrowprops=dict(arrowstyle='-',color='#007266'))
b.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
b.set_ylim(329850,333550)
b.set_xlabel('最小余裕の目標（$10^{-12}$ 周）',labelpad=8)
b.set_ylabel('回路簡約前の推定費用',labelpad=8)
fig.text(.074,.083,'緑は全入力で適合した81通り。橙は超過した139通り。',size=10,color='#52677a')
fig.text(.074,.035,'点の面積は同じ座標をとる桁順の数に応じて増える。',size=10,color='#52677a')
fig.text(.574,.083,'右図は読み出し費用を固定した見積もり。',size=10,color='#52677a')
fig.text(.574,.035,'実回路で再集計し、簡約と読み出し順の変更後は 324,189.88。',size=10,color='#52677a')
fig.savefig('results/selection.png',dpi=142)
