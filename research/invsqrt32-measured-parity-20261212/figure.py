"""Create the README figure directly from the tables without plotting dependencies."""
import csv
from pathlib import Path
obj=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1020 585" font-family="Yu Gothic, Hiragino Sans, Noto Sans CJK JP, sans-serif" fill="#142e46">','<rect width="1020" height="585" fill="#fafbfc"/>']
def text(x,y,msg,size=17,attr=''):
    obj.append(f'<text x="{x}" y="{y}" font-size="{size}" {attr}>{msg}</text>')
def rect(x,y,w,h,color):
    obj.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}"/>')
def line(x,y,u,v,color='#c5d3de',width=1):
    obj.append(f'<path d="M{x} {y} L{u} {v}" stroke="{color}" stroke-width="{width}"/>')
text(37,47,'36量子ビットのまま、補正回路をどこまで軽くできたか',26,'font-weight="bold"')
text(37,82,'全入力各1ショットの費用。横棒は親回路からの増分を示す。短いほど低費用。',17)
costs=list(csv.DictReader(open('costs.csv')))
base=float(costs[0]['cost'])
text(262,122,'33回転の親回路  60,109.68',16,'font-weight="bold"')
for j,(title,q) in enumerate(zip(['先行の32回転版','測定で消去','q20 を再利用','3入力の積を消去','補正を4組に集約','4組 ＋ 角度を再調整'],costs[1:])):
    y=141+j*40
    cost=float(q['cost'])
    text(37,y+18,title)
    length=(cost-base)*.061
    color=['#8496ac','#8496ac','#8496ac','#8496ac','#4d88a2','#007960'][j]
    rect(260,y, length,23,color)
    text(274+length,y+18,f'+{cost-base:,.0f}',16)
    text(975,y+18,f'{cost:,.2f}',18,'text-anchor="end" font-weight="bold"')
line(259,132,259,374,'#1c394b',2)
line(37,399,982,399)
text(37,436,'角度の調整後も許容誤差を超えた74入力の位置',21,'font-weight="bold"')
rows=list(csv.DictReader(open('runs/required.csv')))
for q in rows:
    x=42+int(q['x'])/3133452*930
    line(x,464,x,513,'#007960',2)
line(42,513,972,513,'#72859a')
for v,anchor in [(1,'start'),(1000000,'middle'),(2000000,'middle'),(3133452,'end')]:
    x=42+v/3133452*930
    line(x,513,x,519,'#72859a')
    text(x,542,f'{v:,}',16,f'text-anchor="{anchor}"')
text(505,570,'入力 x',15,'text-anchor="middle"')
Path('progress.svg').write_text('\n'.join(obj+['</svg>']))
