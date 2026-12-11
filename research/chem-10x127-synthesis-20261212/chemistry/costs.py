import math,csv
from dfthcsos.verify import heuristic_costs
old=46.861527871892655
ref=46.86152787070732
target=ref*12792*405
cases=[(9,127,45),(10,127,38),(10,127,39),(10,127,40),(9,111,45),(12,95,34),(12,95,32),(12,96,34),(12,95,35),(12,95,36),(12,111,34),(11,111,37),(10,127,41),(13,95,32),(13,95,33),(13,95,34),(12,111,36),(9,127,44),(9,127,43),(9,127,42),(9,127,41),(9,127,40)]
def run(r,b,c):
 a=heuristic_costs(76,r,b,c,7)
 q=a['persistent_qubits']+35+max(a['temporary_qubits'],82)
 t=a['toffoli']
 def cap(x):return math.ceil((target/(x*q)-t)/2)-1
 return dict(R=r,B=b,C=c,RB=r*b,RC=r*c,params_W=r*b*c,Q=q,H=t,cost_3202=(t+2*3202)*old*q,gain_pct_3202=100*(1-(t+6404)*q/(405*12826)),cost_3185=(t+6370)*ref*q,gain_pct_3185=100*(1-(t+6370)*q/(405*12792)),maxA_same_lambda_vs3185=cap(ref),maxA_at47_vs3185=cap(47),maxA_at48_vs3185=cap(48),lambda_at3272=target/(q*(t+6544)),gain_pct_3272_vs3185=100*(1-(t+6544)*q/(405*12792)))
with open('chemistry/cost.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=run(*cases[0]).keys());w.writeheader()
 for shape in cases:
  row=run(*shape);w.writerow(row)
  print(shape,*[round(row[n],4) for n in ('H','Q','gain_pct_3185','maxA_same_lambda_vs3185','maxA_at48_vs3185','lambda_at3272','gain_pct_3272_vs3185')])
