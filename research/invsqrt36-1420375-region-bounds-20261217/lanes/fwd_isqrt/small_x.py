import sys, math
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import numpy as np, fsim
C = fsim.load()
xs = np.array([1, 2, 3, 4, 5, 6, 7, 8, 12, 15, 16])
order = [('r2',1),('r3',14),('r4',15),('r5',18),('r6',34),('r7',16),('r8',35),('r9',8),('r10',20),('r11',12),('r12',33),('r13',10),('r14',5),('r15',6),('r16',11),('r17',2),('r18',19),('r19',4),('r20',3),('r21',0),('r22',32),('r23',22),('r24',31),('r25',25),('r26',29)]
comp = {'r10','r11','r12','r13','r14','r15','r16','r17','r18','r19','r20','r21','r22','r23','r24','r25','r26'}
qd = fsim.quantities(xs)
st = fsim.init_sample(C, xs); sn = fsim.run_sample(C, st, 0, 2783, snaps=[790, 2783])
for i, x in enumerate(xs):
    N = int(qd['N'][i]); r = math.isqrt(N << 30)  # 26 bits (r1..r26)
    exact = ''.join(str((r >> (25 - j)) & 1) for j in range(1, 26))
    got = '1' + ''.join(str(int(sn[2783][q][i]) ^ (1 if nm in comp else 0)) for nm, q in order)
    print('x=%d k=%d exact %s got %s  k-wires q13 q17 q28 q30 = %s' % (x, qd['k'][i], exact, got, [int(sn[2783][q][i]) for q in (13,17,28,30)]))
