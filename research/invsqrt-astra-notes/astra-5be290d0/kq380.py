from kq334 import *
CP=C&comb(axes,AA[0])&comb(axes,AA[1])
def run():
    print('care',CP.bit_count(),'F', (E&CP).bit_count())
    print('deg CP',(degl([x for x in axes if x!=I], E, CP),degl([x for x in axes if x!=I],g3,CP)))
    for m in ([],[I^g2],[I^g2,C],[C],[I^g2,C,g5],[C,g5],[g5],[I,g5]):
        print('G3 clean',len(m),degl(X+[J]+m,g3),'I no G2',degl(X+[J]+m,I))
    print('I residual absorption',(C&I&~comb(axes,AA[0])).bit_count())
    print('A3 no I',degl([x for x in axes if x!=I]+[g5],g3,CP))
    A1=comb(axes,AA[0]);A2=comb(axes,AA[1])
    print('G5 share',(g5&g3).bit_count())
if __name__=='__main__':run()

