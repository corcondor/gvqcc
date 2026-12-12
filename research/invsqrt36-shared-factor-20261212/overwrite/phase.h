// Required phase dictionary: all affine and quadratic forms in X,F plus
// the L24236 tap. Six further truth vectors are granted for free (a relaxation).
void phase_columns(Basis&ht){
 ht.add(late);ht.add(M);ht.add(F);
 for(int i=0;i<7;i++){ht.add(v[i]);ht.add(v[i]&F);for(int j=0;j<i;j++)ht.add(v[i]&v[j]);}
 assert(ht.rank()==37);
 ht.add((U(0x0000000000000000ULL)<<64) | U(0x00000fffff0f0000ULL));
 ht.add((U(0x0000000000000011ULL)<<64) | U(0x0420442248020800ULL));
 ht.add((U(0x0000000000010005ULL)<<64) | U(0x043044360c050c00ULL));
 ht.add((U(0x0000000000020000ULL)<<64) | U(0x0000400040000000ULL));
 ht.add((U(0x0000000001000105ULL)<<64) | U(0x015041fa13050900ULL));
 ht.add((U(0x0000001000000105ULL)<<64) | U(0x045005c940050900ULL));
 assert(ht.rank()==43);
}
