// SPDX-License-Identifier: Apache-2.0
// Original decoder builder Syed Asad Ali; retain upstream LICENSE and NOTICE.
// These are the local emission identities used by the complete compiler.
// Stream operations: bx(t,c)=conditional XOR t by c; emit(SET0,t,guard)=conditional clear.
// Distinct scratch bits a,b,z; a becomes sum, b carry; z becomes dead.
template<class Stream> void carry_save3(Stream& s, unsigned a, unsigned b, unsigned z) {
  s.bx(a,b); s.bx(b,z);
  s.emit({64,0,0,0,0,b,a,true});
  s.bx(b,z); s.bx(a,z);
}
template<class Stream> void carry_save2(Stream& s,unsigned a,unsigned b) {
  s.bx(a,b); s.emit({64,0,0,0,0,b,a,true});
}
// Read-before-definition rule: initially E[0..49139] and initialized score
// bits are defined. A direct or scope guard is a read. XOR or guarded write
// reads its old target conservatively; unconditional SET0/SET1 at depth zero
// defines its target. Include all 110571 tail-live bits as final reads.
// Objective scratch allocator excludes all tail-live bits and public E bits.
// 12096 weighted operand slots, 12080 full adders, 8 half adders; 16-bit result.
// Collision pre-screen: first 1783910 original prefix instructions, first
// 1024 12-bit rows at classical base 105732; odd-even merge sorting, reflected
// Gray compare with redundant low binary bit, 24063 comparators per chart.
// For each sorted adjacent pair, equality extends the run by one; otherwise
// reset run to zero. Sum run lengths = sum_v choose(hist[v],2), 19-bit count.
// Select chart 4:4078:R strictly when its collision count exceeds 0:1021:R.
// Five original charts remain fixed; full exact cost evaluates only six charts.
// This header is a local excerpt, not the complete KMB generator.
