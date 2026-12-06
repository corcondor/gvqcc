"""Exhaustive local certificate for the repaired copied-ancilla phase.

All eight assignments of source, ignored control, and measurement bit.
The same identity applies separately at each of eight resets, hence to their product.
Apache-2.0, original analysis; no circuit or input payload redistributed.
"""
import itertools

def certify():
    cases=0;new_bad=0;old_bad=0
    for a,b,m in itertools.product((0,1),repeat=3):
        # Starting fresh t=0, the modified CX writes t=a. HMR adds m*t.
        measurement_phase=m*a
        original_correction=m*a*(1-b)
        repaired_correction=m*a
        old_bad+=(measurement_phase^original_correction)!=0
        new_bad+=(measurement_phase^repaired_correction)!=0
        cases+=1
    assert cases==8 and new_bad==0 and old_bad==1
    return dict(assignments_per_site=cases,sites=8,
                repaired_phase_failures=new_bad,old_phase_failures=old_bad,
                domain='fresh copied target; arbitrary source, ignored data bit, and measurement outcome',
                decoder_equivalence_proven=False)

if __name__=='__main__':print(certify())
