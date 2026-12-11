"""Check every expected Lean theorem and permit only the standard axioms."""
from pathlib import Path
import re
import sys

expected = {
    "recorded_35_costs", "core_width", "record_capacity", "record_coefficients",
    "surviving_prefix_tests", "guarded_dirty_loan", "dirty_hmr_loses_value",
    "ccz_debt", "hmr_mask_contraction", "phase_cancellation", "merge_split",
    "merge_is_disjoint", "fermatFactors_succ", "balanced_cost_closed", "locator_budget",
}
seen = set()
pattern = re.compile(r"'DqiTimeSpace\.(\w+)' (?:does not depend on any axioms|depends on axioms: \[([^\]]*)\])")
for match in pattern.finditer(Path(sys.argv[1]).read_text(encoding="utf-8-sig")):
    name, axioms = match.groups()
    assert name not in seen
    assert not axioms or set(axioms.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
    seen.add(name)
assert seen == expected, expected ^ seen
print(f"Audited {len(seen)} Lean declarations.")
