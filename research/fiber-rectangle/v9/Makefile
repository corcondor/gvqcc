.PHONY: all check papers data lean
all: check
check: papers data lean
# Set PYNUM to a Python 3 with NumPy already present to work offline.
PYNUM ?= uv run --with numpy==2.5.5 python
papers:
	@set -eu; export SOURCE_DATE_EPOCH=1782864000; \
	for doc in cubic examples; do \
	  for pass in 1 2 3; do \
	    pdflatex -interaction=nonstopmode -halt-on-error $$doc.tex >/dev/null || { tail -40 $$doc.log; exit 1; }; \
	  done; \
	  if grep -E 'Overfull|undefined references|Citation .* undefined|Reference .* undefined|Rerun to get' $$doc.log; then exit 1; fi; \
	  grep 'Output written' $$doc.log; \
	done

data:
	@set -eu; tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; \
	python3 -B rotors.py > "$$tmp/rotors"; diff -u rotors.json "$$tmp/rotors"; \
	$(PYNUM) -B verify.py > "$$tmp/check"; diff -u checks.json "$$tmp/check"; \
	echo 'Part IX exact checks match'

lean:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	cd ../v4/lean; lake build NCV.OrbitIX NCV.DropIX NCV.KrylovIX NCV.PivotIX NCV.RotorIX; \
	lake env lean ../../v9/AuditIX.lean > "$$tmp"; diff -u ../../v9/lean-audit.txt "$$tmp"; \
	echo 'Part IX Lean audit matches'
