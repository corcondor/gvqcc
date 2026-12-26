.PHONY: all check papers data lean algebra
all: check
check: papers data algebra lean
DOCS = covers flags ternary elementary simple restrictions realize
# If SymPy 1.14.0 is already installed: make check PYSYM=python3
PYSYM ?= uv run --with sympy==1.14.0 python
papers:
	@set -eu; export SOURCE_DATE_EPOCH=1782864000; \
	for doc in $(DOCS); do \
	  for pass in 1 2 3; do \
	    pdflatex -interaction=nonstopmode -halt-on-error $$doc.tex >/dev/null || { tail -40 $$doc.log; exit 1; }; \
	  done; \
	  if grep -E 'Overfull|undefined references|Citation .* undefined|Reference .* undefined|Rerun to get' $$doc.log; then exit 1; fi; \
	  grep 'Output written' $$doc.log; \
	done

data:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	python3 -B verify.py > "$$tmp"; diff -u checks.json "$$tmp"; \
	python3 -B atlas.py > "$$tmp"; diff -u atlas.svg "$$tmp"; \
	python3 -B atlas.py --edges > "$$tmp"; diff -u testgraphs.json "$$tmp"; \
	echo 'Part XI exact checks match'

algebra:
	$(PYSYM) -B prism_check.py

lean:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	cd ../v4/lean; lake build NCV.CubeXI NCV.PrismXI NCV.FlagXI NCV.CoverXI NCV.HeawoodXI; \
	lake env lean ../../v11/AuditXI.lean > "$$tmp"; diff -u ../../v11/lean-audit.txt "$$tmp"; \
	echo 'Part XI Lean audit matches'
