.PHONY: all check paper data lean
all: check
check: paper data lean

paper:
	@set -eu; export SOURCE_DATE_EPOCH=1782864000; \
	for pass in 1 2 3; do \
	  pdflatex -interaction=nonstopmode -halt-on-error rigidity.tex >/dev/null || { tail -40 rigidity.log; exit 1; }; \
	done; \
	if grep -E 'Overfull|undefined references|Citation .* undefined|Reference .* undefined|Rerun to get' rigidity.log; then exit 1; fi; \
	grep 'Output written' rigidity.log

data:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	python3 -B verify.py > "$$tmp"; diff -u checks.json "$$tmp"; \
	echo 'Part VII exact checks match'

lean:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	cd ../v4/lean; lake build NCV.OrbitVII NCV.DiagramVII NCV.CutVII NCV.CubeVII; \
	lake env lean ../../v7/AuditVII.lean > "$$tmp"; diff -u ../../v7/lean-audit.txt "$$tmp"; \
	echo 'Part VII Lean audit matches'
