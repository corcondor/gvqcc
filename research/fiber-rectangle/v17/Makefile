.PHONY: all check papers data lean
all: check
check: papers data lean
DOCS = core cubes elliptic
LEAN_DIR ?= ../v4/lean
papers:
	@set -eu; export SOURCE_DATE_EPOCH=1782864000; \
	for doc in $(DOCS); do \
	  for pass in 1 2 3; do \
	    pdflatex -interaction=nonstopmode -halt-on-error $$doc.tex >/dev/null || { tail -35 $$doc.log; exit 1; }; \
	  done; \
	  if grep -E 'Overfull|undefined references|Citation .* undefined|Reference .* undefined|Rerun to get' $$doc.log; then exit 1; fi; \
	  grep 'Output written' $$doc.log; \
	done

data:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	python3 -B verify.py > "$$tmp"; diff -u checks.json "$$tmp"; \
	python3 -B hrit.py < example.json > "$$tmp"; diff -u diagnosis.json "$$tmp"; \
	python3 -B stress.py > "$$tmp"; diff -u stress.txt "$$tmp"; \
	python3 -B torus.py; echo 'Exact data matched; analytic checks passed within tolerances'

lean:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; base=$$(pwd); \
	cd "$(LEAN_DIR)"; lake build NCV.QuotientXVII NCV.FaceXVII NCV.CubeXVII NCV.TorusXVII; \
	lake env lean "$$base/AuditXVII.lean" > "$$tmp"; diff -u "$$base/lean-audit.txt" "$$tmp"; \
	echo 'Part XVII Lean audit matches'
