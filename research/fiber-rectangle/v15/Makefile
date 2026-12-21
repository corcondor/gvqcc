.PHONY: all check papers data lean
all: check
check: papers data lean
DOCS = qutrit lower family tangent edge walk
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
	for task in verify family tangent walk; do python3 -B $$task.py >> "$$tmp"; done; \
	diff -u checks.txt "$$tmp"; python3 -B edge.py > "$$tmp"; diff -u edge.txt "$$tmp"; echo 'Part XV exact checks match'

lean:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; base=$$(pwd); \
	cd "$(LEAN_DIR)"; lake build NCV.QutritXV NCV.FrameXV NCV.CubicXV; \
	lake env lean "$$base/AuditXV.lean" > "$$tmp"; diff -u "$$base/lean-audit.txt" "$$tmp"; \
	echo 'Part XV Lean audit matches'
