.PHONY: all check papers data lean
all: check
check: papers data lean
DOCS = parity towers plateau bands barrier trees distant links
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
	echo 'Part X exact checks match'

lean:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	cd ../v4/lean; lake build NCV.TraceX NCV.SupportX NCV.TaitX NCV.ForestX; \
	lake env lean ../../v10/AuditX.lean > "$$tmp"; diff -u ../../v10/lean-audit.txt "$$tmp"; \
	echo 'Part X Lean audit matches'
