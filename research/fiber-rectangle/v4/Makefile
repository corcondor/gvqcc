.PHONY: all check pdf lean check-data
all: check
check: pdf lean check-data

pdf:
	@set -eu; cd paper; export SOURCE_DATE_EPOCH=1782864000; \
	for doc in vectors hamilton; do \
	  for pass in 1 2; do \
	    pdflatex -interaction=nonstopmode -halt-on-error $$doc.tex > /dev/null || { tail -50 $$doc.log; exit 1; }; \
	  done; \
	  if grep -E 'Overfull|undefined references|Citation .* undefined|Reference .* undefined' $$doc.log; then exit 1; fi; \
	  grep 'Output written' $$doc.log; \
	done

lean:
	@set -eu; cd lean; lake build; \
	out=$$(mktemp); trap 'rm -f "$$out"' EXIT; \
	lake env lean Audit.lean > "$$out"; \
	diff -u ../lean-audit.txt "$$out"; echo 'Lean audit matches'

check-data:
	@set -eu; out=$$(mktemp); trap 'rm -f "$$out"' EXIT; \
	python3 -B verify.py > "$$out"; diff -u checks.json "$$out"; echo 'Exact checks match'
