.PHONY: all check papers data lean
all: check
check: papers data lean

papers:
	@set -eu; export SOURCE_DATE_EPOCH=1782864000; \
	for doc in rings gates; do \
	  for pass in 1 2 3; do \
	    pdflatex -interaction=nonstopmode -halt-on-error $$doc.tex >/dev/null || { tail -40 $$doc.log; exit 1; }; \
	  done; \
	  if grep -E 'Overfull|undefined references|Citation .* undefined|Reference .* undefined|Rerun to get' $$doc.log; then exit 1; fi; \
	  grep 'Output written' $$doc.log; \
	done

data:
	@set -eu; tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; \
	python3 -B gates.py 4 > "$$tmp/pair"; diff -u pair4.json "$$tmp/pair"; \
	python3 -B necklaces.py > "$$tmp/necklaces"; diff -u necklaces.csv "$$tmp/necklaces"; \
	python3 -B verify.py > "$$tmp/check"; diff -u checks.json "$$tmp/check"; \
	echo 'Part VIII exact checks match'

lean:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	cd ../v4/lean; lake build NCV.KernelVIII NCV.GateVIII NCV.TransferVIII NCV.RingsVIII; \
	lake env lean ../../v8/AuditVIII.lean > "$$tmp"; diff -u ../../v8/lean-audit.txt "$$tmp"; \
	echo 'Part VIII Lean audit matches'
