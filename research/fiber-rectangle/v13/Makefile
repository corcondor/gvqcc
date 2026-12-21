.PHONY: all check papers data lean
all: check
check: papers data lean
DOCS = fold register quarter program rounds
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
	python3 -B fold.py > "$$tmp"; diff -u fold.txt "$$tmp"; \
	python3 -B verify.py > "$$tmp"; diff -u checks.json "$$tmp"; \
	echo 'Part XIII exact checks match'

lean:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	cd ../v4/lean; lake build NCV.BarrierXIII NCV.RankXIII; \
	lake env lean ../../v13/AuditXIII.lean > "$$tmp"; diff -u ../../v13/lean-audit.txt "$$tmp"; \
	echo 'Part XIII Lean audit matches'
