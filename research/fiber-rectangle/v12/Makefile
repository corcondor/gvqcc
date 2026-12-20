.PHONY: all check papers data lean support
all: check
check: papers data lean support
DOCS = sewing ten four slices positive sharp port rims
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
	python3 -B handle.py > "$$tmp"; diff -u handle.json "$$tmp"; \
	python3 -B rims.py > "$$tmp"; diff -u rims.txt "$$tmp"; \
	echo 'Part XII exact checks match'

support:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	sh support.sh > "$$tmp"; diff -u support.txt "$$tmp"; cat "$$tmp"

lean:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	cd ../v4/lean; lake build NCV.HandleXII NCV.CardyXII NCV.GenusXII NCV.SewXII; \
	lake env lean ../../v12/AuditXII.lean > "$$tmp"; diff -u ../../v12/lean-audit.txt "$$tmp"; \
	echo 'Part XII Lean audit matches'
