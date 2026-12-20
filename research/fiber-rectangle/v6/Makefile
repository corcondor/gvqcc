.PHONY: all check papers data lean
all: check
check: papers data lean

papers:
	@set -eu; export SOURCE_DATE_EPOCH=1782864000; \
	for doc in tensors lattice; do \
	  for pass in 1 2 3; do \
	    pdflatex -interaction=nonstopmode -halt-on-error $$doc.tex >/dev/null || { tail -40 $$doc.log; exit 1; }; \
	  done; \
	  if grep -E 'Overfull|undefined references|Citation .* undefined|Reference .* undefined|Rerun to get' $$doc.log; then exit 1; fi; \
	  grep 'Output written' $$doc.log; \
	done

data:
	@set -eu; tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; \
	$(CXX) -std=c++17 -O3 -Wall -Wextra -Werror census.cpp -o "$$tmp/census"; \
	"$$tmp/census" 8 > "$$tmp/census.json"; diff -u census.json "$$tmp/census.json"; \
	python3 -B checkerboard.py > "$$tmp/board"; diff -u checkerboard.json "$$tmp/board"; \
	python3 -B verify.py > "$$tmp/check"; diff -u checks.json "$$tmp/check"; \
	echo 'Enumeration, integer counts and cross-checks match'

lean:
	@set -eu; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	cd ../v4/lean; lake build NCV.RectangleVI NCV.MixedVI NCV.SecondMomentVI; \
	lake env lean ../../v6/AuditVI.lean > "$$tmp"; diff -u ../../v6/lean-audit.txt "$$tmp"; \
	echo 'Part VI Lean audit matches'
