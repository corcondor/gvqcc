.PHONY: check papers check-hulls check-fibers census lean
check: papers check-hulls check-fibers

papers:
	@set -eu; export SOURCE_DATE_EPOCH=1782864000; \
	for doc in hulls asymptotic; do \
	  for pass in 1 2; do \
	    pdflatex -interaction=nonstopmode -halt-on-error $$doc.tex >/dev/null || { tail -40 $$doc.log; exit 1; }; \
	  done; \
	  if grep -E 'Overfull|undefined references|Citation .* undefined|Reference .* undefined' $$doc.log; then exit 1; fi; \
	  grep 'Output written' $$doc.log; \
	done

check-hulls:
	@set -eu; out=$$(mktemp); trap 'rm -f "$$out"' EXIT; \
	python3 -B check_hulls.py > "$$out"; diff -u hulls.json "$$out"; \
	python3 -B eight.py 10000000 > "$$out"; diff -u eight.json "$$out"; echo 'Hull and extremum checks match'

check-fibers:
	python3 -B check_fibers.py

census:
	@set -eu; tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; \
	$(CXX) -O3 -std=c++17 -Wall -Wextra fibers.cpp -o "$$tmp/recount"; \
	"$$tmp/recount" 11 "$$tmp/result.json"; python3 -B check_fibers.py "$$tmp/result.json"

lean:
	$(MAKE) -C ../v4 lean
