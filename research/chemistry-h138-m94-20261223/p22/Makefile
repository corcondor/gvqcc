CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
PYTHON ?= python3

search: search.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

.PHONY: replay verify
replay: search
	$(PYTHON) stage0.py

verify:
	$(PYTHON) stage0.py --verify
