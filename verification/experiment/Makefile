CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -fopenmp
THREADS ?= 8
PYTHON ?= python3
export OPENBLAS_NUM_THREADS=1
.PHONY: results build data verify test pdf

results:
	$(PYTHON) analyze.py
	$(PYTHON) tables.py

build: check sample rectangle collar orbit

check sample rectangle collar orbit: %: %.cpp solver.hpp
	$(CXX) $(CXXFLAGS) $< -o $@

test: check
	@set -e; while read L N rest; do ./check $$L $$N; done < tests.log

verify:
	$(PYTHON) verify_subset.py

data: build
	$(PYTHON) batch.py $(THREADS)
	$(PYTHON) rectangle_batch.py $(THREADS)
	$(PYTHON) collar_batch.py $(THREADS)
	$(PYTHON) orbit_batch.py $(THREADS)
	$(PYTHON) analyze.py --pack
	$(PYTHON) tables.py

pdf: results
	@set -e; for round in 1 2 3; do pdflatex -halt-on-error -interaction=nonstopmode EA_window_experiment.tex; done
