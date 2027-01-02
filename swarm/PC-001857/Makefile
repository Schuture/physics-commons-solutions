CXX ?= g++
ARCH_FLAGS := $(if $(filter x86_64 amd64,$(shell uname -m)),-msse4.2,)
CXXFLAGS := -std=c++17 -O3 -ffp-contract=off $(ARCH_FLAGS) -Wall -Wextra
PYTHON ?= python3
DATA ?= data
OUT ?= .
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

.NOTPARALLEL:
.PHONY: all test simulate audit evaluate figures validate refinement splits results verify
all: gen_aqs test_engine

gen_aqs: gen_aqs.cpp glass2d.hpp
	$(CXX) $(CXXFLAGS) $< -o $@

test_engine: test_engine.cpp gen_aqs.cpp glass2d.hpp
	$(CXX) $(CXXFLAGS) $< -o $@

test: test_engine
	mkdir -p "$(OUT)"
	./test_engine > "$(OUT)/engine_checks.json"
	cat "$(OUT)/engine_checks.json"

simulate: gen_aqs
	$(PYTHON) generate.py --out "$(DATA)"

audit:
	$(PYTHON) audit.py --data "$(DATA)" --out "$(OUT)"

evaluate:
	$(PYTHON) extract_and_eval.py --data "$(DATA)" --out "$(OUT)"

figures:
	$(PYTHON) summarize_and_plot.py --prefix "$(OUT)/n400" --outdir "$(OUT)"

validate:
	$(PYTHON) validate.py --data "$(DATA)" --results "$(OUT)"

refinement: gen_aqs
	$(PYTHON) step_refinement.py --data "$(DATA)" --out "$(OUT)"

splits:
	$(PYTHON) split_check.py --data "$(DATA)" --out "$(OUT)"

results: test audit evaluate figures validate
	$(PYTHON) record.py --results "$(OUT)"

verify:
	$(PYTHON) posted_record.py
	$(PYTHON) pack_data.py --verify-only
	$(PYTHON) record.py --results "$(OUT)" --verify
