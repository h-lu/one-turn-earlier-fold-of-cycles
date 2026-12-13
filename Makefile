SHELL := /bin/bash
export SOURCE_DATE_EPOCH := 1797163200
export FORCE_SOURCE_DATE := 1
export OPENBLAS_NUM_THREADS := 1
export OMP_NUM_THREADS := 1
export PYTHONDONTWRITEBYTECODE := 1
BUILD ?= .build
PYTHON ?= python3
CXX ?= g++
FLAGS := -std=c++20 -O3 -Wall -Wextra
SOURCES := paper.tex references.tex math-unicode.tex $(wildcard sections/*.tex)
ART := figures/limit.pdf figures/peaks.pdf figures/contrast.pdf
HEADERS := $(wildcard reproduction/*.hpp)
PROOF := reproduction/enclose.cpp $(HEADERS)
PLOT := reproduction/contrast.cpp $(HEADERS)

.PHONY: all pdf figures quick check refine physical verify

all: pdf

pdf: $(SOURCES) $(ART)
	@mkdir -p "$(BUILD)"
	@set -e; for i in 1 2 3; do \
		pdflatex -file-line-error -interaction=nonstopmode -halt-on-error \
		 -output-directory="$(BUILD)" paper.tex >"$(BUILD)/pass-$$i.log" \
		 || { tail -70 "$(BUILD)/pass-$$i.log"; exit 1; }; \
	done
	@! grep -E 'undefined references|undefined citations|Rerun to get|Overfull|multiply defined|Fatal error' "$(BUILD)/paper.log"
	@cp "$(BUILD)/paper.pdf" paper.pdf

figures:
	@mkdir -p "$(BUILD)/mpl"
	@MPLCONFIGDIR="$(abspath $(BUILD))/mpl" $(PYTHON) -B figures/draw.py

quick:
	@$(PYTHON) -I -S -B reproduction/audit.py reproduction/normal.tsv reproduction/fine.tsv
	@$(PYTHON) -I -S -B reproduction/plot_bounds.py reproduction/contrast.tsv
	@$(PYTHON) -I -S -B reproduction/plot_bounds.py reproduction/contrast-fine.tsv

$(BUILD)/enclose: $(PROOF)
	@mkdir -p "$(BUILD)"
	$(CXX) $(FLAGS) reproduction/enclose.cpp -o "$@"

$(BUILD)/fine: $(PROOF)
	@mkdir -p "$(BUILD)"
	$(CXX) $(FLAGS) -DREFINED reproduction/enclose.cpp -o "$@"

$(BUILD)/contrast: $(PLOT)
	@mkdir -p "$(BUILD)"
	$(CXX) $(FLAGS) reproduction/contrast.cpp -o "$@"

$(BUILD)/contrast-fine: $(PLOT)
	@mkdir -p "$(BUILD)"
	$(CXX) $(FLAGS) -DREFINED reproduction/contrast.cpp -o "$@"

check: $(BUILD)/enclose $(BUILD)/contrast
	@"$<" > "$(BUILD)/normal.tsv"
	@$(PYTHON) -I -S -B reproduction/audit.py "$(BUILD)/normal.tsv"
	@cmp "$(BUILD)/normal.tsv" reproduction/normal.tsv
	@"$(BUILD)/contrast" > "$(BUILD)/contrast.tsv"
	@$(PYTHON) -I -S -B reproduction/plot_bounds.py "$(BUILD)/contrast.tsv"
	@cmp "$(BUILD)/contrast.tsv" reproduction/contrast.tsv

refine: $(BUILD)/fine $(BUILD)/contrast-fine
	@"$<" > "$(BUILD)/fine.tsv"
	@$(PYTHON) -I -S -B reproduction/audit.py "$(BUILD)/fine.tsv"
	@cmp "$(BUILD)/fine.tsv" reproduction/fine.tsv
	@"$(BUILD)/contrast-fine" > "$(BUILD)/contrast-fine.tsv"
	@$(PYTHON) -I -S -B reproduction/plot_bounds.py "$(BUILD)/contrast-fine.tsv"
	@cmp "$(BUILD)/contrast-fine.tsv" reproduction/contrast-fine.tsv

physical:
	@$(PYTHON) -B reproduction/physical_time.py --all
	@$(PYTHON) -B reproduction/physical_derivatives.py

verify:
	@sha256sum -c SHA256SUMS
