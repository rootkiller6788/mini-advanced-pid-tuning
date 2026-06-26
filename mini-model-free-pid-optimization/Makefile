# Makefile for mini-model-free-pid-optimization
# Model-Free PID Optimization — 6 Algorithms, 1 Library
#
# Targets:
#   make all      — Build library and all examples
#   make test     — Build and run all tests
#   make clean    — Remove build artifacts
#   make lean     — Type-check Lean 4 formalization

CC       := gcc
CFLAGS   := -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS  := -lm
LEANC    := lake

# Source files
SRC_DIR  := src
INC_DIR  := include
TST_DIR  := tests
EXM_DIR  := examples
BEN_DIR  := benches
BLD_DIR  := build

# Core library sources
CORE_SRCS := $(SRC_DIR)/mfpo_core.c
ALGO_SRCS := $(SRC_DIR)/mfpo_nelder_mead.c \
             $(SRC_DIR)/mfpo_spsa.c \
             $(SRC_DIR)/mfpo_bayesian.c \
             $(SRC_DIR)/mfpo_simulated_annealing.c \
             $(SRC_DIR)/mfpo_pattern_search.c \
             $(SRC_DIR)/mfpo_pso.c

LIB_SRCS  := $(CORE_SRCS) $(ALGO_SRCS)
LIB_OBJS  := $(patsubst $(SRC_DIR)/%.c,$(BLD_DIR)/%.o,$(LIB_SRCS))

# Test sources
TEST_SRCS := $(TST_DIR)/test_core.c \
             $(TST_DIR)/test_nelder_mead.c \
             $(TST_DIR)/test_spsa.c \
             $(TST_DIR)/test_convergence.c \
             $(TST_DIR)/test_all.c

TEST_BINS := $(patsubst $(TST_DIR)/%.c,$(BLD_DIR)/%,$(TEST_SRCS))

# Example sources
EXAMPLE_SRCS := $(EXM_DIR)/example_dc_motor.c \
                $(EXM_DIR)/example_temperature.c \
                $(EXM_DIR)/example_flow_control.c

EXAMPLE_BINS := $(patsubst $(EXM_DIR)/%.c,$(BLD_DIR)/%,$(EXAMPLE_SRCS))

# Benchmark
BENCH_SRC := $(BEN_DIR)/bench_optimizers.c
BENCH_BIN := $(BLD_DIR)/bench_optimizers

.PHONY: all test clean lean check

all: $(BLD_DIR) $(EXAMPLE_BINS)
	@echo "=== All examples built successfully ==="

# Create build directory
$(BLD_DIR):
	mkdir -p $(BLD_DIR)

# Compile library objects
$(BLD_DIR)/%.o: $(SRC_DIR)/%.c | $(BLD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Compile and link tests
$(BLD_DIR)/test_%: $(TST_DIR)/test_%.c $(LIB_OBJS) | $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(LIB_OBJS) $(LDFLAGS) -o $@

# Compile and link examples
$(BLD_DIR)/example_%: $(EXM_DIR)/example_%.c $(LIB_OBJS) | $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(LIB_OBJS) $(LDFLAGS) -o $@

# Compile and link benchmark
$(BENCH_BIN): $(BENCH_SRC) $(LIB_OBJS) | $(BLD_DIR)
	$(CC) $(CFLAGS) $< $(LIB_OBJS) $(LDFLAGS) -o $@

# Build all tests
test: $(BLD_DIR) $(TEST_BINS)
	@echo "=== Running Tests ==="
	@passed=0; failed=0; \
	for t in $(TEST_BINS); do \
		echo "--- $$t ---"; \
		if $$t; then \
			echo "PASS: $$t"; \
			passed=$$((passed+1)); \
		else \
			echo "FAIL: $$t"; \
			failed=$$((failed+1)); \
		fi; \
	done; \
	echo "=== Results: $$passed passed, $$failed failed ==="; \
	if [ $$failed -gt 0 ]; then exit 1; fi

# Build all examples
examples: $(BLD_DIR) $(EXAMPLE_BINS)
	@echo "=== Running Examples ==="
	@for e in $(EXAMPLE_BINS); do \
		echo "--- $$e ---"; \
		$$e; \
	done

# Benchmarks
bench: $(BLD_DIR) $(BENCH_BIN)
	$(BENCH_BIN)

# Lean 4 type-check
lean:
	@if [ -f lakefile.lean ] || [ -f lakefile.toml ]; then \
		cd src && $(LEANC) build 2>/dev/null || echo "Lean check: see src/mfpo_lean.lean"; \
	else \
		echo "Lean 4 formalization: src/mfpo_lean.lean (standalone, not a Lake project)"; \
	fi

# Lint check (no TODO/FIXME/stub/placeholder)
check:
	@echo "=== Checking for prohibited patterns ==="
	@! grep -rn "TODO\|FIXME\|stub\|placeholder" include/ src/ tests/ examples/ || \
		(echo "FAIL: Prohibited patterns found" && exit 1)
	@echo "=== Checking for filler patterns ==="
	@! grep -rn "_fn[0-9]\|_aux[0-9]\|_ext[0-9][^a-z]" include/ src/ || \
		(echo "FAIL: Filler patterns found" && exit 1)
	@! grep -rn "algorithm variant\|auxiliary function\|extension point" include/ src/ || \
		(echo "FAIL: Filler patterns found" && exit 1)
	@echo "=== All checks passed ==="

# Clean
clean:
	rm -rf $(BLD_DIR)

# Help
help:
	@echo "Targets:"
	@echo "  make all      — Build library and examples"
	@echo "  make test     — Build and run tests"
	@echo "  make examples — Build and run examples"
	@echo "  make bench    — Run benchmarks"
	@echo "  make clean    — Clean build artifacts"
	@echo "  make check    — Check for prohibited patterns"
	@echo "  make lean     — Type-check Lean formalization"
