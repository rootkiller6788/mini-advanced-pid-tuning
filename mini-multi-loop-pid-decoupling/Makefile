# ============================================================================
# Makefile for mini-multi-loop-pid-decoupling
# Part of mini-control-engineering-practice
# Submodule of 2. mini-advanced-pid-tuning
# ============================================================================

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -g -Iinclude
LDFLAGS = -lm

SRC = src/decoupling_core.c \
      src/relative_gain_array.c \
      src/decoupling_matrix.c \
      src/mimo_pid_controller.c \
      src/interaction_analysis.c \
      src/decoupling_methods.c \
      src/decoupling_advanced.c

TEST_SRC = tests/test_mimo_decoupling.c
TEST_BIN = test_mimo_decoupling

EXAMPLE_BINS = example_wood_berry example_reactor example_hvac

.PHONY: all test examples clean run-examples check

all: $(TEST_BIN) examples

$(TEST_BIN): $(SRC) $(TEST_SRC) include/*.h
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(SRC) $(TEST_SRC) $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

examples: $(EXAMPLE_BINS)

example_wood_berry: examples/example_wood_berry.c $(SRC) include/*.h
	$(CC) $(CFLAGS) -o $@ examples/example_wood_berry.c $(SRC) $(LDFLAGS)

example_reactor: examples/example_reactor.c $(SRC) include/*.h
	$(CC) $(CFLAGS) -o $@ examples/example_reactor.c $(SRC) $(LDFLAGS)

example_hvac: examples/example_hvac.c $(SRC) include/*.h
	$(CC) $(CFLAGS) -o $@ examples/example_hvac.c $(SRC) $(LDFLAGS)

run-examples: examples
	./example_wood_berry
	./example_reactor
	./example_hvac

# Safety checks per SKILL.md §10
check:
	@echo "=== Filler Pattern Scan ==="
	@grep -rn "_fn" --include="*.c" --include="*.h" . | grep -E "_fn[0-9]" || true
	@grep -rn "_aux" --include="*.c" --include="*.h" . | grep -E "_aux[0-9]" || true
	@grep -rn "_ext" --include="*.c" --include="*.h" . | grep -E "_ext[0-9]" || true
	@grep -rn "algorithm variant" --include="*.c" . || true
	@grep -rn "auxiliary function" --include="*.c" . || true
	@grep -rn "extension point" --include="*.c" . || true
	@grep -rn "supplemental assert" --include="*.c" . || true
	@grep -rn "by trivial" --include="*.lean" . || true
	@grep -rn "\bsorry\b" --include="*.lean" . || true
	@grep -rn "traceability_matrix.*:=\s*\[\]" --include="*.lean" . || true
	@echo "=== Stub Detection (<200 byte .c files) ==="
	@find . -name "*.c" -size -200c -exec echo "SUSPECT: {}" \;
	@echo "=== TODO/FIXME/stub/placeholder Scan ==="
	@grep -rn "TODO\|FIXME\|stub\|placeholder" --include="*.c" --include="*.h" --include="*.lean" . || true
	@echo "=== Line Count (include/ + src/) ==="
	@echo -n "Total lines: "
	@find . \( -path "*/include/*.h" -o -path "*/src/*.c" -o -path "*/src/*.lean" \) -exec cat {} + | wc -l

clean:
	rm -f $(TEST_BIN) $(EXAMPLE_BINS)
	rm -f src/*.o tests/*.o tests/*.exe
