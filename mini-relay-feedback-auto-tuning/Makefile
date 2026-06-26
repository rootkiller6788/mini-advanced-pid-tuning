# Makefile for mini-relay-feedback-auto-tuning
# Submodule of 2. mini-advanced-pid-tuning

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -g -Iinclude
LDFLAGS = -lm

SRC = src/relay_feedback_core.c \
      src/relay_describing_function.c \
      src/relay_pid_tuning_rules.c \
      src/relay_auto_tuner.c \
      src/relay_anti_windup.c \
      src/relay_process_models.c \
      src/relay_advanced_analysis.c

TEST_SRC = tests/test_relay_feedback.c
TEST_BIN = test_relay_feedback

EXAMPLE_BINS = example_relay_experiment example_auto_tune example_compare_tuning

.PHONY: all test examples clean run-examples check

all: $(TEST_BIN) examples

$(TEST_BIN): $(SRC) $(TEST_SRC) include/*.h
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(SRC) $(TEST_SRC) $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

examples: $(EXAMPLE_BINS)

example_relay_experiment: examples/example_relay_experiment.c $(SRC) include/*.h
	$(CC) $(CFLAGS) -o $@ examples/example_relay_experiment.c $(SRC) $(LDFLAGS)

example_auto_tune: examples/example_auto_tune.c $(SRC) include/*.h
	$(CC) $(CFLAGS) -o $@ examples/example_auto_tune.c $(SRC) $(LDFLAGS)

example_compare_tuning: examples/example_compare_tuning.c $(SRC) include/*.h
	$(CC) $(CFLAGS) -o $@ examples/example_compare_tuning.c $(SRC) $(LDFLAGS)

run-examples: examples
	./example_relay_experiment
	./example_auto_tune
	./example_compare_tuning

check:
	@echo === Filler Pattern Scan ===
	@grep -rn "_fn[0-9]" --include="*.c" --include="*.h" . || true
	@grep -rn "_aux[0-9]" --include="*.c" --include="*.h" . || true
	@grep -rn "_ext[0-9]" --include="*.c" --include="*.h" . || true
	@grep -rn "algorithm variant" --include="*.c" . || true
	@grep -rn "supplemental assert" --include="*.c" . || true
	@grep -rn "by trivial" --include="*.lean" . || true
	@grep -rn "\bsorry\b" --include="*.lean" . || true
	@echo === TODO/FIXME/stub/placeholder Scan ===
	@grep -rn "TODO\|FIXME\|stub\|placeholder" --include="*.c" --include="*.h" --include="*.lean" . || true
	@echo === Line Count include and src ===
	@echo -n "Total lines: "
	@wc -l include/*.h src/*.c src/*.lean 2>/dev/null || true

clean:
	rm -f $(TEST_BIN) $(EXAMPLE_BINS)
	rm -f *.exe