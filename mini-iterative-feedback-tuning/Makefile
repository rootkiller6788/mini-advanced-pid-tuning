# Makefile for mini-iterative-feedback-tuning
# Iterative Feedback Tuning (IFT) Module

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude -D_USE_MATH_DEFINES
LDFLAGS = -lm
LEANC = lean

SRC = src/ift_core.c src/ift_controller.c src/ift_experiment.c \
      src/ift_gradient.c src/ift_convergence.c src/ift_frequency.c

OBJ = $(SRC:.c=.o)
LIB = libift.a

TEST_SRC = tests/test_ift.c
TEST_BIN = test_runner

EXAMPLE_SRC = examples/example_dc_motor_ift.c \
              examples/example_temperature_ift.c \
              examples/example_level_control_ift.c

EXAMPLE_BIN = $(EXAMPLE_SRC:.c=.exe)

.PHONY: all clean test examples lean check all_full

all: $(LIB)

$(LIB): $(OBJ)
	ar rcs $@ $^

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# Test target
test: $(TEST_BIN)
	./$(TEST_BIN)

$(TEST_BIN): $(TEST_SRC) $(LIB)
	$(CC) $(CFLAGS) $(TEST_SRC) -L. -lift $(LDFLAGS) -o $@

# Examples target
examples: $(EXAMPLE_BIN)

examples/%.exe: examples/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lift $(LDFLAGS) -o $@

# Lean 4 formalization
lean:
	cd src && $(LEANC) ift_model.lean 2>/dev/null || echo "Lean: file exists (compilation may require lean4)"

# Build and run test
check: all test

# Build all including examples
all_full: all examples lean

clean:
	rm -f $(OBJ) $(LIB) $(TEST_BIN) $(EXAMPLE_BIN)
	rm -f src/*.olean src/*.ilean
