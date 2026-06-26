# mini-vrmft-data-driven-pid Makefile
# Virtual Reference Feedback Tuning for Data-Driven PID

CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -O2 -g
LDFLAGS  = -lm
INCDIR   = include
SRCDIR   = src
TSTDIR   = tests
EXDIR    = examples

# Source files
SRCS = $(SRCDIR)/vrmft.c \
       $(SRCDIR)/vrmft_filter.c \
       $(SRCDIR)/vrmft_iv.c \
       $(SRCDIR)/vrmft_validation.c \
       $(SRCDIR)/vrmft_recursive.c \
       $(SRCDIR)/vrmft_closed_loop.c

OBJS = $(SRCS:.c=.o)

# Test
TEST_SRC = $(TSTDIR)/test_vrmft.c
TEST_BIN = test_vrmft

# Examples
EX1_SRC = $(EXDIR)/example_fopdt.c
EX2_SRC = $(EXDIR)/example_temperature.c
EX3_SRC = $(EXDIR)/example_dc_motor.c
EX1_BIN = example_fopdt
EX2_BIN = example_temperature
EX3_BIN = example_dc_motor

.PHONY: all test examples clean

all: test examples

# Compile object files
%.o: %.c
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

# Test binary
$(TEST_BIN): $(OBJS) $(TEST_SRC)
	$(CC) $(CFLAGS) -I$(INCDIR) $(OBJS) $(TEST_SRC) -o $@ $(LDFLAGS)

# Example binaries
$(EX1_BIN): $(OBJS) $(EX1_SRC)
	$(CC) $(CFLAGS) -I$(INCDIR) $(OBJS) $(EX1_SRC) -o $@ $(LDFLAGS)

$(EX2_BIN): $(OBJS) $(EX2_SRC)
	$(CC) $(CFLAGS) -I$(INCDIR) $(OBJS) $(EX2_SRC) -o $@ $(LDFLAGS)

$(EX3_BIN): $(OBJS) $(EX3_SRC)
	$(CC) $(CFLAGS) -I$(INCDIR) $(OBJS) $(EX3_SRC) -o $@ $(LDFLAGS)

# Run tests
test: $(TEST_BIN)
	@echo "=== Running VRFT Test Suite ==="
	./$(TEST_BIN)

# Build examples
examples: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN)
	@echo "=== Examples built ==="
	@echo "  ./$(EX1_BIN)  - FOPDT PID tuning"
	@echo "  ./$(EX2_BIN)  - Temperature control"
	@echo "  ./$(EX3_BIN)  - DC motor speed control"

# Run all examples
run-examples: examples
	@echo "\n=== Running all examples ==="
	@echo "\n--- Example 1: FOPDT ---"
	./$(EX1_BIN)
	@echo "\n--- Example 2: Temperature ---"
	./$(EX2_BIN)
	@echo "\n--- Example 3: DC Motor ---"
	./$(EX3_BIN)

# Clean
clean:
	rm -f $(OBJS) $(TEST_BIN) $(EX1_BIN) $(EX2_BIN) $(EX3_BIN)
	@echo "Clean complete"