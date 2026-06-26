# Makefile for mini-lambda-tuning-first-order
CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -O2 -Iinclude
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

SRCS     = src/lambda_tuning.c src/lambda_pid.c src/lambda_identification.c src/lambda_analysis.c src/lambda_discrete.c src/lambda_simulation.c src/lambda_advanced.c src/lambda_industrial.c
OBJS     = build/lambda_tuning.o build/lambda_pid.o build/lambda_identification.o build/lambda_analysis.o build/lambda_discrete.o build/lambda_simulation.o build/lambda_advanced.o build/lambda_industrial.o

.PHONY: all clean test

all: build build/liblambda_tuning.a

build:
	mkdir -p build

build/liblambda_tuning.a: $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

build/test_lambda: tests/test_lambda_tuning.c build/liblambda_tuning.a
	$(CC) $(CFLAGS) $< -Lbuild -llambda_tuning $(LDFLAGS) -o $@

build/test_pid: tests/test_lambda_pid.c build/liblambda_tuning.a
	$(CC) $(CFLAGS) $< -Lbuild -llambda_tuning $(LDFLAGS) -o $@

build/example_temperature: examples/example_temperature_loop.c build/liblambda_tuning.a
	$(CC) $(CFLAGS) $< -Lbuild -llambda_tuning $(LDFLAGS) -o $@

build/example_compare: examples/example_compare_methods.c build/liblambda_tuning.a
	$(CC) $(CFLAGS) $< -Lbuild -llambda_tuning $(LDFLAGS) -o $@

test: build/test_lambda build/test_pid
	./build/test_lambda
	./build/test_pid
	@echo "All tests passed."

clean:
	rm -rf build

count:
	@echo "include/ lines:"
	@cat include/*.h | wc -l
	@echo "src/ lines:"
	@cat src/*.c | wc -l
