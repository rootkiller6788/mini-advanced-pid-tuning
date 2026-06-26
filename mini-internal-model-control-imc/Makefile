# Makefile for mini-internal-model-control-imc
CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm
AR = ar rcs

SRCDIR = src
INCDIR = include
TESTDIR = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TESTDIR)/%.c=$(BUILDDIR)/test_%)
EXAMPLE_SRCS = $(wildcard $(EXAMPLEDIR)/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/example_%)

.PHONY: all lib test examples clean

all: lib test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

lib: $(BUILDDIR) $(BUILDDIR)/libimc.a

$(BUILDDIR)/libimc.a: $(OBJS)
	$(AR) $@ $^

$(BUILDDIR)/%.o: $(SRCDIR)/%.c $(INCDIR)/imc_core.h
	$(CC) $(CFLAGS) -c $< -o $@

test: $(BUILDDIR) $(TEST_BINS)
	@for t in $(TEST_BINS); do $$t && echo "PASS: $$t" || echo "FAIL: $$t"; done

$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(BUILDDIR)/libimc.a
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -limc $(LDFLAGS) -o $@

examples: $(BUILDDIR) $(EXAMPLE_BINS)

$(BUILDDIR)/example_%: $(EXAMPLEDIR)/%.c $(BUILDDIR)/libimc.a
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -limc $(LDFLAGS) -o $@

clean:
	rm -rf $(BUILDDIR)
