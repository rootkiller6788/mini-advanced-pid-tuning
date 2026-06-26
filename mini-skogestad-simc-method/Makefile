# Makefile for mini-skogestad-simc-method
CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
CPPFLAGS = -Iinclude
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXAMDIR  = examples
BUILDDIR = build

SRCS = $(SRCDIR)/simc_core.c $(SRCDIR)/simc_model.c $(SRCDIR)/simc_tuning.c $(SRCDIR)/simc_robustness.c $(SRCDIR)/simc_model_reduction.c $(SRCDIR)/simc_comparison.c $(SRCDIR)/simc_applications.c $(SRCDIR)/simc_advanced.c

OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
LIB  = $(BUILDDIR)/libsimc.a

.PHONY: all test examples clean count

all: test examples

$(LIB): $(OBJS)
	@mkdir -p $(BUILDDIR)
	$(AR) $(ARFLAGS) $@ $^

$(BUILDDIR)/%.o: $(SRCDIR)/%.c
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) $(CPPFLAGS) -c $< -o $@

$(BUILDDIR)/test_simc: $(TESTDIR)/test_simc.c $(LIB)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) $(CPPFLAGS) $< -L$(BUILDDIR) -lsimc $(LDFLAGS) -o $@

$(BUILDDIR)/example_level: $(EXAMDIR)/example_level.c $(LIB)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) $(CPPFLAGS) $< -L$(BUILDDIR) -lsimc $(LDFLAGS) -o $@

$(BUILDDIR)/example_temp: $(EXAMDIR)/example_temp.c $(LIB)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) $(CPPFLAGS) $< -L$(BUILDDIR) -lsimc $(LDFLAGS) -o $@

$(BUILDDIR)/example_flow: $(EXAMDIR)/example_flow.c $(LIB)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) $(CPPFLAGS) $< -L$(BUILDDIR) -lsimc $(LDFLAGS) -o $@

test: $(LIB) $(BUILDDIR)/test_simc
	$(BUILDDIR)/test_simc

examples: $(LIB) $(BUILDDIR)/example_level $(BUILDDIR)/example_temp $(BUILDDIR)/example_flow

count:
	@find $(INCDIR) -name "*.h" -exec cat {} + | wc -l
	@find $(SRCDIR) -name "*.c" -exec cat {} + | wc -l

clean:
	rm -rf $(BUILDDIR)

.DEFAULT_GOAL := test
