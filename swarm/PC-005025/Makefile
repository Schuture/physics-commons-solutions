CC = gcc
CFLAGS ?= -O2 -frounding-math -ffp-contract=off -shared -fPIC
PYTHON ?= python3

.PHONY: all clean verify tables test

all: libspchol_z.so

libspchol_z.so: spchol_z.c
	$(CC) $(CFLAGS) -o $@ $< -lm

verify:
	$(PYTHON) -B replay.py --compact

tables:
	$(PYTHON) -B analyze_and_plot.py --check

test: libspchol_z.so
	$(PYTHON) -B validation.py

clean:
	rm -f libspchol_z.so
