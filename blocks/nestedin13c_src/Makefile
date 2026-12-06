# Makefile — nestedIn13c (C port of nestedIn13.jar)
# Only libc + pthread. Builds a standalone binary like diamond/mmseqs.

CC      ?= cc
CFLAGS  ?= -O2 -Wall -Wextra -std=gnu11 -D_GNU_SOURCE
LDFLAGS ?= -lm -lpthread

SRC = main.c util.c newick.c taxonomy.c hgt.c phylo.c
OBJ = $(SRC:.c=.o)
BIN = nestedin13c

all: $(BIN)

$(BIN): $(OBJ)
	$(CC) $(CFLAGS) -o $@ $(OBJ) $(LDFLAGS)

%.o: %.c nestedin13.h phylo.h
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(OBJ) $(BIN) test_newick

test_newick: test_newick.c util.c newick.c phylo.c taxonomy.c nestedin13.h phylo.h
	$(CC) $(CFLAGS) -o $@ test_newick.c util.c newick.c phylo.c taxonomy.c $(LDFLAGS)

.PHONY: all clean

test_phylo: test_phylo.c util.c taxonomy.c phylo.c nestedin13.h phylo.h
	$(CC) $(CFLAGS) -o $@ test_phylo.c util.c taxonomy.c phylo.c $(LDFLAGS)
