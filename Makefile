CC=gcc
CFLAGS=-O3 -std=c11 -Wall -Wextra -pthread
LDLIBS=-lm -pthread

stratagem-c: stratagem.c
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

clean:
	rm -f stratagem-c

.PHONY: clean
