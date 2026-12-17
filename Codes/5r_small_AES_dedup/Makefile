CC ?= gcc
CFLAGS ?= -O3 -Wall

ifeq ($(OS),Windows_NT)
EXEEXT := .exe
endif

all: count_quartets_nz2$(EXEEXT) count_quartets_nz1$(EXEEXT) count_quartets_nz0$(EXEEXT)

count_quartets_nz%$(EXEEXT): count_quartets_nz%.c small_aes.c small_aes.h ../common/rmd_random.h
	$(CC) $(CFLAGS) $< small_aes.c -o $@

clean:
	rm -f count_quartets_nz2$(EXEEXT) count_quartets_nz1$(EXEEXT) count_quartets_nz0$(EXEEXT)

.PHONY: all clean
