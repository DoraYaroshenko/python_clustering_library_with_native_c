.PHONY: all clean ext

CC = gcc
CFLAGS = -ansi -Wall -Wextra -Werror -pedantic-errors -lm

all: symnmf ext

symnmf: symnmf.o symnmf.h
	$(CC) -o symnmf symnmf.o $(CFLAGS)

symnmf.o: symnmf.c
	$(CC) -c symnmf.c $(CFLAGS)

ext:
	python3 setup.py build_ext --inplace

clean:
	rm -f *.o *.so symnmf
	rm -rf build
