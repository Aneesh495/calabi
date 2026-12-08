CC ?= clang
CFLAGS ?= -O3 -Wall -Wextra -std=c11 -Iinclude -fPIC
LDFLAGS ?= 
KERNEL_HEADER := include/calabi_simd.h

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
    SO_EXT := dylib
    SHARED_FLAG := -dynamiclib
else
    SO_EXT := so
    SHARED_FLAG := -shared
endif

all: bin/bench_c lib/libcalabi_simd.$(SO_EXT)

bin/bench_c: src/bench_c.c src/calabi_simd.c $(KERNEL_HEADER)
	@mkdir -p bin
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ src/bench_c.c src/calabi_simd.c -lm

lib/libcalabi_simd.$(SO_EXT): src/calabi_simd.c $(KERNEL_HEADER)
	@mkdir -p lib
	$(CC) $(CFLAGS) $(LDFLAGS) $(SHARED_FLAG) -o $@ src/calabi_simd.c -lm

clean:
	rm -rf bin lib *.o

run: bin/bench_c
	./bin/bench_c

.PHONY: all clean run

