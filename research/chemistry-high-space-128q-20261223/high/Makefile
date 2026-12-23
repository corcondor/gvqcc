CXXFLAGS=-std=c++17 -O3 -march=native -fno-strict-aliasing
CFLAGS=-O3 -march=native -fopenmp -fno-strict-aliasing
all: fast cover many small boot collision s94 s2all target_step_base nextstep tight
target_step_base: target_step_omp.c
	$(CC) $(CFLAGS) -o $@ $<
