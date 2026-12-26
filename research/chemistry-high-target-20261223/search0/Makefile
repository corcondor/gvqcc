CFLAGS=-O3 -march=native -fopenmp -fno-strict-aliasing
CXXFLAGS=-std=c++17 -O3 -march=native
all: two sparse s94 target_step_base boot collision
target_step_base: target_step_omp.c
	$(CC) $(CFLAGS) -o $@ $<
