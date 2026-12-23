CFLAGS=-O3 -march=native -fopenmp -fno-strict-aliasing
all: s94 target_step_base boot collision
target_step_base: target_step_omp.c
	$(CC) $(CFLAGS) -o $@ $<
