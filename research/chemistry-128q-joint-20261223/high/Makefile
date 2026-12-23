CFLAGS=-O3 -march=native -fopenmp -fno-strict-aliasing
all: s4 s2all target_step_omp collision solve_3a_alg boot target_big decomp
target_step_base: target_step_omp.c
	$(CC) $(CFLAGS) -o $@ $<
target_step_omp: dispatch.py target_step_base
	cp dispatch.py target_step_omp
	chmod +x target_step_omp
