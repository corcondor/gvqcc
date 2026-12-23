CXXFLAGS=-O3 -march=native -std=c++17
CFLAGS=-O3 -march=native -fopenmp -fno-strict-aliasing
all: three decomp boot s2all s4 collision target_step_omp
decomp boot s2all s4 collision: %: ../high/%.c
	$(CC) $(CFLAGS) -o $@ $<
target_step_base: ../high/target_step_omp.c
	$(CC) $(CFLAGS) -o $@ $<
target_step_omp: ../high/dispatch.py target_step_base
	cp $< $@
	chmod +x $@
