CFLAGS=-O3 -march=native -fopenmp -fno-strict-aliasing
CXXFLAGS=-std=c++17 -O3 -march=native -fno-strict-aliasing
all: s94 target_step_base boot collision search s4pref.so em/s2all em/cover em/fiber em/many
target_step_base: target_step_omp.c
	$(CC) $(CFLAGS) -o $@ $<
s4pref.so: s4pref.cpp
	$(CXX) $(CXXFLAGS) -shared -fPIC -o $@ $<
