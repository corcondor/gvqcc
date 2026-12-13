G6 tensor audit of the user's invsqrt36_1420_5000 bundle
Scope: spec_G6.h (52 distinct reachable rows), not full KMB.
Reproduction (Python 3.10+, C++17 compiler):
  python audit.py
  g++ -std=c++17 -O3 graph_exhaust.cpp -o graph_exhaust
  ./graph_exhaust
  g++ -std=c++17 -O3 joint_exhaust.cpp -o joint_exhaust
  ./joint_exhaust
The first C++ program checks all ordered complementary 3-dimensional subspaces of the 6-dimensional linear coordinate space for the graph tensor zero outside the 52 rows.
The second enumerates all 64 degree-at-most-four extensions and all 714240 such splittings, using rank([F|1]) = rank([1-F|F]) over GF(2). Translations within either party permute its basis, so do not affect rank. The minimum applies only to this finite class, not arbitrary tensors, extensions, partitions or circuit costs.
No new KMB or official verification. The explicit five-AND Boolean expression is an algebraic test only, not a paid improvement.
