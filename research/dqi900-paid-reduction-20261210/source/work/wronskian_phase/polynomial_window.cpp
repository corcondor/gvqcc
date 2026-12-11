#include "../dqi-315072/kmb.hpp"

#include <map>
#include <set>

int main(int argc, char **argv) {
  if (argc < 4 || argc % 2 != 0) {
    std::fprintf(stderr, "usage: polynomial_window tape begin end [begin end ...]\n");
    return 2;
  }
  KMB tape(argv[1]);
  I arg = 2;
  U begin = std::stoull(argv[arg]), end = std::stoull(argv[arg + 1]);
  std::map<I, U> histogram, targets;
  std::set<I> wires, controls, measurements;
  const auto print_set = [](const char *name, const std::set<I> &values) {
    std::printf("%s(%zu)", name, values.size());
    for (I value : values) std::printf(" %u", value);
    std::puts("");
  };
  for (U pc = 0; pc < tape.N; ++pc) {
    const Op op = tape.next(pc);
    if (pc < begin) continue;
    if (op.arity() >= 1) wires.insert(op.a);
    if (op.arity() >= 2) wires.insert(op.b);
    if (op.arity() == 3) {
      wires.insert(op.t);
      if (op.paid()) {
        ++targets[op.t];
        controls.insert(op.a);
        controls.insert(op.b);
      }
    }
    if (op.code() == 80) measurements.insert(op.a);
    ++histogram[op.raw];
    if (pc + 1 != end) continue;
    std::printf("[%llu,%llu)\n", begin, end);
    for (const auto &[code, count] : histogram) std::printf("%u:%llu ", code, count);
    std::puts("");
    std::printf("paid targets(%zu)", targets.size());
    for (const auto &[wire, count] : targets) std::printf(" %u:%llu", wire, count);
    std::puts("");
    print_set("paid controls", controls);
    print_set("measured wires", measurements);
    if (wires.size() < 200) print_set("used wires", wires);
    else std::printf("used wires(%zu)\n", wires.size());
    histogram.clear();
    targets.clear();
    wires.clear();
    controls.clear();
    measurements.clear();
    arg += 2;
    if (arg == static_cast<I>(argc)) return 0;
    const U next_begin = std::stoull(argv[arg]);
    if (next_begin < end) return 2;
    begin = next_begin;
    end = std::stoull(argv[arg + 1]);
  }
  return 1;
}
