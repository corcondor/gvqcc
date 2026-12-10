from pathlib import Path
p=Path("divisor_fraction.cpp")
s=p.read_text()
new=Path("direct_transpose.inc").read_text()
a="void cosets(const Row& row, int depth"
assert s.count(a)==1
s=s.replace(a,new+"\n"+a)
s=s.replace("residue(row, offset);","direct_residue(row, offset);")
s=s.replace("write_kernel(argv[1],mask_bits+1);","write_kernel(argv[1],mask_bits+7);")
Path("direct_transposed.cpp").write_text(s)
