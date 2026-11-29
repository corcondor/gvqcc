#!/usr/bin/env bash
set -euo pipefail
# Run inside a fresh workspace after extracting Exact38 and its nested PR381 source zip.
# The only argument is the original adopted compressed KMB; it is read, never altered.
if [ "$#" -ne 1 ]; then echo "usage: bash reconstruct_385.sh /path/to/adopted.kmb.zst" >&2; exit 2; fi
for p in base.rebuilt.kmb mux_adjoint.kmb orbit8.kmb joint24.kmb exact30_roworder.kmb exact30_post.kmb mux.zst orbit8.zst joint24.zst exact30_pre.zst exact30_post.zst exact30_dce.idx; do
  if [ -e "$p" ]; then echo "refusing to overwrite $p" >&2; exit 2; fi
done
zstd -q -dc -- "$1" >base.rebuilt.kmb
echo '429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0  base.rebuilt.kmb' | sha256sum -c
g++ -O3 -std=c++17 pr372/observed/splice.cpp -o splice
g++ -O3 -std=c++17 orbit_joint.cpp -o orbit_joint
g++ -O3 -std=c++17 hybrid_sparse24.cpp -o hybrid_sparse24
g++ -O3 -std=c++17 exact30_roworder.cpp -o exact30_roworder
g++ -O3 -std=c++17 shadow_dce.cpp -o shadow_dce
./splice base.rebuilt.kmb /dev/stdout pr372/observed/patch_2173.txt pr372/observed/patch_2234.txt pr372/observed/patch_2235.txt pr372/observed/patch_2236.txt pr372/observed/patch_mux*.txt | zstd -q -T2 -1 -o mux.zst
rm base.rebuilt.kmb
zstd -q -df mux.zst -o mux_adjoint.kmb; rm mux.zst
./orbit_joint mux_adjoint.kmb coeff.txt /dev/stdout 8 | zstd -q -T2 -1 -o orbit8.zst
rm mux_adjoint.kmb
zstd -q -df orbit8.zst -o orbit8.kmb; rm orbit8.zst
./hybrid_sparse24 orbit8.kmb /dev/stdout | zstd -q -T2 -1 -o joint24.zst
rm orbit8.kmb
zstd -q -df joint24.zst -o joint24.kmb; rm joint24.zst
echo 'd95cc9d16b3f3b8418d9e2c88ed3983c87750f2795ade5b43c36ff64cb60e7a6  joint24.kmb'|sha256sum -c
./exact30_roworder joint24.kmb coeff.txt /dev/stdout 30 | zstd -q -T2 -1 -o exact30_pre.zst
rm joint24.kmb
zstd -q -df exact30_pre.zst -o exact30_roworder.kmb; rm exact30_pre.zst
echo '04b659c5f9a252493903054954e38d4b38ea6c4ae1682c64bb26d9d123460fee  exact30_roworder.kmb'|sha256sum -c
./shadow_dce exact30_roworder.kmb /dev/stdout exact30_dce.idx | zstd -q -T2 -1 -o exact30_post.zst
rm exact30_roworder.kmb
zstd -q -df exact30_post.zst -o exact30_post.kmb; rm exact30_post.zst
echo '9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9  exact30_post.kmb'|sha256sum -c
