#!/usr/bin/env bash
set -euo pipefail
# Use the pinned v5 integration archive; reproduce its original inputs first.
# Supply gray_joint_fused.cpp, native.hpp, compact.hpp, special.hpp, coeff.txt,
# mux.kmb, gray_integrated.kmb and gray_integrated.kmb.map in this directory.
sha256sum -c <<'EOF'
aa970fe6869f0e37228da12f71340293ef1013d5c6aca805aa508c2db7c54f51  mux.kmb
53af3b2fc9285a3ffab0deab4f42ad822725f30c175422e0412d69fc8f355b6a  gray_integrated.kmb
8dac15889a9712096a1f64f1ba82c220b363486c0dbb02c140baff4cc0c8e3e5  gray_integrated.kmb.map
7e615e39ca3aa9da6aefccf4feb54da558de131636c8d635c26c53bea97ce6a4  gray_joint_fused.cpp
1a34af636c41fc32268840b39678c093a057abcab58941a7ba12817838b46ceb  native.hpp
8895e02be40428ca5f4fba8c0afbd43a795ee9207323e97ef0fb2717d8afa2f8  splice_selector.cpp
EOF
python3 patch_method.py gray_joint_fused.cpp gray_lazy.cpp
g++ -O3 -std=c++20 gray_joint_fused.cpp -o gray_original
g++ -O3 -std=c++20 gray_lazy.cpp -o gray_lazy
NEW_ANCHORS=10 ./gray_original mux.kmb coeff.txt orig.sel 12
NEW_ANCHORS=10 SMALL_ANCHORS=0 ./gray_lazy mux.kmb coeff.txt lazy0.sel 12
sha256sum -c <<'EOF'
ed54ad12e2cec10df106e66297a33cf413f5cc925f33b349a0a8ef52fc993732  orig.sel
36102c7bbf2c911d5cda7f1c308dac01ec93594e432f7b17d70a31d6753c1a3d  lazy0.sel
EOF
g++ -O3 -std=c++17 splice_selector.cpp -o splice_selector
./splice_selector gray_integrated.kmb gray_integrated.kmb.map orig.sel lazy0.sel v6_lazy0.kmb
echo '3013ccfa1ab2ffdccd5493dd3f65afaede3a530225a4112d62435c70f8dfbd37  v6_lazy0.kmb' | sha256sum -c -
