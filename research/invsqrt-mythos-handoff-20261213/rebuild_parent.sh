#!/usr/bin/env bash
set -euo pipefail
pin=6c870e02012b6e41e44fdfa7d2b4cdb974cd7194
dst="${1:-invsqrt-verified-work}"
project=corcondor/gvqcc
a=research/invsqrt-multires-phase-20261213
b=research/invsqrt36-encoded-regions-20261213/next
c=research/invsqrt36-q9-recovery-20261212
if [[ -z "${GVQCC_SOURCE_DIR:-}" ]]; then
  mkdir -p "$dst/pinned"
  source_dir="$dst/pinned"
  for f in "$a/coarse.py" "$a/parent_delta.b64" "$b/early36.kmb" "$b/base/native_kmb.py" "$b/base/inv_guard.py" "$b/base/verify_submission_invsqrt.py" "$c/NOTICE" "$c/LICENSE.txt"; do
    mkdir -p "$source_dir/$(dirname "$f")"
    t="$source_dir/$f.tmp"
    if ! curl --fail --location --silent --show-error --retry 2 "https://raw.githubusercontent.com/$project/$pin/$f" -o "$t"; then
      gh api -H 'Accept: application/vnd.github.raw+json' "repos/$project/contents/$f?ref=$pin" > "$t"
    fi
    mv "$t" "$source_dir/$f"
  done
else
  source_dir="$GVQCC_SOURCE_DIR"
  mkdir -p "$dst"
fi
(
  cd "$source_dir/$a"
  python -c 'import coarse; coarse.parent()'
)
cp "$source_dir/$a/parent.kmb" "$dst/parent.kmb"
cp "$source_dir/$b/base/verify_submission_invsqrt.py" "$dst/verify_submission_invsqrt.py"
cp "$source_dir/$c/NOTICE" "$source_dir/$c/LICENSE.txt" "$dst/"
(
  cd "$dst"
  printf '%s  %s\n' 'b1bf192354e906b5f4dde5d3efb1f5baa58fedd314f9613e65c832739cefe183' parent.kmb | sha256sum -c -
)
printf 'Verified input: %s/parent.kmb\n' "$dst"
