#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
root="$(cd "$(dirname "$0")" && pwd)"
temp="$(mktemp -d)"
trap 'rm -rf "$temp"' EXIT
cd "$temp"
check_receipt(){
  python -B "$root/$1.py" > result.json
  cmp result.json "$root/$2.json"
  echo "PASS $1"
}
check_receipt pair/endpoint pair/endpoint
check_receipt care/care care/care
check_receipt care/close care/close
check_receipt triple_bound/prove triple_bound/proof
check_receipt triple/exterior triple/exterior
check_receipt triple/terminal triple/terminal
check_receipt firstuse/mask firstuse/result
