#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
root="$(cd "$(dirname "$0")" && pwd)"
temp="$(mktemp -d)"
trap 'rm -rf "$temp"' EXIT
cd "$temp"
python "$root/endpoints/endpoint.py" | cmp - "$root/endpoints/endpoint.json"
python "$root/endpoints/endpoint.py" --screen | cmp - "$root/endpoints/screen.json"
echo 'PASS. Joint output bounds.'
bash "$root/mixed_tail/verify.sh"
bash "$root/proxy/verify_proxy.sh"
echo 'PASS. Mixed tail and proxy36.'
for f in seed pool; do
  python "$root/seed/$f.py" | cmp - "$root/seed/$f.json"
done
echo 'PASS. Seed and multislice phase constraints.'
