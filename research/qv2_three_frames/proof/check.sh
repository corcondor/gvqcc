#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
lean --version
for proof in ThreeRotations Frontier Compare Commute; do lean -DwarningAsError=true "$proof.lean"; done
