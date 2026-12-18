#!/usr/bin/env bash
# Usage: scripts/make_certificate.sh NAME b12 b13 b14 b23 b24 b34 P2 P3 P4
# Finds approximate real solutions with the Newton-grid counter, then certifies them.
set -euo pipefail
cd "$(dirname "$0")/.."
name=$1; shift
[ $# -eq 9 ] || { echo "need 9 parameters: b12 b13 b14 b23 b24 b34 P2 P3 P4"; exit 2; }
make -s bin/check
d=certificates/$name; mkdir -p "$d"
echo "$*" > "$d/params.txt"
./bin/check "$@" 60 | tail -n +2 > "$d/approx_solutions.txt"
python3 certify/certify.py "$d" | tee "$d/certificate_output.txt" | tail -2
