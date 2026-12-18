#!/usr/bin/env bash
# Re-run the rigorous interval certificate for every example in certificates/.
set -euo pipefail
cd "$(dirname "$0")/.."
status=0
for d in certificates/*/; do
  printf '%-40s ' "$d"
  if out=$(python3 certify/certify.py "$d"); then echo "$(echo "$out" | tail -1)"; else echo "FAILED"; status=1; fi
done
exit $status
