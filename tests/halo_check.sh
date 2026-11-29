#!/usr/bin/env bash
# Run the halo-exchange check for many (N, P) pairs. Run from the repository root.
# Usage: tests/halo_check.sh            -> compiles tests/halo_check.cpp into build/halo_check
set -u
mkdir -p build
mpicxx -O2 -std=c++17 -o build/halo_check tests/halo_check.cpp || exit 1
fail=0; total=0
for N in 5 8 9 16 33 64 100; do
  for P in 1 2 3 4 5 6 7 8 9 12 16; do
    out=$(mpirun --oversubscribe -np "$P" build/halo_check "$N" 2>&1 | head -1)
    echo "$out"
    case "$out" in PASS*) total=$((total + 1));; SKIP*) ;; *) fail=$((fail + 1)); total=$((total + 1));; esac
  done
done
echo "----"
echo "halo_check: $((total - fail))/$total PASS"
[ "$fail" -eq 0 ]
