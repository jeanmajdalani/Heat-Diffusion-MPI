#!/usr/bin/env bash
# Compare MPI outputs with the serial reference, bit for bit (cmp).
# Usage: tests/compare_all.sh [decomp]   (default: strips)
# Run from the repository root after building into ./build.
# A case counts as a failure if the serial run or the mpirun command fails,
# if an output file is missing/empty, or if cmp reports a difference.
# Output files are deleted before every run, so a stale file can never pass.
set -u
DECOMP="${1:-strips}"
HEAT=./build/heat
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
fail=0; total=0

for c in 1 2 V; do
  for N in 8 9 16 33 64; do
    rm -f "$TMP/serial.bin"
    serial_ok=1
    if ! $HEAT --case "$c" --N "$N" --r 0.2 --steps 40 --out "$TMP/serial.bin" > /dev/null 2>&1 \
       || [ ! -s "$TMP/serial.bin" ]; then
      serial_ok=0
    fi
    for P in 1 2 3 4 5 7 8; do
      [ "$P" -le $((N - 1)) ] || continue
      total=$((total + 1))
      if [ "$serial_ok" -ne 1 ]; then
        echo "ECHEC      case=$c N=$N P=$P (serial reference failed)"; fail=$((fail + 1)); continue
      fi
      rm -f "$TMP/mpi.bin"
      if ! mpirun --oversubscribe -np "$P" $HEAT --case "$c" --N "$N" --r 0.2 --steps 40 \
             --decomp "$DECOMP" --out "$TMP/mpi.bin" > /dev/null 2>&1; then
        echo "ECHEC      case=$c N=$N P=$P (mpirun returned an error)"; fail=$((fail + 1)); continue
      fi
      if [ ! -s "$TMP/mpi.bin" ]; then
        echo "ECHEC      case=$c N=$N P=$P (no output file)"; fail=$((fail + 1)); continue
      fi
      if cmp -s "$TMP/serial.bin" "$TMP/mpi.bin"; then
        echo "IDENTIQUE  case=$c N=$N P=$P"
      else
        echo "DIFFERENT  case=$c N=$N P=$P"; fail=$((fail + 1))
      fi
    done
  done
done
echo "----"
echo "$DECOMP: $((total - fail))/$total identiques"
[ "$fail" -eq 0 ]
