#!/bin/sh
# Reproduce the Erdős #291 census checks. FULL=1 also reruns N=10^10.
set -eu
cd "$(dirname "$0")"
gcc -O3 -Wall -o census census.c -lm
gcc -O3 -Wall -o alt_census alt_census.c -lm

echo "== pilot: N=10^8 byte-mask SHA-256 (prior published digest) =="
./census 100000000 --write-mask 2>/dev/null | sha256sum
echo "expected: da51cc67e4c6912abe8a825998bb92d6403ce07721a290b54a2146ff3f7e73e3"

echo "== main census N=10^9 =="
./census 1000000000 intervals_1e9_new.txt
diff intervals_1e9.txt intervals_1e9_new.txt && echo "intervals_1e9 match shipped"

echo "== alternative implementation N=10^9 =="
./alt_census 1000000000 intervals_alt_1e9.txt
diff intervals_1e9.txt intervals_alt_1e9.txt && echo "alt implementation matches"

echo "== python verifier on shipped 10^10 intervals =="
python3 verify.py intervals_1e10.txt 10000000000

if [ "${FULL:-0}" = "1" ]; then
  echo "== FULL: main census N=10^10 =="
  ./census 10000000000 intervals_1e10_new.txt
  diff intervals_1e10.txt intervals_1e10_new.txt && echo "intervals_1e10 match shipped"
fi
echo "RUN.SH OK"
