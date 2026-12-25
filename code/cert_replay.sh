#!/bin/sh
# Full certificate replay that writes only to OUT.
# Usage: sh code/cert_replay.sh OUT [JOBS]
# Compiles ebs_cert.c at -O2, certifies every leaf of leaves.txt in parallel,
# and joins the result lines in leaf order into OUT/results_branch_cert.txt.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
out=$1
jobs=${2:-8}
mkdir -p "$out/leaf"
gcc -std=c99 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off \
  -frounding-math -mno-fma -fno-builtin -O2 "$here/ebs_cert.c" -o "$out/ebs_cert_O2"
n=$(wc -l < "$here/leaves.txt")
seq 0 $((n - 1)) | xargs -P "$jobs" -I '{}' \
  sh -c '"$1/ebs_cert_O2" "$2/leaves.txt" "$3" "$3" > "$1/leaf/$3.txt"' sh "$out" "$here" '{}'
i=0
while [ "$i" -lt "$n" ]; do
  cat "$out/leaf/$i.txt"
  i=$((i + 1))
done > "$out/results_branch_cert.txt.part"
mv "$out/results_branch_cert.txt.part" "$out/results_branch_cert.txt"
