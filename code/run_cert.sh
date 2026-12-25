#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

# Full end-to-end reproduction (runs all leaves in code/leaves.txt on 2 workers at -O2,
# plus full -O0/-O2 audit, sabotage checks, SymPy verification, mpmath cross-check, and SHA256SUMS).
FLAGS="-std=c99 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
gcc $FLAGS -O2 code/ebs_cert.c -o code/ebs_cert_O2
gcc $FLAGS -O0 code/ebs_cert.c -o code/ebs_cert_O0

NLEAVES=$(wc -l < code/leaves.txt)
MID=$((NLEAVES / 2))
LAST=$((NLEAVES - 1))
echo "Running full certification of $NLEAVES leaves across 2 workers..."
./code/ebs_cert_O2 code/leaves.txt 0 $((MID - 1)) > results/shard0.tmp &
P1=$!
./code/ebs_cert_O2 code/leaves.txt "$MID" "$LAST" > results/shard1.tmp &
P2=$!
wait "$P1"
wait "$P2"
cat results/shard0.tmp results/shard1.tmp > results/results_branch_cert.txt
rm -f results/shard0.tmp results/shard1.tmp

bash code/replay.sh
