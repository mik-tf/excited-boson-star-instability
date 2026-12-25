#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

FLAGS="-std=c99 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
echo "=== 1. Compiling ebs_cert.c at -O2 and -O0 ==="
gcc $FLAGS -O2 code/ebs_cert.c -o code/ebs_cert_O2
gcc $FLAGS -O0 code/ebs_cert.c -o code/ebs_cert_O0

echo "=== 2. Machine-code and dynamic-link audit ==="
{
  echo "Compiler: $(gcc --version | head -n 1)"
  echo "Flags: $FLAGS"
  for bin in code/ebs_cert_O2 code/ebs_cert_O0; do
    n_bad=$(( $(objdump -d "$bin" | grep -cE $'\t(v?fmadd|v?fmsub|v?fnmadd|v?fnmsub|v?sqrtsd|v?sqrtss|fild|fist|fld|fst|fadd|fiadd|fsub|fisub|fmul|fimul|fdiv|fidiv|fsqrt|fcom|fucom|fchs|fabs|fxch)' || true) ))
    echo "$bin: forbidden_fp_mnemonics=$n_bad"
    test "$n_bad" -eq 0
    echo "$bin ldd (load addresses stripped):"
    ldd "$bin" | sed -E 's/[[:space:]]*\(0x[0-9a-fA-F]+\)//g'
    if ldd "$bin" | grep -q libm; then
      echo "ERROR: libm linked in $bin" >&2
      exit 1
    fi
  done
} | tee results/audit_cert.txt

echo "=== 3. Running built-in negative-control (sabotage) checks ==="
./code/ebs_cert_O2 --selftest | tee -a results/audit_cert.txt

echo "=== 4. Running 28-identity SymPy symbolic verification ==="
python3 code/verify_symbolic.py > results/verify_symbolic.txt
tail -n 3 results/verify_symbolic.txt

echo "=== 5. Verifying -O0 == -O2 byte-identical across 12 stratified leaves (2 workers) ==="
# Check 12 stratified leaves covering all 3 dyadic mesh regions (exact eps=0 through eps=35/128)
STRAT_A="0 100 223 224 400 607"
STRAT_B="608 800 950 1020 1100 1183"
rm -f results/o2_a.tmp results/o2_b.tmp results/o0_a.tmp results/o0_b.tmp results/o2_strat.txt results/o0_strat.txt results/cert_strat.txt
( for lid in $STRAT_A; do ./code/ebs_cert_O2 code/leaves.txt "$lid" "$lid"; done > results/o2_a.tmp ) &
P1=$!
( for lid in $STRAT_B; do ./code/ebs_cert_O2 code/leaves.txt "$lid" "$lid"; done > results/o2_b.tmp ) &
P2=$!
wait "$P1"
wait "$P2"
cat results/o2_a.tmp results/o2_b.tmp > results/o2_strat.txt

( for lid in $STRAT_A; do ./code/ebs_cert_O0 code/leaves.txt "$lid" "$lid"; done > results/o0_a.tmp ) &
P1=$!
( for lid in $STRAT_B; do ./code/ebs_cert_O0 code/leaves.txt "$lid" "$lid"; done > results/o0_b.tmp ) &
P2=$!
wait "$P1"
wait "$P2"
cat results/o0_a.tmp results/o0_b.tmp > results/o0_strat.txt
for lid in $STRAT_A $STRAT_B; do awk -v id="$lid" '$1==id{print; exit}' results/results_branch_cert.txt; done > results/cert_strat.txt
diff -u results/o2_strat.txt results/o0_strat.txt
diff -u results/o2_strat.txt results/cert_strat.txt
rm -f results/o2_a.tmp results/o2_b.tmp results/o0_a.tmp results/o0_b.tmp results/o2_strat.txt results/o0_strat.txt results/cert_strat.txt
echo "STRATIFIED -O0 == -O2 == COMMITTED CERT BYTE-IDENTICAL: 0 diffs across 12 stratified leaves" | tee -a results/audit_cert.txt

echo "=== 6. Running mpmath consistency check (35-digit working precision) ==="
python3 code/verify_mpmath.py results/results_branch_cert.txt | tee results/verify_mpmath.txt

echo "=== 7. Verifying SHA-256 digests ==="
if [ -f results/SHA256SUMS ]; then
  sha256sum -c results/SHA256SUMS
fi
echo "ALL VERIFICATION GATES PASSED."
