# Oscillatory radial instability of first-excited four-dimensional mini-boson stars for central amplitudes from the Newtonian limit to 35/128

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-26.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25643731.svg)](https://doi.org/10.5281/zenodo.25643731)

A computer-assisted interval proof that for every central amplitude `eps = sigma_0 in (0, 35/128] = (0, 0.2734375]`, there exists a smooth, exponentially decaying first-excited (one-node) four-dimensional spherically symmetric mini-boson star that is linearly radially unstable via a particle-number-conserving (`delta N = 0`) complex-conjugate eigenvalue quartet, with the rescaled instability also certified at the Newtonian Schrodinger-Newton limit `eps = 0`.

## Main results

- **Pointwise existence, one-node structure, and mass enclosures (Theorem 1.1):** Across `eps in [0, 35/128]`, every certified equilibrium has a single simple radial node `x_0` and exponential exterior decay, uniform upper mass bound `M <= 1.356597`, and strict mass inequalities `M(0.24) <= 1.355790 < 1.355932 <= M(0.25)` and `M(35/128) <= 1.354101 < 1.355932 <= M(0.25)`.
- **Oscillatory radial linear instability (Theorem 1.2):** Across all 1,184 exact dyadic leaves covering `[0, 35/128]`, the rescaled linearized system admits a smooth exponentially decaying complex mode with `Re S in [0.062414, 0.201394] > 0`, `Im S in [0.412170, 0.720732] > 0`, and `delta N = 0`, giving a physical unstable Hamiltonian quartet `{+/- s_inf, +/- conj(s_inf)}` for every `eps in (0, 35/128]`.
- **Newtonian Schrodinger-Newton limit (Corollary 1.3):** At `eps = 0`, the three-dimensional Schrodinger-Newton system admits a one-node radial bound state with `G(0) in [1.711140, 1.712663]` and unstable oscillatory radial modes with `S_R(0) in [0.062414, 0.062573]` and `S_I(0) in [0.412170, 0.412566]`.

## Contents

- `excited-boson-star-instability.pdf` and `paper.md`: the research paper.
- `intro/`: a plain-language companion introduction (`intro.md`, `intro.pdf`) and figure.
- `figures/`: the manuscript figures and `make_figures.py`.
- `code/`: self-contained zero-libm C99 interval certifier (`ebs_cert.c`), exact dyadic cover (`leaves.txt`), replay scripts (`replay.sh`, `cert_replay.sh`, `run_cert.sh`), SymPy symbolic verifier (`verify_symbolic.py`), and 35-digit `mpmath` consistency verifier (`verify_mpmath.py`).
- `results/`: certified binary64 interval output (`results_branch_cert.txt`), audit and verification logs (`audit_cert.txt`, `verify_symbolic.txt`, `verify_mpmath.txt`, `boundary_scan.txt`, `residual_risk_audit_2026-12-25.txt`), and `SHA256SUMS`.
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `ldd`, and Python 3 (with `mpmath` and `sympy`):

```bash
bash code/replay.sh
sh code/cert_replay.sh build_replay 8
diff -u results/results_branch_cert.txt build_replay/results_branch_cert.txt
```

`code/replay.sh` compiles `code/ebs_cert.c` at both `-O2` and `-O0` with `-std=c99 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`, verifies zero FMA, zero hardware square root, zero x87, and zero `libm`, runs all 6 built-in sabotage checks (`--selftest`), runs the 28-check SymPy verifier, confirms byte-identical `-O0` and `-O2` outputs across 12 stratified leaves against `results/results_branch_cert.txt`, and runs the 35-digit `mpmath` check across 10 checkpoints. `code/cert_replay.sh` replays all 1,184 leaves in parallel for full byte-for-byte comparison.

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
