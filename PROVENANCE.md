# Provenance

This file records how the paper was made. Certificates and checks can be repeated from `code/`.

## Timeline

| Date | Step |
|---|---|
| 2026-12-25 | Analytic derivation of desingularized background and reduced complex linearized Einstein-Klein-Gordon equations, linearized Noether charge conservation (`delta N = 0`), strict-egress background and mode Riccati cone lemmas, and finite-horizon Brouwer degree framework |
| 2026-12-25 | Symbolic verification (`code/verify_symbolic.py`, 28/28 checks) and self-contained zero-libm IEEE-754 interval C99 certifier (`code/ebs_cert.c`) covering all 1,184 exact dyadic leaves of `[0, 35/128]` with `-O0`/`-O2` byte identity (`results/results_branch_cert.txt`, `results/audit_cert.txt`) |
| 2026-12-25 | Independent 35-digit `mpmath` consistency check (`code/verify_mpmath.py`, 0 violations across 10 checkpoints) and companion introduction (`intro/intro.md`) |
| 2026-12-25 | Residual-risk upgrades: outward rounding audit, 6 targeted sabotage controls (`ebs_cert_O2 --selftest`), and 2,412-point `mpmath` adversarial boundary-hypothesis scan (`results/boundary_scan.txt`, `results/residual_risk_audit_2026-12-25.txt`) |
| 2026-12-25 | Five AI referee rounds and writing review |
| 2026-12-25 | Release metadata staging |

## Not done

No human referee has examined the proof. MathSciNet and zbMATH were not consulted during the literature search. The boundary scan is a 35-digit floating-point check, not a proof. Uniqueness of the equilibria, continuity or smoothness of `M(eps)` as a function, and perturbations outside the spherically symmetric (`l = 0`) sector are not proved by the certificate. There is no Lean formalization.

## Authorship

The author is Michaël Perreault. The use of AI is stated in the paper.
