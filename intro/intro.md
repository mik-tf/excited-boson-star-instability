---
title: "Why first-excited mini-boson stars are linearly unstable up to central amplitude 35/128: an introduction"
description: "A plain-language companion introduction to Oscillatory radial instability of first-excited four-dimensional mini-boson stars for central amplitudes from the Newtonian limit to 35/128."
author: "Michaël Perreault"
date: "2026-12-26"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Why first-excited mini-boson stars are unstable"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A mini-boson star is a smooth, horizonless ball of massive quantum waves held together by its own gravity. In its lowest-energy ground state, the wave forms a single bell-shaped cloud that stays stable against radial vibrations as long as its mass is still climbing toward the Kaup peak. Higher-energy *excited* boson stars behave very differently. In the first-excited state, the wave crosses zero once, creating a dense inner core surrounded by an outer ring of opposite sign. Even though numerical studies trace a mass curve rising to more than twice the ground-state Kaup mass, a certified one-node star exists at every central amplitude in $(0, 35/128]$ and is already linearly unstable well below the numerically observed peak. Instead of tipping over quietly in one direction, the star responds to a gentle particle-number-conserving nudge with an oscillation that grows exponentially in the linearized equations, and the rescaled equations keep this growing oscillation in the Newtonian limit. This companion article explains why a single zero crossing breaks the familiar stability rule and how a computer-assisted proof certifies the instability at every central amplitude in $(0, 35/128]$ with no gaps. It accompanies the research paper *Oscillatory radial instability of first-excited four-dimensional mini-boson stars for central amplitudes from the Newtonian limit to 35/128*.

**Keywords.** boson stars; excited states; gravitational instability; Einstein-Klein-Gordon equations; Schrödinger-Newton limit; complex eigenvalues; computer-assisted proof.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25643731](https://doi.org/10.5281/zenodo.25643731). This text is licensed under CC BY 4.0.*

# From a single bell to a core with an outer ring {#sec.ring}

Imagine a cloud of identical spin-zero quantum particles floating in empty space. Gravity pulls the cloud inward, while quantum wave mechanics resists squeezing it into too small a region. When those two effects balance, they form a *mini-boson star* [Kau68], a smooth self-gravitating wave packet with no solid crust and no event horizon.

In the simplest configuration, the *ground state*, the wave amplitude is tallest at the center and drops smoothly to zero at large distances without ever changing sign. In our earlier companion paper [Per26], we proved that this ground-state family obeys a clean stability rule: as you raise the central amplitude $\varepsilon = \sigma_0$, the star's total mass $M(\varepsilon)$ climbs to a peak called the Kaup mass ($M_{\max}^{(0)} \approx 0.633$ in natural units), and every star on the rising side of that curve is linearly stable against radial breathing perturbations.

Quantum waves, however, also allow *excited* standing-wave patterns, much like the overtones on a plucked string or the higher orbitals of a hydrogen atom [BW00]. In the *first-excited* state, the wave starts positive at the center, crosses through zero at one spherical shell (a single radial *node*), becomes negative in an outer ring, and finally fades exponentially to zero. Numerically, these one-node stars trace a smooth curve indexed by their central amplitude $\varepsilon$, whose total mass climbs to a first-excited peak $M_{\max}^{(1)} \approx 1.3563$ around $\varepsilon \approx 0.250$, more than twice the ground-state Kaup mass.

![Comparison of the ground-state (nodeless) and first-excited (one-node) mini-boson stars. Panel (a) contrasts the single bell of the ground state with the core-and-outer-ring profile of the first-excited state at $\varepsilon = 0.125$. Panel (b) compares their mass plots: an illustrative ground-state curve matching our earlier ground-state proof (blue, stable up to the Kaup peak) versus the certified first-excited mass enclosures (red, midpoints joined for display), which are already oscillatory-unstable at every central amplitude from just above $0$ to $35/128$, past the numerically observed mass peak.](figures/fig1_excited_vs_ground.png)

<!-- audio-description
Two-panel explanatory figure. Panel (a) compares a smooth positive blue bell curve for the ground-state boson star against a red curve for the first-excited boson star that crosses zero once at a marked radial node and forms a negative outer ring before decaying to zero. Panel (b) plots total gravitational mass M against central wave amplitude eps: the lower illustrative blue ground-state curve matching [Per26] is stable up to 0.633 and dashed gray unstable beyond, while the taller red first-excited curve (midpoints of certified mass enclosures) sits entirely inside a light-red unstable region from just above eps=0 across its numerical mass peak M_max^(1) near 1.356.
-->

Placed side by side in Figure 1, the two families look deceptively similar in their rising mass curves, which might suggest that first-excited stars are also stable up to their peak.

Early studies actually disagreed on this point: Lee and Pang [LP89] argued from a Hamiltonian analysis that excited mini-boson stars are unstable, whereas Jetzer [Jet89] used a real-frequency variational test and reported stability up to a critical density under perturbations that preserve total particle number. The question is still live in recent numerical work: Hao, Guo, Tan, and Wang [HGTW26] tracked the real fundamental radial eigenvalue and found that it first vanishes at the mass maximum, while Santos, Benone, and Herdeiro [SBH24] described the one-node stars below the maximum as putatively mode-stable.

# Why a single node breaks the stability rule {#sec.node}

Later spectral studies and numerical relativity simulations revealed what really happens. In the nonrelativistic Schrödinger-Newton limit [TM99], Harrison, Moroz, and Tod [HMT03] explicitly computed complex eigenvalue quadruples for excited states, and Roque, Chávez Nambo, and Sarbach [RCS23] found $2n$ exponentially growing modes for the $n$-th excited state, while Guzmán and Ureña-López [GUL04] evolved excited states directly in time. In full general relativity, Balakrishna, Seidel, and Suen [BSS98] evolved perturbed first-excited mini-boson stars well below $M_{\max}^{(1)}$ and observed them decay toward the ground state, collapse to a black hole, or disperse depending on the perturbation and compactness. Even when strong quartic self-interactions stabilize spherical excited stars against purely spherical dynamics, Brito, Herdeiro, Radu, Sanchis-Gual, and Zilhão [BHR26] showed that $3+1$-dimensional evolutions still uncover non-spherical instabilities.

Why does the turning-point intuition (and the real-frequency variational test of [Jet89]) fail here? The answer lies in the kind of motion the perturbation equations allow:

1. **In the ground state, vibrations stay on the real line.** Because the ground-state wave never changes sign, the radial pulsation equations can be rewritten as a symmetric (self-adjoint) vibration problem [Per26]. Its squared frequencies $\Omega^2$ must be real numbers. A star can lose stability only when a vibration slows all the way to zero frequency ($\Omega^2 = 0$) and tips over, which happens exclusively at the mass peak.
2. **In the first-excited state, vibrations can spiral outward.** The usual heuristic picture, which the proof does not rely on, is that the single zero crossing makes part of the linearized energy operator indefinite, so that two oscillatory modes with opposite energy signs can resonate. When they lock together, their growth exponent $s = s_R + i s_I$ leaves the axis of pure oscillations and moves into the complex plane with both $s_R > 0$ and $s_I > 0$. Physically, this is an *overstability*: the star does not quietly tip over in one direction, but rings with an amplitude that grows exponentially with every beat. Crucially, any localized growing mode with $s \neq 0$ automatically conserves total particle number at first order ($\delta N = 0$), so this complex instability is invisible to a real-$\omega^2$ variational test even though it obeys particle-number conservation.
3. **The instability is already built into the Newtonian limit.** This complex resonance does not need strong-field gravity: in rescaled variables it survives down to $\varepsilon = 0$, the nonrelativistic Schrödinger-Newton limit [TM99; HMT03; GUL04; RCS23].

These three facts explain why the mass curve alone does not decide stability for one-node stars.

# How the proof certifies every amplitude in $[0, 35/128]$ with no gaps {#sec.proof}

Certifying this behavior rigorously across the entire range $[0, 35/128]$ requires solving three concrete mathematical obstacles:

1. **No division by the wave profile.** Because the wave crosses zero at the node, the change of variables used for the ground state [Per26] would divide by zero. We instead keep the real and imaginary wave perturbations directly and eliminate the gravitational lapse perturbation algebraically through a shifted complex variable that stays completely smooth across the node.
2. **Reaching $\varepsilon = 0$ cleanly.** In ordinary radial coordinates, a star's radius stretches to infinity as $\varepsilon \to 0$. Rescaling radius by $\sqrt{\varepsilon}$ and time-growth rate by $\varepsilon$ turns the equations into a smooth polynomial system whose $\varepsilon = 0$ slice is the exact Newtonian Schrödinger-Newton equation.
3. **Certifying every amplitude in $[0, 35/128]$ at once.** Rather than checking isolated numerical points, we tile the entire interval $[0, 35/128] = [0, 0.2734375]$ with 1,184 touching binary intervals leaving zero gaps. On each interval, a self-contained C99 program using hardware upward rounding tracks degree-6 parameter polynomials across six multiple-shooting segments, seals off the infinite exterior with strict-egress coupled Riccati cones, and proves via finite-horizon Brouwer degree that every $\varepsilon$ in the interval admits a genuine one-node equilibrium and a genuine complex growing mode with $\mathrm{Re} S > 0$ and $\mathrm{Im} S > 0$.

The certificate proves pointwise existence at every $\varepsilon$. It does not prove uniqueness, or that $M(\varepsilon)$ is a smooth single-valued function.

The paper's Code and data section says how to rerun the certificate and its independent checks.

# What the certificate establishes {#sec.summary}

For every central amplitude $\varepsilon \in (0, 35/128]$, and for the rescaled Newtonian limit at $\varepsilon = 0$, the certificate rigorously proves the existence of a smooth, exponentially decaying one-node equilibrium inside the covering leaf's enclosure such that:

- The equilibrium has exactly one simple radial node and decays exponentially at infinity.
- Its ADM mass satisfies the uniform upper bound $M \le 1.356597$ across all 1,184 leaves and the strict three-point mass inequalities $M(0.24) \le 1.355790 < 1.355932 \le M(0.25)$ and $M(35/128) \le 1.354101 < 1.355932 \le M(0.25)$, confirming that the certified interval straddles the mass peak observed numerically near $\varepsilon \approx 0.250$.
- At every $\varepsilon \in (0, 35/128]$ the certified one-node star possesses a complex-conjugate pair of particle-number-conserving exponentially growing oscillatory radial modes ($\mathrm{Re} S \ge 0.062414 > 0$, $\mathrm{Im} S \ge 0.412170 > 0$). The rescaled Newtonian limit $\varepsilon = 0$ has such a pair as well, with $S(0) \approx 0.0624 + 0.4122 i$.

Together these statements establish linear instability at every certified amplitude. They do not describe the later nonlinear evolution.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Piotr Bizoń and Arthur Wasserman, whose existence proof in *On existence of mini-boson stars* [BW00], together with the excited-state studies of T. D. Lee and Yang Pang [LP89] and Jayashree Balakrishna, Edward Seidel, and Wai-Mo Suen [BSS98], provides the foundation on which this work builds.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full argument, including every lemma, symbolic derivation, coupled Riccati cone proof, finite-horizon Brouwer degree argument, interval enclosure, and reproducibility script, is given in the accompanying research paper *Oscillatory radial instability of first-excited four-dimensional mini-boson stars for central amplitudes from the Newtonian limit to 35/128*.

# References {#sec.refs .unnumbered}

**[BSS98]** J. Balakrishna, E. Seidel, and Wai-Mo Suen, *Dynamical evolution of boson stars. II. Excited states and self-interacting fields*, Phys. Rev. D **58** (1998), 104004, doi:10.1103/PhysRevD.58.104004.

**[BW00]** P. Bizoń and A. Wasserman, *On existence of mini-boson stars*, Commun. Math. Phys. **215** (2000), 357-373, doi:10.1007/s002200000307, arXiv:gr-qc/0002034.

**[BHR26]** M. Brito, C. Herdeiro, E. Radu, N. Sanchis-Gual, and M. Zilhão, *Stability and collisions of excited spherical boson stars: Glimpses of chains and rings*, Phys. Rev. D **113** (2026), 024008, doi:10.1103/8bwz-wqhp, arXiv:2506.06442.

**[GUL04]** F. S. Guzmán and L. A. Ureña-López, *Evolution of the Schrödinger-Newton system for a self-gravitating scalar field*, Phys. Rev. D **69** (2004), 124033, doi:10.1103/PhysRevD.69.124033, arXiv:gr-qc/0404014.

**[HGTW26]** Chen-Hao Hao, Wen-Di Guo, Qin Tan, and Jieci Wang, *Radial spectra and dynamical signatures of excited boson stars*, arXiv:2608.06067 (2026).

**[HMT03]** R. Harrison, I. M. Moroz, and K. P. Tod, *A numerical study of the Schrödinger-Newton equations*, Nonlinearity **16** (2003), 101-122, doi:10.1088/0951-7715/16/1/307.

**[Jet89]** P. Jetzer, *Stability of excited bosonic stellar configurations*, Phys. Lett. B **222** (1989), 447-452, doi:10.1016/0370-2693(89)90342-0.

**[Kau68]** D. J. Kaup, *Klein-Gordon Geon*, Phys. Rev. **172** (1968), 1331-1342, doi:10.1103/PhysRev.172.1331.

**[LP89]** T. D. Lee and Y. Pang, *Stability of mini-boson stars*, Nucl. Phys. B **315** (1989), 477-516, doi:10.1016/0550-3213(89)90365-9.

**[Per26]** M. Perreault, *Radial stability of four-dimensional mini-boson stars across the Kaup mass*, Zenodo (2026), doi:10.5281/zenodo.25620866.

**[RCS23]** A. A. Roque, E. Chávez Nambo, and O. Sarbach, *Radial linear stability of nonrelativistic $\ell$-boson stars*, Phys. Rev. D **107** (2023), 084001, doi:10.1103/PhysRevD.107.084001, arXiv:2302.00717.

**[SBH24]** N. M. Santos, C. L. Benone, and C. A. R. Herdeiro, *Radial stability of spherical bosonic stars and critical points*, J. Cosmol. Astropart. Phys. **06** (2024), 068, doi:10.1088/1475-7516/2024/06/068, arXiv:2404.07257.

**[TM99]** P. Tod and I. M. Moroz, *An analytical approach to the Schrödinger-Newton equations*, Nonlinearity **12** (1999), 201-216, doi:10.1088/0951-7715/12/2/002.
