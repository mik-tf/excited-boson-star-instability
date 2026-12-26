---
title: "Oscillatory radial instability of first-excited four-dimensional mini-boson stars for central amplitudes from the Newtonian limit to 35/128"
author: "Michaël Perreault"
description: "A computer-assisted proof that for every central amplitude eps in (0, 35/128], with the Schrodinger-Newton limit eps = 0 certified in rescaled variables, there exists a one-node four-dimensional spherically symmetric mini-boson star admitting a complex-conjugate quartet of exponentially growing oscillatory radial eigenmodes."
date: "2026-12-26"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Oscillatory instability of first-excited mini-boson stars"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We prove rigorously by computer-assisted interval methods that for every central amplitude $\varepsilon = \sigma_0 \in (0, 35/128] = (0, 0.2734375]$, there exists a smooth, exponentially decaying first-excited (one-node) four-dimensional spherically symmetric mini-boson star that is linearly radially unstable. On this interval the certified equilibria satisfy the strict mass inequalities $M(0.24) \le 1.355790 < 1.355932 \le M(0.25)$ and $M(35/128) \le 1.354101 < 1.355932 \le M(0.25)$ with uniform upper bound $M \le 1.356597$ (the location of the maximum itself, near $\varepsilon \approx 0.250$, is numerical), and admit an off-axis complex-conjugate Hamiltonian quartet $\{\pm s_\infty, \pm \bar{s}_\infty\}$ with strictly positive growth rate $\mathrm{Re} s_\infty > 0$, strictly positive oscillation frequency $\mathrm{Im} s_\infty > 0$, and vanishing first-order Noether particle-number variation $\delta N = 0$. In contrast to the ground-state ($n = 0$) family certified in [Per26], where a self-adjoint Sturm-Liouville reduction confines radial eigenvalues to the real axis and yields stability below the Kaup mass, the certified complex quartet, present already at central amplitudes below the numerically observed mass maximum, rules out any such reduction for these one-node stars. Eliminating the lapse perturbation algebraically in coordinates regular at $\varepsilon = 0$, sealing the infinite exterior by strict-egress weighted Riccati cones and finite-horizon Brouwer degree, and certifying 1,184 exact dyadic parameter intervals (leaves) in directed-rounding interval arithmetic, we obtain uniform two-sided enclosures on the rescaled complex eigenvalue $S$ across $[0, 35/128]$, including the rescaled Newtonian limit $\varepsilon = 0$.

**Keywords.** mini-boson stars, excited states, Einstein-Klein-Gordon equations, Schrödinger-Newton limit, radial linear instability, complex eigenvalue quartet, interval arithmetic, computer-assisted proof.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25643731](https://doi.org/10.5281/zenodo.25643731). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

A massive complex scalar field minimally coupled to four-dimensional Einstein gravity admits an infinite discrete sequence of static, spherically symmetric, horizonless equilibrium families known as mini-boson stars, indexed by the number $n \in \{0, 1, 2, \dots\}$ of radial nodes of the scalar profile $\sigma(r)$ [Kau68; BW00]. For the nodeless ground state ($n = 0$), the gravitational ADM mass $M(\sigma_0)$ rises from zero in the weak-field Newtonian limit to the Kaup maximum $M_{\max}^{(0)} \approx 0.633$ at $\sigma_c^{(0)} \approx 0.271$ and then turns downward. Classical numerical and variational studies [Gle88; GW89; LP89; SS90; Kai21; LP23] indicated that $M_{\max}^{(0)}$ separates radially stable stars from radially unstable ones (Gleiser's original stability bound [Gle88] was revised to coincide with $M_{\max}^{(0)}$ in the 1989 Erratum), and our companion computer-assisted proof [Per26] (`doi:10.5281/zenodo.25620866`) certified this sharp stability transition rigorously across $(0, 0.400]$ with zero gap.

Self-interacting quartic scalar fields [CSW86] and higher-node excited states exhibit substantially richer stability behavior. For the first-excited ($n = 1$, one-node) mini-boson star family, numerical continuation traces a smooth mass curve rising from the Newtonian limit $\sigma_0 \to 0^+$ to a peak $M_{\max}^{(1)} \approx 1.3563$ near $\sigma_0 \approx 0.250$ before turning downward. Yet the stability literature on excited mini-boson stars contains two sharply contrasting early claims alongside extensive later numerical evidence:

- **Lee and Pang [LP89]** analyzed mini-boson stars in a Hamiltonian perturbation framework without imposing a real-frequency Sturm-Liouville reduction and argued analytically that all excited ($n \ge 1$) configurations are unstable, without constructing verified eigenvalue enclosures or proving existence of an explicit unstable eigenmode down to $\varepsilon = 0$.
- **Jetzer [Jet89]**, by contrast, applied a real-$\omega^2$ variational pulsation formalism to excited bosonic configurations and reported that excited stars remain stable up to a critical central density under perturbations that conserve total particle number $N$. Recent numerical work by Hao, Guo, Tan, and Wang [HGTW26] likewise tracked the constrained real fundamental radial eigenvalue across nodes in additive regular variables and confirmed that its first zero coincides with the simultaneous critical point of ADM mass, Noether charge, and binding energy. Santos, Benone, and Herdeiro [SBH24] described the one-node stars between the Newtonian limit and the maximum mass as putatively mode-stable and suggested that their decay in the evolutions of [BSS98] shows that mode stability may not persist once nonlinear effects are included; Theorem 1.2 shows that the one-node equilibria certified here already have a linear radial instability.
- **Nonrelativistic spectra and nonlinear evolutions:** For the nonrelativistic ($\varepsilon = 0$) Schrödinger-Newton system [TM99], Harrison, Moroz, and Tod [HMT03] explicitly computed the linear stability spectra of excited bound states and found $n$ complex eigenvalue quadruples for the $n$-node state (with nonlinear evolutions showing decay via scalar wave radiation); Roque, Chávez Nambo, and Sarbach [RCS23] studied radial perturbations of nonrelativistic $\ell$-boson stars and similarly reported $2n$ exponentially growing modes (appearing in complex quadruples for $\ell = 0$) for the $n$-th excited state, while Guzmán and Ureña-López [GUL04] evolved excited Schrödinger-Newton states numerically. In full general relativity, nonlinear spherical evolutions of first-excited mini-boson stars by Balakrishna, Seidel, and Suen [BSS98] observed instability well below $M_{\max}^{(1)}$, with outcomes including cascade/decay toward the ground state, gravitational collapse to a black hole, or dispersal depending on the perturbation and compactness. For quartically self-interacting excited stars, Brito, Herdeiro, Radu, Sanchis-Gual, and Zilhão [BSR23] found that sufficiently strong repulsive self-interaction can stabilize spherical excited configurations against purely spherical dynamics (a nonrelativistic self-interacting stability band was likewise found by Chávez Nambo, Diez-Tejedor, Roque, and Sarbach [CDRS24]), whereas $3+1$-dimensional evolutions by Brito et al. [BHR26] showed that such spherically stabilized self-interacting excited stars still succumb to non-spherical instabilities.

From an analytical standpoint, the following heuristic picture, which the proof does not use, explains both why the ground-state proof of [Per26] does not transfer to $n \ge 1$ and why the real-$\omega^2$ variational criterion of [Jet89] misses the instability on the rising-mass side. In the ground-state ($n = 0$) analysis, the Liouville transformation divides by a multiple of $\sigma(r)$, which is strictly positive everywhere on $(0, \infty)$, and maps the radial pulsation equations onto a self-adjoint $2 \times 2$ Sturm-Liouville operator whose eigenvalues $\Omega^2$ are purely real; stability can change only when an eigenvalue crosses zero at a mass extremum $dM/d\sigma_0 = 0$. For any excited state ($n \ge 1$), $\sigma(r)$ vanishes at $n$ finite radii, introducing poles into the Liouville map. More deeply, in the Hamiltonian linearized formulation, the radial node causes the imaginary-part Schrödinger operator $L_-$ to acquire a negative eigenvalue. Because $L_-$ is indefinite, the linearized Einstein-Klein-Gordon generator is not symmetrizable to a self-adjoint operator, and pairs of purely imaginary oscillatory modes can collide and split off the imaginary axis into a complex-conjugate Hamiltonian quartet $\{\pm s, \pm \bar{s}\}$ with $\mathrm{Re} s > 0$ and $\mathrm{Im} s \neq 0$, completely independent of any turning point $dM/d\sigma_0 = 0$. Crucially, as we verify directly from the linearized $U(1)$ Noether continuity equation in Section 2 (Lemma 2.1), **every exponentially decaying radial eigenmode with $s \neq 0$ automatically has zero first-order particle-number variation ($\delta N = 0$)** as well as zero first-order ADM-mass variation ($\delta M = 0$). Thus the off-axis oscillatory growing modes certified here are particle-number-conserving radial perturbations, directly reconciling [Jet89] and [HGTW26] with [LP89; BSS98; HMT03; RCS23]: the real-$\omega^2$ variational ansatz detects only purely real unstable modes ($s \in \mathbb{R} \setminus \{0\}$) crossing zero at $dM/d\sigma_0 = 0$, whereas the true linear spectrum already contains a particle-number-conserving complex quartet $\{\pm s_\infty, \pm \bar{s}_\infty\}$ with $\mathrm{Re} s_\infty > 0$ and $\mathrm{Im} s_\infty > 0$ for every $\varepsilon \in (0, 35/128]$, and its rescaled eigenvalue $S$ stays off the axes down to $\varepsilon = 0$.

What is new in this paper, relative to Lee and Pang's analytical Hamiltonian argument [LP89] and the numerical spectral and evolution studies [BSS98; HMT03; GUL04; RCS23; BSR23; CDRS24; BHR26; HGTW26], is a **complete, zero-gap computer-assisted interval proof** across the closed central-amplitude interval $\varepsilon = \sigma_0 \in [0, 35/128] = [0, 0.2734375]$ that simultaneously certifies pointwise existence of a one-node equilibrium, exact one-node radial structure, mass enclosures on both sides of the numerically observed maximum near $\varepsilon = 0.250$, and explicit uniform two-sided enclosures on an off-axis complex-conjugate unstable quartet $\{\pm s_\infty, \pm \bar{s}_\infty\}$ for every $\varepsilon \in (0, 35/128]$, with the rescaled eigenvalue $S$ also certified in the Schrödinger-Newton limit $\varepsilon = 0$. A general web search on 25 December 2026, for rigorous or computer-assisted proofs of instability of excited boson stars and of excited Schrödinger-Newton states, found no earlier proof of this kind.

Working in the same natural units $G = c = \hbar = \mu = 1$ and scalar normalization $\sigma(r) = \sqrt{8\pi}\,|\Phi(t, r)|$ as [Per26], with spherically symmetric metric
$$ds^2 = -e^{\nu(r)}\,dt^2 + e^{\lambda(r)}\,dr^2 + r^2\,d\Omega^2,$$
we pass to $\varepsilon$-desingularized variables $x = \sqrt{\varepsilon}\,r$, $A = e^{\lambda} = 1 + \varepsilon a(x)$, $C = e^{-\nu} = 1 - \varepsilon c(x)$, $\sigma(r) = \varepsilon f(x)$, $\tilde{\omega}^2 = 1 + \varepsilon G$, and rescaled complex growth parameter $S = S_R + i S_I$ related to the origin-gauge temporal exponent $s$ by $s = \varepsilon S / \tilde{\omega}$ and to the asymptotic observer exponent $s_\infty$ by
$$s_\infty = \frac{\varepsilon S}{\sqrt{(1 + \varepsilon G)(1 + \varepsilon j_\infty)}}, \qquad j_\infty = \lim_{x \to \infty} \frac{a(x) + c(x)}{1 - \varepsilon c(x)}. \tag{1.1}$$
Because the desingularized background and linearized perturbation equations remain polynomial and regular at $\varepsilon = 0$, a single exact dyadic cover of $[0, 35/128]$ certifies both the exact Newtonian Schrödinger-Newton limit $\varepsilon = 0$ and the relativistic range $(0, 35/128]$ simultaneously. We prove two main theorems and an immediate corollary.

The statements use the following notation. From here on $G$ denotes the frequency parameter in $\tilde{\omega}^2 = 1 + \varepsilon G$ and $c$ the lapse variable, not the constants set to $1$ above. We write $g = f'$, and $m_\infty$ is the limit as $x \to \infty$ of the rescaled mass function $m(x) = x a(x)/(2A(x))$. A *leaf* is one of the 1,184 closed dyadic subintervals that cover $[0, 35/128]$. Each leaf carries a matching radius $X \in \{14, 15, 16\}$, a certified bound $F_X$ on $|f(X)|$, a certified exterior decay rate $\nu_f > 0$ (Lemma \ref{lem.bgcone}), and a bracket $[x_{\mathrm{lo}}, x_{\mathrm{hi}}]$ made of the integration steps on which $f$ can vanish. Finally, $\alpha$ is the rescaled real part of the scalar perturbation, defined in (2.6).

```{=latex}
\begin{theorem}[Pointwise global existence, one-node structure, and mass enclosures across $\lbrack 0, 35/128 \rbrack$]\label{thm.bg}
For every central amplitude $\varepsilon \in [0, 35/128]$, there exists a smooth, exponentially decaying equilibrium solution $(a, c, f, g)$ of the desingularized radial Einstein-Klein-Gordon system on $[0, \infty)$ with $a(0) = c(0) = g(0) = 0$, $f(0) = 1$, and parameter $G$ lying in the certified interval of a leaf containing $\varepsilon$. Moreover:
\begin{enumerate}[label=(\arabic*)]
\item The profile $f(x)$ has exactly one zero $x_0 \in (0, \infty)$, which is simple and lies inside the certified bracket $[x_{\mathrm{lo}}, x_{\mathrm{hi}}]$ of its leaf, with $f(x) < 0$ for all $x > x_0$ and $|f(x)| \le F_X e^{-\nu_f(x - X)}$ on $[X, \infty)$.
\item For every $\varepsilon \in (0, 35/128]$, the physical ADM mass $M = \sqrt{\varepsilon}\,m_\infty$ and asymptotic frequency $\omega_0 = \sqrt{(1 + \varepsilon G)/(1 + \varepsilon j_\infty)}$ of this certified equilibrium satisfy the enclosures in Table~1 and the uniform global upper bound $M \le 1.356597$ across all $1,184$ leaves. In particular, at the three certified checkpoints $\varepsilon \in \{0.24,\, 0.25,\, 35/128\}$,
\begin{gather*}
M(0.24) \le 1.355790 < 1.355932 \le M(0.25),\\
M(35/128) \le 1.354101 < 1.355932 \le M(0.25).
\end{gather*}
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-bg
label: PROVED
certificate: [results/results_branch_cert.txt, results/verify_symbolic.txt]
-->

```{=latex}
\begin{theorem}[Oscillatory radial linear instability on $(0, 35/128\rbrack$ and in the rescaled Newtonian limit]\label{thm.instab}
For every $\varepsilon \in [0, 35/128]$, the rescaled spherically symmetric ($\ell = 0$) linearized system (2.12) around the certified one-node equilibrium of Theorem~\ref{thm.bg} admits a nontrivial ($\alpha(0) = 1$), smooth, exponentially decaying complex solution whose eigenvalue $S = S_R + i S_I$ satisfies the strict uniform bounds
$$S_R \in [0.062414,\; 0.201394], \qquad S_I \in [0.412170,\; 0.720732].$$
In particular, both $\mathrm{Re} S > 0$ and $\mathrm{Im} S > 0$ hold for every $\varepsilon \in [0, 35/128]$. For every $\varepsilon \in (0, 35/128]$, this solution is a radial eigenmode (2.6) of the linearized Einstein-Klein-Gordon equations with temporal dependence $e^{s t}$, $s = \varepsilon S / \tilde{\omega}$ (equivalently $s_\infty$ of (1.1) in asymptotic time), and it has identically vanishing first-order Noether particle-number and ADM-mass variations ($\delta N = 0$, $\delta M = 0$); by complex conjugation of the real linearized field equations, $\bar{S} = S_R - i S_I$ is also an unstable eigenvalue, and by time-reversal symmetry the physical spectrum contains the unstable Hamiltonian quartet $\{\pm s_\infty, \pm \bar{s}_\infty\}$ with $\mathrm{Re} s_\infty > 0$ and $\mathrm{Im} s_\infty > 0$.
\end{theorem}
```

<!-- statement
id: thm-instab
label: PROVED
certificate: [results/results_branch_cert.txt, results/verify_symbolic.txt]
-->

```{=latex}
\begin{corollary}[Newtonian Schrödinger-Newton instability and absence of a stable interval]\label{cor.sn}
At $\varepsilon = 0$, the three-dimensional Schrödinger-Newton system admits a first-excited (one-node) radial bound state with certified eigenvalue parameter $G(0) \in [1.711140,\; 1.712663]$ and a complex-conjugate pair of exponentially growing oscillatory radial modes with
$$S_R(0) \in [0.062414,\; 0.062573] > 0, \qquad S_I(0) \in [0.412170,\; 0.412566] > 0.$$
Consequently, unlike the ground-state mini-boson star branch certified radially stable below the Kaup mass in [Per26], across the entire interval $(0, 35/128]$ (including arbitrarily close to the Newtonian limit $\varepsilon = 0$ and below the numerically observed mass maximum near $\varepsilon = 0.25$), every certified one-node equilibrium of Theorem~\ref{thm.bg} already possesses at least two linearly independent particle-number-conserving exponentially growing oscillatory radial modes.
\end{corollary}
```

<!-- statement
id: cor-sn
label: PROVED
certificate: results/results_branch_cert.txt
-->

**Remark (Scope: pointwise existence vs. branch continuity and global uniqueness).** Because the multiple-shooting verification of Section 4 uses a finite-horizon Brouwer degree argument with strict-egress exterior Riccati cones, Theorems 1.1 and 1.2 prove *pointwise existence* at every $\varepsilon \in [0, 35/128]$ of a one-node equilibrium inside its leaf's certified box together with a solution of the rescaled mode system (2.12) with $\mathrm{Re} S > 0$ and $\mathrm{Im} S > 0$ (hence, for $\varepsilon \in (0, 35/128]$, the unstable quartet of the physical star), plus the strict three-point mass inequalities $M(0.24) < M(0.25)$ and $M(35/128) < M(0.25)$ and global upper bound $M \le 1.356597$. Continuity or smoothness of $M(\varepsilon)$ as a single-valued function (and hence attainment of an interior maximum or monotonicity on either side of $\varepsilon \approx 0.250$) and uniqueness of one-node equilibria (within a leaf box or globally outside the certified boxes) are not proved by the certificate and remain numerical observations consistent with Figure 1(b) and the high-precision numerical checkpoints.

![First-excited (one-node) radial profiles and certified ADM mass enclosures across $\lbrack 0, 35/128 \rbrack$. Panel (a) shows the rescaled radial scalar field $f(x) = \sigma(r)/\varepsilon$ at $\varepsilon = 0$ (Newtonian limit), $\varepsilon = 0.125$ (below the numerically observed mass maximum), and $\varepsilon = 0.250$ (near the numerically observed mass maximum), illustrating the unique simple node $x_0$ and exponential decay. Panel (b) compares the certified mass enclosures (midpoints joined for display) for $M(\varepsilon)$ (red, oscillatory-unstable for every $\varepsilon \in (0, 35/128\rbrack$, shaded) against an illustrative numerical ground-state ($n = 0$) curve matching [Per26] (dashed blue stable below $M_{\max}^{(0)} \approx 0.633$, dotted gray unstable above).](figures/fig1_mass_and_profile.png)

<!-- audio-description
Two-panel figure. Panel (a) plots three one-node rescaled radial profiles f(x) starting at f(0)=1, crossing zero once between x=2 and x=3, reaching a negative trough of about -0.20 to -0.22, and decaying exponentially to zero: eps=0 in blue, eps=0.125 in dashed amber, and eps=0.250 in dash-dotted red. Panel (b) plots ADM mass M against central amplitude eps from 0 to 0.285: the red n=1 certified mass enclosures (midpoints joined for display) rise from zero across a light-red unstable region to a numerical mass peak M_max^(1) near 1.3563 at eps=0.250 and then descend to 35/128, while the lower illustrative n=0 curve matching [Per26] rises in dashed blue (stable) to 0.633 at 0.271 and falls in dotted gray (unstable).
-->

The rest of the paper is organized as follows. Section 2 derives the desingularized background and reduced 12-component complex perturbation system, proves first-order Noether particle-number conservation $\delta N = 0$, and records the 28-check SymPy verification. Section 3 establishes the strict-egress background and coupled weighted mode Riccati cone lemmas on $[X, \infty)$, including explicit formulas for all exterior error constants $E_u, E_{d+}, E_{d-}$. Section 4 proves global existence from the finite-horizon Brouwer degree and strict-egress cones, and describes the degree-6 parameter-polynomial multiple-shooting certifier, exact dyadic cover, and zero-`libm` IEEE-754 implementation. Section 5 presents the certified quantitative results and proves Theorems 1.1 and 1.2 and Corollary 1.3. Section 6 offers brief concluding remarks.

# Desingularized Background and Reduced Perturbation System {#sec.eqs}

## Rational Desingularized Background Equations {#sec.eqs.bg}

In natural units $G = c = \hbar = \mu = 1$ with $\sigma(t, r) = \sqrt{8\pi}\,|\Phi(t, r)|$ and spherically symmetric metric $ds^2 = -e^{\nu(t, r)}\,dt^2 + e^{\lambda(t, r)}\,dr^2 + r^2\,d\Omega^2$, the Einstein-Klein-Gordon field equations are
$$\begin{aligned}
e^{-\lambda}\!\left(\frac{\lambda_r}{r} - \frac{1}{r^2}\right) + \frac{1}{r^2} &= e^{-\nu}|\sigma_t|^2 + e^{-\lambda}|\sigma_r|^2 + |\sigma|^2, \\
e^{-\lambda}\!\left(\frac{\nu_r}{r} + \frac{1}{r^2}\right) - \frac{1}{r^2} &= e^{-\nu}|\sigma_t|^2 + e^{-\lambda}|\sigma_r|^2 - |\sigma|^2, \\
\frac{\lambda_t}{r} &= 2\mathrm{Re}\!\left(\sigma_t^*\,\sigma_r\right), \\
e^{-\nu}\!\left(-\sigma_{tt} + \frac{\nu_t - \lambda_t}{2}\,\sigma_t\right) &+ e^{-\lambda}\!\left(\sigma_{rr} + \left(\frac{2}{r} + \frac{\nu_r - \lambda_r}{2}\right)\sigma_r\right) - \sigma = 0.
\end{aligned} \tag{2.1}$$
For a stationary state $\sigma(t, r) = e^{-i\tilde{\omega} t}\sigma_0 f(\sqrt{\varepsilon}\,r)$ in the origin gauge $\nu(0) = 0$, we set $\varepsilon = \sigma_0 \ge 0$, $x = \sqrt{\varepsilon}\,r$, and define the $\varepsilon$-regular variables
$$A = e^{\lambda} = 1 + \varepsilon a(x), \qquad C = e^{-\nu} = 1 - \varepsilon c(x), \qquad b(x) = \frac{a(x)}{x}, \qquad \tilde{\omega}^2 = 1 + \varepsilon G, \qquad k = G - c - \varepsilon G c. \tag{2.2}$$
Writing $P(x) = \frac{2}{x} + \varepsilon(b - x A f^2)$, the stationary equations (2.1) reduce to the purely rational system
$$\begin{aligned}
b' &= -\frac{2 b}{x} + A\left(A(2 + \varepsilon k)f^2 + \varepsilon g^2\right) - \varepsilon b^2, \\
c' &= C\left(b + x\left(A \varepsilon k f^2 + \varepsilon g^2\right)\right), \\
f' &= g, \\
g' &= -P g - A k f,
\end{aligned} \tag{2.3}$$
with regular origin data $b(0) = c(0) = g(0) = 0$ and $f(0) = 1$. The local rescaled Misner-Sharp mass and lapse-ratio invariants are
$$m(x) = \frac{x a(x)}{2 A(x)} = \frac{x^2 b(x)}{2 A(x)}, \qquad j(x) = \frac{a(x) + c(x)}{C(x)} = \frac{A(x)/C(x) - 1}{\varepsilon}, \tag{2.4}$$
which satisfy $M = \lim_{x \to \infty} \sqrt{\varepsilon}\,m(x)$ and $C_\infty = \lim_{x \to \infty} C(x) = (1 + \varepsilon j_\infty)^{-1}$ whenever $f(x), g(x)$ decay exponentially. Along (2.3), both invariants are strictly nondecreasing and exactly conserved in vacuum ($f = g = 0$):
$$m'(x) = \frac{1}{2}x^2\!\left((2 + \varepsilon k)f^2 + \frac{\varepsilon g^2}{A}\right), \qquad j'(x) = 2 x (1 + \varepsilon j)\!\left(A \tilde{\omega}^2 C f^2 + \varepsilon g^2\right). \tag{2.5}$$

## Algebraic Elimination of $\delta\nu$, Complex Rotated System, and Charge Conservation {#sec.eqs.lin}

To linearize (2.1) around the stationary one-node equilibrium without dividing by $f(x)$ (which vanishes at the radial node $x_0$), we perturb directly in Cartesian real and imaginary scalar components with complex temporal exponent $s = \varepsilon S / \tilde{\omega}$ ($S = S_R + i S_I \in \mathbb{C} \setminus \{0\}$):
$$\lambda(t, r) = \ln A + \delta\,\varepsilon L(x) e^{s t}, \qquad \nu(t, r) = -\ln C + \delta\,\varepsilon \mathfrak{n}(x) e^{s t},$$
$$\sigma(t, r) = e^{-i\tilde{\omega} t}\left(\varepsilon f(x) + \delta\,\varepsilon\left(\alpha(x) + i b_{\mathrm{phys}}(x)\right) e^{s t}\right). \tag{2.6}$$
A key simplification eliminates the lapse perturbation $\mathfrak{n}(x)$ completely from the first-order differential system. Define the shifted imaginary scalar perturbation and derivative
$$\beta(x) = b_{\mathrm{phys}}(x) + \frac{\tilde{\omega}^2}{2 S}\,f(x)\,\mathfrak{n}(x), \qquad \gamma(x) = b_{\mathrm{phys}}'(x) + \frac{\tilde{\omega}^2}{2 S}\,g(x)\,\mathfrak{n}(x). \tag{2.7}$$
Because $\mathfrak{n}(x)$ cancels identically from $g b_{\mathrm{phys}} - f b_{\mathrm{phys}}' = g \beta - f \gamma$, the linearized momentum constraint $G_{tr} = 2\mathrm{Re}(\sigma_t^*\sigma_r)$ yields the exact algebraic formula for the metric perturbation $L$:
$$L(x) = 2 x \left(\varepsilon g \alpha + \frac{\tilde{\omega}^2}{S}(g \beta - f \gamma)\right). \tag{2.8}$$
The linearized $tt$ and $rr$ Einstein equations give explicit rational expressions for $\mathfrak{n}'$ and $L'$ in terms of $(\alpha, \alpha', \beta, \gamma, L)$ alone, with $\mathfrak{n}$ itself dropping out identically:
$$\begin{aligned}
\mathfrak{n}' &= \frac{A L}{x} + \varepsilon\left(\varepsilon x A k f^2 L + x A(2 f k \alpha - 2 C S f \beta) + 2 x g \alpha'\right), \\
\mathfrak{n}' - L' &= \frac{2 A L}{x} - 2 \varepsilon x A f^2 L - 4 x A f \alpha.
\end{aligned} \tag{2.9}$$
Substituting (2.7) to (2.9) into the linearized real and imaginary Klein-Gordon equations gives a closed second-order system for $(\alpha, \alpha', \beta, \gamma)$:
$$\begin{aligned}
\alpha'' &= -P \alpha' - A k \alpha + A C\!\left(\frac{\varepsilon S^2}{\tilde{\omega}^2}\alpha + 2 S \beta\right) - \varepsilon A k f L - \frac{\varepsilon}{2}(\mathfrak{n}' - L') g, \\
\beta' &= \gamma + \frac{\tilde{\omega}^2}{2 S}\,f\,\mathfrak{n}', \\
\gamma' &= -P \gamma - A k \beta + A C\!\left(\frac{\varepsilon S^2}{\tilde{\omega}^2}\beta - 2 S \alpha\right) - \frac{\varepsilon}{2} A C S f L + \frac{\tilde{\omega}^2}{2 S}\,g\,\mathfrak{n}'.
\end{aligned} \tag{2.10}$$
Finally, to diagonalize the leading $2 \times 2$ coupling matrix $\begin{pmatrix} 0 & 2 S \\ -2 S & 0 \end{pmatrix}$ in the asymptotic exterior $x \to \infty$, we pass to the complex rotated coordinates
$$u_\pm = \alpha \pm i \beta, \qquad p_\pm = \alpha' \pm i \gamma, \tag{2.11}$$
which decouple asymptotically into two independent scalar second-order equations:
$$\begin{aligned}
u_\pm' &= p_\pm \pm i \frac{\tilde{\omega}^2}{2 S} f \mathfrak{n}', \\
p_\pm' &= -P p_\pm + \left[-A k + A C\!\left(\frac{\varepsilon S^2}{\tilde{\omega}^2} \mp 2 i S\right)\right] u_\pm + K_2 \pm i B_2,
\end{aligned} \tag{2.12}$$
where $K_2 = -\varepsilon A k f L - \frac{\varepsilon}{2}(\mathfrak{n}' - L') g$ and $B_2 = \frac{\tilde{\omega}^2}{2 S} g \mathfrak{n}' - \frac{\varepsilon}{2} A C S f L$ vanish quadratically fast with $(f, g)$ as $x \to \infty$. Separating real and imaginary parts of $(u_+, p_+, u_-, p_-)$ together with $(b, c, f, g)$ yields the 12-component real ODE state
$$y = \left(b, c, f, g, \mathrm{Re} u_+, \mathrm{Im} u_+, \mathrm{Re} p_+, \mathrm{Im} p_+, \mathrm{Re} u_-, \mathrm{Im} u_-, \mathrm{Re} p_-, \mathrm{Im} p_-\right) \in \mathbb{R}^{12}$$
integrated by the certifier. Normalization $\alpha(0) = 1$ with $\beta(0) = b_R + i b_I$ corresponds to the exact regular origin data
$$u_+(0) = (1 - b_I) + i b_R, \qquad u_-(0) = (1 + b_I) - i b_R, \qquad p_\pm(0) = 0, \qquad \mathfrak{n}(0) = 0. \tag{2.13}$$
Once an exponentially decaying solution of (2.12) is established, $\mathfrak{n}'(x) = O(x f(x) |u_\pm(x)|)$ is exponentially decaying on $[0, \infty)$, so $\mathfrak{n}(x) = \int_0^x \mathfrak{n}'(\xi)\,d\xi$ converges to a finite asymptotic lapse shift $\mathfrak{n}_\infty$; shifting $\mathfrak{n} \mapsto \mathfrak{n} - \mathfrak{n}_\infty$ fixes the asymptotic time coordinate while preserving $\mathfrak{n}'$ and recovers $b_{\mathrm{phys}} = \beta - \frac{\tilde{\omega}^2}{2S} f \mathfrak{n}$ with exponential decay as $x \to \infty$.

Furthermore, the global $U(1)$ symmetry of (2.1) yields the radial Noether charge density and flux (up to the constant normalization factor $1/2$)
$$Q_{\mathrm{dens}}(t, r) = -r^2 e^{(\lambda - \nu)/2}\mathrm{Im}(\sigma^* \sigma_t), \qquad J_{\mathrm{rad}}(t, r) = r^2 e^{(\nu - \lambda)/2}\mathrm{Im}(\sigma^* \sigma_r), \tag{2.14}$$
which obey $\partial_t Q_{\mathrm{dens}} + \partial_r J_{\mathrm{rad}} = 0$ identically. For any exponentially decaying eigenmode (2.6) with $s \neq 0$, writing $\delta Q_{\mathrm{dens}} = q_1(r) e^{st}$ and $\delta J_{\mathrm{rad}} = j_1(r) e^{st}$, we have $j_1(r) = O(r^2)$ as $r \to 0$ and $j_1(r) = O(r^2 e^{-(\nu_f + \chi)\sqrt{\varepsilon}\,r}) \to 0$ as $r \to \infty$, where $\chi > 0$ is the decay margin of Lemma \ref{lem.modecone}. Integrating the linearized continuity equation $s q_1(r) + \partial_r j_1(r) = 0$ over $[0, \infty)$ gives
$$s\,\delta N = s\int_0^\infty q_1(r)\,dr = -\left[j_1(r)\right]_0^\infty = 0 \implies \delta N = 0. \tag{2.15}$$
Likewise, the first-order ADM mass variation $\delta M = \lim_{r \to \infty} \frac{r}{2} e^{-\lambda}\,\delta\lambda = \lim_{x \to \infty} \frac{\sqrt{\varepsilon}\,x}{2 A(x)}\,\varepsilon L(x)$ vanishes identically because $L(x)$ in (2.8) decays exponentially as $x \to \infty$.

```{=latex}
\begin{lemma}[Symbolic equivalence, charge conservation, and regularity at $\varepsilon = 0$]\label{lem.sym}
Every solution of the 12-component real system \textup{(2.3)} and \textup{(2.12)} with $S \neq 0$ and $\mathfrak{n}(x) = \int_0^x \mathfrak{n}'(\xi)\,d\xi$ satisfies all five linearized Einstein-Klein-Gordon field equations \textup{(2.1)} to first order in $\delta$, the algebraic constraint consistency identity $dL/dx \equiv L'$, the exact mass and lapse-ratio identities \textup{(2.5)}, the frozen-vacuum metric reconstruction formulas of Section~\ref{sec.tail}, and the linearized $U(1)$ Noether continuity identity $\partial_t(\delta Q_{\mathrm{dens}}) + \partial_r(\delta J_{\mathrm{rad}}) \equiv 0$. Consequently, for every $\varepsilon > 0$, any exponentially decaying solution with $S \neq 0$ conserves total particle number and ADM mass to first order ($\delta N = 0$, $\delta M = 0$). Moreover, every component of the right-hand sides of \textup{(2.3)} and \textup{(2.12)} has a finite smooth limit as $\varepsilon \to 0^+$, coinciding with the three-dimensional radial Schrödinger-Newton system and its linearized complex radial perturbation equations.
\end{lemma}
```

<!-- statement
id: lem-sym
label: PROVED
certificate: results/verify_symbolic.txt
-->

```{=latex}
\begin{proof}
We checked the identities by exact computer algebra. The computation re-derives the mixed spherically symmetric Einstein tensor components $(G^t{}_t, G^r{}_r, G_{tr})$ directly from the Christoffel symbols of the metric, substitutes \textup{(2.6)} to \textup{(2.11)} into \textup{(2.1)}, expands to orders $\delta^0$ and $\delta^1$, verifies $dL/dx - L' \equiv 0$, checks the recorded sequence of arithmetic operations that evaluates $(u_\pm', p_\pm')$, verifies \textup{(2.5)}, the vacuum reconstruction identities, the linearized Noether continuity equation $\partial_t(\delta Q_{\mathrm{dens}}) + \partial_r(\delta J_{\mathrm{rad}}) \equiv 0$, and confirms finite symbolic limits as $\varepsilon \to 0$. The script reports 28 checks: 27 identities that simplify identically to $0$, and one check that these limits are finite. Integrating the continuity equation over $r \in [0, \infty)$ gives $\delta N = 0$ by \textup{(2.15)}, and exponential decay of $L(x)$ in \textup{(2.8)} gives $\delta M = 0$.
\end{proof}
```

# Exterior Riccati Cones and Exponential Decay {#sec.tail}

**Notation for Sections 3 and 4.** The symbol $t$ denotes the reciprocal radius $1/x$ (it is no longer the time coordinate of Section 2), and $\theta \in [-1, 1]$ is the position inside a parameter leaf $\varepsilon(\theta) = \varepsilon_c + h\theta$. The growth exponents keep their names $s$ and $S$. The subscripted constants $\nu_f, \nu_\pm$ are lower bounds on exponential decay rates and are unrelated to the metric function $\nu$. $W$ is the weighted mode amplitude, $N$ stays reserved for the particle number, and $B$ is the box of deviations $r_0$ in the shooting unknowns (Section 4). A subscript $\max$ on $\varepsilon$, $k$, $J$, $A$, $C$ or $\tilde{\omega}$ denotes the supremum of the absolute value over the leaf, the enlarged exterior box of Lemma \ref{lem.bgcone} and $t \in [0, 1/X]$.

To certify true $L^2$-decaying solutions on the half-line $[0, \infty)$ from a finite integration radius $X \in \{14, 15, 16\}$, we construct strict-egress (negatively invariant) Riccati cones for both the background profile $f$ and the coupled mode vector $(u_+, u_-)$ on $[X, \infty)$ in the reciprocal coordinate $t = 1/x \in [0, 1/X]$.

## Background Riccati Cone and Frozen-Vacuum Bootstrap {#sec.tail.bg}

In the exterior $x \ge X$ where $m(x) \in [m_{0,\mathrm{lo}}, m_{0,\mathrm{hi}} + \Delta m]$ and $j(x) \in [j_{0,\mathrm{lo}}, j_{0,\mathrm{hi}} + \Delta j]$, with $[m_{0,\mathrm{lo}}, m_{0,\mathrm{hi}}]$ and $[j_{0,\mathrm{lo}}, j_{0,\mathrm{hi}}]$ enclosing $m(X)$ and $j(X)$, inverting (2.4) reconstructs the exact frozen-vacuum metric quantities rationally from $(m, j, t = 1/x)$:
$$A = \frac{1}{1 - 2\varepsilon m t}, \qquad J = 1 + \varepsilon j, \qquad C = \frac{A}{J}, \qquad c = (j - 2 m t - 2\varepsilon j m t) C, \qquad k = G - \tilde{\omega}^2 c, \tag{3.1}$$
with frozen-vacuum damping $P_0(t) = 2 t + 2\varepsilon m A t^2$ (note that $2\varepsilon m A / x^2 = \varepsilon b$, so $P(x) - P_0(1/x) = -\varepsilon x A f^2$) and potential $q_{\mathrm{bg}}(t) = -A k$. On any interval where $f \neq 0$, the logarithmic derivative $\rho = g/f$ satisfies
$$\rho' = -\rho^2 - P_0(1/x)\rho + q_{\mathrm{bg}}(1/x) + \varepsilon x A f^2 \rho. \tag{3.2}$$
Given a polynomial trial function $\rho_f(t, \theta) = \sum_{k=0}^{K_P-1} e_k(\theta)(2 t X - 1)^k$ ($K_P = 24$, degree 6 in $\theta \in [-1, 1]$), define its frozen-vacuum Riccati residual on $t \in [0, 1/X]$:
$$\mathcal{R}_f(t) = -t^2 \partial_t \rho_f + \rho_f^2 + P_0(t)\rho_f - q_{\mathrm{bg}}(t).$$
Writing $d_f = \rho - \rho_f$, the error satisfies $d_f' = -(2\rho_f + P_0) d_f - d_f^2 - \mathcal{R}_f + \varepsilon x A f^2 (\rho_f + d_f)$.

```{=latex}
\begin{lemma}[Strict-egress background Riccati cone and mass/lapse bootstrap]\label{lem.bgcone}
Fix $X > 0$, a leaf parameter box, and a trial function $\rho_f(t, \theta)$ on $t \in [0, 1/X]$. Suppose there exist positive constants $\delta_f, \Delta m, \Delta j, F > 0$ such that across the enlarged exterior box $m \in [m_{0,\mathrm{lo}}, m_{0,\mathrm{hi}} + \Delta m]$, $j \in [j_{0,\mathrm{lo}}, j_{0,\mathrm{hi}} + \Delta j]$, and all $t \in [0, 1/X]$, the uniform bounds
\begin{gather*}
R_f \ge \sup |\mathcal{R}_f|, \qquad r_f \ge \sup |\rho_f|,\\
\nu_f := \inf(-\rho_f) - \delta_f > \frac{1}{X}, \qquad g_f := \inf(-2\rho_f - P_0) > 0
\end{gather*}
satisfy the bootstrap and strict-egress inequalities:
\begin{enumerate}[label=(\arabic*)]
\item Using $I_1 = \frac{X}{2\nu_f} + \frac{1}{4\nu_f^2}$ and $I_2 = \frac{X^2}{2\nu_f} + \frac{X}{2\nu_f^2} + \frac{1}{4\nu_f^3}$ (exact integrals of $x e^{-2\nu_f(x-X)}$ and $x^2 e^{-2\nu_f(x-X)}$ on $[X, \infty)$) and $\kappa_f = r_f + \delta_f$,
\begin{gather*}
\frac{1}{2} I_2 F^2 \left((2 + \varepsilon_{\max} k_{\max}) + \varepsilon_{\max} \kappa_f^2\right) \le \Delta m,\\
2 J_{\max} I_1 F^2 \left(A_{\max} \tilde{\omega}_{\max}^2 C_{\max} + \varepsilon_{\max} \kappa_f^2\right) \le \Delta j.
\end{gather*}
\item The Riccati cone residual inequality holds strictly:
$$R_f + \delta_f^2 + \varepsilon_{\max} X A_{\max} F^2 \kappa_f < g_f\,\delta_f.$$
\end{enumerate}
Then for every trajectory of \textup{(2.3)} starting at $x = X$ with $(m(X), j(X)) \in [m_{0,\mathrm{lo}}, m_{0,\mathrm{hi}}] \times [j_{0,\mathrm{lo}}, j_{0,\mathrm{hi}}]$, $f(X) < 0$, and $|f(X)| \le F$, on any interval $[X, R]$ ($R \in (X, \infty]$) throughout which $|d_f(x)| \le \delta_f$:
\begin{itemize}
\item $f(x) < 0$ has no zeros, $|f(x)| \le F e^{-\nu_f(x-X)}$, $|g(x)| \le \kappa_f |f(x)|$, $m(x) \in [m_{0,\mathrm{lo}}, m_{0,\mathrm{hi}} + \Delta m]$, and $j(x) \in [j_{0,\mathrm{lo}}, j_{0,\mathrm{hi}} + \Delta j]$ for all $x \in [X, R]$;
\item at every point $x \in [X, R]$ where $|d_f(x)| = \delta_f$, the strict egress inequality $\frac{d}{dx}|d_f(x)| > 0$ holds (in particular, a trajectory remaining in $\{|d_f| \le \delta_f\}$ on $[X, R]$ cannot touch $|d_f| = \delta_f$ at any $x < R$).
\end{itemize}
\end{lemma}
```

<!-- statement
id: lem-bgcone
label: PROVED
certificate: results/results_branch_cert.txt
-->

```{=latex}
\begin{proof}
Suppose $|d_f(x)| \le \delta_f$ on $[X, R]$. Since $\rho(x) = \rho_f(1/x, \theta) + d_f(x) \in [-\kappa_f, -\nu_f]$ with $\nu_f > 0$, the differential equation $f' = \rho f$ yields $f(x) = f(X)\exp(\int_X^x \rho(\xi)\,d\xi) < 0$ everywhere on $[X, R]$, with $|f(x)| \le |f(X)| e^{-\nu_f(x-X)} \le F e^{-\nu_f(x-X)}$ and $|g(x)| = |\rho(x)|\,|f(x)| \le \kappa_f |f(x)|$. Because $\nu_f X > 1$, both $x \mapsto x e^{-\nu_f(x-X)}$ and $x \mapsto x e^{-2\nu_f(x-X)}$ are strictly decreasing on $[X, \infty)$, so $x|f(x)| \le X F$, $x|g(x)| \le X \kappa_f F$, and $\varepsilon x A f^2 \le \varepsilon_{\max} X A_{\max} F^2$ whenever $m(x)$ and $j(x)$ remain in the enlarged bootstrap box. By continuity and \textup{(2.5)} (using $A \ge 1$), integrating $m'$ and $j'$ from $X$ to any $x \in [X, R]$ gives $0 \le m(x) - m(X) \le \Delta m$ and $0 \le j(x) - j(X) \le \Delta j$ via condition (1) (strictly closing the bootstrap on $[X, R]$ since $f(x) \neq 0$ cuts off the tail integrals strictly below $I_1, I_2$ for finite $x$). On the boundary $|d_f(x)| = \delta_f$, condition (2) then gives
$$\frac{d}{dx}|d_f(x)| = \mathrm{sgn}(d_f)\,d_f'(x) \ge g_f \delta_f - \left(R_f + \delta_f^2 + \varepsilon_{\max} X A_{\max} F^2 \kappa_f\right) > 0.$$
Hence if $|d_f(x^*)| = \delta_f$ at some $x^* < R$, then $|d_f(x)| > \delta_f$ for $x > x^*$ sufficiently close to $x^*$, contradicting $|d_f| \le \delta_f$ on $[X, R]$.
\end{proof}
```

The uniform amplitude cap $F = f_{\mathrm{cap}}$ and strict sign $f(X) < 0$ on the cone slice $|d_f(X)| \le \delta_f$ are verified over the entire shooting box $r_0 \in B$ by enclosing the linear combination $l(r_0) = f(X) - \zeta\,(g(X) - \rho_f(1/X, \theta) f(X))$ (with scalar $\zeta$ chosen to cancel the leading $r_{0,0}$ dependence). Whenever $-l(r_0) \in [l_{\mathrm{lo}}, l_{\mathrm{hi}}]$ with $l_{\mathrm{lo}} > 0$ and $1 - |\zeta|\delta_f > 0.2$, any $r_0 \in B$ with $|g(X) - \rho_f(1/X, \theta) f(X)| \le \delta_f |f(X)|$ satisfies $f(X) \le -l_{\mathrm{lo}} + |\zeta|\delta_f |f(X)|$, which forces $f(X) < 0$ strictly and $|f(X)| \le l_{\mathrm{hi}}/(1 - |\zeta|\delta_f) =: f_{\mathrm{cap}}$.

## Coupled Weighted Mode Riccati Cone and Explicit Error Constants {#sec.tail.mode}

In the exterior $x \ge X$, the two complex mode channels $u_+$ and $u_-$ have distinct asymptotic decay rates because $\mathrm{Im} S > 0$:
$$q_\pm(t) = -A k + A C\!\left(\frac{\varepsilon S^2}{\tilde{\omega}^2} \mp 2 i S\right). \tag{3.3}$$
Let $\rho_\pm(t, \theta)$ be degree-$(K_P - 1)$ polynomial trial solutions of $-t^2 \partial_t \rho_\pm + \rho_\pm^2 + P_0 \rho_\pm - q_\pm = 0$ with uniform residual bounds $R_\pm$, moduli $r_\pm$, decay bounds $\nu_\pm = \inf(-\mathrm{Re} \rho_\pm)$, upper decay bound $\nu_-^{\max} = \sup(-\mathrm{Re} \rho_-)$, damping cap $P_{\max} = \sup |P_0|$, and spectral gap $g_- = \inf(-2\mathrm{Re}\rho_- - P_0)$. Define the complex Riccati defects
$$d_+ = p_+ - \rho_+ u_+, \qquad d_- = p_- - \rho_- u_-, \tag{3.4}$$
and introduce a fixed positive weight $K \ge 1$ (chosen near $\max(1, |u_+(X)|/|u_-(X)|)$) together with the weighted mode amplitude $W(x) = \max(|u_+(x)|/K, |u_-(x)|)$.

Inside the weighted cone
$$\mathcal{C}_{\mathrm{mode}} = \left\{|d_+(x)| \le \delta_+ K W(x), \quad |d_-(x)| \le \delta_- W(x)\right\}, \tag{3.5}$$
we have $|u_+| \le K W$, $|u_-| \le W$, $|p_+| \le p_+^{\max} W$ with $p_+^{\max} := (r_+ + \delta_+) K$, and $|p_-| \le p_-^{\max} W$ with $p_-^{\max} := r_- + \delta_-$. Hence $|\alpha|, |\beta| \le a_0 W$ and $|\alpha'|, |\gamma| \le p_0 W$, where
$$a_0 := \frac{K + 1}{2}, \qquad p_0 := \frac{p_+^{\max} + p_-^{\max}}{2}.$$
Let $g_{\max} := \kappa_f F$, $T_1 := X A_{\max} F^2$, $\tilde{\omega}_{\max}^2 := \sup |1 + \varepsilon G|$, $S_{\max} := \sup |S|$, $S_{\min}^{-1} := \sup |S|^{-1}$, and $h_2 := \frac{1}{2}\tilde{\omega}_{\max}^2 S_{\min}^{-1}$. Because $\nu_f X > 1$ implies $x|f(x)| \le X F$, $x|g(x)| \le X g_{\max}$, and $x A f^2 \le T_1$ for all $x \ge X$ along any background trajectory satisfying Lemma 3.1, direct substitution into (2.8) to (2.12) yields $|L(x)/x| \le \widehat{L}_x W$, $|L(x)| \le \widehat{L} W$, $|\mathfrak{n}'(x)| \le \widehat{\mathfrak{n}}' W$, and $|\mathfrak{n}'(x) - L'(x)| \le \widehat{\Delta}_{\mathfrak{n}L} W$, where
$$\begin{aligned}
\widehat{L}_x &:= 2\!\left(\varepsilon_{\max} g_{\max} a_0 + \tilde{\omega}_{\max}^2 S_{\min}^{-1}(g_{\max} a_0 + F p_0)\right), \qquad \widehat{L} := X \widehat{L}_x, \\
\widehat{\mathfrak{n}}' &:= A_{\max}\widehat{L}_x + \varepsilon_{\max}\!\left(\varepsilon_{\max} k_{\max} T_1 \widehat{L} + 2 X A_{\max} F (k_{\max} + C_{\max} S_{\max}) a_0 + 2 X g_{\max} p_0\right), \\
\widehat{\Delta}_{\mathfrak{n}L} &:= 2 A_{\max}\widehat{L}_x + 2 \varepsilon_{\max} T_1 \widehat{L} + 4 X A_{\max} F a_0.
\end{aligned} \tag{3.6}$$
Differentiating (3.4) along (2.12) and using $P - P_0 = -\varepsilon x A f^2$ gives
$$\begin{aligned}
u_\pm' - (\rho_\pm u_\pm + d_\pm) &= \pm i \frac{\tilde{\omega}^2}{2 S} f \mathfrak{n}', \\
d_\pm' + (\rho_\pm + P_0) d_\pm + \mathcal{R}_\pm u_\pm &= K_2 \pm i B_2 + \varepsilon x A f^2 p_\pm \mp i \rho_\pm \frac{\tilde{\omega}^2}{2 S} f \mathfrak{n}'.
\end{aligned}$$
Defining the exterior error constants
$$\begin{aligned}
E_u &:= h_2 F \widehat{\mathfrak{n}}', \\
E_p &:= \varepsilon_{\max} F A_{\max} k_{\max} \widehat{L} + \tfrac{1}{2}\varepsilon_{\max} \widehat{\Delta}_{\mathfrak{n}L} g_{\max} + \tfrac{1}{2}\varepsilon_{\max} S_{\max} F A_{\max} C_{\max} \widehat{L} + h_2 g_{\max} \widehat{\mathfrak{n}}', \\
E_{d+} &:= \frac{E_p + \varepsilon_{\max} T_1 p_+^{\max} + r_+ E_u}{K}, \qquad E_{d-} := E_p + \varepsilon_{\max} T_1 p_-^{\max} + r_- E_u,
\end{aligned} \tag{3.7}$$
every trajectory inside $\mathcal{C}_{\mathrm{mode}}$ satisfies
$$\begin{aligned}
|u_\pm' - (\rho_\pm u_\pm + d_\pm)| &\le E_u W, \\
|d_+' + (\rho_+ + P_0) d_+ + \mathcal{R}_+ u_+| &\le E_{d+} K W, \\
|d_-' + (\rho_- + P_0) d_- + \mathcal{R}_- u_-| &\le E_{d-} W.
\end{aligned} \tag{3.8}$$

```{=latex}
\begin{lemma}[Strict-egress coupled weighted mode Riccati cone and exponential decay]\label{lem.modecone}
Assume the hypotheses of Lemma~\ref{lem.bgcone} hold on $[X, \infty)$ and that there exist $K \ge 1$ and $\delta_+, \delta_- > 0$ such that the effective decay rates and cone gaps satisfy
$$\chi_+ := \nu_+ - \delta_+ - \frac{E_u}{K} > 0, \qquad \chi_- := \nu_- - \delta_- - E_u > 0, \qquad \chi := \min(\chi_+, \chi_-) > 0,$$
$$g_+^{\mathrm{eff}} := \nu_+ + \chi - P_{\max} > 0, \qquad g_-^{\mathrm{eff}} := g_- - \delta_- - E_u > 0, \qquad \nu_-^{\max} < \chi_+,$$
together with the strict-egress inequalities
$$R_+ + E_{d+} < g_+^{\mathrm{eff}}\,\delta_+, \qquad R_- + E_{d-} < g_-^{\mathrm{eff}}\,\delta_-.$$
Then for every nontrivial solution $(u_+, p_+, u_-, p_-)$ of \textup{(2.12)} over a background trajectory staying in the cone of Lemma~\ref{lem.bgcone} on $[X, R]$ ($R \in (X, \infty]$) that remains inside $\mathcal{C}_{\mathrm{mode}}$ on $[X, R]$:
\begin{enumerate}[label=(\arabic*)]
\item $W(x) > 0$ everywhere on $[X, R]$, and $W(x) \le W(X) e^{-\chi(x-X)}$, $|u_\pm(x)| \le K W(X) e^{-\chi(x-X)}$, and $|p_\pm(x)| \le (r_\pm + \delta_\pm) K W(X) e^{-\chi(x-X)}$ for all $x \in [X, R]$ (in particular, if $R = \infty$, the mode defines a square-integrable exponentially growing radial eigenmode of \textup{(2.1)}).
\item At every $x \in [X, R]$ on the exit face $|d_+(x)| = \delta_+ K W(x)$, the lower right Dini derivative satisfies $D_+(|d_+| / (K W))(x) > 0$; at every $x \in [X, R]$ on the exit face $|d_-(x)| = \delta_- W(x)$, $D_+(|d_-| / W)(x) > 0$. Consequently, a trajectory remaining in $\mathcal{C}_{\mathrm{mode}}$ on $[X, R]$ cannot touch $\partial\mathcal{C}_{\mathrm{mode}}$ at any $x < R$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-modecone
label: PROVED
certificate: results/results_branch_cert.txt
-->

```{=latex}
\begin{proof}
Inside $\mathcal{C}_{\mathrm{mode}}$, $|p_\pm| \le (r_\pm + \delta_\pm) K W$, so $W(x) = 0$ would force $(u_+, p_+, u_-, p_-)(x) = 0$, contradicting nontriviality by uniqueness of solutions to the linear ODE \textup{(2.12)}. Thus $W(x) > 0$ on $[X, R]$. At any $x \in [X, R]$, if $|u_+(x)|/K = W(x) > 0$, then $|u_+|$ is $C^1$ near $x$, $|d_+(x)| \le \delta_+ K W(x) = \delta_+ |u_+(x)|$, and \textup{(3.8)} yields
$$\frac{1}{K}\frac{d|u_+|}{dx}(x) = \frac{1}{K}\mathrm{Re}\!\left(\frac{\bar{u}_+}{|u_+|} u_+'\right) \le \left(\mathrm{Re}\rho_+ + \delta_+ + \frac{E_u}{K}\right) W(x) \le -\chi_+ W(x) \le -\chi W(x).$$
Similarly, if $|u_-(x)| = W(x) > 0$, then $|u_-|$ is $C^1$ near $x$, $|d_-(x)| \le \delta_- |u_-(x)|$, and \textup{(3.8)} yields
$$\frac{d|u_-|}{dx}(x) \le \left(\mathrm{Re}\rho_- + \delta_- + E_u\right) W(x) \le -\chi_- W(x) \le -\chi W(x).$$
Whenever $|u_+(x)|/K = |u_-(x)| = W(x) > 0$, both $|u_+|/K$ and $|u_-|$ are $C^1$ near $x$, so the upper right Dini derivative of $W = \max(|u_+|/K, |u_-|)$ is exact:
$$D^+ W(x) = \max\!\left(\frac{1}{K}\frac{d|u_+|}{dx}(x),\; \frac{d|u_-|}{dx}(x)\right) \le -\chi W(x).$$
Integrating $D^+ W \le -\chi W$ gives $W(x) \le W(X) e^{-\chi(x-X)}$ and hence claim (1).

For claim (2), on the face $|d_+(x)| = \delta_+ K W(x) > 0$, \textup{(3.8)} gives $\frac{d}{dx}|d_+| \ge \mathrm{Re}(-\rho_+ - P_0)|d_+| - R_+ |u_+| - E_{d+} K W \ge (\nu_+ - P_{\max})\delta_+ K W - (R_+ + E_{d+}) K W$. Combining this with $D^+ W \le -\chi W$ yields
$$\begin{aligned}
D_+\!\left(\frac{|d_+|}{K W}\right)\!(x) &= \frac{|d_+|'(x)}{K W(x)} - \delta_+ \frac{D^+ W(x)}{W(x)} \\
&\ge (\nu_+ + \chi - P_{\max})\delta_+ - (R_+ + E_{d+}) = g_+^{\mathrm{eff}}\delta_+ - (R_+ + E_{d+}) > 0.
\end{aligned}$$
On the face $|d_-(x)| = \delta_- W(x) > 0$, we treat all three possible configurations of $W(x) = \max(|u_+(x)|/K, |u_-(x)|)$ uniformly using the separation hypothesis $\nu_-^{\max} < \chi_+$, which gives $-\chi_+ < -\nu_-^{\max} \le \mathrm{Re}\rho_- < \mathrm{Re}\rho_- + \delta_- + E_u$:
\begin{itemize}
\item if $|u_-(x)| > |u_+(x)|/K$, then $W = |u_-|$ near $x$ and $D^+ W(x) = |u_-|'(x) \le (\mathrm{Re}\rho_- + \delta_- + E_u) W(x)$;
\item if $|u_+(x)|/K > |u_-(x)|$, then $W = |u_+|/K$ near $x$ and $D^+ W(x) = \frac{1}{K}|u_+|'(x) \le -\chi_+ W(x) < (\mathrm{Re}\rho_- + \delta_- + E_u) W(x)$;
\item if $|u_+(x)|/K = |u_-(x)| = W(x)$, then both branches are $C^1$ near $x$ and $D^+ W(x) = \max(\frac{1}{K}|u_+|'(x), |u_-|'(x)) \le (\mathrm{Re}\rho_- + \delta_- + E_u) W(x)$.
\end{itemize}
In all three cases, combining $D^+ W(x) \le (\mathrm{Re}\rho_- + \delta_- + E_u) W(x)$ with $|d_-|'(x) \ge \mathrm{Re}(-\rho_- - P_0)\delta_- W(x) - (R_- + E_{d-}) W(x)$ (using $|u_-| \le W$) gives
$$\begin{aligned}
D_+\!\left(\frac{|d_-|}{W}\right)\!(x) &\ge \left(\mathrm{Re}(-2\rho_- - P_0) - \delta_- - E_u\right)\delta_- - (R_- + E_{d-}) \\
&\ge g_-^{\mathrm{eff}}\delta_- - (R_- + E_{d-}) > 0.
\end{aligned}$$
Therefore no trajectory remaining in $\mathcal{C}_{\mathrm{mode}}$ on $[X, R]$ can touch either exit face at any $x^* < R$, since strict positivity of the lower right Dini derivative would force it strictly outside $\mathcal{C}_{\mathrm{mode}}$ for $x > x^*$ sufficiently close to $x^*$.
\end{proof}
```

With both exterior Riccati cones established, we combine them with polynomial multiple shooting and a finite-horizon Brouwer degree argument on $[0, X]$.

# Degree-6 Polynomial Multiple Shooting and Directed-Rounding Certification {#sec.cert}

## Multiple-Shooting Map and Finite-Horizon Brouwer Degree Proof {#sec.cert.kraw}

To certify a continuous leaf $\varepsilon(\theta) = \varepsilon_c + h \theta$ ($\theta \in [-1, 1]$) simultaneously without losing precision from the linear variation of the solution across the leaf, we subdivide $[0, X]$ by six multiple-shooting break points $0 < X_1 < \dots < X_6 < X$. The unknown vector
$$z = \left(G, S_R, S_I, b_R, b_I,\; \eta^{(1)}, \dots, \eta^{(6)}\right) \in \mathbb{R}^{77}$$
comprises the 5 shooting parameters $(G, S_R, S_I, b_R, b_I)$ plus the full 12-component ODE state $\eta^{(k)} \in \mathbb{R}^{12}$ at each break point $X_k$ ($5 + 12 \times 6 = 77$ unknowns).

For each leaf, untrusted floating-point continuation and Chebyshev interpolation at 7 nodes produce a degree-6 polynomial hint curve $Z_c(\theta) \in \mathbb{R}^{77}$ and degree-6 polynomial tail trial functions $\rho_f(t, \theta), \rho_\pm(t, \theta)$, together with an approximate inverse Jacobian $V \in \mathbb{R}^{77 \times 77}$ at the leaf center $\theta = 0$. All rigor resides exclusively in the verification step:

1. **Order-18 Taylor-Picard polynomial propagation:** On every ODE step $[x_0, x_0 + h_x]$ (with exact dyadic step sizes $h_x \in \{0.5, 0.25, 0.125, 0.0625\}$ and singular Frobenius division by $k + 1 + \kappa_i$ at $x_0 = 0$, where $k$ is the Taylor order and $\kappa_i \in \{0, 2\}$ is the coefficient of the singular term $-\kappa_i y_i / x$ in equation $i$), the center trajectory $Y(\theta)$ is propagated as a degree-6 polynomial in $\theta$ using order-18 Taylor recurrences on the recorded sequence of arithmetic operations, enclosed uniformly in $\theta \in [-1, 1]$ by an interval Picard fixed-point test.
2. **Lohner QR affine set propagation with dyadic $\theta$-subdivision:** Writing $z(\theta) = Z_c(\theta) + V r_0$ with preconditioned deviation $r_0 \in B := \prod_{j=0}^{76} [-b_j, b_j]$, we propagate the affine deviation $y(\theta) - Y(\theta) = \Pi r_0 + Q r$, where the matrix $\Pi$ carries the linear dependence on $r_0$, $Q$ is a nearly orthogonal matrix and $r$ is an interval vector enclosing the remaining error, using Lohner's orthogonalized QR error box [Loh87] (verifying $\|Q^T Q - I\|_\infty < 10^{-6}$ explicitly on every step). Because the mode block is linear in the mode variables, the mean-value Jacobian matrix keeps the modes on the center polynomial while enclosing the background over its full deviation box; to suppress naive interval wrapping near the origin, this matrix is evaluated over dyadic sub-intervals of $\theta \in [-1, 1]$ (16 at $x = 0$, 8 for $x < 2.5$, 2 for $x \ge 2.5$) and hulled.
3. **Trial defect enclosure:** Define the trial shooting map $F_{\mathrm{trial}}(\cdot; \theta): \mathbb{R}^{77} \to \mathbb{R}^{77}$ whose rows $i = 5, \dots, 76$ are the six break-point matching defects $\Phi(X_k; \theta, z) - \eta^{(k)}$ and whose rows $i = 0, \dots, 4$ are the trial tail matching defects at $x = X$:
   $$F_{\mathrm{trial},0}(z; \theta) = g(X) - \rho_f(1/X, \theta) f(X) = d_f(X) f(X),$$
   $$(F_{\mathrm{trial},1}, F_{\mathrm{trial},2}) = (\mathrm{Re} d_+(X), \mathrm{Im} d_+(X)), \qquad (F_{\mathrm{trial},3}, F_{\mathrm{trial},4}) = (\mathrm{Re} d_-(X), \mathrm{Im} d_-(X)).$$
   For every $\theta \in [-1, 1]$ and $r_0 \in B$, the interval evaluation bounds $|r_{0,i} - F_{\mathrm{trial},i}(Z_c(\theta) + V r_0; \theta)| \le \mathrm{rowneed}_i$ for all $i = 0, \dots, 76$, and verifies
   $$\mathrm{need}_i := \mathrm{rowneed}_i + \Delta_i^{\mathrm{cone}} < b_i \qquad \forall i = 0, \dots, 76, \tag{4.1}$$
   where $\Delta_0^{\mathrm{cone}} = \delta_f \sup_{B} |f(X)|$, $\Delta_1^{\mathrm{cone}} = \Delta_2^{\mathrm{cone}} = \delta_+ K W_{\max}$, $\Delta_3^{\mathrm{cone}} = \Delta_4^{\mathrm{cone}} = \delta_- W_{\max}$ (with $W_{\max} \ge \sup_B W(X)$), and $\Delta_i^{\mathrm{cone}} = 0$ for $i \ge 5$.
4. **Exact node count certification:** On every ODE step $[x_0, x_0 + h_x] \subset [0, X]$, the Taylor-Picard enclosure returns strict bounds $f_{\mathrm{rng}}$ and $g_{\mathrm{rng}}$ over all $x \in [x_0, x_0 + h_x]$, all $\theta \in [-1, 1]$, and all $r_0 \in B$. The certifier requires that $0 \in f_{\mathrm{rng}}$ occur on a single connected block of steps $[x_{\mathrm{lo}}, x_{\mathrm{hi}}]$ on which $g_{\mathrm{rng}}$ has strict constant sign ($g < 0$), that $0 \notin f_{\mathrm{rng}}$ at $x = X$, and that $f(X) < 0$ strictly on the cone slice.

The following lemma closes the passage from the finite-radius test (4.1) and the strict-egress cones of Lemmas 3.1 and 3.2 to global existence on $[0, \infty)$.

```{=latex}
\begin{lemma}[Global existence from finite-horizon Brouwer degree and strict-egress cones]\label{lem.brouwer}
Fix any $\theta \in [-1, 1]$ on a leaf for which \textup{(4.1)}, the slice condition $f(X) < 0$ with $|f(X)| \le f_{\mathrm{cap}}$ on $\{|d_f(X)| \le \delta_f\}$, and the hypotheses of Lemmas~\ref{lem.bgcone} and~\ref{lem.modecone} hold. Then there exists $r_0^* \in \mathrm{int}(B)$ such that $z^* = Z_c(\theta) + V r_0^*$ defines a smooth global solution of \textup{(2.3)} and \textup{(2.12)} on $[0, \infty)$ whose trajectory remains inside both $\{|d_f(x)| \le \delta_f\}$ and $\mathcal{C}_{\mathrm{mode}}$ for all $x \ge X$ (hence decays exponentially as $x \to \infty$ by Lemmas~\ref{lem.bgcone} and~\ref{lem.modecone}).
\end{lemma}
```

<!-- statement
id: lem-brouwer
label: PROVED
certificate: results/results_branch_cert.txt
-->

```{=latex}
\begin{proof}
Fix $R_1 > X$. For each $R \in [X, R_1]$, let $\Omega_R^{\circ} \subset \mathrm{int}(B)$ be the set of $r_0 \in \mathrm{int}(B)$ for which the forward ODE trajectory from the endpoint of $z = Z_c(\theta) + V r_0$ at $x = X$ exists on $[X, R]$ and satisfies the strict cone inequalities $|d_f(x)| < \delta_f$, $|d_+(x)| < \delta_+ K W(x)$, and $|d_-(x)| < \delta_- W(x)$ for all $x \in [X, R]$. By Lemma~\ref{lem.bgcone}, the slice condition gives $f(X) < 0$ and $|f(X)| \le f_{\mathrm{cap}}$, and the bootstrap bounds prevent blow-up on $[X, R]$; by continuous dependence on initial data and compactness of $[X, R]$, the space-time set $\mathcal{U} = \{(r_0, R) \in \mathrm{int}(B) \times [X, R_1] : r_0 \in \Omega_R^{\circ}\}$ is a bounded open subset of $\mathbb{R}^{77} \times [X, R_1]$. Define the continuous map $\Psi: \overline{\mathcal{U}} \to \mathbb{R}^{77}$ by setting $\Psi_R(r_0) := \Psi(r_0, R)$ with
\begin{align*}
\Psi_{R,0}(r_0) &= d_f(R)\,f(X), \\
(\Psi_{R,1}, \Psi_{R,2})(r_0) &= (\mathrm{Re} d_+(R), \mathrm{Im} d_+(R)), \\
(\Psi_{R,3}, \Psi_{R,4})(r_0) &= (\mathrm{Re} d_-(R), \mathrm{Im} d_-(R)), \\
\Psi_{R,i}(r_0) &= F_{\mathrm{trial},i}(Z_c(\theta) + V r_0; \theta) \qquad (i = 5, \dots, 76).
\end{align*}
Notice that at $R = X$, $\Psi_X(r_0) \equiv F_{\mathrm{trial}}(Z_c(\theta) + V r_0; \theta)$ identically.

We claim that the zero set $Z := \{(r_0, R) \in \overline{\mathcal{U}} : \Psi_R(r_0) = 0\}$ is contained in $\mathcal{U}$ (hence compact in $\mathcal{U}$ and disjoint from $\partial \Omega_R^{\circ}$ for every $R \in [X, R_1]$). Indeed, let $(r_0, R) \in \overline{\mathcal{U}}$ satisfy $\Psi_R(r_0) = 0$. Then the trajectory stays in the closed cones $\{|d_f| \le \delta_f\}$ and $\mathcal{C}_{\mathrm{mode}}$ on $[X, R]$; in particular, at $x = X$ we have $|F_{\mathrm{trial},i}(Z_c(\theta) + V r_0; \theta)| \le \Delta_i^{\mathrm{cone}}$ for $i = 0, \dots, 4$, while $F_{\mathrm{trial},i}(Z_c(\theta) + V r_0; \theta) = 0$ for $i = 5, \dots, 76$. Using \textup{(4.1)},
$$\begin{aligned}
|r_{0,i}| &\le |r_{0,i} - F_{\mathrm{trial},i}(Z_c(\theta) + V r_0; \theta)| + |F_{\mathrm{trial},i}(Z_c(\theta) + V r_0; \theta)| \\
&\le \mathrm{rowneed}_i + \Delta_i^{\mathrm{cone}} = \mathrm{need}_i < b_i
\end{aligned}$$
for all $i = 0, \dots, 76$, so $r_0 \in \mathrm{int}(B)$. Moreover, because $F_{\mathrm{trial},i} = 0$ for $i = 5, \dots, 76$, the six break points glue into a continuous solution on $[0, R]$ with $\alpha(0) = 1$, hence nontrivial with $W(x) > 0$ on $[X, R]$ by Lemma~\ref{lem.modecone}(1). By strict egress (Lemmas~\ref{lem.bgcone} and~\ref{lem.modecone}(2)), the trajectory cannot touch either cone boundary at any $x^* < R$, and it cannot touch either cone boundary at $x^* = R$ because $\Psi_R(r_0) = 0$ forces $d_f(R) = 0$ (since $f(X) < 0$), $d_+(R) = 0$, and $d_-(R) = 0$ while $W(R) > 0$. Thus $(r_0, R) \in \mathcal{U}$, proving the claim.

At $R = X$, every zero of $F_{\mathrm{trial}}(Z_c(\theta) + V\,\cdot; \theta)$ in $B$ satisfies $d_f(X) = 0$, $d_\pm(X) = 0$, and $|r_{0,i}| \le \mathrm{rowneed}_i < b_i$, hence lies in $\Omega_X^{\circ}$. By excision and straight-line homotopy $\tau \mapsto (1 - \tau)r_0 + \tau F_{\mathrm{trial}}(Z_c(\theta) + V r_0; \theta)$ (which has no zeros on $\partial B$ since $|r_{0,i} - F_{\mathrm{trial},i}| < b_i$),
$$\deg(\Psi_X, \Omega_X^{\circ}, 0) = \deg(F_{\mathrm{trial}}(Z_c(\theta) + V\,\cdot; \theta), \mathrm{int}(B), 0) = \deg(\mathrm{id}, \mathrm{int}(B), 0) = +1.$$
By generalized homotopy invariance of the Brouwer degree on the bounded open non-cylindrical domain $\mathcal{U}$ [Dei85], $\deg(\Psi_R, \Omega_R^{\circ}, 0) = +1$ for every $R \in [X, R_1]$. Since $R_1 > X$ was arbitrary, for each integer $k \ge 1$ there exists $r_0^{(k)} \in \Omega_{X+k}^{\circ} \subset B$ with $\Psi_{X+k}(r_0^{(k)}) = 0$. Passing to a convergent subsequence $r_0^{(k_j)} \to r_0^* \in B$ by compactness of $B$, continuity of the ODE flow on every compact interval $[0, L]$ ($L > X$) shows that $z^* = Z_c(\theta) + V r_0^*$ satisfies $F_{\mathrm{trial},i}(z^*; \theta) = 0$ for all $i = 5, \dots, 76$ and remains in the closed cones $\{|d_f(x)| \le \delta_f\}$ and $\mathcal{C}_{\mathrm{mode}}$ for all $x \ge X$. Applying the bound above at $x = X$ gives $|r_{0,i}^*| \le \mathrm{need}_i < b_i$, so $r_0^* \in \mathrm{int}(B)$.
\end{proof}
```

## Exact Dyadic Tiling and Zero-Libm IEEE-754 Implementation {#sec.cert.c99}

The closed interval $[0, 35/128] = [0, 0.2734375]$ is partitioned into exact dyadic binary64 leaves across three mesh regions so that every endpoint $\varepsilon_c \pm h$ is exact in binary64 with zero rounding gap ($\varepsilon_{\mathrm{hi}}^{(i)} = \varepsilon_{\mathrm{lo}}^{(i+1)}$ bit-for-bit):

- **Region 1** ($[0, 7/64] = [0, 0.109375]$): base half-width $h = 2^{-12}$, $X = 16$, break points $(2.5, 5, 7.5, 10, 12, 14)$;
- **Region 2** ($[7/64, 13/64] = [0.109375, 0.203125]$): base half-width $h = 2^{-13}$, $X = 15$, break points $(2, 4.5, 7, 9.5, 11.5, 13.5)$;
- **Region 3** ($[13/64, 35/128] = [0.203125, 0.2734375]$): base half-width $h = 2^{-14}$, $X = 14$, break points $(1.5, 3, 5, 7, 9.5, 12)$, with refined origin step $h_0 = 0.25$ for $\varepsilon_c \ge 0.23$.

The C99 certifier uses x86_64 SSE2 upward directed rounding (`ldmxcsr 0x5F80`) with negated-lower-endpoint intervals (the pair $(-p, q)$ is stored for $[p, q]$) so both bounds round outward without mode switches. Square roots use a software Newton upper bound $u \ge \sqrt{x}$, verified by checking $(-u)u \le -x$ in upward rounding. Every certified leaf verifies that the sticky MXCSR exception mask (`invalid | div-by-zero | overflow`, `0x000D`) is zero, that $\mathrm{Re} S_{\mathrm{lo}} > 0$, $\mathrm{Im} S_{\mathrm{lo}} > 0$, and that there is exactly one node with $f(X) < 0$.

# Quantitative Results and Proofs of Main Theorems {#sec.results}

## Certified Enclosures {#sec.results.table}

The full certification covers $[0, 35/128]$ in 1,184 exact dyadic leaves with zero gaps and zero failures. Table 1 lists representative certified enclosures across $[0, 35/128]$, from the exact Newtonian Schrödinger-Newton limit $\varepsilon = 0$ across the mass checkpoints $\varepsilon \in \{0.24, 0.25, 35/128\}$.

| $\varepsilon$ | $G$ | $S_R$ | $S_I$ | $M$ | $\omega_0$ | Node $x_0$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $0$ | [1.7111, 1.7127] | [0.06241, 0.06258] | [0.41217, 0.41257] | $0$ | $1$ | [2.75, 3.00] |
| $1/64$ | [1.7592, 1.7609] | [0.06710, 0.06728] | [0.42432, 0.42474] | [0.55397, 0.55457] | [0.99004, 0.99008] | [2.75, 3.00] |
| $1/16$ | [1.9214, 1.9233] | [0.08321, 0.08341] | [0.46510, 0.46556] | [1.00071, 1.00177] | [0.96228, 0.96241] | [2.50, 2.75] |
| $1/8$ | [2.1746, 2.1758] | [0.10930, 0.10942] | [0.52776, 0.52804] | [1.23916, 1.23981] | [0.93005, 0.93018] | [2.25, 2.75] |
| $3/16$ | [2.4768, 2.4782] | [0.14185, 0.14201] | [0.60067, 0.60099] | [1.33305, 1.33373] | [0.90299, 0.90317] | [2.25, 2.50] |
| $0.24$ | [2.7797, 2.7806] | [0.17592, 0.17602] | [0.67132, 0.67151] | [1.35545, 1.35579] | [0.88413, 0.88425] | [2.00, 2.50] |
| $0.25$ | [2.8421, 2.8430] | [0.18311, 0.18321] | [0.68555, 0.68574] | [1.35626, 1.35660] | [0.88093, 0.88105] | [2.00, 2.25] |
| $35/128$ | [2.9980, 2.9989] | [0.20129, 0.20140] | [0.72054, 0.72074] | [1.35377, 1.35411] | [0.87387, 0.87400] | [2.00, 2.25] |

: Representative certified enclosures across the closed interval $[0, 35/128]$. Every interval is computed from the exact binary64 output of the certifier rounded outward to the displayed digits. The amplitudes $\varepsilon = 1/64$, $1/16$, $1/8$, $3/16$ and $0.25$ are endpoints shared by two leaves; their rows refer to leaves 31, 127, 287, 543 and 991.

Across the checkpoints in Table 1, $G$, $S_R$, and $S_I$ increase monotonically across the certified boxes from $\varepsilon = 0$ to $35/128$, while the radial node $x_0$ moves inward from $[2.75, 3.00]$ to $[2.00, 2.25]$. The ADM mass enclosures climb to $[1.35545, 1.35579]$ at $\varepsilon = 0.24$ and $[1.35626, 1.35660]$ at $\varepsilon = 0.25$ ($M(0.25) \ge 1.355932$ on both adjacent leaves), then drop to $[1.35377, 1.35411]$ at $35/128$. Figure 2 tracks $S(\varepsilon)$ and the physical growth rate $\mathrm{Re} s_\infty(\varepsilon)$ from (1.1) across all 1,184 leaves.

![Certified eigenvalue enclosures $S(\varepsilon) = S_R(\varepsilon) + i S_I(\varepsilon)$ (midpoints joined for display) and growth rates across $\lbrack 0, 35/128 \rbrack$. Panel (a) plots the certified eigenvalue enclosures in the first quadrant of $\mathbb{C}$ together with an inset showing the full Hamiltonian quartet $\{\pm S, \pm \bar{S}\}$; both $S_R$ and $S_I$ remain strictly bounded away from zero across the entire interval, including $\varepsilon = 0$. Panel (b) compares the desingularized growth rate $\mathrm{Re} S(\varepsilon)$ with the physical asymptotic growth rate $\mathrm{Re} s_\infty(\varepsilon)$ from \textup{(1.1)}, marking the numerical mass peak near $\varepsilon \approx 0.250$.](figures/fig2_complex_eigenvalue.png)

<!-- audio-description
Two-panel figure. Panel (a) shows the certified eigenvalue enclosures S(eps) = S_R + i S_I (midpoints joined for display) rising smoothly from (0.0624, 0.4122) at eps=0 through (0.1832, 0.6857) at the numerically observed mass maximum eps=0.250 to (0.2014, 0.7207) at eps=35/128, with an inset plotting all four symmetric branches of the Hamiltonian quartet +-S, +-conj(S). Panel (b) plots both the desingularized growth rate Re S(eps) in solid red (rising from 0.0624 to 0.2014) and the physical asymptotic growth rate Re s_inf(eps) in dashed blue (rising smoothly from 0 at eps=0 to roughly 0.026 at 35/128) across the dotted amber vertical line at the numerical mass peak eps=0.250.
-->

As shown in Figure 2, the complex instability persists with a wide margin across the entire interval ($S_R \ge 0.062414$, $S_I \ge 0.412170$ even at $\varepsilon = 0$), and $\mathrm{Re} s_\infty(\varepsilon)$ rises smoothly past the numerical mass peak near $\varepsilon \approx 0.250$ with no threshold. Figure 3 displays the certified exterior Riccati cone radii $\delta_f$ and $\delta_-$, the exterior scalar cap $|f(X)|$, and the leaf enclosure widths across all three dyadic mesh regions.

![Certified exterior Riccati cone bounds and leaf enclosure widths across all $\lbrack 0, 35/128 \rbrack$ leaves. Panel (a) plots the background cone radius $\delta_f$, mode cone radius $\delta_-$, and exterior scalar amplitude cap $|f(X)|$ on a logarithmic scale across the three dyadic mesh regions (vertical dotted lines at $7/64$ and $13/64$). Panel (b) plots the certified leaf enclosure widths for $G$, $S_R$, $S_I$, and $m_\infty$, remaining below $10^{-2}$ across all 1,184 leaves.](figures/fig3_certificate_margins.png)

<!-- audio-description
Two-panel log-scale diagnostic figure across eps from 0 to 35/128 with vertical dotted dividers at 7/64 and 13/64. Panel (a) plots exterior Riccati cone radii delta_f in blue, delta_- in red, and exterior scalar cap |f(X)| in dashed green, all lying between roughly 1e-5 and 3e-4 across the entire interval. Panel (b) plots the leaf enclosure widths for G, S_R, S_I, and m_inf across all certified leaves, staying between 5e-5 and 6e-3 across all three mesh regions.
-->

Both panels of Figure 3 confirm that the cone radii, tail caps, and parameter widths remain uniformly small (all widths below $10^{-2}$) across all 1,184 leaves, yielding the proofs of the main theorems.

## Proofs of Theorems 1.1 and 1.2 and Corollary 1.3 {#sec.results.proofs}

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.bg}]
The certifier accepts all $1,184$ exact dyadic leaves covering $[0, 35/128]$ with exact contiguity $\varepsilon_{\mathrm{hi}}^{(i)} = \varepsilon_{\mathrm{lo}}^{(i+1)}$ from $\varepsilon_{\mathrm{lo}}^{(0)} = 0$ to $\varepsilon_{\mathrm{hi}}^{(1183)} = 35/128$ (checked by a separate program). For every $\varepsilon \in [0, 35/128]$ lying in a covering leaf, Lemma~\ref{lem.brouwer} together with Lemma~\ref{lem.bgcone} produces a smooth equilibrium solution $(a, c, f, g)$ on $[0, \infty)$ inside the certified leaf box satisfying $|f(x)| \le F_X e^{-\nu_f(x-X)}$ on $[X, \infty)$, and the step-by-step node check confirms exactly one simple zero $x_0 \in [x_{\mathrm{lo}}, x_{\mathrm{hi}}]$ on $(0, X)$ with $f(x) < 0$ on $[X, \infty)$. By Lemma~\ref{lem.sym}, this solves the full four-dimensional stationary Einstein-Klein-Gordon equations \textup{(2.1)} for all $\varepsilon > 0$ and the Schrödinger-Newton equations at $\varepsilon = 0$. Across all $1,184$ leaves, the maximum of $\sqrt{\varepsilon_{\mathrm{hi}}}\,m_{\mathrm{hi}}$ is bounded above by $1.356597$, and evaluating the certified enclosures $M(\varepsilon) = \sqrt{\varepsilon}\,m_\infty$ at $\varepsilon = 0.24$ (Leaf 910), $\varepsilon = 0.25$ (the smaller lower bound of Leaves 991 and 992, which share this endpoint), and $\varepsilon = 35/128$ (Leaf 1183) yields the disjoint binary64 inequalities $M(0.24) \le 1.355790 < 1.355932 \le M(0.25)$ and $M(35/128) \le 1.354101 < 1.355932 \le M(0.25)$.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.instab}]
For every $\varepsilon \in [0, 35/128]$ on its covering leaf, Lemma~\ref{lem.brouwer} together with Lemma~\ref{lem.modecone} yields a solution of \textup{(2.12)} around the certified one-node equilibrium of Theorem~\ref{thm.bg} with normalization $\alpha(0) = 1$ (hence nontrivial), exponential decay $|u_\pm(x)| \le K W(X) e^{-\chi(x-X)}$ on $[X, \infty)$, and certified eigenvalue bounds satisfying $\mathrm{Re} S \in [0.062414, 0.201394]$ and $\mathrm{Im} S \in [0.412170, 0.720732]$. By Lemma~\ref{lem.sym}, for every $\varepsilon \in (0, 35/128]$ this reconstructs a genuine square-integrable exponentially growing radial eigenmode of \textup{(2.1)} with physical asymptotic exponent $s_\infty$ given by \textup{(1.1)}, whose real and imaginary parts are both strictly positive, and which satisfies $\delta N = 0$ and $\delta M = 0$. Because the linearization of \textup{(2.1)}, written in the co-rotating frame of \textup{(2.6)}, has real coefficients in $(\delta\lambda, \delta\nu, \mathrm{Re}\delta\sigma, \mathrm{Im}\delta\sigma)$, complex conjugation yields a second linearly independent unstable eigenmode with eigenvalue $\bar{s}_\infty$ ($\mathrm{Im}\bar{s}_\infty = -\mathrm{Im} s_\infty \neq \mathrm{Im} s_\infty$), and time-reversal symmetry $t \mapsto -t$ together with conjugation of $\sigma$ completes the Hamiltonian quartet $\{\pm s_\infty, \pm \bar{s}_\infty\}$.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Corollary~\ref{cor.sn}]
Leaf 0 covers $[0, 2^{-11}]$ and explicitly contains $\varepsilon = 0$. Evaluating Theorem~\ref{thm.bg} and Theorem~\ref{thm.instab} at $\varepsilon = 0$ on Leaf 0 yields the certified Schrödinger-Newton bounds for $G(0)$, $S_R(0) > 0$, and $S_I(0) > 0$. The second assertion follows directly from Theorem~\ref{thm.instab} for every $\varepsilon \in (0, 35/128]$.
\end{proof}
```

# Concluding remarks {#sec.concl}

We have established a computer-assisted interval proof showing that for every central amplitude $\varepsilon = \sigma_0 \in (0, 35/128]$, there exists a smooth, exponentially decaying one-node four-dimensional spherically symmetric mini-boson star that is linearly radially unstable via a particle-number-conserving ($\delta N = 0$) off-axis complex-conjugate Hamiltonian quartet $\{\pm s_\infty, \pm \bar{s}_\infty\}$ with explicit uniform two-sided enclosures on $\mathrm{Re} S > 0$ and $\mathrm{Im} S > 0$. This certifies, with explicit bounds, and in rescaled variables also in the Schrödinger-Newton limit $\varepsilon = 0$, the linear instability found analytically by Lee and Pang [LP89] and in the numerical spectral studies [HMT03; RCS23], and it is consistent with the nonlinear evolutions [BSS98; GUL04]. It also reconciles the apparent contradiction with Jetzer's real-$\omega^2$ variational analysis [Jet89] by showing that the certified off-axis quartet conserves particle number at first order, and sharpens the contrast with the ground-state ($n = 0$) stability transition certified in [Per26].

The certified instability is oscillatory and is already present on the numerically rising side of the mass curve, so for these stars loss of stability is not tied to a turning point of the mass. The certificate proves existence of an equilibrium and of its unstable mode at each $\varepsilon$. It does not prove uniqueness or smooth dependence on $\varepsilon$, and the position of the mass maximum near $\varepsilon \approx 0.250$ remains a numerical observation.

# Code and data {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/excited-boson-star-instability (DOI: 10.5281/zenodo.25643731).

All source code, exact dyadic leaf specifications, certified binary64 interval outputs, verification logs, figure-generation scripts, manuscript sources, and compiled PDFs are archived there with SHA-256 checksums in `results/SHA256SUMS`:

- `code/ebs_cert.c`: self-contained zero-`libm` C99 interval certifier (order-18 Taylor-Picard, degree-6 parameter polynomials, Lohner QR multiple shooting, coupled weighted Riccati cones, targeted 6-check `--selftest`).
- `code/leaves.txt`: exact dyadic cover of $[0, 35/128]$ (1,184 leaves).
- `code/verify_symbolic.py`: 28-check SymPy symbolic derivation and consistency verifier (`results/verify_symbolic.txt`).
- `code/verify_mpmath.py`: exact zero-gap coverage verifier and 35-digit working-precision `mpmath` ODE/shooting consistency check (`results/verify_mpmath.txt`).
- `code/cert_replay.sh`: parallel replay of all 1,184 leaves into a chosen output directory, for byte comparison with `results/results_branch_cert.txt`; `code/replay_record.txt` records the 12-leaf `-O0`/`-O2` comparison.
- `code/replay.sh` and `code/run_cert.sh`: deterministic verification replay script (strict `-O2`/`-O0` build, disassembly audit, sabotage checks, SymPy, stratified `-O0 == -O2 == cert` byte identity, `mpmath` consistency check, and `sha256sum -c`) and full 2-worker certification script.
- `figures/make_figures.py` and `intro/figures/make_intro_figure.py`: reproducible figure generators reading `results/results_branch_cert.txt`.

Five verification layers confirm the certificate and code integrity:

1. **Symbolic algebra (28/28 checks pass):** `code/verify_symbolic.py` verifies 27 zero-residual identities and one finite-limit check (28 checks in all), covering the metric, linearization, momentum-constraint, complex mode-system, vacuum-conservation, and linearized $U(1)$ Noether charge continuity identities, and the finiteness of the $\varepsilon \to 0$ limits (`results/verify_symbolic.txt`).
2. **Machine-code and dynamic-link audit:** Both `-O2` and `-O0` binaries compiled from `code/ebs_cert.c` with `gcc -std=c99 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin` contain `0` FMA instructions, `0` hardware `sqrtsd`/`sqrtss` instructions, `0` x87 floating-point instructions, and `0` `libm` dependency (`results/audit_cert.txt`).
3. **Compiler optimization independence (`-O0 == -O2 == committed certificate`):** Across 12 stratified leaves spanning all three dyadic mesh regions (including Leaf 0 at exact $\varepsilon = 0$, region boundaries, the peak region near $\varepsilon = 0.25$, and Leaf 1183 at $\varepsilon = 35/128$), `-O0` and `-O2` produce byte-identical binary64 hex outputs matching the committed `results/results_branch_cert.txt` lines (`0` diffs, `results/audit_cert.txt`).
4. **Targeted negative-control sabotage suite (6/6 rejected):** Running `./code/ebs_cert_O2 --selftest` confirms that every sabotage input fails through its intended verification gate (`results/audit_cert.txt`): S1 (negative $\mathrm{Re} S = -0.0983$) is rejected by `Re S sign`; S2 (a genuine $n = 2$ two-node excited star with a complex unstable quartet at $\varepsilon = 0.05$) passes the full Brouwer inclusion (4.1) and is rejected exclusively by `node count`; S3 (a genuine purely oscillatory $\mathrm{Re} S = 0$, $\mathrm{Im} S \approx 0.3418$ bound mode of the $n = 1$ star near $\varepsilon = 0$) passes the full Brouwer inclusion (4.1) and is rejected exclusively by `Re S sign`; S4 (negative $\mathrm{Im} S = -0.5020$) is rejected by `mode cone inequality`; S5 (over-wide leaf $h = 0.004$) is rejected by `mode cone inequality`; and S6 (zero-straddling interval division `inv([-1, 1])`) is rejected by `division`.
5. **High-precision `mpmath` consistency check (`0` violations):** `code/verify_mpmath.py` verifies exact zero-gap dyadic coverage of $[0, 35/128]$ and integrates and shoots the paper's desingularized ODEs from each leaf midpoint at 35 decimal digits of working precision (200-step 6th-order Richardson-extrapolated RK4, achieving shooting residuals between $4 \times 10^{-17}$ and $10^{-11}$) at 10 stratified checkpoints $\varepsilon \in \{0, 0.01, 0.04, 0.08, 0.12, 0.16, 0.20, 0.24, 0.25, 0.27\}$; every resulting value of $(G, S_R, S_I, b_R, b_I, m_\infty, j_\infty)$ and the node count $n = 1$ lies strictly inside its C99-certified binary64 enclosure with `0` violations (`results/verify_mpmath.txt`).

The command `bash code/replay.sh` reruns the checks.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Piotr Bizoń and Arthur Wasserman, whose shooting existence proof in *On existence of mini-boson stars* [BW00], together with the excited-state studies of T. D. Lee and Yang Pang [LP89] and Jayashree Balakrishna, Edward Seidel, and Wai-Mo Suen [BSS98], provides the mathematical and physical foundation on which this work builds.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[BSS98]** J. Balakrishna, E. Seidel, and Wai-Mo Suen, *Dynamical evolution of boson stars. II. Excited states and self-interacting fields*, Phys. Rev. D **58** (1998), 104004, doi:10.1103/PhysRevD.58.104004.

**[BW00]** P. Bizoń and A. Wasserman, *On existence of mini-boson stars*, Commun. Math. Phys. **215** (2000), 357-373, doi:10.1007/s002200000307, arXiv:gr-qc/0002034.

**[BSR23]** M. Brito, C. Herdeiro, E. Radu, N. Sanchis-Gual, and M. Zilhão, *Stability and physical properties of spherical excited scalar boson stars*, Phys. Rev. D **107** (2023), 084022, doi:10.1103/PhysRevD.107.084022, arXiv:2302.08900.

**[BHR26]** M. Brito, C. Herdeiro, E. Radu, N. Sanchis-Gual, and M. Zilhão, *Stability and collisions of excited spherical boson stars: Glimpses of chains and rings*, Phys. Rev. D **113** (2026), 024008, doi:10.1103/8bwz-wqhp, arXiv:2506.06442.

**[CDRS24]** E. Chávez Nambo, A. Diez-Tejedor, A. A. Roque, and O. Sarbach, *Linear stability of nonrelativistic self-interacting boson stars*, Phys. Rev. D **109** (2024), 104011, doi:10.1103/PhysRevD.109.104011, arXiv:2402.07998.

**[CSW86]** M. Colpi, S. L. Shapiro, and I. Wasserman, *Boson stars: Gravitational equilibria of self-interacting scalar fields*, Phys. Rev. Lett. **57** (1986), 2485-2488, doi:10.1103/PhysRevLett.57.2485.

**[Dei85]** K. Deimling, *Nonlinear Functional Analysis*, Springer, Berlin, 1985, doi:10.1007/978-3-662-00547-7.

**[Gle88]** M. Gleiser, *Stability of boson stars*, Phys. Rev. D **38** (1988), 2376-2385, doi:10.1103/PhysRevD.38.2376; Erratum, Phys. Rev. D **39** (1989), 1257, doi:10.1103/PhysRevD.39.1257.

**[GW89]** M. Gleiser and R. Watkins, *Gravitational stability of scalar matter*, Nucl. Phys. B **319** (1989), 733-746, doi:10.1016/0550-3213(89)90627-5.

**[GUL04]** F. S. Guzmán and L. A. Ureña-López, *Evolution of the Schrödinger-Newton system for a self-gravitating scalar field*, Phys. Rev. D **69** (2004), 124033, doi:10.1103/PhysRevD.69.124033, arXiv:gr-qc/0404014.

**[HGTW26]** Chen-Hao Hao, Wen-Di Guo, Qin Tan, and Jieci Wang, *Radial spectra and dynamical signatures of excited boson stars*, arXiv:2608.06067 (2026).

**[HMT03]** R. Harrison, I. M. Moroz, and K. P. Tod, *A numerical study of the Schrödinger-Newton equations*, Nonlinearity **16** (2003), 101-122, doi:10.1088/0951-7715/16/1/307.

**[Jet89]** P. Jetzer, *Stability of excited bosonic stellar configurations*, Phys. Lett. B **222** (1989), 447-452, doi:10.1016/0370-2693(89)90342-0.

**[Kai21]** B. Kain, *Boson stars and their radial oscillations*, Phys. Rev. D **103** (2021), 123003, doi:10.1103/PhysRevD.103.123003, arXiv:2106.01740.

**[Kau68]** D. J. Kaup, *Klein-Gordon Geon*, Phys. Rev. **172** (1968), 1331-1342, doi:10.1103/PhysRev.172.1331.

**[LP89]** T. D. Lee and Y. Pang, *Stability of mini-boson stars*, Nucl. Phys. B **315** (1989), 477-516, doi:10.1016/0550-3213(89)90365-9.

**[LP23]** S. L. Liebling and C. Palenzuela, *Dynamical boson stars*, Living Rev. Relativ. **26** (2023), 1, doi:10.1007/s41114-023-00043-4.

**[Loh87]** R. J. Lohner, *Enclosing the solutions of ordinary initial- and boundary-value problems*, in E. Kaucher, U. Kulisch, and Ch. Ullrich (eds.), *Computerarithmetic: Scientific Computation and Programming Languages*, B. G. Teubner, Stuttgart, 1987, 255-286.

**[Per26]** M. Perreault, *Radial stability of four-dimensional mini-boson stars across the Kaup mass*, Zenodo (2026), doi:10.5281/zenodo.25620866.

**[RCS23]** A. A. Roque, E. Chávez Nambo, and O. Sarbach, *Radial linear stability of nonrelativistic $\ell$-boson stars*, Phys. Rev. D **107** (2023), 084001, doi:10.1103/PhysRevD.107.084001, arXiv:2302.00717.

**[SBH24]** N. M. Santos, C. L. Benone, and C. A. R. Herdeiro, *Radial stability of spherical bosonic stars and critical points*, J. Cosmol. Astropart. Phys. **06** (2024), 068, doi:10.1088/1475-7516/2024/06/068, arXiv:2404.07257.

**[SS90]** E. Seidel and Wai-Mo Suen, *Dynamical evolution of boson stars: Perturbing the ground state*, Phys. Rev. D **42** (1990), 384-403, doi:10.1103/PhysRevD.42.384.

**[TM99]** P. Tod and I. M. Moroz, *An analytical approach to the Schrödinger-Newton equations*, Nonlinearity **12** (1999), 201-216, doi:10.1088/0951-7715/12/2/002.
