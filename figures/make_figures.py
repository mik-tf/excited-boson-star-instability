#!/usr/bin/env python3
"""Generate publication-grade 300 DPI PNG figures directly from results/results_branch_cert.txt."""
import os
import math
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CERT = os.path.join(BASE, "results", "results_branch_cert.txt")
FIGDIR = os.path.join(BASE, "figures")
os.makedirs(FIGDIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.25,
})

def load_cert():
    data = []
    for line in open(CERT):
        t = line.strip().split()
        if not t or t[1] != "OK":
            continue
        elo, ehi = float.fromhex(t[3]), float.fromhex(t[4])
        Glo, Ghi = float.fromhex(t[5]), float.fromhex(t[6])
        SRlo, SRhi = float.fromhex(t[7]), float.fromhex(t[8])
        SIlo, SIhi = float.fromhex(t[9]), float.fromhex(t[10])
        bRlo, bRhi = float.fromhex(t[11]), float.fromhex(t[12])
        bIlo, bIhi = float.fromhex(t[13]), float.fromhex(t[14])
        mlo, mhi = float.fromhex(t[15]), float.fromhex(t[16])
        jlo, jhi = float.fromhex(t[17]), float.fromhex(t[18])
        zlo, zhi = float.fromhex(t[20]), float.fromhex(t[21])
        df = float.fromhex(t[22])
        dn = float.fromhex(t[23])
        fX = float.fromhex(t[24])
        data.append({
            "elo": elo, "ehi": ehi, "ec": 0.5*(elo+ehi),
            "Glo": Glo, "Ghi": Ghi, "G": 0.5*(Glo+Ghi),
            "SRlo": SRlo, "SRhi": SRhi, "SR": 0.5*(SRlo+SRhi),
            "SIlo": SIlo, "SIhi": SIhi, "SI": 0.5*(SIlo+SIhi),
            "mlo": mlo, "mhi": mhi, "m": 0.5*(mlo+mhi),
            "jlo": jlo, "jhi": jhi, "j": 0.5*(jlo+jhi),
            "zlo": zlo, "zhi": zhi, "df": df, "dn": dn, "fX": fX,
        })
    return data

def exact_G1(e, Glo, Ghi):
    lo, hi = Glo - 0.01, Ghi + 0.01
    for _ in range(52):
        G = 0.5*(lo+hi)
        def rhs(x, y):
            a, c, f, g = y
            A = 1+e*a; C = 1-e*c; k = G-c-e*G*c; P = 2/x + e*(a/x - x*A*f*f)
            return [-A*a/x + x*A*(A*(2+e*k)*f*f + e*g*g), C*a/x + x*C*(A*e*k*f*f + e*g*g), g, -P*g - A*k*f]
        ev = lambda x, y: abs(y[2]) - 2.0
        ev.terminal = True
        x0 = 1e-4
        y0 = [x0*x0*(2+e*G)/3, x0*x0*(1+2*e*G)/3, 1-G*x0*x0/6, -G*x0/3]
        s = solve_ivp(rhs, (x0, 26.0), y0, events=ev, rtol=1e-11, atol=1e-13, method="DOP853")
        f = s.y[2]
        nd = int(np.sum(np.sign(f[1:]) != np.sign(f[:-1])))
        if nd > 1: hi = G
        else: lo = G
    return 0.5*(lo+hi)

def integrate_profile(e, G, X=14.0):
    def rhs(x, y):
        a, c, f, g = y
        A = 1 + e*a
        C = 1 - e*c
        k = G - c - e*G*c
        P = 2/x + e*(a/x - x*A*f*f)
        return [
            -A*a/x + x*A*(A*(2+e*k)*f*f + e*g*g),
            C*a/x + x*C*(A*e*k*f*f + e*g*g),
            g,
            -P*g - A*k*f,
        ]
    x0 = 1e-4
    y0 = [x0*x0*(2+e*G)/3, x0*x0*(1+2*e*G)/3, 1 - G*x0*x0/6, -G*x0/3]
    sol = solve_ivp(rhs, (x0, X), y0, dense_output=True, rtol=1e-11, atol=1e-13, method="DOP853")
    xs = np.linspace(x0, X, 600)
    ys = sol.sol(xs)
    return xs, ys[2]

def ground_state_mass_curve():
    # Quick illustrative ground-state (n=0) curve matching [Per26]
    es = np.linspace(0.005, 0.35, 50)
    Ms = []
    for e in es:
        lo, hi = 0.8, 3.0
        for _ in range(45):
            G = 0.5*(lo+hi)
            def rhs(x, y):
                a, c, f, g = y
                A = 1+e*a; C = 1-e*c; k = G-c-e*G*c; P = 2/x + e*(a/x - x*A*f*f)
                return [-A*a/x + x*A*(A*(2+e*k)*f*f + e*g*g), C*a/x + x*C*(A*e*k*f*f + e*g*g), g, -P*g - A*k*f]
            ev = lambda x, y: abs(y[2]) - 2.0
            ev.terminal = True
            x0 = 1e-4
            y0 = [x0*x0*(2+e*G)/3, x0*x0*(1+2*e*G)/3, 1-G*x0*x0/6, -G*x0/3]
            s = solve_ivp(rhs, (x0, 20.0), y0, events=ev, rtol=1e-9, atol=1e-11, method="DOP853")
            if np.any(s.y[2] < 0):
                hi = G
            else:
                lo = G
        G = 0.5*(lo+hi)
        def rhs(x, y):
            a, c, f, g = y
            A = 1+e*a; C = 1-e*c; k = G-c-e*G*c; P = 2/x + e*(a/x - x*A*f*f)
            return [-A*a/x + x*A*(A*(2+e*k)*f*f + e*g*g), C*a/x + x*C*(A*e*k*f*f + e*g*g), g, -P*g - A*k*f]
        x0 = 1e-4
        y0 = [x0*x0*(2+e*G)/3, x0*x0*(1+2*e*G)/3, 1-G*x0*x0/6, -G*x0/3]
        s = solve_ivp(rhs, (x0, 12.0), y0, rtol=1e-10, atol=1e-12, method="DOP853")
        a_end = s.y[0, -1]
        Ms.append(math.sqrt(e) * 12.0 * a_end / (2*(1 + e*a_end)))
    return es, np.array(Ms)

def main():
    data = load_cert()
    ec = np.array([d["ec"] for d in data])
    G = np.array([d["G"] for d in data])
    SR = np.array([d["SR"] for d in data])
    SI = np.array([d["SI"] for d in data])
    m = np.array([d["m"] for d in data])
    j = np.array([d["j"] for d in data])
    M = np.sqrt(ec) * m
    M_lo = np.sqrt(np.array([d["elo"] for d in data])) * np.array([d["mlo"] for d in data])
    M_hi = np.sqrt(np.array([d["ehi"] for d in data])) * np.array([d["mhi"] for d in data])

    # Physical asymptotic growth rate Re s_inf = eps * SR / sqrt((1 + eps*G)*(1 + eps*j))
    sR_phys = ec * SR / np.sqrt((1 + ec*G)*(1 + ec*j))
    sI_phys = ec * SI / np.sqrt((1 + ec*G)*(1 + ec*j))

    # --- Figure 1: One-node profiles and certified ADM mass enclosures ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    L125 = next(d for d in data if d["elo"] <= 0.125 <= d["ehi"])
    L250 = next(d for d in data if d["elo"] <= 0.250 <= d["ehi"])
    samples = [
        (0.0, exact_G1(0.0, data[0]["Glo"], data[0]["Ghi"]), r"$\varepsilon = 0$ (Newtonian limit)", "#1f5a99", "-"),
        (0.125, exact_G1(0.125, L125["Glo"], L125["Ghi"]), r"$\varepsilon = 0.125$ (below mass maximum)", "#d97706", "--"),
        (0.250, exact_G1(0.250, L250["Glo"], L250["Ghi"]), r"$\varepsilon = 0.250$ (near mass maximum)", "#b91c1c", "-."),
    ]
    for e_s, G_s, lbl, col, ls in samples:
        xs, fs = integrate_profile(e_s, G_s, X=13.5)
        ax1.plot(xs, fs, color=col, linestyle=ls, linewidth=1.8, label=lbl)
    ax1.axhline(0.0, color="black", linewidth=0.8, alpha=0.6)
    ax1.set_xlim(0, 13.5)
    ax1.set_ylim(-0.32, 1.08)
    ax1.set_xlabel(r"Rescaled radius $x = \sqrt{\varepsilon}\,r$")
    ax1.set_ylabel(r"Rescaled scalar profile $f(x) = \sigma(r)/\varepsilon$")
    ax1.set_title("(a) First-excited (one-node) radial profiles")
    ax1.legend(loc="upper right", frameon=True)

    # Panel (b): Certified M(eps) enclosures vs. illustrative [Per26] ground-state curve
    es0, Ms0 = ground_state_mass_curve()
    ax2.axvspan(0, 35/128, color="#fee2e2", alpha=0.55, label=r"Certified unstable ($\operatorname{Re} S > 0, \operatorname{Im} S > 0$)")
    ax2.plot(ec, M, color="#b91c1c", linewidth=2.0, label=r"Certified $n=1$ mass enclosures (midpoints)")
    ax2.plot(es0[es0 <= 0.271], Ms0[es0 <= 0.271], color="#1f5a99", linestyle="--", linewidth=1.4, label=r"Illustrative $n=0$ stable ([Per26])")
    ax2.plot(es0[es0 >= 0.271], Ms0[es0 >= 0.271], color="#6b7280", linestyle=":", linewidth=1.4, label=r"Illustrative $n=0$ unstable ([Per26])")
    ipeak = int(np.argmax(M))
    ax2.scatter([ec[ipeak]], [M[ipeak]], color="#991b1b", s=32, zorder=5)
    ax2.annotate(f"$M_{{\\max}}^{{(1)}} \\approx {M[ipeak]:.4f}$\n($\\varepsilon \\approx {ec[ipeak]:.3f}$)",
                 xy=(ec[ipeak], M[ipeak]), xytext=(0.125, 1.40),
                 arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.0),
                 fontsize=8.5, color="#7f1d1d")
    ax2.set_xlim(0, 0.285)
    ax2.set_ylim(0, 1.56)
    ax2.set_xlabel(r"Central amplitude $\varepsilon = \sigma_0$")
    ax2.set_ylabel(r"ADM mass $M(\varepsilon)$")
    ax2.set_title(r"(b) Certified $n=1$ mass enclosures vs. $n=0$")
    ax2.legend(loc="lower right", frameon=True, fontsize=7.8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig1_mass_and_profile.png"), bbox_inches="tight")
    plt.close(fig)

    # --- Figure 2: Certified eigenvalue enclosures & physical growth rate ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    SR0_exact, SI0_exact = 0.0624193, 0.4121753
    SRend_exact, SIend_exact = 0.2013928, 0.7207308
    ax1.plot(SR, SI, color="#b91c1c", linewidth=2.2, label=r"Certified eigenvalue enclosures $S(\varepsilon)$")
    ax1.scatter([SR0_exact, SR[ipeak], SRend_exact], [SI0_exact, SI[ipeak], SIend_exact], color=["#1f5a99", "#d97706", "#7f1d1d"], s=40, zorder=5)
    ax1.annotate(r"$\varepsilon = 0$" + f"\n({SR0_exact:.4f}, {SI0_exact:.4f})", xy=(SR0_exact, SI0_exact), xytext=(0.085, 0.425),
                 arrowprops=dict(arrowstyle="->", color="#1f5a99", lw=1.0), fontsize=8.3, color="#1f5a99")
    ax1.annotate(r"$\varepsilon \approx 0.250$" + "\n(mass maximum)", xy=(SR[ipeak], SI[ipeak]), xytext=(0.148, 0.575),
                 arrowprops=dict(arrowstyle="->", color="#b45309", lw=1.0), fontsize=8.3, color="#b45309")
    ax1.annotate(r"$\varepsilon = 35/128$" + f"\n({SRend_exact:.4f}, {SIend_exact:.4f})", xy=(SRend_exact, SIend_exact), xytext=(0.126, 0.715),
                 arrowprops=dict(arrowstyle="->", color="#7f1d1d", lw=1.0), fontsize=8.3, color="#7f1d1d")
    ax1.axvline(0.0, color="black", linewidth=0.8, linestyle="--", alpha=0.5)
    ax1.set_xlim(0.04, 0.215)
    ax1.set_ylim(0.39, 0.76)
    ax1.set_xlabel(r"Desingularized growth rate $\operatorname{Re} S(\varepsilon) = S_R(\varepsilon)$")
    ax1.set_ylabel(r"Desingularized frequency $\operatorname{Im} S(\varepsilon) = S_I(\varepsilon)$")
    ax1.set_title(r"(a) Certified eigenvalue enclosures in $\mathbb{C}$")
    ax1.legend(loc="lower right", frameon=True)

    # Inset showing the full Hamiltonian quartet +-S, +-conj(S)
    ins = ax1.inset_axes([0.13, 0.56, 0.34, 0.36])
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            ins.plot(s1*SR, s2*SI, color="#b91c1c" if s1 > 0 else "#6b7280", linewidth=1.2)
    ins.axhline(0, color="black", lw=0.6)
    ins.axvline(0, color="black", lw=0.6)
    ins.set_xlim(-0.24, 0.24)
    ins.set_ylim(-0.82, 0.82)
    ins.set_xticks([-0.2, 0, 0.2])
    ins.set_yticks([-0.6, 0, 0.6])
    ins.tick_params(labelsize=6.5)
    ins.set_title("Quartet $\\pm S, \\pm\\bar S$", fontsize=7.5)

    # Panel (b): Desingularized Re S and physical asymptotic Re s_inf
    ax2.plot(ec, SR, color="#b91c1c", linewidth=2.0, label=r"Desingularized $\operatorname{Re} S(\varepsilon)$")
    ax2.plot(ec, sR_phys, color="#1f5a99", linewidth=2.0, linestyle="--", label=r"Physical $\operatorname{Re} s_\infty(\varepsilon) = \varepsilon S_R / \sqrt{(1+\varepsilon G)(1+\varepsilon j_\infty)}$")
    ax2.axvline(ec[ipeak], color="#d97706", linestyle=":", linewidth=1.3, label=r"Numerical mass peak $\varepsilon_{\max}^{(1)} \approx 0.250$")
    ax2.set_xlim(0, 0.28)
    ax2.set_ylim(0, 0.22)
    ax2.set_xlabel(r"Central amplitude $\varepsilon = \sigma_0$")
    ax2.set_ylabel("Exponential growth rate")
    ax2.set_title("(b) Desingularized vs. physical growth rate")
    ax2.legend(loc="upper left", frameon=True, fontsize=8.0)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig2_complex_eigenvalue.png"), bbox_inches="tight")
    plt.close(fig)

    # --- Figure 3: Certificate margins, tail cone bounds, and interval widths ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    df = np.array([d["df"] for d in data])
    dn = np.array([d["dn"] for d in data])
    fX = np.array([d["fX"] for d in data])
    ax1.semilogy(ec, df, color="#1f5a99", linewidth=1.4, label=r"Background Riccati cone $\delta_f$")
    ax1.semilogy(ec, dn, color="#b91c1c", linewidth=1.4, label=r"Mode Riccati cone ($\delta_-$)")
    ax1.semilogy(ec, fX, color="#059669", linewidth=1.4, linestyle="--", label=r"Exterior scalar cap $|f(X)|$")
    for xb in (7/64, 13/64):
        ax1.axvline(xb, color="#6b7280", linestyle=":", linewidth=1.0)
    ax1.set_xlim(0, 0.28)
    ax1.set_ylim(1.2e-5, 3.8e-4)
    ax1.set_xlabel(r"Central amplitude $\varepsilon = \sigma_0$")
    ax1.set_ylabel("Certified exterior upper bound")
    ax1.set_title("(a) Exterior Riccati cone and tail bounds")
    ax1.legend(loc="upper left", frameon=True, fontsize=8.0)

    wG = np.array([d["Ghi"] - d["Glo"] for d in data])
    wSR = np.array([d["SRhi"] - d["SRlo"] for d in data])
    wSI = np.array([d["SIhi"] - d["SIlo"] for d in data])
    wm = np.array([d["mhi"] - d["mlo"] for d in data])
    ax2.semilogy(ec, wG, color="#1f5a99", linewidth=1.3, label=r"Leaf width $\mathrm{wid}(G)$")
    ax2.semilogy(ec, wSR, color="#b91c1c", linewidth=1.3, label=r"Leaf width $\mathrm{wid}(S_R)$")
    ax2.semilogy(ec, wSI, color="#d97706", linewidth=1.3, label=r"Leaf width $\mathrm{wid}(S_I)$")
    ax2.semilogy(ec, wm, color="#059669", linewidth=1.3, linestyle="--", label=r"Leaf width $\mathrm{wid}(m_\infty)$")
    for xb in (7/64, 13/64):
        ax2.axvline(xb, color="#6b7280", linestyle=":", linewidth=1.0)
    ax2.set_xlim(0, 0.28)
    ax2.set_ylim(5e-5, 9e-3)
    ax2.set_xlabel(r"Central amplitude $\varepsilon = \sigma_0$")
    ax2.set_ylabel("Certified leaf enclosure width")
    ax2.set_title("(b) Enclosure widths across all three mesh regions")
    ax2.legend(loc="upper right", frameon=True, fontsize=8.0)
    from matplotlib.ticker import LogLocator, FuncFormatter, NullFormatter
    for ax in (ax1, ax2):
        ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: (lambda e: r"$%d\times10^{%d}$" % (round(v / 10.0**e), e))(math.floor(math.log10(v) + 1e-9))))
        ax.yaxis.set_minor_formatter(NullFormatter())
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig3_certificate_margins.png"), bbox_inches="tight")
    plt.close(fig)
    print("Generated fig1_mass_and_profile.png, fig2_complex_eigenvalue.png, fig3_certificate_margins.png")

if __name__ == "__main__":
    main()
