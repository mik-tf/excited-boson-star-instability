#!/usr/bin/env python3
"""Generate warm plain-English companion figure for intro/intro.md."""
import os
import math
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CERT = os.path.join(BASE, "results", "results_branch_cert.txt")
OUT = os.path.join(BASE, "intro", "figures", "fig1_excited_vs_ground.png")

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.25,
})

def profile_n(e, G, X=13.0):
    def rhs(x, y):
        a, c, f, g = y
        A = 1+e*a; C = 1-e*c; k = G-c-e*G*c; P = 2/x + e*(a/x - x*A*f*f)
        return [-A*a/x + x*A*(A*(2+e*k)*f*f + e*g*g), C*a/x + x*C*(A*e*k*f*f + e*g*g), g, -P*g - A*k*f]
    x0 = 1e-4
    y0 = [x0*x0*(2+e*G)/3, x0*x0*(1+2*e*G)/3, 1-G*x0*x0/6, -G*x0/3]
    sol = solve_ivp(rhs, (x0, X), y0, dense_output=True, rtol=1e-11, atol=1e-13, method="DOP853")
    xs = np.linspace(x0, X, 500)
    return xs, sol.sol(xs)[2]

def main():
    ec, M1 = [], []
    G1_mid = None
    for line in open(CERT):
        t = line.strip().split()
        if not t or t[1] != "OK":
            continue
        elo, ehi = float.fromhex(t[3]), float.fromhex(t[4])
        mlo, mhi = float.fromhex(t[15]), float.fromhex(t[16])
        e = 0.5*(elo+ehi)
        ec.append(e)
        M1.append(math.sqrt(e) * 0.5*(mlo+mhi))
        if elo <= 0.125 <= ehi:
            G1_mid = 0.5*(float.fromhex(t[5]) + float.fromhex(t[6]))
    ec, M1 = np.array(ec), np.array(M1)

    # Ground-state profile at e=0.125 (G0 ~ 1.4666)
    lo, hi = 1.0, 2.2
    for _ in range(45):
        G = 0.5*(lo+hi)
        _, fs = profile_n(0.125, G, X=14.0)
        if np.any(fs < 0): hi = G
        else: lo = G
    G0_mid = 0.5*(lo+hi)

    # Exact 14-digit G1 at e=0.125 so the plotted tail decays cleanly
    lo, hi = G1_mid - 0.01, G1_mid + 0.01
    for _ in range(50):
        G = 0.5*(lo+hi)
        _, fs = profile_n(0.125, G, X=22.0)
        nd = int(np.sum(np.sign(fs[1:]) != np.sign(fs[:-1])))
        if nd > 1: hi = G
        else: lo = G
    G1_mid = 0.5*(lo+hi)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    xs0, f0 = profile_n(0.125, G0_mid, X=13.0)
    xs1, f1 = profile_n(0.125, G1_mid, X=13.0)
    ax1.plot(xs0, f0, color="#1f5a99", linewidth=2.0, label="Ground state (0 nodes: single bell)")
    ax1.plot(xs1, f1, color="#b91c1c", linewidth=2.0, label="First excited state (1 node: core + outer ring)")
    ax1.axhline(0.0, color="black", linewidth=0.8, alpha=0.6)
    # Mark the node of f1
    iz = int(np.argmin(np.abs(f1[:250])))
    ax1.scatter([xs1[iz]], [0.0], color="#b91c1c", s=45, zorder=5)
    ax1.annotate("Single radial node\n(sign flip)", xy=(xs1[iz], 0.0), xytext=(5.2, 0.25),
                 arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.0), fontsize=8.5, color="#7f1d1d")
    ax1.set_xlim(0, 13.0)
    ax1.set_ylim(-0.32, 1.08)
    ax1.set_xlabel(r"Rescaled distance from center $x$")
    ax1.set_ylabel(r"Normalized wave amplitude $f(x)$")
    ax1.set_title("(a) Ground state vs. first-excited boson star")
    ax1.legend(loc="upper right", frameon=True)

    # Panel (b): Ground state stable/unstable vs First excited ALWAYS unstable
    # Quick ground-state curve
    es0 = np.linspace(0.004, 0.34, 48)
    Ms0 = []
    for e in es0:
        lo, hi = 0.8, 3.0
        for _ in range(42):
            G = 0.5*(lo+hi)
            def rhs(x, y):
                a, c, f, g = y
                A=1+e*a; C=1-e*c; k=G-c-e*G*c; P=2/x+e*(a/x-x*A*f*f)
                return [-A*a/x+x*A*(A*(2+e*k)*f*f+e*g*g), C*a/x+x*C*(A*e*k*f*f+e*g*g), g, -P*g-A*k*f]
            ev = lambda x, y: abs(y[2]) - 2.0
            ev.terminal = True
            x0 = 1e-4
            y0 = [x0*x0*(2+e*G)/3, x0*x0*(1+2*e*G)/3, 1-G*x0*x0/6, -G*x0/3]
            s = solve_ivp(rhs, (x0, 20.0), y0, events=ev, rtol=1e-9, atol=1e-11, method="DOP853")
            if np.any(s.y[2] < 0): hi = G
            else: lo = G
        G = 0.5*(lo+hi)
        def rhs(x, y):
            a, c, f, g = y
            A=1+e*a; C=1-e*c; k=G-c-e*G*c; P=2/x+e*(a/x-x*A*f*f)
            return [-A*a/x+x*A*(A*(2+e*k)*f*f+e*g*g), C*a/x+x*C*(A*e*k*f*f+e*g*g), g, -P*g-A*k*f]
        x0 = 1e-4
        y0 = [x0*x0*(2+e*G)/3, x0*x0*(1+2*e*G)/3, 1-G*x0*x0/6, -G*x0/3]
        s = solve_ivp(rhs, (x0, 12.0), y0, rtol=1e-10, atol=1e-12, method="DOP853")
        Ms0.append(math.sqrt(e)*12.0*s.y[0,-1]/(2*(1+e*s.y[0,-1])))
    Ms0 = np.array(Ms0)

    ax2.axvspan(0, 35/128, color="#fee2e2", alpha=0.45)
    ax2.plot(ec, M1, color="#b91c1c", linewidth=2.2, label="First-excited star: unstable everywhere on (0, 35/128]")
    ax2.plot(es0[es0 <= 0.271], Ms0[es0 <= 0.271], color="#1f5a99", linewidth=2.0, label="Ground state: stable below Kaup peak ([Per26])")
    ax2.plot(es0[es0 >= 0.271], Ms0[es0 >= 0.271], color="#6b7280", linestyle="--", linewidth=1.6, label="Ground state: unstable above Kaup peak ([Per26])")
    ipeak = int(np.argmax(M1))
    ax2.scatter([ec[ipeak]], [M1[ipeak]], color="#991b1b", s=38, zorder=5)
    ax2.annotate("Excited mass peak\n($M_{\\max}^{(1)} \\approx 1.356$)\nAlready unstable below!",
                 xy=(ec[ipeak], M1[ipeak]), xytext=(0.06, 1.32),
                 arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.0), fontsize=8.3, color="#7f1d1d")
    ax2.set_xlim(0, 0.285)
    ax2.set_ylim(0, 1.58)
    ax2.set_xlabel(r"Central wave amplitude $\varepsilon = \sigma_0$")
    ax2.set_ylabel("Total gravitational mass $M$")
    ax2.set_title("(b) Rising mass does not guarantee stability")
    ax2.legend(loc="lower right", frameon=True, fontsize=7.6)
    fig.tight_layout()
    fig.savefig(OUT, bbox_inches="tight")
    plt.close(fig)
    print("Generated", OUT)

if __name__ == "__main__":
    main()
