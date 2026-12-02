"""Part 1 Q1: free-body diagram of the XV-15 (longitudinal plane)."""
import matplotlib.pyplot as plt
import numpy as np

import model as m

th_n, al = 60 * m.d2r, 8 * m.d2r
fig, ax = plt.subplots(figsize=(11, 6), constrained_layout=True)
ax.set_aspect("equal"); ax.axis("off")


def rot(p):  # body (x fwd, z up) -> drawing frame (x to the LEFT = forward, pitched by alpha)
    x, z = p
    c, s = np.cos(al), np.sin(al)
    return np.array([-(c * x - s * z), s * x + c * z])


def arrow(p, v, label, color, off=(0.1, 0.1)):
    p, v = rot(p), rot(v) - rot((0, 0))
    ax.annotate("", p + v, p, arrowprops=dict(arrowstyle="-|>", color=color, lw=2))
    ax.text(*(p + v + off), label, color=color, fontsize=12)


# fuselage outline + reference axis
fus = np.array([[3.5, 0.3], [2.5, 0.8], [-4.5, 0.8], [-7, 0.5], [-7.2, 1.6], [-6.6, 1.6],
                [-6, 0.2], [-4, -0.6], [2.5, -0.7], [3.5, -0.2], [3.5, 0.3]])
ax.plot(*np.array([rot(p) for p in fus]).T, color="0.6")
ax.plot(*np.array([rot((4, 0)), rot((-7.5, 0))]).T, "k-.", lw=0.7)
s = np.array([np.cos(th_n), np.sin(th_n)])
art = np.array([-m.l_nac, 0]); hub = art + m.l_hub * s; nac = art + m.l2 * s
ax.plot(*np.array([rot(art - 0.4 * s), rot(hub)]).T, color="0.3", lw=6, alpha=0.4)
disk = np.array([-s[1], s[0]]) * m.R * 0.5
ax.plot(*np.array([rot(hub - disk), rot(hub + disk)]).T, color="0.5", lw=2)
af = np.array([-m.l_cg, m.z_c]); wbp = np.array([-m.l_wb, 0]); tp = np.array([-m.l_t, 0])
for p, lab in ((af, "CG$_{af}$"), (nac, "CG$_{nac}$"), (art, "tilt shaft")):
    ax.plot(*rot(p), "ko", ms=5); ax.text(*(rot(p) + (0.15, -0.35)), lab, fontsize=9)

eL, eD = np.array([np.sin(al), np.cos(al)]), np.array([-np.cos(al), np.sin(al)])  # in body (fwd, up)
arrow(wbp, 2.2 * eL, r"$L_{wb}$", "b"); arrow(wbp, 1.0 * eD, r"$D_{wb}$", "b", (-0.2, 0.15))
ax.text(*(rot(wbp) + (0.6, -1.0)), r"$M_{0}=\frac{1}{2}\rho V^2 S\bar c\, C_{m_{00}}$", color="b", fontsize=10)
arrow(tp, 1.2 * eL, r"$L_t$", "g"); arrow(tp, 0.6 * eD, r"$D_t$", "g", (-0.2, -0.4))
arrow(nac, 0.9 * eD, r"$2D_n$", "m", (-0.3, 0.1))
arrow(hub, 2.0 * s, r"$2T$", "r")
arrow(hub, 1.2 * np.array([-s[1], s[0]]), r"$2H_x$ (incl. $T\theta_{1s}$)", "r", (0.1, 0.1))
eW = -eL  # earth-down
arrow(af, 2.0 * eW, r"$M_{af}g$", "k", (0.1, -0.3))
arrow(nac, 1.0 * eW, r"$2M_{nac}g$", "k", (-1.3, -0.3))
# freestream and angles
ax.annotate("", (-4.6, -1.0), (-6.5, -1.0), arrowprops=dict(arrowstyle="-|>", lw=2))
ax.text(-6.5, -1.5, r"$V_\infty$ (horizontal)", fontsize=11)
ax.text(1.5, 4.6, rf"$\alpha$ = fuselage AoA = pitch attitude ({al/m.d2r:.0f}° here)" "\n"
        rf"$\theta_{{nac}}$ = nacelle tilt ({th_n/m.d2r:.0f}° here), $\alpha_r=\alpha+\theta_{{nac}}$",
        fontsize=10)
ax.text(5.2, 2.6, r"$\alpha_t=\alpha-\epsilon+\delta_e$", color="g", fontsize=10)
ax.set(xlim=(-7, 9.5), ylim=(-3.5, 5.5))
ax.set_title("XV-15 longitudinal free-body diagram (forward = left)")
fig.savefig("fig_fbd.png", dpi=150)
