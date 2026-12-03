"""Figures for Part 2: eigenvalues and mode properties along the conversion schedule."""
import matplotlib.pyplot as plt
import numpy as np

d = np.load("stability.npz")
V, mu, lam = d["V"], d["mu"], d["lam"]

# mode grouping: the two eigenvalues with the most negative real part form the "fast" mode
# (pitch/heave subsidences at hover -> short period), the other two the "slow" mode
# (hover oscillation -> phugoid)
order = np.argsort(lam.real, axis=1)
fast = np.take_along_axis(lam, order[:, :2], axis=1)
slow = np.take_along_axis(lam, order[:, 2:], axis=1)

fig, ax = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
for a, lim in zip(ax, (None, 0.8)):
    sc = a.scatter(lam.real.ravel(), lam.imag.ravel(), c=np.repeat(V, 4), cmap="viridis", s=14)
    a.axvline(0, color="k", lw=0.6); a.axhline(0, color="k", lw=0.6)
    a.set(xlabel=r"Re($\lambda$) [1/s]", ylabel=r"Im($\lambda$) [rad/s]")
    a.grid(alpha=0.3)
    if lim:
        a.set(xlim=(-0.35, 0.15), ylim=(-lim, lim), title="zoom on the slow mode")
    else:
        a.set(title="Eigenvalues of A along the conversion (5 to 95 m/s)")
plt.colorbar(sc, ax=ax, label="V [m/s]")
fig.savefig("fig_root_locus.png", dpi=150)


def props(z):
    T = np.where(np.abs(z.imag) > 1e-9, 2 * np.pi / np.abs(z.imag), np.nan)
    t12 = np.log(2) / np.abs(z.real)
    return T, t12, z.real > 0


fig, ax = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
for z, name, c in ((fast, "fast mode (pitch/heave subsidences -> short period)", "C0"),
                   (slow, "slow mode (hover oscillation -> phugoid)", "C3")):
    for k, mk in ((0, "o"), (1, "s")):
        T, t12, unst = props(z[:, k])
        ax[0].plot(mu, T, mk, color=c, ms=4, label=name if k == 0 else None)
        ax[1].plot(mu[~unst], t12[~unst], mk, color=c, ms=4, label=name if k == 0 else None)
        ax[1].plot(mu[unst], t12[unst], mk, color=c, mfc="none", ms=7,
                   label="time to double (unstable)" if (k == 0 and c == "C3") else None)
for a, yl in zip(ax, (r"Period $T$ [s]", r"$T_{1/2}$ (open: $T_2$) [s]")):
    a.set(xlabel=r"$\mu$", ylabel=yl, yscale="log")
    a.grid(alpha=0.3, which="both")
    a2 = a.secondary_xaxis("top", functions=(lambda x: x * 218.86, lambda v: v / 218.86))
    a2.set_xlabel("V [m/s]")
ax[0].legend(fontsize=8); ax[1].legend(fontsize=8)
fig.savefig("fig_mode_props.png", dpi=150)

fig, ax = plt.subplots(1, 3, figsize=(13, 3.8), constrained_layout=True)
for a, keys in zip(ax, (("Xu", "Xw", "Xq"), ("Zu", "Zw", "Zq"), ("Mu", "Mw", "Mq"))):
    for k in keys:
        a.plot(V, d[k], label=k)
    a.set(xlabel="V [m/s]"); a.grid(alpha=0.3); a.legend()
fig.suptitle("Dimensional stability derivatives along the conversion schedule (aircraft + rotors)")
fig.savefig("fig_derivatives.png", dpi=150)
