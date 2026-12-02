"""Figures for Part 1 (trim maps, power ratio, minimum-power transition)."""
import matplotlib.pyplot as plt
import numpy as np

d = np.load("trim_map.npz")
mu, th = d["mu"], d["th_n"] / (np.pi / 180)
MU, TH = np.meshgrid(mu, th, indexing="ij")
deg = 180 / np.pi
ok = np.isfinite(d["alpha"])


def cmap_plot(ax, Z, title, cmap="viridis", levels=21, center=False):
    Zm = np.ma.masked_invalid(Z)
    ax.contourf(MU, TH, ~ok, levels=[0.5, 1.5], colors="none", hatches=["///"])
    kw = {}
    if center:
        v = np.nanmax(np.abs(Z))
        kw = dict(vmin=-v, vmax=v)
    cs = ax.contourf(MU, TH, Zm, levels=levels, cmap=cmap, **kw)
    ax.contour(MU, TH, Zm, levels=cs.levels[::4], colors="k", linewidths=0.4)
    plt.colorbar(cs, ax=ax)
    ax.set(title=title, xlabel=r"$\mu$", ylabel=r"$\theta_{nac}$ [deg]")


fig, axs = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
cmap_plot(axs[0, 0], d["alpha"] * deg, r"Fuselage angle of attack $\alpha$ [deg]", "RdBu_r", center=True)
cmap_plot(axs[0, 1], d["de"] * deg, r"Stabilator $\delta_e$ [deg]", "RdBu_r", center=True)
cmap_plot(axs[1, 0], d["theta0"] * deg, r"Collective $\theta_0$ [deg]")
cmap_plot(axs[1, 1], d["theta1s"] * deg, r"Longitudinal cyclic $\theta_{1s}$ [deg]", "RdBu_r", center=True)
fig.suptitle("Trim variables (hatched: no trim within the control/data limits)")
fig.savefig("fig_trim_variables.png", dpi=150)

fig, ax = plt.subplots(figsize=(6.5, 5), constrained_layout=True)
cmap_plot(ax, d["P_ratio"], r"$P_{req}/P_{max}$ (per engine)", "magma_r",
          levels=np.linspace(np.nanmin(d["P_ratio"]), min(np.nanmax(d["P_ratio"]), 1.5), 22))
Pm = np.ma.masked_invalid(d["P_ratio"])
ax.contour(MU, TH, Pm, levels=[1.0], colors="r", linewidths=2)
# minimum-power nacelle schedule
P = np.where(ok, d["P_ratio"], np.inf)
jmin = np.argmin(P, axis=1)
has = np.isfinite(P.min(axis=1))
ax.plot(mu[has], th[jmin[has]], "c-o", ms=3, label="min power")
ax.legend(loc="lower left")
fig.savefig("fig_power_ratio.png", dpi=150)

fig, ax = plt.subplots(figsize=(6.5, 4), constrained_layout=True)
ax.plot(mu[has], P.min(axis=1)[has], "k-o", ms=3, label=r"min over $\theta_{nac}$")
ax.plot(mu[ok[:, -1]], d["P_ratio"][ok[:, -1], -1], "--", label=r"$\theta_{nac}=90°$")
ax.plot(mu[ok[:, 0]], d["P_ratio"][ok[:, 0], 0], "--", label=r"$\theta_{nac}=0°$")
ax.axhline(1, color="r")
ax.set(xlabel=r"$\mu$", ylabel=r"$P_{req}/P_{max}$", title="Power required along the transition")
ax.grid(alpha=0.3); ax.legend()
fig.savefig("fig_min_power.png", dpi=150)

print("min-power schedule (mu, th_nac, P/Pmax, alpha, de, theta0):")
for i in np.where(has)[0]:
    j = jmin[i]
    print(f"{mu[i]:.2f} {th[j]:5.1f} {P[i, j]:.3f} {d['alpha'][i, j]*deg:6.2f} "
          f"{d['de'][i, j]*deg:6.2f} {d['theta0'][i, j]*deg:6.2f}")
