"""LMECA2550 HW2 - F-35B (F135 afterburning turbojet + lift fan) cycle analysis.

Run:  python3 hw2_code.py      -> prints every answer and writes the figures (vector PDF) in figs/

Assumptions (stated in the report):
  * calorically perfect air, gamma = 1.4, cp = gamma R / (gamma - 1), same gas everywhere;
  * ideal inlet, burner, afterburner and nozzles (pi_d = pi_b = pi_AB = pi_n = 1), mechanical efficiency 1;
  * compressor and turbine with polytropic efficiencies e_c, e_t;
  * f << 1: fuel mass neglected in mass flows (power balance, thrust), as in the ideal-cycle course formulas;
  * nozzles optimally expanded (P9 = P1e = P0); lift fan cycle ideal.
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ------------------------------------------------------------------ data (Table 1)
g, R = 1.4, 287.05
cp = g * R / (g - 1)
pi_c, Tt4, Tt7 = 25.0, 1800.0, 2200.0
e_c, e_t = 0.9, 0.9
beta, LHV = 2.0, 43e6
T_SL, P_SL, lapse = 288.15, 101325.0, 0.00649
g0 = 9.80665
F_lf, mdot_lf = 89e3, 200.0                      # lift fan design point (hover)

k = (g - 1) / g                                  # exponent (gamma-1)/gamma
tau_c = pi_c ** (k / e_c)                        # polytropic compressor


def T_atm(z):
    """ISA troposphere (statement); isothermal above 11 km."""
    return T_SL - lapse * np.minimum(z, 11000.0)


def P_atm(z):
    """Hydrostatic pressure consistent with T_atm (only needed for the fan diameter and mass-flow ratios)."""
    z = np.asarray(z, float)
    T11 = T_atm(11000.0)
    P11 = P_SL * (T11 / T_SL) ** (g0 / (R * lapse))
    return np.where(z <= 11000, P_SL * (T_atm(z) / T_SL) ** (g0 / (R * lapse)),
                    P11 * np.exp(-g0 * (z - 11000) / (R * T11)))


def tau_r(M0):
    return 1 + (g - 1) / 2 * M0**2


# ------------------------------------------------------------------ Question 1: hover (M0 = 0, z = 0)
def lift_fan_specific_thrust(tau_lf, T0=T_SL, M0=0.0):
    """Ideal fan + optimally expanded nozzle: F/mdot = a0 [ sqrt(2/(g-1) (tau_r tau_lf - 1)) - M0 ]."""
    a0 = np.sqrt(g * R * T0)
    return a0 * (np.sqrt(2 / (g - 1) * (tau_r(M0) * tau_lf - 1)) - M0)


def mass_flow_parameter(M):
    """mdot sqrt(Tt) / (A Pt) for a calorically perfect gas."""
    return np.sqrt(g / R) * M * (1 + (g - 1) / 2 * M**2) ** (-(g + 1) / (2 * (g - 1)))


def fan_diameter(M_fan, mdot=mdot_lf, Tt=T_SL, Pt=P_SL, hub_tip=0.0):
    A = mdot * np.sqrt(Tt) / (Pt * mass_flow_parameter(M_fan))
    return np.sqrt(4 * A / (np.pi * (1 - hub_tip**2)))


def hover():
    sp_lf = F_lf / mdot_lf
    tau_lf = 1 + sp_lf**2 / (2 * cp * T_SL)                         # inverse of (a) at M0 = 0
    assert abs(lift_fan_specific_thrust(tau_lf) - sp_lf) < 1e-9
    tau_lam = Tt4 / T_SL
    tau_t = 1 - (tau_c - 1 + beta * (tau_lf - 1)) / tau_lam          # (d) with tau_r = 1
    cyc = turbojet(0.0, T_SL, tau_t=tau_t)
    mdot_c = mdot_lf / beta
    F_c = mdot_c * cyc["sp"]
    return dict(sp_lf=sp_lf, tau_lf=tau_lf, pi_lf=tau_lf ** (1 / k), tau_lam=tau_lam, tau_t=tau_t,
                mdot_c=mdot_c, F_c=F_c, F_tot=F_c + F_lf, m_max=(F_c + F_lf) / g0,
                F_c_with_f=mdot_c * (1 + cyc["f"]) * cyc["u9"], D_fan=fan_diameter(0.5),
                fan_power=mdot_lf * cp * T_SL * (tau_lf - 1), cyc=cyc)


# ------------------------------------------------------------------ turbojet cycle (design and off-design)
def turbojet(M0, T0, tau_t=None, tau_c_=tau_c):
    """Afterburning turbojet, optimally expanded. tau_t=None -> power balance without lift fan (cruise).

    Returns station states (Tt, Pt/P0) plus performance; specific quantities per kg/s of core air.
    """
    tr = tau_r(M0)
    tl = Tt4 / T0
    if tau_t is None:
        tau_t = 1 - tr * (tau_c_ - 1) / tl                           # Q2(c): tau_lam (1 - tau_t) = tau_r (tau_c - 1)
    pc = tau_c_ ** (e_c / k)
    pt = tau_t ** (1 / (k * e_t))
    u0 = M0 * np.sqrt(g * R * T0)
    Pt9_P0 = tr ** (1 / k) * pc * pt                                  # pi_d = pi_b = pi_AB = pi_n = 1
    T9 = Tt7 / Pt9_P0 ** k
    u9 = np.sqrt(2 * cp * (Tt7 - T9))
    f_b = cp * T0 * (tl - tr * tau_c_) / LHV
    f_ab = cp * (Tt7 - Tt4 * tau_t) / LHV
    f = f_b + f_ab
    sp = u9 - u0
    with np.errstate(divide="ignore", invalid="ignore"):
        eta_th = 0.5 * (u9**2 - u0**2) / (f * LHV)
        eta_p = np.where(u0 > 0, 2 * u0 / (u9 + u0), 0.0)
    return dict(M0=M0, T0=T0, tau_r=tr, tau_lam=tl, tau_c=tau_c_, pi_c=pc, tau_t=tau_t, pi_t=pt,
                Tt2=T0 * tr, Tt3=T0 * tr * tau_c_, Tt5=Tt4 * tau_t, Pt9_P0=Pt9_P0, T9=T9, u0=u0, u9=u9,
                f_b=f_b, f_ab=f_ab, f=f, sp=sp, TSFC=f / sp, eta_th=eta_th, eta_p=eta_p,
                eta_0=eta_th * eta_p)


def z_R(M0):
    """Q2(a): on-design <=> Tt2 = Tt4 / tau_lam,design = T_SL (same corrected compressor point as hover)."""
    T0 = T_SL / tau_r(M0)
    return (T_SL - T0) / lapse                                        # valid while z <= 11 km


M_STRAT = np.sqrt((T_SL / T_atm(11000.0) - 1) * 2 / (g - 1))        # Mach at which z_R reaches 11 km
M_DES = 0.9
Z_DES = z_R(M_DES)
T0_DES = T_atm(Z_DES)


def rubber(M0):
    """Q2(b): fixed altitude z_R(0.9), each M0 a new on-design engine (pi_c = 25, Tt4, Tt7 fixed)."""
    return turbojet(M0, T0_DES)


DES = turbojet(M_DES, T0_DES)                                         # Q2(c,d)


def off_design(M0):
    """Q2(e): same engine as at M0 = 0.9; tau_t, Tt4, Tt7 fixed (choked turbine and nozzle throats).

    Power balance at fixed tau_t: tau_r (tau_c - 1) = tau_lam (1 - tau_t)  ->  tau_c = 1 + (tau_r,R / tau_r)(tau_c,R - 1)
    (T0 is the same since z is fixed). Mass flow: mdot / mdot_R = (pi_r pi_c) / (pi_r,R pi_c,R) at fixed Tt4 and P0.
    """
    tc = 1 + DES["tau_r"] / tau_r(M0) * (tau_c - 1)
    out = turbojet(M0, T0_DES, tau_t=DES["tau_t"], tau_c_=tc)
    out["mdot_ratio"] = (tau_r(M0) / DES["tau_r"]) ** (1 / k) * out["pi_c"] / pi_c
    out["F_ratio"] = out["mdot_ratio"] * out["sp"] / DES["sp"]
    return out


# ------------------------------------------------------------------ T-s diagram
def ts_path(c, n=60):
    """Static 0 -> total 2..7 -> static 9 -> back to 0 along P0. Returns list of (label, s, T) segments.

    s - s_ref = cp ln(T/T0) - R ln(P/P0), reference = free stream static state.
    """
    T0 = c["T0"]
    s = lambda T, P: cp * np.log(T / T0) - R * np.log(P)            # P in units of P0
    Pt2 = c["tau_r"] ** (1 / k)
    Pt3 = Pt2 * c["pi_c"]
    Pt5 = Pt3 * c["pi_t"]
    lin = lambda a, b: np.linspace(a, b, n)
    T = lin(T0, c["Tt2"]); seg = [("inlet 0-2", s(T, (T / T0) ** (1 / k)), T)]
    T = lin(c["Tt2"], c["Tt3"]); seg.append(("compressor 2-3", s(T, Pt2 * (T / c["Tt2"]) ** (e_c / k)), T))
    T = lin(c["Tt3"], Tt4); seg.append(("burner 3-4", s(T, Pt3 + 0 * T), T))
    T = lin(Tt4, c["Tt5"]); seg.append(("turbine 4-5", s(T, Pt3 * (T / Tt4) ** (1 / (k * e_t))), T))
    T = lin(c["Tt5"], Tt7); seg.append(("afterburner 5-7", s(T, Pt5 + 0 * T), T))
    T = lin(Tt7, c["T9"]); seg.append(("nozzle 7-9", s(T, Pt5 * (T / Tt7) ** (1 / k)), T))
    T = lin(c["T9"], T0); seg.append(("heat rejection 9-0 (P0)", s(T, 1 + 0 * T), T))
    pts = {"0": (0.0, T0), "2": (s(c["Tt2"], Pt2), c["Tt2"]), "3": (s(c["Tt3"], Pt3), c["Tt3"]),
           "4": (s(Tt4, Pt3), Tt4), "5": (s(c["Tt5"], Pt5), c["Tt5"]), "7": (s(Tt7, Pt5), Tt7),
           "9": (s(c["T9"], 1.0), c["T9"])}
    return seg, pts


# ------------------------------------------------------------------ figures and printout
def style(ax, xl, yl):
    ax.grid(True, which="both", alpha=0.35)
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)


def figures(out="figs"):
    Path(out).mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 10, "figure.dpi": 100})

    # Q1(c) fan diameter vs inlet Mach
    M = np.linspace(0.3, 0.7, 100)
    fig, ax = plt.subplots(figsize=(5, 3.4))
    ax.plot(M, fan_diameter(M), label="no hub")
    ax.plot(M, fan_diameter(M, hub_tip=0.3), "--", label="hub/tip = 0.3")
    ax.axvline(0.5, color="k", lw=0.8, ls=":")
    style(ax, r"Fan-face Mach number $M_{12}$ [-]", "Lift-fan diameter $D$ [m]")
    ax.set_xlim(0.3, 0.7); ax.legend(); fig.tight_layout(); fig.savefig(f"{out}/q1c_fan_diameter.pdf"); plt.close(fig)

    # Q2(a) z_R(M0)
    M = np.linspace(0, M_STRAT, 300)
    fig, ax = plt.subplots(figsize=(5, 3.6))
    ax.plot(M, z_R(M) / 1e3, label=r"$z_R(M_0)$ (troposphere)")
    ax.plot([M_STRAT, M_STRAT], [11, 20], "C3--", label=f"stratosphere: only $M_0$ = {M_STRAT:.3f}")
    ax.axhline(11, color="k", lw=0.8, ls=":")
    ax.plot(M_DES, Z_DES / 1e3, "ko"); ax.annotate(f"  $M_0$=0.9, z={Z_DES:.0f} m", (M_DES, Z_DES / 1e3), va="top")
    style(ax, "Flight Mach number $M_0$ [-]", "Altitude $z_R$ [km]")
    ax.set_xlim(0, 1.5); ax.set_ylim(0, 20); ax.legend(loc="upper left"); fig.tight_layout()
    fig.savefig(f"{out}/q2a_zR.pdf"); plt.close(fig)

    # Q2(b,e) performance: rubber vs off-design
    M = np.linspace(0.05, 2.2, 300)
    rb, od = rubber(M), off_design(M)
    panels = [("sp", "Specific thrust $F/\\dot m$ [N s/kg]", 1),
              ("TSFC", "TSFC [g/(kN s)]", 1e6),
              ("f", "Fuel-to-air ratio $f$ [-]", 1),
              ("eta_th", r"Thermal efficiency $\eta_{th}$ [-]", 1),
              ("eta_p", r"Propulsive efficiency $\eta_p$ [-]", 1),
              ("eta_0", r"Overall efficiency $\eta_0$ [-]", 1)]
    for name, curves in (("q2b_rubber", [(rb, "-", "on-design (rubber)")]),
                         ("q2e_offdesign", [(rb, "--", "on-design (rubber)"), (od, "-", "off-design")])):
        fig, axs = plt.subplots(2, 3, figsize=(10, 5.6))
        for ax, (key, lab, sc) in zip(axs.flat, panels):
            for c, ls, l in curves:
                ax.plot(M, c[key] * sc, ls, label=l)
            ax.axvline(M_DES, color="k", lw=0.8, ls=":")
            style(ax, "$M_0$ [-]", lab); ax.set_xlim(0, 2.2)
        axs[0, 0].legend(fontsize=8)
        fig.tight_layout(); fig.savefig(f"{out}/{name}.pdf"); plt.close(fig)

    # Q2(e) compressor ratio, mass flow and thrust off-design
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
    axs[0].plot(M, od["pi_c"]); axs[0].axhline(pi_c, color="k", lw=0.8, ls="--")
    style(axs[0], "$M_0$ [-]", r"Compressor ratio $\pi_c$ [-]")
    axs[1].plot(M, od["mdot_ratio"], label=r"$\dot m/\dot m_R$")
    axs[1].plot(M, od["F_ratio"], label=r"$F/F_R$")
    style(axs[1], "$M_0$ [-]", "Ratio to design value [-]"); axs[1].legend()
    for ax in axs:
        ax.axvline(M_DES, color="k", lw=0.8, ls=":"); ax.set_xlim(0, 2.2)
    fig.tight_layout(); fig.savefig(f"{out}/q2e_offdesign_operating.pdf"); plt.close(fig)

    # Q1 hover and Q2(d) T-s diagrams
    for name, cases in (("q1_ts_hover", [(hover()["cyc"], "hover (with lift fan)")]),
                        ("q2d_ts_design", [(DES, "$M_0$ = 0.9 on-design")]),
                        ("q2f_ts_offdesign", [(DES, "$M_0$ = 0.9 (design)")] +
                         [(off_design(m), f"$M_0$ = {m} off-design") for m in (0.3, 1.5, 2.0)])):
        fig, ax = plt.subplots(figsize=(6, 4.4))
        for i, (c, lab) in enumerate(cases):
            seg, pts = ts_path(c)
            for j, (sl, s_, T_) in enumerate(seg):
                ax.plot(s_, T_, color=f"C{i}", ls=":" if sl.startswith("heat") else "-",
                        label=lab if j == 0 else None)
            if i == 0 or len(cases) == 1:
                for n_, (s_, T_) in pts.items():
                    ax.annotate(n_, (s_, T_), textcoords="offset points", xytext=(4, 4))
        style(ax, r"$s - s_0$ [J/(kg K)]", "$T$ [K]")
        ax.set_ylim(0, 2400); ax.legend(fontsize=8, loc="upper left"); fig.tight_layout()
        fig.savefig(f"{out}/{name}.pdf"); plt.close(fig)


def report():
    h = hover()
    print("=== Question 1: hover (M0 = 0, z = 0) ===")
    print(f"(a) F_lf/mdot_lf = sqrt(2 cp T0 (tau_lf - 1))")
    print(f"(b) F_lf/mdot_lf = {h['sp_lf']:.1f} m/s -> tau_lf = {h['tau_lf']:.4f}, pi_lf = {h['pi_lf']:.3f}")
    for M in (0.4, 0.5, 0.6):
        print(f"(c) M12 = {M}: D = {fan_diameter(M):.3f} m  (hub/tip 0.3: {fan_diameter(M, hub_tip=0.3):.3f} m)")
    print(f"(d) tau_lam (1 - tau_t) = (tau_c - 1) + beta (tau_lf - 1),  tau_c = {tau_c:.4f}, tau_lam = {h['tau_lam']:.4f}")
    print(f"(e) tau_t = {h['tau_t']:.4f}, pi_t = {h['cyc']['pi_t']:.4f}, fan power = {h['fan_power']/1e6:.2f} MW")
    c = h["cyc"]
    print(f"    core: Pt9/P0 = {c['Pt9_P0']:.3f}, T9 = {c['T9']:.1f} K, u9 = {c['u9']:.1f} m/s, f = {c['f']:.5f}")
    print(f"(f) mdot_c = {h['mdot_c']:.0f} kg/s, F_c = {h['F_c']/1e3:.1f} kN, F_lf = {F_lf/1e3:.0f} kN, "
          f"W_max = {h['F_tot']/1e3:.1f} kN -> m = {h['m_max']:.0f} kg (with (1+f): F_c = {h['F_c_with_f']/1e3:.1f} kN)")
    print("\n=== Question 2: cruise ===")
    print(f"(a) z_R(M0) = (T_SL/lapse)(1 - 1/tau_r);  z_R(0.9) = {Z_DES:.1f} m, T0 = {T0_DES:.2f} K; "
          f"z_R = 11 km at M0 = {M_STRAT:.4f}")
    for M in (0.5, 0.9, 1.5, 2.0):
        r = rubber(M)
        print(f"(b) M0={M}: F/m={r['sp']:.1f} N s/kg, TSFC={r['TSFC']*1e6:.2f} g/(kN s), f={r['f']:.5f}, "
              f"eta_th={r['eta_th']:.3f}, eta_p={r['eta_p']:.3f}, eta_0={r['eta_0']:.3f}")
    d = DES
    print(f"(c) tau_t = 1 - tau_r (tau_c - 1)/tau_lam = {d['tau_t']:.4f}  (tau_r={d['tau_r']:.4f}, tau_lam={d['tau_lam']:.4f}), "
          f"pi_t = {d['pi_t']:.4f}")
    print("(d) stations at M0 = 0.9:")
    P0 = P_atm(Z_DES)
    Pt2 = d["tau_r"] ** (1 / k)
    rows = [("0 (static)", d["T0"], 1.0), ("t0 = t2", d["Tt2"], Pt2), ("t3", d["Tt3"], Pt2 * d["pi_c"]),
            ("t4", Tt4, Pt2 * d["pi_c"]), ("t5", d["Tt5"], Pt2 * d["pi_c"] * d["pi_t"]),
            ("t7", Tt7, d["Pt9_P0"]), ("9 (static)", d["T9"], 1.0)]
    for n, T, P in rows:
        print(f"    {n:11s} T = {T:8.2f} K   P/P0 = {P:8.3f}   P = {P*P0/1e3:8.2f} kPa")
    print(f"    u0 = {d['u0']:.1f}, u9 = {d['u9']:.1f} m/s, F/m = {d['sp']:.1f}, f_b = {d['f_b']:.5f}, "
          f"f_ab = {d['f_ab']:.5f}, TSFC = {d['TSFC']*1e6:.2f} g/(kN s), eta_th = {d['eta_th']:.3f}, "
          f"eta_p = {d['eta_p']:.3f}, eta_0 = {d['eta_0']:.3f}")
    for M in (0.3, 0.6, 0.9, 1.2, 1.5, 2.0):
        o = off_design(M)
        print(f"(e) M0={M}: pi_c={o['pi_c']:.2f}, F/m={o['sp']:.1f}, TSFC={o['TSFC']*1e6:.2f}, f={o['f']:.5f}, "
              f"eta_th={o['eta_th']:.3f}, eta_p={o['eta_p']:.3f}, eta_0={o['eta_0']:.3f}, "
              f"mdot/mdot_R={o['mdot_ratio']:.3f}, F/F_R={o['F_ratio']:.3f}")


def self_check():
    # off-design and rubber engine coincide at the design Mach number
    a, b = rubber(M_DES), off_design(M_DES)
    for key in ("sp", "f", "TSFC", "eta_0", "tau_t"):
        assert abs(a[key] - b[key]) < 1e-9 * max(1, abs(a[key])), key
    assert abs(T_atm(Z_DES) * tau_r(M_DES) - T_SL) < 1e-9          # on-design condition holds
    # energy check: thermal efficiency = (kinetic energy gain) / (heat added), first law over the cycle
    c = DES
    q_in = cp * (Tt4 - c["Tt3"]) + cp * (Tt7 - c["Tt5"])
    q_out = cp * (c["T9"] - c["T0"])
    assert abs((q_in - q_out) - 0.5 * (c["u9"]**2 - c["u0"]**2)) < 1e-6 * q_in
    # T-s cycle closes: s(9) on the P0 isobar back to state 0
    seg, pts = ts_path(c)
    assert abs(seg[-1][1][-1]) < 1e-9


if __name__ == "__main__":
    self_check()
    report()
    figures()
