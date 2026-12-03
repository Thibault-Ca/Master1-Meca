"""XV-15 longitudinal model (MECA2830 HW2).

Conventions
-----------
Body axes: x forward along the fuselage reference axis, z down, origin at the
total CG (which moves with the nacelle angle). Positions given in the statement
are measured aft of the datum, so a point at distance l aft has x = -l.
Angles in radians unless the name ends in _deg. Pitching moment M > 0 nose-up.
Rotor coefficients use the helicopter convention: T = CT * rho*A*(Omega R)^2,
Q = CQ * rho*A*(Omega R)^2 * R, P = Omega*Q.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

HERE = Path(__file__).parent
d2r = np.pi / 180

# ---------------------------------------------------------------- data (Table 1)
rho, g = 1.225, 9.81
b, S, St, bt, Sn = 9.8, 15.7, 4.67, 3.91, 1.5
D, sigma, gamma_lock = 7.6, 0.089, 3.83
R = D / 2
Omega = 550 * 2 * np.pi / 60
OR = Omega * R                      # tip speed, ~218.9 m/s
A = np.pi * R**2
e_wb, CD_wb0, Cm00 = 0.96, 0.05, -0.04
e_t, CD_t0 = 0.6, 0.01
CD_n0, CD_n1 = 0.05, 1.5
eps0, deps = 2.0 * d2r, 0.2
l_wb, l_t, l_nac = 0.16, 6.83, 0.24
l_cg = 0.16                          # Part 1 assumption
z_c = -0.4                           # height ABOVE reference axis -> 0.4 m below
l_hub, l2 = 2.4, 0.8
M_tot, M_nac = 6800.0, 650.0
M_af = M_tot - 2 * M_nac            # airframe without nacelles
Iyy_a, Iyy_h = 17900.0, 19400.0
P_max = 1160e3                       # per engine (one engine per rotor)
W = M_tot * g
cbar = S / b                         # mean chord for the wing-body moment
AR_wb, AR_t = b**2 / S, bt**2 / St
k_c, V_c = -2.5, 50.0                # cyclic/stabilator mixing law
de_min, de_max = -20 * d2r, 10 * d2r
CD_max = 1.3

# reference quantities for non-dimensionalisation (one rotor)
F_ref = rho * A * OR**2              # force
M_ref = F_ref * R                    # moment
P_ref = F_ref * OR                   # power
CW = W / F_ref                       # weight coefficient (~0.025)


# ----------------------------------------------------------------- aerodynamics
class Polar:
    def __init__(self, CL0, AR, e, CD0, a1, a2, as_, a3):
        self.CL0, self.CD0 = CL0, CD0
        self.CLa = 2 * np.pi / (1 + 2 / AR)
        self.k = 1 / (np.pi * e * AR)
        self.a1, self.a2, self.as_, self.a3 = (x * d2r for x in (a1, a2, as_, a3))

    def _CL_pos(self, a):
        """Eq. (1) for a >= 0."""
        a1, a2, as_, a3, CL0, CLa = self.a1, self.a2, self.as_, self.a3, self.CL0, self.CLa
        sat = lambda x: CL0 + CLa * a1 / np.sin(a2) * np.sin(
            (np.pi / 2 * (x - a1) - a2 * (x - as_)) / (as_ - a1))
        at = np.clip((a - a3) / (np.pi / 2 - a3), 0, 1)
        deep = sat(a3) * ((1 - at)**1.5 - np.sin(2 * np.pi * at) / 6)
        return np.where(a <= a1, CL0 + CLa * a, np.where(a <= a3, sat(a), deep))

    def CL(self, a):
        # symmetric about CL0 for negative incidence (exactly odd for the tail, CL0 = 0)
        a = np.asarray(a, float)
        return self.CL0 + np.sign(a) * (self._CL_pos(np.abs(a)) - self.CL0)

    def CD(self, a):
        c = np.cos(a)
        return self.CD0 + self.k * (self.CLa * a)**2 * c + (CD_max - self.CD0) * (1 - c)**2


wb = Polar(0.1, AR_wb, e_wb, CD_wb0, 8, 36, 18, 24)
tail = Polar(0.0, AR_t, e_t, CD_t0, 8, 40, 16, 20)


def CD_nac(an):
    return CD_n0 + CD_n1 * (1 - np.cos(an))**2


# ------------------------------------------------------------------------ rotor
def _load_rotor(method="linear"):
    df = pd.read_csv(HERE / "xv15_hub_loads_dimensionless.csv")
    axes = [np.unique(df[c].round(6)) for c in ("theta0_deg", "V_mps", "shaft_pitch_deg")]
    df = df.sort_values(["theta0_deg", "V_mps", "shaft_pitch_deg"])
    shape = tuple(len(a) for a in axes)
    return {c: RegularGridInterpolator(axes, df[c].to_numpy().reshape(shape),
                                       method=method, bounds_error=False, fill_value=None)  # extrapolates
            for c in ("CT", "CHx", "CQ")}


_rotor = _load_rotor()


def rotor_coefs(theta0, V, alpha_r):
    """CT, CHx, CQ for zero cyclic. theta0, alpha_r in rad, V in m/s.

    Negative alpha_r (flow from above the shaft) is obtained by symmetry about
    the shaft axis: CT, CQ even, CHx odd.
    """
    s = np.sign(alpha_r) if alpha_r != 0 else 1.0
    pt = np.array([theta0 / d2r, V, abs(alpha_r) / d2r])
    return (float(_rotor["CT"](pt)[0]), s * float(_rotor["CHx"](pt)[0]),
            float(_rotor["CQ"](pt)[0]))


def theta1s(de, V):
    """Mixing law, Eq. (5)."""
    return k_c * max(0.0, 1 - V / V_c) * de


# --------------------------------------------------------------------- geometry
def geometry(th_n):
    """Positions (x fwd, z down) relative to the total CG, and Iyy."""
    s = np.array([np.cos(th_n), -np.sin(th_n)])         # shaft unit vector
    art = np.array([-l_nac, 0.0])
    p = {"wb": np.array([-l_wb, 0.0]), "t": np.array([-l_t, 0.0]),
         "hub": art + l_hub * s, "nac": art + l2 * s,
         "af": np.array([-l_cg, -z_c])}
    cg = (M_af * p["af"] + 2 * M_nac * p["nac"]) / M_tot
    Iyy = Iyy_a + (Iyy_h - Iyy_a) * th_n / (np.pi / 2)
    return {k: v - cg for k, v in p.items()}, Iyy, s


def moment(r, F):
    """Pitching moment (nose-up) of force F (x fwd, z down) applied at r."""
    return r[1] * F[0] - r[0] * F[1]


# ------------------------------------------------------------------------ loads
def loads(u, w, q, th_n, theta0, de):
    """Aerodynamic + rotor loads in body axes about the CG (no gravity).

    Returns dict with X, Z, M (N, N, N m) and the rotor power per engine P (W).
    q enters through the tail angle of attack (q l_t / V); rotor q-derivatives
    are added separately in the stability analysis (Part 2).
    """
    pos, _, s = geometry(th_n)
    h = np.array([-np.sin(th_n), -np.cos(th_n)])        # hub-force (in-plane) direction
    V = np.hypot(u, w)
    al = np.arctan2(w, u)
    qd = 0.5 * rho * V**2
    eD = np.array([-np.cos(al), -np.sin(al)])           # drag direction (along -V)
    eL = np.array([np.sin(al), -np.cos(al)])            # lift direction (perp. to V, up)

    F_wb = qd * S * (wb.CL(al) * eL + wb.CD(al) * eD)
    al_t = al - (eps0 + deps * al) + de + (q * (-pos["t"][0]) / V if V > 1e-6 else 0.0)
    F_t = qd * St * (tail.CL(al_t) * eL + tail.CD(al_t) * eD)
    al_r = th_n + al
    F_n = 2 * qd * Sn * CD_nac(al_r) * eD

    CT, CHx, CQ = rotor_coefs(theta0, V, al_r)
    CH = CHx + CT * theta1s(de, V)                      # first-order cyclic tilt (Part 1 Q3)
    F_r = 2 * F_ref * (CT * s + CH * h)

    F = F_wb + F_t + F_n + F_r
    M = (moment(pos["wb"], F_wb) + qd * S * cbar * Cm00 + moment(pos["t"], F_t)
         + moment(pos["nac"], F_n) + moment(pos["hub"], F_r))
    return {"X": F[0], "Z": F[1], "M": M, "P": CQ * P_ref, "CT": CT, "CH": CH,
            "Xr": F_r[0], "Zr": F_r[1], "Mr": moment(pos["hub"], F_r),
            "CQ": CQ, "alpha_t": al_t, "alpha_r": al_r}
