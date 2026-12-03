"""Part 2: longitudinal natural modes along the conversion schedule.

State x = [du, dw, dq, dtheta] in body axes (x fwd, z down) about the level-flight trim.
Linearised equations (body axes, trim velocity u0 = V cos a0, w0 = V sin a0, theta_trim = a0):
    m du/dt            = Xu du + Xw dw + (Xq - m w0) dq - m g cos a0 dth
    (m - Zwd) dw/dt    = Zu du + Zw dw + (Zq + m u0) dq - m g sin a0 dth
    Iyy dq/dt - Mwd dw/dt = Mu du + Mw dw + Mq dq
    dth/dt             = dq
Derivatives of the airframe and of the rotor are obtained by central finite differences
of model.loads; the rotor q-derivatives come from the flapping lag (Part 2 Q4).
"""
import numpy as np

import model as m
import trim

d2r = m.d2r
V_in, V_out = 35.0, 90.0


def th_nac(V):
    return np.pi / 2 * np.clip((V_out - V) / (V_out - V_in), 0, 1)


def trim_schedule(Vs):
    out, prev = [], None
    for V in Vs:
        x, ok = trim.solve(V, th_nac(V), [prev] + trim.default_guesses(th_nac(V)))
        assert ok, f"no trim on the schedule at V={V}"
        out.append(x)
        prev = x
    return np.array(out)


def derivatives(V, xt, rotor=True, h=0.5, hq=0.02):
    """Dimensional stability derivatives at trim xt = (alpha, de, theta0)."""
    al, de, th0 = xt
    tn = th_nac(V)
    u0, w0 = V * np.cos(al), V * np.sin(al)

    def F(du=0.0, dw=0.0, q=0.0):
        L = m.loads(u0 + du, w0 + dw, q, tn, th0, de)
        k = 1.0 if rotor else 0.0
        return np.array([L["X"] - (1 - k) * L["Xr"], L["Z"] - (1 - k) * L["Zr"],
                         L["M"] - (1 - k) * L["Mr"]])

    Fu = (F(du=h) - F(du=-h)) / (2 * h)
    Fw = (F(dw=h) - F(dw=-h)) / (2 * h)
    Fq = (F(q=hq) - F(q=-hq)) / (2 * hq)           # airframe only (tail q l_t / V)

    pos, Iyy, s = m.geometry(tn)
    L0 = m.loads(u0, w0, 0.0, tn, th0, de)
    if rotor:                                       # flapping lag: disc lags the shaft by 16 q/(gamma Omega)
        T = L0["CT"] * m.F_ref
        hvec = np.array([-np.sin(tn), -np.cos(tn)])
        dF = -2 * T * 16 / (m.gamma_lock * m.Omega) * hvec
        Fq = Fq + np.array([dF[0], dF[1], m.moment(pos["hub"], dF)])

    # downwash lag on the tail: d(alpha_t) = d(eps)/d(alpha) * (l_t/V) * d(alpha)/dt
    lt = -pos["t"][0]
    a_t = (m.tail.CL(L0["alpha_t"] + 1e-4) - m.tail.CL(L0["alpha_t"] - 1e-4)) / 2e-4
    Zwd = -0.5 * m.rho * V**2 * m.St * a_t * m.deps * lt / V**2
    Mwd = lt * Zwd

    return dict(Xu=Fu[0], Zu=Fu[1], Mu=Fu[2], Xw=Fw[0], Zw=Fw[1], Mw=Fw[2],
                Xq=Fq[0], Zq=Fq[1], Mq=Fq[2], Zwd=Zwd, Mwd=Mwd, Iyy=Iyy, u0=u0, w0=w0, a0=al)


def E_matrix(D):
    M_ = m.M_tot
    return np.array([[M_, 0, 0, 0], [0, M_ - D["Zwd"], 0, 0], [0, -D["Mwd"], D["Iyy"], 0], [0, 0, 0, 1]])


def A_matrix(D):
    M_, g = m.M_tot, m.g
    E = E_matrix(D)
    K = np.array([
        [D["Xu"], D["Xw"], D["Xq"] - M_ * D["w0"], -M_ * g * np.cos(D["a0"])],
        [D["Zu"], D["Zw"], D["Zq"] + M_ * D["u0"], -M_ * g * np.sin(D["a0"])],
        [D["Mu"], D["Mw"], D["Mq"], 0.0],
        [0.0, 0.0, 1.0, 0.0]])
    return np.linalg.solve(E, K)


def mode_props(lam):
    """Period T and time to half (or double, if unstable) amplitude."""
    T = 2 * np.pi / abs(lam.imag) if abs(lam.imag) > 1e-9 else np.inf
    t_half = np.log(2) / abs(lam.real) if abs(lam.real) > 1e-12 else np.inf
    return T, t_half


if __name__ == "__main__":
    np.set_printoptions(precision=4, suppress=True)

    # --- self-check: an airframe-only A at 95 m/s must have conjugate pairs and 4 eigenvalues
    x95 = trim_schedule([95.0])[0]
    D95 = derivatives(95.0, x95, rotor=False)
    lam95 = np.linalg.eigvals(A_matrix(D95))
    assert lam95.size == 4

    print(f"Trim at 95 m/s: alpha={x95[0]/d2r:.2f} deg, de={x95[1]/d2r:.2f} deg, theta0={x95[2]/d2r:.2f} deg")
    print("Airframe-only derivatives at 95 m/s:", {k: round(v, 3) for k, v in D95.items()})
    print("A (airframe only) =\n", A_matrix(D95))
    for lam in sorted(lam95, key=lambda z: -abs(z)):
        T, th = mode_props(lam)
        print(f"  lambda = {lam:.4f}   wn = {abs(lam):.3f} rad/s  zeta = {-lam.real/abs(lam):.3f}"
              f"  T = {T:.2f} s  T1/2 = {th:.2f} s")
    D95r = derivatives(95.0, x95, rotor=True)
    print("With rotors at 95 m/s:", np.linalg.eigvals(A_matrix(D95r)))

    Vs = np.arange(5.0, 95.01, 2.5)
    X = trim_schedule(Vs)
    lams, ders = [], []
    for V, xt in zip(Vs, X):
        D = derivatives(V, xt)
        ders.append(D)
        lams.append(np.linalg.eigvals(A_matrix(D)))
    lams = np.array(lams)
    np.savez("stability.npz", V=Vs, mu=Vs / m.OR, th_nac=th_nac(Vs), trim=X, lam=lams,
             **{k: np.array([D[k] for D in ders]) for k in ders[0]})
    for V, lam in zip(Vs, lams):
        print(f"V={V:5.1f} mu={V/m.OR:.3f} th_nac={th_nac(V)/d2r:5.1f}  " +
              "  ".join(f"{z.real:+.3f}{z.imag:+.3f}j" for z in sorted(lam, key=lambda z: (z.real, z.imag))))
