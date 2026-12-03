# HW2 Part 2 — Detailed work log

This is a step-by-step account of how Part 2 was solved. The final write-up is Section 2 of `report.tex` /
`report.pdf`; this file explains how it was obtained. Run it with:

```
python3 stability.py && python3 plot_stability.py
```

This takes about 8 s and writes `stability.npz` and three figures.

---

## Step 1 — Reading Part 2

The questions to answer:

* **Q1:** justify the longitudinal/lateral decoupling.
* **Q2:** compute the eigenvalues of A at 95 m/s *without* the rotor contributions.
* **Q3:** give analytic $X_u, X_w, Z_u, Z_w, M_u, M_w$ of the rotors, in terms of the thrust and hub-force
  derivatives.
* **Q4:** give first-order analytic $X_q, Z_q, M_q$ of the rotors, with $T_q\approx0$.
* **Q5:** compute the eigenvalues for 5–95 m/s, with T and T½ versus μ, and characterize the modes.

The constraint used throughout is the nacelle schedule $\theta_{nac}(V)=\frac{\pi}{2}\frac{V_{out}-V}{V_{out}-V_{in}}$,
clipped to [0, π/2], with $V_{in}=35$ m/s and $V_{out}=90$ m/s.

---

## Step 2 — One change to the model

Q2 needs the A matrix with the rotor contributions removed. `model.loads` now also returns the rotor-only loads
`Xr, Zr, Mr` (force $2F_{ref}(C_T\mathbf s + C_H\mathbf h)$ and its moment about the CG).

* This is one added line; nothing else in Part 1 changes.
* The Part 1 trim results are unaffected, because `trim.py` only reads `X, Z, M, P`.

---

## Step 3 — Trim along the schedule

* `stability.trim_schedule(Vs)`: for each speed, solve the Part 1 trim with $\theta_{nac}$ fixed by the schedule.
  The previous speed's solution is used as the first guess.
* An `assert` stops the run if any point of the schedule is untrimmable. None is: the schedule stays inside the
  Part 1 envelope everywhere from 5 to 95 m/s. Cross-check with the Part 1 map:
  * V = 45 m/s is μ = 0.21 with θ = 74°, inside the band (the 80° column is trimmable up to μ = 0.22);
  * the hole at θ ≈ 62° occurs at a different speed.
* Trim at 95 m/s: α = 7.21°, δe = −4.09°, θ0 = 21.95°.

---

## Step 4 — Linearised equations (choice of form)

* **Axes.** Body axes with the trim velocity $(u_0,w_0)=V(\cos\alpha_0,\sin\alpha_0)$, so $w_0\neq0$ terms appear.
  Body axes were chosen because the loads are already computed in body axes, so no axis transformation of the
  derivatives is needed.
* **Equations.**
  * $m\dot u = X_u u + X_w w + (X_q - m w_0) q - mg\cos\theta_0\,\theta$
  * $(m - Z_{\dot w})\dot w = Z_u u + Z_w w + (Z_q + m u_0) q - mg\sin\theta_0\,\theta$
  * $I_{yy}\dot q - M_{\dot w}\dot w = M_u u + M_w w + M_q q$
  * $\dot\theta = q$

  The code solves this as the mass-matrix system $E\dot x = Kx$, $A = E^{-1}K$ (`A_matrix`).
* **Inertia.** $I_{yy}$ is interpolated linearly in $\theta_{nac}$, as the statement asks. It was already returned
  by `model.geometry`.
* **Downwash lag.** $Z_{\dot w}, M_{\dot w}$ are added because they are part of the standard airplane system.
  * With a lag $l_t/V$, the downwash at the tail is $\epsilon(t-l_t/V)$, so $\Delta\alpha_t = +\frac{d\epsilon}{d\alpha}\frac{l_t}{V}\dot\alpha$.
  * This gives $Z_{\dot w} = -\tfrac12\rho S_t a_t \frac{d\epsilon}{d\alpha} l_t$ and $M_{\dot w} = l_t Z_{\dot w} < 0$.
  * I first wrote the opposite sign. It was caught by checking against the textbook result $C_{m_{\dot\alpha}}<0$
    and corrected before any run.
  * $a_t$ is the local slope of the nonlinear tail polar at the trim $\alpha_t$.
* **Controls.** Frozen (stick-fixed): $\delta_e$, $\theta_0$ and $\theta_{nac}$ are constant. The mixing law
  $\theta_{1s}(V)$ still varies with $u$, because it is part of the flight-control law at fixed stick.

---

## Step 5 — Derivatives

* **$u$, $w$ and airframe $q$.** Central finite differences of `model.loads`, with steps of 0.5 m/s for $u$ and
  $w$ and 0.02 rad/s for $q$. In `loads`, $q$ only enters through the tail term $q l_t/V$.
* **Airframe-only (Q2).** The same differences, applied to $X-X_r$, $Z-Z_r$, $M-M_r$. No rotor $q$ term is added.
* **Rotor $q$ (Q4).** Analytic flapping lag, added to the finite-difference $q$ derivatives.

---

## Step 6 — Q2: airframe-only A at 95 m/s

Results:

| mode | λ | ωn | ζ | T | T½ |
|---|---|---|---|---|---|
| short period | −2.023 ± 5.735i | 6.08 | 0.333 | 1.10 s | 0.34 s |
| phugoid | −0.0098 ± 0.1251i | 0.125 | 0.078 | 50.2 s | 71 s |

Sanity checks:
* The phugoid period of 50 s is close to Lanchester's estimate π√2·V/g = 43 s.
* The short period is well damped, with $M_w < 0$, so the airframe is statically stable.

This is a conventional airplane.

With the rotors included at the same speed, the short period becomes −2.10 ± 5.30i and the phugoid **splits
into two real roots**, −0.222 and −0.105. The cause was investigated in Step 7.

---

## Step 7 — Q3: analytic rotor $u$, $w$ derivatives, and their verification

**Derivation.** The rotor force is $2(T\mathbf s + H\mathbf h)$ at the hub. At frozen controls, $T$ and $H$
depend on $V$ and $\alpha_r = \theta_{nac}+\alpha$. Applying the chain rule with
$\partial V/\partial u = \cos\alpha_0$, $\partial V/\partial w = \sin\alpha_0$,
$\partial\alpha/\partial u = -\sin\alpha_0/V$, $\partial\alpha/\partial w = \cos\alpha_0/V$ gives $T_u, T_w, H_u, H_w$:

* $X^r = 2(T\cos\theta_{nac} - H\sin\theta_{nac})$
* $Z^r = -2(T\sin\theta_{nac} + H\cos\theta_{nac})$
* $M^r = z_h X^r - x_h Z^r$

$H$ includes $T\theta_{1s}(V)$, so $H_V$ also contains the mixing-law term $-Tk_c\delta_e/V_c$ below 50 m/s.

**Verification.** I evaluated the formula numerically, with $T_V$ and $T_\alpha$ from the table, and compared it
with direct finite differences of `Xr, Zr, Mr` at V = 20, 60 and 95 m/s. All six derivatives agree to within 0.1 N.

**Physical findings:**
* Helicopter mode: $M_u^r = +765$ at 20 m/s. This is the rotor speed instability (the disc flaps back with speed,
  at a hub above the CG).
* Airplane mode: $X_u^r = -2154$ against $-117$ for the airframe, because the fixed-collective propeller thrust
  falls with speed. This is what kills the phugoid oscillation.
* Airplane mode: $M_w^r = +1007$, destabilizing. The propeller normal force acts ahead of the CG.

---

## Step 8 — Q4: rotor $q$ derivatives

* **Gimballed rotor, $e = 0$.** There is no hub moment, and the force follows the tip-path plane.
* **Pitch-rate response.** The response of a zero-offset rotor to a pitch rate is a longitudinal lag of the disc
  behind the shaft, $\Delta\beta_{1c} = -16q/(\gamma\Omega)$. The Lock number γ = 3.83 is given in Table 1, and
  this is the only place it is used. The lateral (gyroscopic) term cancels between the counter-rotating rotors.
* **Sign.** For $q>0$ the shaft rotates towards $+\mathbf h$ (checked: at θnac = 0, nose-up turns the forward
  shaft upward, which is $\mathbf h$). The lagging disc therefore tilts the force towards $-\mathbf h$. This
  matches the cyclic result of Part 1 with $\theta_{1s} = -16q/(\gamma\Omega)$, which gives
  $\Delta H = -16Tq/(\gamma\Omega)$ and $\Delta T = 0$.
* **Result.** With $k = 32T/(\gamma\Omega)$:
  $X_q^r = k\sin\theta_{nac}$, $Z_q^r = k\cos\theta_{nac}$, $M_q^r = k(z_h\sin\theta_{nac} - x_h\cos\theta_{nac})$.
* **Check.**
  * $16/(\gamma\Omega) = 0.073$ s.
  * In hover, $k\approx4840$ N·s and $M_q^r \approx -12\,400$ N·m·s. This is damping, because the hub is
    2.57 m above the CG.
  * In the run, the total $M_q$ at 5 m/s is −15 000 (rotor plus a little tail), and $X_q$ is about 4850. Both are
    consistent.
* **Neglected.** The kinematic hub velocity $q\times r_{hub}$, which would change $T$. This is consistent with
  "$T_q$ negligible".

---

## Step 9 — Q5: sweep 5–95 m/s

* 37 speeds, every 2.5 m/s (μ = 0.023–0.434). The eigenvalues are printed and saved in `stability.npz`, together
  with the trims and all derivatives.
* **Mode identification.** I printed the eigenvectors at V = 5, 30, 60 and 95 m/s, normalized on Δθ.

| V | λ | dominant components | mode |
|---|---|---|---|
| 5 | −1.049 | u, θ, q | pitch–surge subsidence |
| 5 | −0.224 | w (≈ $Z_w/m$) | heave subsidence |
| 5 | +0.118 ± 0.534i | u, θ | unstable hover oscillation |
| 30–95 | fast pair | w, q | short period |
| 30–60 | slow pair | u, θ | phugoid |
| 95 | two real slow roots | u | speed subsidences |

* **Grouping rule** (used for the plots): the two eigenvalues with the most negative real part form the "fast"
  mode, the other two the "slow" mode. I checked that this matches the eigenvector identification at the speeds
  above.
* **Key numbers.** They were read from the printed table and are all in the report's Table 3. Every period or
  half-time quoted in the text was recomputed from the printed λ.
  * The hover oscillation is unstable: T = 11.8 s, doubling time T₂ = 5.9 s. It becomes stable between 12.5 and
    15 m/s.
  * The subsidences merge into the short period at about 15 m/s. Its period falls from 8.7 s at 20 m/s to 1.2 s
    at 95 m/s.
  * The slow mode is least damped at 47–50 m/s: λ = −0.020 ± 0.137i, T = 46 s, T½ = 35 s.
  * The slow mode becomes non-oscillatory at about 80 m/s.

---

## Step 10 — Figures (`plot_stability.py`)

* `fig_root_locus.png`: eigenvalues in the complex plane coloured by V, with a zoom on the slow mode.
* `fig_mode_props.png`: T and T½ versus μ (log scale, with a V axis on top). Open circles show the doubling time
  of unstable roots.
* `fig_derivatives.png`: all nine derivatives versus V.

All three were inspected visually. The small kinks in $X_w$ and $Z_w$ come from the linearly interpolated rotor
table; this is noted as a limitation in the report.

---

## Step 11 — LaTeX

* Section 2 is added to `report.tex`:
  * the schedule and the linearised system;
  * Q1 (symmetry and counter-rotation argument);
  * Q2 (derivatives, A matrix, mode table);
  * Q3 and Q4 (boxed derivations and physical interpretation);
  * Q5 (3 figures, a table of eigenvalues at selected speeds, and a discussion by speed regime), followed by a
    summary and limitations.
* **Self-review against the numbers.** Three statements were corrected before committing:
  * "the tail starts to provide $M_w$, $M_q$" became a hedged statement (not isolated numerically);
  * "rotor $X_u$ least negative" became "total $X_u$" (what the plot shows);
  * hub "2.16 m" ahead of the CG became "about 2.2 m" (2.16 is measured from the tilt shaft, not the CG).
* The document compiles without errors or overfull boxes (13 pages).

---

## Assumptions to double-check against your course notes

1. The A-matrix form: body axes with $w_0$ terms and downwash-lag $Z_{\dot w}, M_{\dot w}$. The course version may
   use stability axes and/or drop $Z_{\dot w}$; the eigenvalues barely change.
2. Stick-fixed analysis with the collective frozen. The real XV-15 governs rotor RPM with the collective, which
   would weaken the propeller $X_u$ and the phugoid damping.
3. Quasi-static flapping lag $16q/(\gamma\Omega)$ for every rotor angle of attack. This is derived for hover and
   axial flow, and is first-order in forward flight.
4. The kinematic hub velocity due to $q$ is neglected.
5. In Q2, "neglecting the rotors" means removing them from the derivatives only. The trim still needs their
   thrust.

## Not done / not verified

* Part 3 (bonus time responses) is not done yet.
* There is no sensitivity study on the finite-difference step or the interpolation method.
* The modes were identified from eigenvectors at 4 speeds only; the grouping rule is assumed in between.
