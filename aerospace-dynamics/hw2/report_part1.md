# HW2 – Part 1: Trim of the XV-15

Code: `model.py` (aircraft model), `trim.py` (trim solver, writes `trim_map.npz`),
`plot_trim.py`, `plot_fbd.py` (figures). Run `python3 trim.py && python3 plot_trim.py && python3 plot_fbd.py`.

## Modelling choices and conventions

* Body axes: $x$ forward along the fuselage reference axis, $z$ down, origin at the **total** CG.
  Distances of Table 1 are measured aft of the datum. The airframe CG is $z_c=-0.4$ m *above* the axis,
  i.e. 0.4 m below it. The tilt shaft, wing-body neutral point and tail are on the reference axis.
* The nacelle axis makes the angle $\theta_{nac}$ with the fuselage axis. The hub is at $l_{hub}$ and the nacelle CG
  at $l_2$ from the tilt shaft, along that axis. The total CG therefore moves with $\theta_{nac}$:
  $\mathbf r_{cg} = (M_{af}\mathbf r_{af} + 2M_{nac}\mathbf r_{nac})/M_{tot}$, with $M_{af}=5500$ kg.
* Level flight ($\gamma=0$): the pitch attitude is the fuselage angle of attack, $\theta=\alpha$.
  The rotor angle of attack is the angle between $V_\infty$ and the shaft: $\alpha_r=\alpha+\theta_{nac}$.
  This is the `shaft_pitch` of the data file: 0° is the propeller (axial) state and 90° is edgewise flight.
* Rotor coefficients use the helicopter convention: $T = C_T\,\rho A(\Omega R)^2$, $Q=C_Q\,\rho A(\Omega R)^2R$,
  $P=\Omega Q$, with $R=3.8$ m, $\Omega R = 218.9$ m/s. This is consistent with the data: hover at
  $C_T=W/(2\rho A(\Omega R)^2)=0.0125$ needs $\theta_0\approx4.6°$ and 625 kW per rotor.
* $T$ acts along the shaft (outward). $H_x$ lies in the disc plane and is positive "aft/up", as in Fig. 3.
  This is aft in helicopter mode and up in airplane mode, i.e. along the in-plane component of the relative wind.
* For $\alpha_r<0$ (outside the table) we use the axisymmetry of the rotor: $C_T, C_Q$ even and $C_{Hx}$ odd in $\alpha_r$.
  The table is interpolated linearly in $(\theta_0, V, \alpha_r)$. It is linearly extrapolated for $V>100$ m/s,
  i.e. $\mu>0.457$, which is needed to reach $\mu=0.5$.
* Lift and drag of the wing-body and tail are taken perpendicular and parallel to $V_\infty$. The rotation of the tail
  forces by the downwash angle is neglected, and the tail dynamic pressure equals the free-stream one.
  The wing-body moment uses $\bar c = S/b = 1.60$ m.
* Rotor torques cancel (counter-rotating rotors). With $e=0$ the rotor transmits no hub moment.

## Q1 – Free-body diagram

![FBD](fig_fbd.png)

The forces are:
* wing-body lift and drag at the neutral point, plus the pitching moment $\tfrac12\rho V^2S\bar cC_{m_{00}}$;
* stabilator lift and drag at $l_t$, with $\alpha_t=\alpha-\epsilon+\delta_e$;
* drag of the two nacelles at the nacelle CG, along $V_\infty$;
* thrust $2T$ and hub force $2H_x$ at the hubs, with $H_x$ including the cyclic contribution;
* weights of the airframe and of the nacelles at their own CGs.

## Q2 – Hover without cyclic

At $V=0$ the aerodynamic surfaces produce nothing, $C_{Hx}=0$, and without cyclic $\delta_e$ has no effect at all.
The only force besides weight is $2T$ along the shaft, so equilibrium needs:

1. **Force:** the shaft must be vertical, $\alpha+\theta_{nac}=90°$, and $2T=W$.
2. **Moment:** the thrust line must pass through the CG. The nacelle CG is on the shaft axis, so this is equivalent
   to the **airframe CG lying on the shaft axis**:
   $$\tan\theta_{nac} = \frac{-z_c}{\,l_{cg}-l_{nac}\,}\quad(\text{CG below and ahead of the tilt shaft}).$$

The corresponding trim inputs are:
* With the given $l_{cg}=0.16$ m: $\theta_{nac}=180°-\arctan(0.4/0.08)=101.3°$ and $\alpha=-11.3°$ (nose down).
  This nacelle angle is **outside the 0–90° range**. The XV-15 therefore cannot hover at its nominal CG without
  cyclic, which is why the mixing law uses cyclic at low speed.
* If the nacelles are at 90° with a level fuselage ($\alpha=0$), the condition becomes $l_{cg}=l_{nac}=0.24$ m:
  the airframe CG must be directly below the tilt shaft.
* In both cases $C_T = W/(2\rho A(\Omega R)^2) = 0.01253$, which gives $\theta_0 = 4.56°$ ($P/P_{max}=0.54$).
  $\delta_e$ is arbitrary because it is ineffective.

## Q3 – First-order effect of the longitudinal cyclic

For a zero-offset articulated (or gimballed) rotor, the flapping response to cyclic pitch is a pure tilt of the
tip-path plane (feathering–flapping equivalence). The blades respond to the pitch measured relative to the
no-feathering plane. A cyclic $\theta_{1s}$ tilts that plane with respect to the shaft by $\theta_{1s}$, and the
tip-path plane follows it, at every advance ratio:
$$\Delta\beta_{1c} = -\theta_{1s}\quad\text{(hover; first order in forward flight)}.$$
With $e=0$ no hub moment is transmitted, and the rotor force stays (to first order) normal to the tip-path plane.
Tilting a force of magnitude $T$ by the small angle $\theta_{1s}$ gives:
$$\Delta T = T(\cos\theta_{1s}-1) = \mathcal O(\theta_{1s}^2)\approx 0,\qquad
\Delta H_x = T\sin\theta_{1s}\approx T\,\theta_{1s}
\;\;\Rightarrow\;\; \boxed{\Delta C_{Hx} = C_T\,\theta_{1s},\quad \Delta C_T = 0.}$$
The sign is such that $\theta_{1s}<0$ tilts the thrust forward, so the in-plane force points forward/down.
With $k_c<0$, a positive $\delta_e$ gives $\theta_{1s}<0$. The resulting force at the hub, which is above the CG,
gives a nose-down moment, the same sense as the stabilator. Stick and cyclic are therefore consistent.
The cyclic acts on the aircraft only through the moment of $2\Delta H_x$ about the CG, with lever arm ≈ the hub height
above the CG along the shaft. It also adds a small direct force.
$C_Q$ is unchanged to first order.

## Q4 – Non-dimensional trim equations

Forces are scaled by $\rho A(\Omega R)^2$ and moments by $\rho A(\Omega R)^2R$. We write $\hat{\mathbf r}=\mathbf r/R$,
$C_W = W/(\rho A(\Omega R)^2)=0.02506$, and $\hat q=\tfrac12\mu^2$. The three unknowns are $(\alpha,\delta_e,\theta_0)$
for given $(\mu,\theta_{nac})$:

$$
\begin{aligned}
C_X &= 2\left[C_T\cos\theta_{nac} - C_H\sin\theta_{nac}\right]
 + \hat q\Big[\tfrac{S}{A}(C_{L_{wb}}\sin\alpha - C_{D_{wb}}\cos\alpha) + \tfrac{S_t}{A}(C_{L_t}\sin\alpha - C_{D_t}\cos\alpha) - 2\tfrac{S_n}{A}C_{D_n}\cos\alpha\Big] - C_W\sin\alpha = 0\\
-C_Z &= 2\left[C_T\sin\theta_{nac} + C_H\cos\theta_{nac}\right]
 + \hat q\Big[\tfrac{S}{A}(C_{L_{wb}}\cos\alpha + C_{D_{wb}}\sin\alpha) + \tfrac{S_t}{A}(C_{L_t}\cos\alpha + C_{D_t}\sin\alpha) + 2\tfrac{S_n}{A}C_{D_n}\sin\alpha\Big] - C_W\cos\alpha = 0\\
C_M &= \sum_i \left(\hat z_i\, C_{X,i} - \hat x_i\, C_{Z,i}\right) + \hat q\,\tfrac{S\bar c}{AR}\,C_{m_{00}} = 0
\end{aligned}
$$

The closure relations are:
* $C_H = C_{Hx}(\theta_0,\mu,\alpha_r) + C_T\,\theta_{1s}$
* $\theta_{1s} = k_c\max(0,1-\mu\Omega R/V_c)\,\delta_e$
* $C_T = C_T(\theta_0,\mu,\alpha_r)$
* $\alpha_r=\alpha+\theta_{nac}$
* $\alpha_t = \alpha - \epsilon_0 - \tfrac{d\epsilon}{d\alpha}\alpha + \delta_e$
* $C_{D_n}$ evaluated at $\alpha_n=\alpha_r$

The sum in $C_M$ runs over the wing-body force (at $l_{wb}$), the tail force (at $l_t$), the nacelle drag (at the
nacelle CG) and the rotor force (at the hub). All positions are measured from the $\theta_{nac}$-dependent total CG.
The constraints are $-20°\le\delta_e\le10°$ and $0\le\theta_0\le28°$ (data range).

## Q5 – Trim maps

The system is solved with `scipy.optimize.least_squares` (box-bounded), with continuation in $\mu$ and $\theta_{nac}$
and several restarts. A point counts as trimmed when all residuals are below $10^{-4}C_W$.
The grid is $0\le\mu\le0.5$ (26 values) × $0\le\theta_{nac}\le90°$ (37 values).
The fuselage attitude is limited to $|\alpha|\le30°$, and $|\alpha_r|\le95°$ (data range).

![trim](fig_trim_variables.png)

**Trim envelope.** The hatched regions cannot be trimmed. There are two of them, and they shape a diagonal
**conversion corridor**:

| $\theta_{nac}$ | 0° | 20° | 40° | 60° | 80° | 90° |
|---|---|---|---|---|---|---|
| trimmable $\mu$ | 0.32–0.50 | 0.30–0.50 | 0.16–0.50 | 0–0.42 | 0–0.22 | 0–0.18 |

* **Lower-left (low speed, nacelles forward).** The rotor thrust is mostly horizontal and the wing cannot carry the
  weight. Airplane mode needs $\mu\ge0.32$ ($V\approx70$ m/s), close to the wing-body stall speed
  $\sqrt{2W/(\rho S C_{L_{max}})}\approx 76$ m/s, lowered slightly by the thrust component. Before this boundary the
  fuselage has to pitch up to the 30° attitude limit and the wing stalls ($\alpha_{wb}>18°$).
  In hover the nacelles can be anywhere between ≈55° and 90°: the fuselage pitches up to keep the thrust vertical
  ($\alpha\approx90°-\theta_{nac}$).
* **Upper-right (high speed, nacelles up).** The rotor flies edgewise. To get a propulsive force the whole aircraft
  must pitch nose-down ($\alpha<0$). At the same time the large rotor force on a hub high above the CG, and the
  growing $H_x$, require ever more nose-down stabilator. Trim is lost when $\delta_e$ saturates at $+10°$.
  Helicopter mode is limited to $\mu\approx0.18$ ($V\approx40$ m/s).
* **Small hole** ($\mu\approx0.21$, $\theta_{nac}\approx62°$). At this point the wing already carries most of the weight
  and the rotor would need $\theta_0<0$, which is outside the data. This is a data limit, not a physical one.

**Trim variables.**
* **$\alpha$.** It grows as the nacelles are lowered at low speed, because the fuselage must pitch the shaft back
  to vertical. It falls toward small values (2–8°) at high speed, where the wing carries the weight.
* **$\delta_e$.** It is close to zero in hover, where only the cyclic part matters. It is strongly negative (up to
  −19°, nose-up) along the low-speed edge of the corridor, where the wing is near stall. It turns positive
  (nose-down) at high speed with the nacelles up.
* **$\theta_{1s}$.** It is non-zero only for $V<V_c=50$ m/s ($\mu<0.23$), as required by the mixing law.
* **$\theta_0$.** It is about 4.5° in hover and drops to ≈0–2° around $\mu\approx0.15$–0.25 with $\theta_{nac}\approx50$–70°.
  There the wing unloads the rotor, which also benefits from the translational lift of edgewise flight. In airplane
  mode it then rises steeply (to 20–27° at $\mu=0.5$, $\theta_{nac}=0$), as in a propeller, where the blade pitch must
  follow the inflow $V/\Omega r$.

The continuity of the trim solution across the corridor shows that a quasi-static conversion is
possible: at every $\mu$ there is a range of trimmable $\theta_{nac}$.

## Q6 – Power required / available

![power](fig_power_ratio.png)
![minpower](fig_min_power.png)

$P_{req}$ is the power per rotor, $\Omega Q$, compared with $P_{max}=1160$ kW per engine.
The cyclic does not change $C_Q$ to first order.

* Over the whole trimmable domain, $0.19\le P_{req}/P_{max}\le 0.68$. The aircraft is **never power-limited** in level
  flight at MTOW: the envelope is set by aerodynamics and control (stall, stabilator saturation), not by power.
* The power is highest in hover (0.54) and in edgewise flight at high speed with the nacelles up (up to 0.68).
  It is lowest (≈0.19) around $\mu\approx0.3$ ($V\approx65$ m/s) with $\theta_{nac}\approx30$–40°, where the wing
  carries most of the weight and the rotors act as efficient propellers (the bucket of the power curve).
* **Minimum-power schedule.** The nacelles are at ≈70° for $\mu\le0.1$ and ≈75–55° for $\mu=0.15$–0.25. They are at
  ≈30–40° for $\mu=0.28$–0.4 and close to airplane mode beyond. The valley is very flat in $\theta_{nac}$, so the
  optimal angle jumps between neighbouring grid values. The power, however, varies smoothly from 0.54 to 0.19.

**Can the aircraft safely fly the slow transition at minimum power?** On power alone, yes: there is a margin of at
least ≈46% at every speed. Following the minimum-power schedule exactly is not advisable, though:

* Between $\mu\approx0.2$ and 0.3 the optimum lies right next to the lower trim boundary. There the fuselage is at
  $\alpha\approx11$–16° (wing in the saturated part of the polar, $C_{L_{max}}$ at 18°), and the stabilator is already at −5 to −9°.
* A gust, or a small speed loss, would then push the aircraft out of the trim envelope (wing stall), with little
  stabilator authority left to recover.

Because the power valley is flat, flying with the nacelles 10–15° higher than the optimum costs only a few percent
of power. In exchange it keeps the wing well below stall and leaves control margin. A slow conversion
along such a schedule is safe.

**Limits of the analysis.** The following are not included:
* rotor/wing interaction: the download in hover adds about 10% power, and the slipstream over the wing would delay
  stall;
* second-order cyclic effects (θ1s reaches ~8° here);
* uncertainty of the table extrapolation for $\mu>0.457$.
