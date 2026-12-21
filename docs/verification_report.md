# Verification Notes: Hypersonic Waverider Inverse Design and 3D Euler CFD

---

## 1. Governing Equations and Analytical Verification (`src/waverider_aerodynamics.py`)

### 1.1 Atmosphere and Generating Shock Flowfields

At geometric altitude $H = 25\thinspace 000\ \mathrm{m}$, the USSA 1976 geopotential transform $h = r _ 0 H / (r _ 0 + H)$ ($r _ 0 = 6\thinspace 356\thinspace 766\ \mathrm{m}$, $g _ 0 = 9.80665\ \mathrm{m/s^2}$) lies in the lower stratospheric lapse layer ($20\ \mathrm{km} < h \le 32\ \mathrm{km}$, $\mathrm{d}T/\mathrm{d}h = +1.0\ \mathrm{K/km}$), yielding $T _ \infty = 221.552\ \mathrm{K}$, $p _ \infty = 2549.22\ \mathrm{Pa}$, $\rho _ \infty = 0.0400913\ \mathrm{kg/m^3}$, $a _ \infty = 298.362\ \mathrm{m/s}$, $V _ \infty = 1491.81\ \mathrm{m/s}$, dynamic pressure $q _ \infty = \frac{1}{2}\rho _ \infty V _ \infty^2 = 44\thinspace 611.4\ \mathrm{Pa}$, Sutherland viscosity $\mu _ \infty = 1.44836 \times 10^{-5}\ \mathrm{Pa\cdot s}$, and length Reynolds number $Re _ L = \rho _ \infty V _ \infty L / \mu _ \infty = 1.23882 \times 10^8$ for $L = 30.0\ \mathrm{m}$.

Both vehicles are generated at $M _ \infty = 5.0$ and $\alpha = 0^\circ$ from an attached weak shock of wave angle $\beta _ {\mathrm{des}} = 14.0^\circ$, which exceeds the freestream Mach angle $\mu _ \infty = \arcsin(1/M _ \infty) = 11.5370^\circ$ and remains well below planar shock detachment ($\theta _ {\max} = 41.1177^\circ$ at $\beta = 66.5843^\circ$):

- **Planar wedge generating field:** Normal Mach number $M _ {n,1} = M _ \infty\sin\beta _ {\mathrm{des}} = 1.2096$ gives deflection angle $\theta _ w = 3.5987^\circ$, downstream Mach number $M _ 2 = 4.6319$, static ratios $p _ 2/p _ \infty = 1.54035$, $T _ 2/T _ \infty = 1.13402$, $\rho _ 2/\rho _ \infty = 1.35830$, total-pressure recovery $p _ {02}/p _ {01} = 0.991843$, and pressure coefficient:

$$C_{p,2} = \frac{2}{\gamma M_\infty^2}\left(\frac{p_2}{p_\infty} - 1\right) = 0.030877$$

- **Conical Taylor-Maccoll generating field:** Starting from the oblique-shock jump at $\theta = \beta _ {\mathrm{des}}$ with velocity components normalized by the maximum adiabatic speed $V _ {\max} = \sqrt{2 c _ p T _ 0}$:

$$\bar{V}_2 = \left(1 + \frac{2}{(\gamma - 1)M_2^2}\right)^{-1/2}, \qquad V_r(\beta) = \bar{V}_2\cos(\beta - \theta_w), \qquad V_\theta(\beta) = -\bar{V}_2\sin(\beta - \theta_w)$$

fourth-order Runge-Kutta integration with $\Delta\theta = -0.005^\circ$ (step-halving discrepancy $< 10^{-5}\ \mathrm{deg}$ against $\Delta\theta = -0.0025^\circ$) reaches $V _ \theta(\theta _ c) = 0$ at semi-vertex angle $\theta _ c = 7.8826^\circ$, where $M _ c = 4.4771$, $p _ c/p _ \infty = 1.86592$, and $T _ c/T _ \infty = 1.19788$ (`data/taylor_maccoll_profile.csv`). Streamline tracing across the conical shock layer achieves a maximum base-plane step-halving position error $|\Delta\mathbf{r} _ {\mathrm{end}}| _ {\max} = 1.14 \times 10^{-6}\ \mathrm{m}$.

---

## 2. Geometry, Base-Pressure Sensitivity, and Viscous Drag

### 2.1 Closed-Form Power-Law Integrals vs. 3D Cone-Derived Stream Surface

With upper-surface plane offset $d/R _ s = 0.62$ on a virtual cone of length $L _ {\mathrm{cone}} = L / (1 - d/R _ s) = 78.9474\ \mathrm{m}$ and base shock radius $R _ s = L _ {\mathrm{cone}}\tan\beta _ {\mathrm{des}} = 19.6838\ \mathrm{m}$, the plane offset $d = 12.2039\ \mathrm{m}$ strictly exceeds the solid generating-cone radius $R _ c = L _ {\mathrm{cone}}\tan\theta _ c = 10.9304\ \mathrm{m}$, guaranteeing that all traced lower-surface streamlines lie entirely inside the shock layer outside the generating cone. The resulting full span is:

$$W = 2b = 2R_s\sqrt{1 - \left(\frac{d}{R_s}\right)^2} = 30.8879\ \mathrm{m}$$

Matching $\left(L, b\right)$ on the power-law leading-edge projection $x _ {\mathrm{LE}}(z) = L(|z|/b)^n$ with freestream upper surface $y _ u(x, z) = -x _ {\mathrm{LE}}(z)\tan\beta _ {\mathrm{des}}$ and planar compression surface $y _ l(x, z) = y _ u(x, z) - [x - x _ {\mathrm{LE}}(z)]\tan\theta _ w$ yields exact integrals:

$$S_p(n) = \frac{2n}{n + 1}\,bL, \qquad A_b(n) = S_p(n)\tan\theta_w, \qquad V(n) = \frac{2n^2}{(n + 1)(2n + 1)}\,bL^2\tan\theta_w$$

For $n = 0.50$, the closed-form volume $V = 145.694\ \mathrm{m}^3$ agrees with the watertight 3D CAD surface-triangulation volume ($145.708\ \mathrm{m}^3$) within $0.010\\%$.

| Vehicle | Base Assumption | $C _ L$ | $C _ {D,w}$ | $C _ {D,f,\mathrm{lam}}$ | $C _ {D,f,\mathrm{turb}}$ | $\left(L/D\right) _ {\mathrm{inv}}$ | $\left(L/D\right) _ {\mathrm{lam}}$ | $\left(L/D\right) _ {\mathrm{turb}}$ | $S _ p$ ($\mathrm{m}^2$) | $V$ ($\mathrm{m}^3$) | $\eta$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Power-law ($n = 0.50$) | $p _ b = p _ \infty$ | $0.030879$ | $0.001942$ | $0.000397$ | $0.002521$ | $15.9004$ | $13.1951$ | $6.8997$ | $308.88$ | $145.69$ | $0.0896$ |
| Power-law ($n = 0.50$) | $p _ b = 0$ (vacuum) | $0.030879$ | $0.005536$ | $0.000397$ | $0.002521$ | $5.5780$ | $5.2024$ | $3.8219$ | $308.88$ | $145.69$ | $0.0896$ |
| Cone-derived ($d/R _ s = 0.62$) | $p _ b = p _ \infty$ | $0.038818$ | $0.003109$ | $0.000253$ | $0.001915$ | $12.4839$ | $11.5431$ | $7.7099$ | $587.70$ | $521.70$ | $0.1103$ |
| Cone-derived ($d/R _ s = 0.62$) | $p _ b = 0$ (vacuum) | $0.038818$ | $0.007617$ | $0.000253$ | $0.001915$ | $5.0964$ | $4.9316$ | $4.0640$ | $587.70$ | $521.70$ | $0.1103$ |

---

## 3. Three-Dimensional ANSYS Fluent 2024 R1 Euler Verification (`data/mach5_cfd_endpoints.csv`)

### 3.1 Solver Setup and Stopping Criteria

All three-dimensional CFD cases solve the steady compressible Euler equations on half-body unstructured tetrahedral meshes (`symmetry` at $z = 0$, slip `wall` on upper/lower waverider surfaces excluding the blunt base plane so $p _ b = p _ \infty$ is evaluated consistently, `pressure-far-field` on inflow/outer boundaries, and supersonic `pressure-outlet` downstream):

- **Discretization:** Implicit density-based formulation, calorically perfect air ($\gamma = 1.4$, $M _ w = 28.966\ \mathrm{kg/kmol}$), AUSM flux-vector splitting, Green-Gauss node-based gradient reconstruction, and second-order upwind flow discretization with Courant number ramped to $\mathrm{CFL} = 5.0$ ($\mathrm{CFL} = 1.0$ during the cone-derived `Fine` diagnostic continuation).
- **Convergence metrics:** Solver journals specify a five-equation scaled-residual threshold $R _ {\max} = \max(R _ {\mathrm{cont}}, R _ {v _ x}, R _ {v _ y}, R _ {v _ z}, R _ E) \le 10^{-6}$, supplemented by relative mass-flux imbalance $|\dot{m} _ {\mathrm{net}}|/\dot{m} _ {\mathrm{in}}$ and the 100-iteration peak-to-peak $\left(L/D\right) _ {\mathrm{inv}}$ fluctuation band.

![Compiled LaTeX table of 3D Euler grid-refinement and residual verification](../figures/table1_cfd_grid_verification.png)

*(See `figures/table1_cfd_grid_verification.png` and `scripts/verify_cfd_endpoints.py` for full endpoint verification.)*

### 3.2 Grid Refinement and Leading-Edge Sliver Diagnostics

1. **Power-law mesh sequence (`Coarse` $\to$ `Medium` $\to$ `Fine` $\to$ `r4`):**
   - `Coarse` ($29\thinspace 540$ cells, continued from iteration $700$ to $836$), `Medium` ($67\thinspace 688$ cells, iteration $673$), and `Fine` ($158\thinspace 413$ cells, continued from iteration $700$ to $1237$) converge all five scaled residuals below $10^{-6}$ with $|\dot{m} _ {\mathrm{net}}|/\dot{m} _ {\mathrm{in}} \le 2.17 \times 10^{-8}\\%$.
   - Continuing the fourth grid `r4` ($258\thinspace 448$ cells) from iteration $700$ ($R _ {\max} = 1.32 \times 10^{-2}$) to iteration $3200$ reduces $R _ {\max}$ by over two orders of magnitude to $3.12 \times 10^{-5}$ ($|\dot{m} _ {\mathrm{net}}|/\dot{m} _ {\mathrm{in}} = 2.52 \times 10^{-10}\\%$, trailing 100-iteration $\left(L/D\right) _ {\mathrm{inv}}$ variation $4.80 \times 10^{-13}\\%$), while $C _ L$ shifts by only $0.0004\\%$ relative to iteration $700$ and by $\delta C _ L = +0.120\\%$ relative to `Fine`.
   - Across all four grids, $\left(L/D\right) _ {\mathrm{inv}} \in [15.9000, 15.9013]$ matches $\cot\theta _ w = 15.9004$ within $0.006\\%$. Because the signed differences $\Delta _ {21} = C _ {L,\mathrm{Medium}} - C _ {L,\mathrm{Coarse}} = +1.60 \times 10^{-5}$ and $\Delta _ {32} = C _ {L,\mathrm{Fine}} - C _ {L,\mathrm{Medium}} = +7.81 \times 10^{-5}$ yield ratio $\Delta _ {32}/\Delta _ {21} = 4.89 > 1$, Roache's asymptotic Grid Convergence Index (GCI) is not applicable on `(Coarse, Medium, Fine)`, whereas `(Medium, Fine, r4)` exhibits monotonic decay ($\Delta _ {43}/\Delta _ {32} = 0.475 < 1$).

2. **Cone-derived mesh sequence and uniform $\phi$ diagnostic:**
   - `Coarse` ($32\thinspace 196$ cells, iteration $234$) and `Medium` ($74\thinspace 726$ cells, iteration $243$) reach $R _ {\max} \le 9.76 \times 10^{-7}$ with $\delta C _ L = -0.053\\%$, $\delta C _ D = -0.189\\%$, and $\left(L/D\right) _ {\mathrm{inv}} = 12.4334$ ($-0.40\\%$ from exact Taylor-Maccoll $12.4839$).
   - Refining the structured surface triangulation along the zero-thickness 3D intersection of the upper plane and curved stream surface (`Fine` $178\thinspace 956$ cells and `r4` $317\thinspace 579$ cells) creates degenerate sliver tetrahedra ($\mathrm{OQ} _ {\min} = 0.00$, $\mathrm{AR} _ {\max} = 5.41 \times 10^6$ on `Fine` and $3.55 \times 10^7$ on `r4`), causing high-frequency residual limit cycles ($R _ {\max} = 7.51 \times 10^{-1}$ at $\mathrm{CFL} = 1.0$, iteration $1900$ on `Fine`; $R _ {\max} = 3.29 \times 10^{-1}$ on `r4`) despite global force stabilization within $0.03\\%$ of $\left(L/D\right) _ {\mathrm{inv}} = 12.484$.
   - Replacing wingtip-clustered azimuthal spacing ($\phi^{1.5}$) with uniform azimuthal spacing (`uniform`, $\phi^{1.0}$, $305\thinspace 870$ cells) increases minimum surface triangle area by $48\times$ and lowers $R _ {\max}$ by $3.4\times$ to $9.53 \times 10^{-2}$, confirming tip-clustering amplification while showing that complete residual convergence below $10^{-6}$ on finer cone-derived grids requires explicit finite leading-edge radius blunting ($r _ {\mathrm{LE}} \sim 1\text{--}5\ \mathrm{mm}$). Consequently, `Medium` is retained as the highest verified grid level where both configurations satisfy $R _ {\max} \le 10^{-6}$, and formal grid independence is not claimed for the cone-derived family.

---

## 4. Off-Design Mach Sweep ($M _ \infty \in [4.0, 6.0]$) and Bias Calibration (`data/offdesign_mach_sweep.csv`)

Evaluating local planar tangent-wedge theory on the 3D cone-derived lower surface at the design point $M _ \infty = 5.0$ yields $C _ {L,\mathrm{TW}}(5) = 0.042639$ versus exact conical integration $C _ {L,\mathrm{TM}}(5) = 0.038818$ ($+9.84\\%$ overprediction) because planar two-dimensional shock relations omit axisymmetric three-dimensional pressure relief, whereas local tangent-cone theory underpredicts lift ($C _ {L,\mathrm{TC}}(5) = 0.021002$, $-45.90\\%$) because downstream stream-surface inclination angles are much shallower than the generating cone $\theta _ c$. Anchoring the off-design strip model with the multiplicative design-point relief factors:

$$\kappa_L = \frac{C_{L,\mathrm{TM}}(5)}{C_{L,\mathrm{TW}}(5)} = 0.91038, \qquad \kappa_D = \frac{C_{D,w,\mathrm{TM}}(5)}{C_{D,w,\mathrm{TW}}(5)} = 0.90298$$

tracks `Medium`-grid 3D Euler CFD across $M _ \infty \in \lbrace 4.0, 5.0, 6.0 \rbrace$ (all off-design Fluent runs converged to $R _ {\max} \le 9.8 \times 10^{-7}$) within $0.75\\%$ in $C _ L$ and $0.96\\%$ in $\left(L/D\right) _ {\mathrm{inv}}$:

| Configuration | $M _ \infty$ | $C _ {L,\mathrm{raw}}$ | $C _ {L,\mathrm{cal}}$ | $C _ {L,\mathrm{CFD}}$ (`Medium`) | $\left(L/D\right) _ {\mathrm{inv,cal}}$ | $\left(L/D\right) _ {\mathrm{CFD}}$ (`Medium`) | $\left(L/D\right) _ {\mathrm{turb}}$ | Küchemann Bound |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Power-law ($n = 0.50$) | $4.0$ | $0.037637$ | $0.037637$ | $0.038094$ | $15.9004$ | $15.9027$ | $7.4479$ | $7.0000$ |
| Power-law ($n = 0.50$) | $5.0$ | $0.030879$ | $0.030879$ | $0.030794$ | $15.9004$ | $15.9000$ | $6.8997$ | $6.4000$ |
| Power-law ($n = 0.50$) | $6.0$ | $0.026532$ | $0.026532$ | $0.026055$ | $15.9004$ | $15.8997$ | $6.5340$ | $6.0000$ |
| Cone-derived ($d/R _ s = 0.62$) | $4.0$ | $0.051379$ | $0.046774$ | $0.046975$ | $12.4943$ | $12.5619$ | $8.2999$ | $7.0000$ |
| Cone-derived ($d/R _ s = 0.62$) | $5.0$ | $0.042639$ | $0.038818$ | $0.039108$ | $12.4839$ | $12.4334$ | $7.9018^{\mathrm{a}}$ | $6.4000$ |
| Cone-derived ($d/R _ s = 0.62$) | $6.0$ | $0.037051$ | $0.033730$ | $0.033979$ | $12.4738$ | $12.3575$ | $7.6209$ | $6.0000$ |

<sup>a</sup>Off-design uncalibrated tangent-wedge + Eckert turbulent reference-temperature curve gives $7.9018$ at $M _ \infty = 5.0$, whereas exact Taylor-Maccoll pressure + Eckert turbulent drag gives $7.7099$ (Section 2.1).

---

## 5. Parametric Sensitivity to Power-Law Exponent $n$ (`data/powerlaw_exponent_sweep.csv`)

Varying $n \in [0.20, 1.00]$ at fixed $\left(M _ \infty = 5.0,\ \beta _ {\mathrm{des}} = 14.0^\circ,\ L = 30.0\ \mathrm{m},\ W = 30.888\ \mathrm{m}\right)$ leaves inviscid $\left(L/D\right) _ {\mathrm{inv}} = \cot\theta _ w = 15.9004$ invariant because the compression surface remains a uniform planar wedge of angle $\theta _ w = 3.5987^\circ$. By contrast, volumetric efficiency and viscous lift-to-drag ratio depend monotonically on $n$:

$$\eta(n) = \frac{V(n)^{2/3}}{S_p(n)} = \left(\frac{n + 1}{2}\right)^{1/3}\left(\frac{n\tan\theta_w}{2n + 1}\right)^{2/3}\left(\frac{L}{b}\right)^{1/3}$$

- **Concave cusped planforms ($n < 0.50$):** At $n = 0.20$, planform area drops to $154.44\ \mathrm{m}^2$ and volume drops to $41.63\ \mathrm{m}^3$ ($\eta = 0.0778$), while large upper/lower overhang and short local streamwise chords drive $C _ {D,f,\mathrm{turb}} = 0.004043$ and reduce $\left(L/D\right) _ {\mathrm{turb}}$ to $5.14$ (below Küchemann's $6.40$ threshold).
- **Delta planform limit ($n = 1.00$):** Straight leading edges maximize power-law planform area ($463.32\ \mathrm{m}^2$), internal volume ($291.39\ \mathrm{m}^3$), volumetric efficiency ($\eta = 0.0949$, closing $25.3\\%$ of the $\eta$ deficit relative to the cone-derived benchmark $\eta = 0.1103$), and turbulent lift-to-drag ratio ($\left(L/D\right) _ {\mathrm{turb}} = 7.64$, within $0.9\\%$ of the cone-derived turbulent value $7.71$).
