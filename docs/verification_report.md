# Technical Notes: Inverse Design and 3D Euler CFD Verification

These notes document the analytical calculations in `src/waverider_aerodynamics.py` and the 3D ANSYS Fluent 2024 R1 grid and Mach-sweep datasets stored under `data/`.

---

## 1. Freestream state and generating shock flowfields

At geometric altitude $H = 25\,000\ \mathrm{m}$, the U.S. Standard Atmosphere 1976 geopotential altitude $h = r _ 0 H / (r _ 0 + H)$ ($r _ 0 = 6\,356\,766\ \mathrm{m}$, $g _ 0 = 9.80665\ \mathrm{m/s^2}$) lies in the lower stratospheric lapse layer ($20\ \mathrm{km} < h \le 32\ \mathrm{km}$, $\mathrm{d}T/\mathrm{d}h = +1.0\ \mathrm{K/km}$). Evaluating temperature, pressure, and Sutherland viscosity at $M _ \infty = 5.0$ and vehicle length $L = 30.0\ \mathrm{m}$ gives:

- $T _ \infty = 221.552\ \mathrm{K}$, $p _ \infty = 2549.22\ \mathrm{Pa}$, $\rho _ \infty = 0.0400913\ \mathrm{kg/m^3}$
- $a _ \infty = 298.362\ \mathrm{m/s}$, $V _ \infty = 1491.81\ \mathrm{m/s}$, $q _ \infty = 44\,611.4\ \mathrm{Pa}$
- $\mu _ \infty = 1.44836 \times 10^{-5}\ \mathrm{Pa\cdot s}$, $Re _ L = 1.23882 \times 10^8$

Both vehicles are generated at $\alpha = 0^\circ$ from an attached weak shock with wave angle $\beta _ {\mathrm{des}} = 14.0^\circ$, above the Mach angle $\mu _ \infty = \arcsin(1/M _ \infty) = 11.5370^\circ$ and well below planar shock detachment ($\theta _ {\max} = 41.1177^\circ$ at $\beta = 66.5843^\circ$).

### Planar wedge flowfield

With normal Mach number $M _ {n,1} = M _ \infty\sin\beta _ {\mathrm{des}} = 1.2096$, the planar oblique-shock relations give deflection angle $\theta _ w = 3.5987^\circ$, downstream Mach number $M _ 2 = 4.6319$, static ratios $p _ 2/p _ \infty = 1.54035$, $T _ 2/T _ \infty = 1.13402$, $\rho _ 2/\rho _ \infty = 1.35830$, stagnation pressure ratio $p _ {02}/p _ {01} = 0.991843$, and pressure coefficient:

$$C_{p,2} = \frac{2}{\gamma M_\infty^2}\left(\frac{p_2}{p_\infty} - 1\right) = 0.030877$$

### Conical Taylor-Maccoll flowfield

Starting from the oblique-shock state immediately behind $\theta = \beta _ {\mathrm{des}}$, velocity components are normalized by the maximum adiabatic speed $V _ {\max} = \sqrt{2 c _ p T _ 0}$:

$$\bar{V}_2 = \left(1 + \frac{2}{(\gamma - 1)M_2^2}\right)^{-1/2}, \qquad V_r(\beta) = \bar{V}_2\cos(\beta - \theta_w), \qquad V_\theta(\beta) = -\bar{V}_2\sin(\beta - \theta_w)$$

Integrating inward with fourth-order Runge-Kutta in steps of $\Delta\theta = -0.005^\circ$ (checked against $\Delta\theta = -0.0025^\circ$ to within $10^{-5}\ \mathrm{deg}$) reaches $V _ \theta(\theta _ c) = 0$ at cone half-angle $\theta _ c = 7.8826^\circ$, where $M _ c = 4.4771$, $p _ c/p _ \infty = 1.86592$, and $T _ c/T _ \infty = 1.19788$ (`data/taylor_maccoll_profile.csv`). Streamline tracing across the conical shock layer has a step-halving position error of $1.14 \times 10^{-6}\ \mathrm{m}$ at the base plane.

---

## 2. Planform sizing, base-pressure bounds, and viscous drag

Cutting the conical shock on a virtual cone of length $L _ {\mathrm{cone}} = L / (1 - d/R _ s) = 78.9474\ \mathrm{m}$ and base shock radius $R _ s = L _ {\mathrm{cone}}\tan\beta _ {\mathrm{des}} = 19.6838\ \mathrm{m}$ at vertical plane offset $d/R _ s = 0.62$ gives $d = 12.2039\ \mathrm{m}$. Because $d$ is larger than the solid generating-cone radius at the base ($R _ c = L _ {\mathrm{cone}}\tan\theta _ c = 10.9304\ \mathrm{m}$), all traced lower-surface streamlines stay inside the shock layer without intersecting the generating cone. The full wingspan is:

$$W = 2b = 2R_s\sqrt{1 - \left(\frac{d}{R_s}\right)^2} = 30.8879\ \mathrm{m}$$

Using the same length $L$ and half-span $b$ on the power-law leading edge $x _ {\mathrm{LE}}(z) = L(|z|/b)^n$ with freestream upper surface $y _ u(x, z) = -x _ {\mathrm{LE}}(z)\tan\beta _ {\mathrm{des}}$ and planar compression surface $y _ l(x, z) = y _ u(x, z) - [x - x _ {\mathrm{LE}}(z)]\tan\theta _ w$ gives exact closed-form integrals:

$$S_p(n) = \frac{2n}{n + 1}\,bL, \qquad A_b(n) = S_p(n)\tan\theta_w, \qquad V(n) = \frac{2n^2}{(n + 1)(2n + 1)}\,bL^2\tan\theta_w$$

At $n = 0.50$, the closed-form volume ($145.694\ \mathrm{m}^3$) matches the 3D triangulated CAD solid volume ($145.708\ \mathrm{m}^3$) within 0.010%. Table A below compares both vehicles under powered-cruise freestream base pressure ($p _ b = p _ \infty$) and unpowered vacuum base pressure ($p _ b = 0$).

| Vehicle | Base condition | $C _ L$ | $C _ {D,w}$ | $C _ {D,f,\mathrm{lam}}$ | $C _ {D,f,\mathrm{turb}}$ | $\left(L/D\right) _ {\mathrm{inv}}$ | $\left(L/D\right) _ {\mathrm{lam}}$ | $\left(L/D\right) _ {\mathrm{turb}}$ | $S _ p$ ($\mathrm{m}^2$) | $V$ ($\mathrm{m}^3$) | $\eta$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Power-law ($n = 0.50$) | $p _ b = p _ \infty$ | $0.030879$ | $0.001942$ | $0.000397$ | $0.002521$ | $15.9004$ | $13.1951$ | $6.8997$ | $308.88$ | $145.69$ | $0.0896$ |
| Power-law ($n = 0.50$) | $p _ b = 0$ (vacuum) | $0.030879$ | $0.005536$ | $0.000397$ | $0.002521$ | $5.5780$ | $5.2024$ | $3.8219$ | $308.88$ | $145.69$ | $0.0896$ |
| Cone-derived ($d/R _ s = 0.62$) | $p _ b = p _ \infty$ | $0.038818$ | $0.003109$ | $0.000253$ | $0.001915$ | $12.4839$ | $11.5431$ | $7.7099$ | $587.70$ | $521.70$ | $0.1103$ |
| Cone-derived ($d/R _ s = 0.62$) | $p _ b = 0$ (vacuum) | $0.038818$ | $0.007617$ | $0.000253$ | $0.001915$ | $5.0964$ | $4.9316$ | $4.0640$ | $587.70$ | $521.70$ | $0.1103$ |

---

## 3. 3D Euler CFD grid study in ANSYS Fluent 2024 R1 (`data/mach5_cfd_endpoints.csv`)

### 3.1 Domain and solver settings

The 3D runs solve the steady compressible Euler equations on half-body conformal unstructured tetrahedral meshes (`symmetry` at $z = 0$, slip `wall` on `wall_upper` and `wall_lower`, `pressure-far-field` on inflow and outer boundaries, and supersonic `pressure-outlet` directly on the $x = 30\ \mathrm{m}$ base plane so $p _ b = p _ \infty$ is enforced without wake modeling). Since the entire exit flow at $x = 30\ \mathrm{m}$ is supersonic ($M > 4.4$), truncating the domain at the base plane cannot propagate disturbances upstream onto the body surfaces.

Simulations ran in double precision (`3ddp`) using the implicit density-based solver, ideal-gas air ($\gamma = 1.4$), AUSM flux splitting, and positivity-preserving first-order monotone upwind spatial discretization (ramping $\mathrm{CFL}$ from $1.0$ during initial shock formation to $5.0$) to prevent negative-pressure undershoots on thin tetrahedra bordering the $3.60^\circ$ zero-thickness sharp leading edge. Convergence was tracked through the five-equation maximum scaled residual $R _ {\max} \le 10^{-6}$, global mass-flux imbalance $\lvert\dot{m} _ {\mathrm{net}}\rvert / \dot{m} _ {\mathrm{in}}$, and force-history stabilization.

![3D Euler grid refinement and residual summary at Mach 5](../figures/table1_cfd_grid_verification.png)

### 3.2 Grid sensitivity and leading-edge sliver behavior

1. **Power-law grids (`Coarse` $\to$ `Medium` $\to$ `Fine` $\to$ `r4`):**
   - `Coarse` ($29\,540$ cells, iteration $836$), `Medium` ($67\,688$ cells, iteration $673$), and `Fine` ($158\,413$ cells, iteration $1237$) all drop below $R _ {\max} = 10^{-6}$ with mass imbalance under $2.2 \times 10^{-8}$%.
   - Continuing the fourth grid `r4` ($258\,448$ cells) from iteration $700$ to $3200$ lowers $R _ {\max}$ from $1.32 \times 10^{-2}$ to $3.12 \times 10^{-5}$, while $C _ L$ changes by only +0.120% relative to `Fine` (half the +0.253% shift from `Medium` to `Fine`) and inviscid $L/D = 15.9004$ matches $\cot\theta _ w$ to four decimal places.
   - On the first three grids (`Coarse`, `Medium`, `Fine`), $\Delta C _ L$ grows from $+1.60 \times 10^{-5}$ to $+7.81 \times 10^{-5}$, so those three levels are not yet in the monotonic asymptotic regime required for Roache's GCI; adding `r4` restores monotonic reduction ($\Delta _ {43}/\Delta _ {32} = 0.475 < 1$).

2. **Cone-derived grids and the `uniform` $\phi$ test:**
   - `Coarse` ($32\,196$ cells, iteration $234$) and `Medium` ($74\,726$ cells, iteration $243$) converge below $10^{-6}$ ($R _ {\max} \le 9.76 \times 10^{-7}$), agreeing with Taylor-Maccoll theory within 0.75% in $C _ L$ and -0.40% in $L/D$ ($12.4334$ vs. $12.4839$).
   - On `Fine` ($178\,956$ cells) and `r4` ($317\,579$ cells), refining surface triangles along the zero-thickness 3D leading edge toward the wingtip creates high-aspect-ratio sliver tetrahedra ($\mathrm{OQ} _ {\min} = 0.00$, $\mathrm{AR} _ {\max} = 5.41 \times 10^6$ to $3.55 \times 10^7$). Integrated $L/D$ remains steady at $12.487$ and $12.484$ with global mass balance within $3.7 \times 10^{-5}$%, but localized limit cycles in those sliver cells hold $R _ {\max}$ at $0.751$ and $0.329$.
   - Rebuilding the cone surface mesh with uniform azimuthal spacing (`uniform`, $\phi^{1.0}$ instead of tip-clustered $\phi^{1.5}$, $305\,870$ cells) enlarges the smallest tip triangle by $48\times$ and reduces $R _ {\max}$ by $3.4\times$ to $9.53 \times 10^{-2}$, but $\mathrm{OQ} _ {\min}$ remains zero along the sharp leading-edge seam itself. Eliminating those slivers completely on finer meshes would require a small physical leading-edge radius ($r _ {\mathrm{LE}} \sim 1\text{--}5\ \mathrm{mm}$). We therefore report raw grid sensitivity and use `Medium` for cross-case comparisons where every equation is converged below $10^{-6}$.

---

## 4. Off-design Mach sweep ($M _ \infty = 4$ to $6$) (`data/offdesign_mach_sweep.csv`)

Applying local 2D planar tangent-wedge theory directly to the 3D cone-derived lower surface at Mach 5 predicts $C _ {L,\mathrm{TW}}(5) = 0.042639$ versus the exact Taylor-Maccoll integral $C _ {L,\mathrm{TM}}(5) = 0.038818$ (+9.84%), because a 2D wedge model misses axisymmetric 3D side-relief. Scaling the tangent-wedge pressure forces by the design-point relief ratios:

$$\kappa_L = \frac{C_{L,\mathrm{TM}}(5)}{C_{L,\mathrm{TW}}(5)} = 0.91038, \qquad \kappa_D = \frac{C_{D,w,\mathrm{TM}}(5)}{C_{D,w,\mathrm{TW}}(5)} = 0.90298$$

aligns the analytical off-design predictions with `Medium`-grid 3D Euler CFD at Mach 4 and Mach 6 (all converged to $R _ {\max} \le 9.8 \times 10^{-7}$) to within 0.75% in $C _ L$ for the cone-derived body and 1.8% for the uncalibrated power-law wedge:

| Configuration | $M _ \infty$ | $C _ {L,\mathrm{raw}}$ | $C _ {L,\mathrm{cal}}$ | $C _ {L,\mathrm{CFD}}$ (`Medium`) | $\left(L/D\right) _ {\mathrm{inv,cal}}$ | $\left(L/D\right) _ {\mathrm{CFD}}$ (`Medium`) | $\left(L/D\right) _ {\mathrm{turb}}$ | Küchemann bound |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Power-law ($n = 0.50$) | $4.0$ | $0.037637$ | $0.037637$ | $0.038094$ | $15.9004$ | $15.9027$ | $7.4479$ | $7.0000$ |
| Power-law ($n = 0.50$) | $5.0$ | $0.030879$ | $0.030879$ | $0.030794$ | $15.9004$ | $15.9000$ | $6.8997$ | $6.4000$ |
| Power-law ($n = 0.50$) | $6.0$ | $0.026532$ | $0.026532$ | $0.026055$ | $15.9004$ | $15.8997$ | $6.5340$ | $6.0000$ |
| Cone-derived ($d/R _ s = 0.62$) | $4.0$ | $0.051379$ | $0.046774$ | $0.046975$ | $12.4943$ | $12.5619$ | $8.2999$ | $7.0000$ |
| Cone-derived ($d/R _ s = 0.62$) | $5.0$ | $0.042639$ | $0.038818$ | $0.039108$ | $12.4839$ | $12.4334$ | $7.9018^{\mathrm{a}}$ | $6.4000$ |
| Cone-derived ($d/R _ s = 0.62$) | $6.0$ | $0.037051$ | $0.033730$ | $0.033979$ | $12.4738$ | $12.3575$ | $7.6209$ | $6.0000$ |

<sup>a</sup>The uncalibrated tangent-wedge sweep reads $7.9018$ at Mach 5, whereas using exact Taylor-Maccoll pressures with the same Eckert turbulent friction model gives $7.7099$ (Section 2).

---

## 5. Power-law exponent sensitivity ($n = 0.20$ to $1.00$) (`data/powerlaw_exponent_sweep.csv`)

Varying $n$ at fixed Mach 5, $\beta _ {\mathrm{des}} = 14^\circ$, $L = 30.0\ \mathrm{m}$, and $W = 30.888\ \mathrm{m}$ leaves inviscid $\left(L/D\right) _ {\mathrm{inv}} = \cot\theta _ w = 15.9004$ unchanged because every design shares the same $3.5987^\circ$ planar compression slope, while volumetric efficiency and turbulent $L/D$ both rise with $n$:

$$\eta(n) = \frac{V(n)^{2/3}}{S_p(n)} = \left(\frac{n + 1}{2}\right)^{1/3}\left(\frac{n\tan\theta_w}{2n + 1}\right)^{2/3}\left(\frac{L}{b}\right)^{1/3}$$

At $n = 0.20$, the narrow cusped planform ($S _ p = 154.44\ \mathrm{m}^2$, $V = 41.63\ \mathrm{m}^3$, $\eta = 0.0778$) suffers heavy turbulent friction drag ($C _ {D,f,\mathrm{turb}} = 0.004043$), pulling turbulent $L/D$ down to $5.14$. Increasing $n$ to $1.00$ (a straight delta leading edge) raises turbulent $L/D$ to $7.64$ and volume to $291.39\ \mathrm{m}^3$ ($\eta = 0.0949$), nearly matching the cone-derived turbulent $L/D$ ($7.71$) while still closing only a quarter of the volumetric-efficiency gap relative to $\eta = 0.1103$.
