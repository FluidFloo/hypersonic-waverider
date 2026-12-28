# Hypersonic Waverider Design and 3D CFD Study (Mach 5)

This repository contains the analytical solver, 3D CFD verification data, and plotting code for a comparative design study of two 30-meter hypersonic waveriders sized for Mach 5 cruise at 25 km altitude ($\alpha = 0^\circ$, design shock angle $\beta = 14^\circ$, and a matched 30.89 m wingspan): a **power-law wedge waverider** ($n = 0.50$) cut from a planar oblique shock, and a **cone-derived waverider** ($d/R _ s = 0.62$) traced through an axisymmetric conical shock layer.

Conventional hypersonic wings lose lift near the tips because high-pressure air behind the shock leaks around the leading edge onto the upper surface. A waverider avoids that spillage through inverse design: instead of picking a wing shape first and computing the shock afterward, we solve a known generating shock flowfield first and place the vehicle's sharp leading edge directly on the shock wave. At the design Mach number, the shock stays attached along the entire leading edge and traps the high-pressure compression flow underneath the body.

| Power-Law Wedge $(n = 0.50)$ | Cone-Derived $(d/R _ s = 0.62)$ |
| :---: | :---: |
| ![Power-law wedge waverider 3D surface mesh](figures/mesh_powerlaw.png) | ![Cone-derived waverider 3D surface mesh](figures/mesh_conederived.png) |
| ![Power-law wedge waverider Mach 5 static pressure flow](figures/flow_powerlaw_m5.gif) | ![Cone-derived waverider Mach 5 static pressure flow](figures/flow_conederived_m5.gif) |

The top row shows the mirrored surface meshes used for the 3D Euler runs in ANSYS Fluent 2024 R1 (modeled on a half-domain across the $z = 0$ symmetry plane, with finer triangles concentrated along the nose and sharp leading edges). The bottom row shows slow-motion volumetric static-pressure visualizations at Mach 5, where the shock wave sweeps from nose to tail during startup and locks onto the leading edges with high-pressure air contained beneath the compression surface.

## Why the aerodynamic ranking flips once friction is included

If you look purely at inviscid pressure forces, the power-law wedge wins by a wide margin, reaching $L/D = 15.90$ compared with $12.48$ for the cone-derived body because its $3.60^\circ$ planar wedge deflects the flow more gently. At 25 km altitude over a 30 m vehicle, however, the length Reynolds number is $1.24 \times 10^8$, putting almost the entire airframe in turbulent boundary-layer flow.

Once turbulent skin friction is added (computed strip-by-strip with Eckert's reference temperature at a $1000\ \mathrm{K}$ wall), the order reverses: the **cone-derived waverider achieves $L/D = 7.71$**, whereas the **power-law wedge drops to $6.90$**. The culprit is wetted area. Because the power-law planform has a narrow cusped nose and overhanging concave sides, its wetted-to-planform area ratio reaches $2.51$ versus $2.01$ on the fuller cone-derived body, so friction drag accounts for more than half of its total drag. The cone-derived shape also encloses $3.58\times$ more internal volume ($521.7\ \mathrm{m}^3$ vs. $145.7\ \mathrm{m}^3$), making it far more practical for carrying fuel and payload.

| Design metric ($M _ \infty = 5.0$, $H = 25\ \mathrm{km}$, $\alpha = 0^\circ$) | Power-law wedge ($n = 0.50$) | Cone-derived ($d/R _ s = 0.62$) |
| :--- | ---: | ---: |
| Planform reference area, $S _ p$ (m²) | 308.88 | 587.70 |
| Wetted-to-planform ratio, $S _ {\mathrm{wet}}/S _ p$ | 2.511 | 2.013 |
| Base area, $A _ b$ (m²) | 19.43 | 46.36 |
| Internal volume, $V$ (m³) | 145.69 | 521.70 |
| Volumetric efficiency, $\eta = V^{2/3}/S _ p$ | 0.0896 | 0.1103 |
| Analytical inviscid $C _ L$ | 0.030879 | 0.038818 |
| Analytical wave drag, $C _ {D,w}$ | 0.001942 | 0.003109 |
| Analytical inviscid $L/D$ | 15.9004 | 12.4839 |
| ANSYS Fluent 3D Euler $C _ L$ (`Medium` mesh) | 0.030794 | 0.039108 |
| ANSYS Fluent 3D Euler $C _ D$ (`Medium` mesh) | 0.001937 | 0.003145 |
| ANSYS Fluent 3D Euler $L/D$ (`Medium` mesh) | 15.9000 | 12.4334 |
| Laminar friction drag, $C _ {D,f,\mathrm{lam}}$ | 0.000397 | 0.000253 |
| Total $L/D$ (fully laminar) | 13.20 | 11.54 |
| Turbulent friction drag, $C _ {D,f,\mathrm{turb}}$ | 0.002521 | 0.001915 |
| Total $L/D$ (fully turbulent) | 6.90 | 7.71 |

All numbers in the table assume freestream pressure on the blunt base ($p _ b = p _ \infty$), which is standard for powered cruise when a nozzle plume fills the base area. Under that assumption, both vehicles clear Küchemann's empirical hypersonic barrier of $4(M _ \infty + 3)/M _ \infty = 6.40$ at Mach 5. Under a conservative unpowered vacuum-base assumption ($p _ b = 0$), base drag pulls turbulent $L/D$ down to $3.82$ (power-law) and $4.06$ (cone-derived); see [docs/verification_report.md](docs/verification_report.md) for the full breakdown.

## How the two geometries are generated

At 25 km in the 1976 U.S. Standard Atmosphere ($T _ \infty = 221.55\ \mathrm{K}$, $p _ \infty = 2549.22\ \mathrm{Pa}$, $\rho _ \infty = 0.04009\ \mathrm{kg/m^3}$), Mach 5 corresponds to a flight speed of $1491.81\ \mathrm{m/s}$ and dynamic pressure $q _ \infty = 44.61\ \mathrm{kPa}$. We treat air as a calorically perfect gas ($\gamma = 1.4$, $R = 287\ \mathrm{J/(kg\cdot K)}$).

### 1. Planar wedge flow and the power-law waverider

For a planar oblique shock set at $\beta = 14^\circ$ in a Mach 5 stream, the flow deflection angle $\theta _ w = 3.5987^\circ$ follows from the oblique shock $\theta\text{-}\beta\text{-}M$ relation:

$$\tan\theta_w = 2\cot\beta\,\frac{M_\infty^2\sin^2\beta - 1}{M_\infty^2(\gamma + \cos 2\beta) + 2}$$

Behind the shock, the Mach number drops to $4.6319$ and static pressure rises uniformly to $1.5403\,p _ \infty$ ($C _ {p,2} = 0.03088$). Projected onto the horizontal plane, the leading edge follows $x _ {\mathrm{LE}}(z) = L(|z|/b)^n$ with $n = 0.50$, while the upper surface trails parallel to the freestream and the lower surface slopes downward at $\theta _ w$. Because the compression surface has constant slope everywhere, planform area, internal volume, and inviscid $L/D$ reduce to closed-form expressions:

$$S_p(n) = \frac{2n}{n + 1}\,bL, \qquad V(n) = \frac{2n^2}{(n + 1)(2n + 1)}\,bL^2\tan\theta_w, \qquad \eta = \frac{V^{2/3}}{S_p}, \qquad \left(\frac{L}{D}\right)_{\mathrm{inv}} = \cot\theta_w$$

### 2. Conical flow and the cone-derived waverider

Behind a conical shock of the same $14^\circ$ wave angle, the flow does not stay uniform; it continues turning and compressing isentropically toward the generating cone. Starting from the oblique-shock jump at $\theta = \beta$, [src/waverider_aerodynamics.py](src/waverider_aerodynamics.py) integrates the Taylor-Maccoll equations inward in $0.005^\circ$ steps with a fourth-order Runge-Kutta scheme until the polar velocity component $V _ \theta$ reaches zero:

$$\frac{\mathrm{d}V_r}{\mathrm{d}\theta} = V_\theta, \qquad \frac{\mathrm{d}V_\theta}{\mathrm{d}\theta} = \frac{V_r V_\theta^2 - \frac{\gamma - 1}{2}\left(1 - V_r^2 - V_\theta^2\right)\left(2V_r + V_\theta\cot\theta\right)}{\frac{\gamma - 1}{2}\left(1 - V_r^2 - V_\theta^2\right) - V_\theta^2}$$

That locates the generating cone surface at $\theta _ c = 7.8826^\circ$ ($M _ c = 4.4771$, $p _ c/p _ \infty = 1.8659$). Slicing the conical shock cone with a flat horizontal upper surface at vertical offset $d/R _ s = 0.62$ fixes both the hyperbolic leading-edge curve and the 30.89 m full span, which we then reuse for the power-law design so both vehicles share identical length and wingspan:

$$x_{\mathrm{LE,cone}}(z) = \left(\sqrt{z^2 + d^2} - d\right)\cot\beta, \qquad x_{\mathrm{LE,wedge}}(z) = L\left(\frac{|z|}{b}\right)^n$$

Tracing streamlines backward from that leading edge through the conical velocity field forms the curved 3D lower compression surface.

![Shock polars and planform leading-edge traces at M = 5.0](figures/fig1_shock_and_planform.png)

### 3. Strip-theory skin friction

Since inviscid theory and Euler CFD only capture pressure forces, viscous drag is estimated along lengthwise surface strips using flat-plate boundary-layer correlations evaluated at Eckert's reference temperature $T^{\ast}$ (for an isothermal wall at $T _ w = 1000\ \mathrm{K}$ and $\Pr = 0.72$):

$$\frac{T^{\ast}}{T_e} = \frac{1}{2}\left(1 + \frac{T_w}{T_e}\right) + 0.22\,r\,\frac{\gamma - 1}{2}M_e^2$$

$$c_{f,\mathrm{lam}}^{\ast} = 0.664\left(Re_x^{\ast}\right)^{-1/2}\ \ (r = \Pr^{1/2}), \qquad c_{f,\mathrm{turb}}^{\ast} = 0.0592\left(Re_x^{\ast}\right)^{-1/5}\ \ (r = \Pr^{1/3})$$

Evaluating both full-laminar and full-turbulent bounds brackets the real flight state without guessing an arbitrary transition location.

## 3D Euler CFD verification in ANSYS Fluent

To check whether the 3D inverse-designed CAD surfaces actually hold their design shocks without pressure spillage, we ran compressible inviscid Euler simulations in ANSYS Fluent 2024 R1 (`3ddp`, implicit density-based solver, AUSM flux splitting, half-domain terminating at the $x = 30\ \mathrm{m}$ supersonic base plane so $p _ b = p _ \infty$ matches the analytical convention). Full-vehicle force coefficients follow from doubling the half-model wall forces:

$$C_L = \frac{2\,L_{\mathrm{half}}}{q_\infty S_p}, \qquad C_D = \frac{2\,D_{\mathrm{half}}}{q_\infty S_p}, \qquad \delta\phi_{1\to 2} = 100\,\frac{\phi_2 - \phi_1}{|\phi_2|}$$

![3D Euler grid refinement and residual summary at Mach 5](figures/table1_cfd_grid_verification.png)

![Inviscid L/D and maximum scaled residual across grid refinement levels](figures/fig2_grid_and_residuals.png)

We tested four systematic unstructured tetrahedral grid densities (`Coarse`, `Medium`, `Fine`, and `r4`, spanning roughly 30k to 318k cells per half-domain) plus a uniform $\phi$ diagnostic mesh for the cone-derived wingtip. Two practical lessons came out of the grid study:

1. **Agreement on `Medium` grids:** On `Medium` (67.7k cells for power-law, 74.7k for cone-derived), all five scaled residuals drop below $10^{-6}$, and integrated CFD forces match analytical theory within 0.75% in $C _ L$ and 1.16% in $C _ D$ ($L/D = 15.90$ vs. $15.90$ on power-law; $12.43$ vs. $12.48$ on cone-derived).
2. **Sharp leading-edge sliver cells on finer cone grids:** While the power-law meshes continue converging cleanly (`r4` reaches $R _ {\max} = 3.12 \times 10^{-5}$ with $L/D = 15.9004$), refining the cone-derived mesh beyond `Medium` along a mathematically zero-thickness $3.6^\circ$ sharp leading edge produces sliver tetrahedra with near-zero orthogonal quality near the wingtip. Global mass balance still closes to better than $4 \times 10^{-5}$% and $L/D$ stays locked near $12.48$, but local residuals stall around $10^{-1}$. Redistributing azimuthal points uniformly (`uniform` $\phi$) cuts that residual by $3.4\times$, showing that driving residuals below $10^{-6}$ on ultra-fine grids would require modeling a physical finite leading-edge radius ($r _ {\mathrm{LE}} \sim 1\text{--}5\ \mathrm{mm}$). For that reason we use `Medium` for cross-case CFD comparisons and do not claim formal asymptotic GCI on the cone-derived family.

## Off-design Mach sweep and planform exponent study

To see how both vehicles behave away from the Mach 5 cruise point, we ran analytical tangent-wedge strip sweeps from Mach 4 to Mach 6 alongside 3D Euler CFD checkpoints at Mach 4, 5, and 6 ([data/offdesign_mach_sweep.csv](data/offdesign_mach_sweep.csv)). Because local 2D tangent-wedge theory ignores 3D conical pressure relief on the cone-derived belly, it overpredicts cone-derived lift by 9.8% at Mach 5 (which also makes the raw uncalibrated turbulent sweep read 7.90 at Mach 5 instead of the exact Taylor-Maccoll value of 7.71). Calibrating that relief ratio once at Mach 5 brings the analytical off-design curve within 0.8% of 3D CFD at both Mach 4 and Mach 6, and shows the cone-derived design losing less turbulent $L/D$ across the Mach range (8.2% drop vs. 12.3% on the power-law wedge).

![Off-design lift coefficient and viscous L/D across Mach 4 to 6](figures/fig3_offdesign_mach_sweep.png)

We also varied the power-law leading-edge exponent from $n = 0.20$ (deeply cusped) to $n = 1.00$ (straight delta wing) at fixed length and span ([data/powerlaw_exponent_sweep.csv](data/powerlaw_exponent_sweep.csv)). Straightening the leading edge to $n = 1.00$ cuts wetted-area overhang enough for turbulent $L/D$ to climb from $6.90$ to $7.64$, nearly catching the cone-derived vehicle ($7.71$), but internal volume only reaches $291.4\ \mathrm{m}^3$ ($\eta = 0.0949$ vs. $0.1103$), leaving internal packaging as the decisive advantage of the cone-derived configuration.

![Volumetric efficiency and lift-to-drag ratio versus power-law exponent](figures/fig4_powerlaw_exponent_sweep.png)

## Repository layout and running the code

- [src/waverider_aerodynamics.py](src/waverider_aerodynamics.py) - USSA 1976 atmosphere, planar oblique shock relations, RK4 Taylor-Maccoll conical integrator, and closed-form/planform geometry routines.
- [scripts/verify_cfd_endpoints.py](scripts/verify_cfd_endpoints.py) - Checks force coefficients, residual levels, and grid-to-grid percentage shifts across all 13 exported Mach 5 Fluent runs in [data/mach5_cfd_endpoints.csv](data/mach5_cfd_endpoints.csv).
- [scripts/plot_verification_figures.py](scripts/plot_verification_figures.py) & [scripts/plot_verification_tables.py](scripts/plot_verification_tables.py) - Regenerate `fig1` through `fig4` and `table1` inside [figures/](figures/).
- [docs/verification_report.md](docs/verification_report.md) - Detailed derivations, base-pressure bounds, mesh-quality diagnostics, and off-design calibration tables.

To run the analytical solver and check the exported CFD summary tables locally (Python 3.10+ with NumPy 2.0+):

```bash
python -m pip install -r requirements.txt
python src/waverider_aerodynamics.py
python scripts/verify_cfd_endpoints.py
```

To regenerate the plots and grid-study table (uses `pdflatex` if installed on `PATH` for matching serif math labels):

```bash
python scripts/plot_verification_figures.py
python scripts/plot_verification_tables.py
```

## Contributors

- [Thompson (@Thompy150605)](https://github.com/Thompy150605)
- [Riflo (@FluidFloo)](https://github.com/FluidFloo)

---

## References

1. J. D. Anderson, *Modern Compressible Flow: With Historical Perspective*, 3rd ed. New York: McGraw-Hill, 2003.
2. J. D. Anderson, *Hypersonic and High-Temperature Gas Dynamics*, 2nd ed. Reston, VA: AIAA, 2006.
3. D. Küchemann, *The Aerodynamic Design of Aircraft*. Oxford: Pergamon Press, 1978.
4. T. R. F. Nonweiler, "Aerodynamic problems of manned space vehicles," *Journal of the Royal Aeronautical Society*, vol. 63, no. 585, pp. 521-528, 1959.
5. I. I. Mazhul and R. D. Rakhimov, "Numerical investigation of off-design regimes of flow past power-law waveriders based on the flows behind plane shocks," *Fluid Dynamics*, vol. 38, no. 5, pp. 806-814, 2003.
6. I. I. Mazhul and R. D. Rakhimov, "Hypersonic power-law shaped waveriders in off-design regimes," *Journal of Aircraft*, vol. 41, no. 4, pp. 839-845, 2004.
7. R. P. Starkey and M. J. Lewis, "Simple analytical model for parametric studies of hypersonic waveriders," *Journal of Spacecraft and Rockets*, vol. 36, no. 4, pp. 516-523, 1999.
8. J. G. Jones, K. C. Moore, J. Pike, and P. L. Roe, "A method for designing lifting configurations for high supersonic speeds, using axisymmetric flow fields," *Ingenieur-Archiv*, vol. 37, no. 1, pp. 56-72, 1968.
9. F. Ding, J. Liu, C.-B. Shen, Z. Liu, S.-H. Chen, and X. Fu, "An overview of research on waverider design methodology," *Acta Astronautica*, vol. 140, pp. 190-205, 2017.
10. NOAA, NASA, and USAF, *U.S. Standard Atmosphere, 1976*. Washington, DC: U.S. Government Printing Office, 1976.
11. E. R. G. Eckert, "Engineering relations for friction and heat transfer to surfaces in high velocity flow," *Journal of the Aeronautical Sciences*, vol. 22, no. 8, pp. 585-587, 1955.
12. P. J. Roache, *Verification and Validation in Computational Science and Engineering*. Albuquerque, NM: Hermosa Publishers, 1998.
13. I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman, and P. E. Raad, "Procedure for estimation and reporting of uncertainty due to discretization in CFD applications," *Journal of Fluids Engineering*, vol. 130, no. 7, 078001, 2008.
14. J. J. Bertin, *Hypersonic Aerothermodynamics*. Washington, DC: AIAA Education Series, 1994.
15. K. G. Bowcutt, J. D. Anderson, and D. Capriotti, "Viscous optimized hypersonic waveriders," *AIAA Paper 87-0272*, 1987.
16. NASA Glenn Research Center, [Examining Spatial (Grid) Convergence](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html), Verification and Validation Tutorial, NPARC Alliance.
