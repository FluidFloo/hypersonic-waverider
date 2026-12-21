# Hypersonic Waverider Inverse Design and 3D CFD Verification

At Mach 5, the power-law wedge in this study has a higher inviscid lift-to-drag ratio than a cone-derived waverider of the same length and span (15.90 vs. 12.48). Adding turbulent skin friction reverses the ranking. The cone-derived design reaches 7.71 and the wedge reaches 6.90.

We compare the two designs at 25 km altitude and zero angle of attack. The [analytical model](src/waverider_aerodynamics.py) gives the generating flow and planform geometry. Three-dimensional Euler simulations in ANSYS Fluent 2024 R1 provide an numerical check on pressure forces. The viscous estimates add skin friction separately using Eckert's reference temperature method.

| Power-Law Wedge Waverider ($n = 0.50$) | Cone-Derived Waverider ($d/R _ s = 0.62$) |
| :---: | :---: |
| ![Power-law wedge waverider surface mesh](figures/mesh_powerlaw.png) | ![Cone-derived waverider surface mesh](figures/mesh_conederived.png) |
| ![Power-law waverider Mach 5 transient startup static pressure](figures/anim1_powerlaw_m5_transient.gif) | ![Cone-derived waverider Mach 5 transient startup static pressure](figures/anim2_conederived_m5_transient.gif) |

**Surface meshes (top).** The triangles get smaller near the nose and sharp leading edges to resolve the local geometry. The images show both halves of each vehicle. The Euler calculations use a symmetry plane at $z = 0$ and an unstructured tetrahedral mesh over half the domain.

**Fluent animations (bottom).** The first 26 ms of startup show how pressure builds on the lower surface as the flow develops. The color scale gives static pressure in Pa. The lines trace particle paths near the wall. The steady force coefficients below come from separate calculations.

**Grid selection.** At Mach 5, we tested four grid levels for each design (`Coarse`, `Medium`, `Fine` and `r4`). The finest grid on which both designs met the $10^{-6}$ residual target was `Medium`. We used it for the Mach sweep, with 67,688 cells for the wedge and 74,726 for the cone-derived vehicle. On finer cone-derived grids, thin tetrahedra along the sharp leading edge limited convergence. The [mesh diagnostics](docs/verification_report.md#32-grid-refinement-and-leading-edge-sliver-diagnostics) detail the effect of these cells.

## Inverse Design and Aerodynamic Formulation

Both vehicles are 30 m long and 30.89 m wide. The design Mach number is 5 and the shock angle is $14^\circ$. At 25 km, the atmospheric model gives a temperature of 221.55 K, a pressure of 2,549.22 Pa and a density of 0.04009 kg/m³. The freestream speed is 1,491.81 m/s, giving a dynamic pressure of 44.61 kPa and a length-based Reynolds number of $1.239 \times 10^8$. The calculations assume perfect air with $\gamma = 1.4$ and $R = 287\ \mathrm{J/(kg\cdot K)}$.

### Power-law wedge

The oblique shock turns the flow through $3.5987^\circ$. Behind the shock, the Mach number falls to 4.6319 and the pressure rises to 1.5403 times the freestream value. The wedge angle follows from the oblique shock relation

$$\tan\theta_w = 2\cot\beta\,\frac{M_\infty^2\sin^2\beta - 1}{M_\infty^2(\gamma + \cos 2\beta) + 2}$$

### Cone-derived waverider

For the cone, the flow continues to turn and compress behind the shock. The Taylor-Maccoll calculation starts at the shock and advances inward in steps of $0.005^\circ$ using fourth-order Runge-Kutta integration. The cone surface lies where the polar velocity component vanishes. This gives a cone half-angle of $7.8826^\circ$, a surface Mach number of 4.4771 and a pressure ratio of 1.8659. The equations below use nondimensional radial and polar velocities.

$$\frac{\mathrm{d}V_r}{\mathrm{d}\theta} = V_\theta, \qquad \frac{\mathrm{d}V_\theta}{\mathrm{d}\theta} = \frac{V_r V_\theta^2 - \frac{\gamma - 1}{2}\left(1 - V_r^2 - V_\theta^2\right)\left(2V_r + V_\theta\cot\theta\right)}{\frac{\gamma - 1}{2}\left(1 - V_r^2 - V_\theta^2\right) - V_\theta^2}$$

### Matching the planforms

The upper plane cuts the conical shock at an offset $d = 0.62 R _ s$, where $R _ s$ is the shock radius at the base. This intersection fixes the leading edge and the half-span $b$. The wedge uses the same half-span and length $L$, with exponent $n = 0.50$.

$$x_{\mathrm{LE,cone}}(z) = (\sqrt{z^2+d^2}-d)\cot\beta,\qquad x_{\mathrm{LE,wedge}}(z) = L\left(\frac{|z|}{b}\right)^n$$

For the wedge, the planform area, internal volume, volumetric efficiency and inviscid lift-to-drag ratio follow directly from the geometry when base pressure equals freestream pressure.

$$S_p(n) = \frac{2n}{n + 1}\,bL, \qquad V(n) = \frac{2n^2}{(n + 1)(2n + 1)}\,bL^2\tan\theta_w, \qquad \eta = \frac{V^{2/3}}{S_p}, \qquad \left(\frac{L}{D}\right)_{\mathrm{inv}} = \cot\theta_w$$

### Skin friction

The Euler solution gives pressure forces only. To estimate friction drag, the strip analysis divides each wetted surface into streamwise strips and applies flat-plate correlations at a wall temperature of 1,000 K. The local edge temperature and Mach number set Eckert's reference temperature.

$$\frac{T^{\ast}}{T_e} = \frac{1}{2}\left(1+\frac{T_w}{T_e}\right)+0.22\,r\,\frac{\gamma-1}{2}M_e^2$$

The two estimates assume either laminar or turbulent flow over the full surface. The Reynolds number uses properties at $T^{\ast}$ and the distance from the local leading edge. With $\Pr = 0.72$, the correlations are

$$c_{f,\mathrm{lam}}^{\ast}=0.664(Re_x^{\ast})^{-1/2},\quad r=\Pr^{1/2},\qquad c_{f,\mathrm{turb}}^{\ast}=0.0592(Re_x^{\ast})^{-1/5},\quad r=\Pr^{1/3}.$$

![Shock polars and planform leading-edge traces at M = 5.0](figures/fig1_shock_and_planform.png)

---

## Verification Summary

At Mach 5 and zero angle of attack, the wedge produces less lift per unit planform area, but its lower pressure drag gives it the higher inviscid lift-to-drag ratio. The table uses freestream base pressure for both vehicles.

| Quantity | Power-law wedge | Cone-derived |
| :--- | ---: | ---: |
| CFD reference area (m²) | 308.88 | 587.70 |
| Base area (m²) | 19.43 | 46.36 |
| Internal volume (m³) | 145.69 | 521.70 |
| Volumetric efficiency | 0.0896 | 0.1103 |
| Analytical lift coefficient | 0.030879 | 0.038818 |
| Analytical wave drag coefficient | 0.001942 | 0.003109 |
| Analytical inviscid L/D | 15.9004 | 12.4839 |
| Fluent lift coefficient (`Medium`) | 0.030794 | 0.039108 |
| Fluent drag coefficient (`Medium`) | 0.001937 | 0.003145 |
| Fluent inviscid L/D (`Medium`) | 15.9000 | 12.4334 |
| Laminar friction drag coefficient | 0.000397 | 0.000253 |
| L/D with laminar skin friction | 13.20 | 11.54 |
| Turbulent friction drag coefficient | 0.002521 | 0.001915 |
| L/D with turbulent skin friction | 6.90 | 7.71 |

The wedge has more wetted area per unit planform area (2.51 vs. 2.01) and shorter chords near the tips. In the fully turbulent estimate, friction accounts for more than half of its total drag. The ranking therefore depends on the assumed boundary-layer state. Neither estimate predicts where transition occurs.

### Checking the CFD results

The steady Fluent runs used the implicit density-based solver with AUSM flux splitting. To recover full-vehicle coefficients, double the half-model forces and divide by freestream dynamic pressure times the full planform area. The last expression gives the percentage change between grids, using the finer grid as the reference.

$$C_L = \frac{2\thinspace L_{\mathrm{half}}}{q_\infty S_p}, \qquad C_D = \frac{2\thinspace D_{\mathrm{half}}}{q_\infty S_p}, \qquad \delta\phi_{1\to 2} = 100\thinspace\frac{\phi_2 - \phi_1}{|\phi_2|}$$

![Compiled LaTeX table of 3D Euler grid-refinement and residual verification](figures/table1_cfd_grid_verification.png)

![Inviscid L/D and maximum scaled residual across grid refinement levels](figures/fig2_grid_and_residuals.png)

The [Mach 5 results](data/mach5_cfd_endpoints.csv) show why a stable L/D alone is a poor convergence test. On the finest wedge grid, L/D agrees with the analytical value to four decimal places, yet the largest scaled residual is $3.12 \times 10^{-5}$ after 3,200 iterations. The three coarser wedge grids meet the residual target.

For the cone-derived vehicle, the lift coefficient changes by only 0.053% between `Coarse` and `Medium`. The finer grids fail to converge, so this small difference does not establish grid independence.

### Off-design performance

The [Mach sweep](data/offdesign_mach_sweep.csv) compares analytical predictions with Fluent at Mach 4, 5 and 6. At Mach 4.5 and 5.5 the file contains model predictions only. For the cone-derived vehicle, the lift comparison uses a tangent-wedge model calibrated at Mach 5.

The cone-derived turbulent L/D at Mach 5 is **7.90 in the sweep** and **7.71 in the design table**. The sweep uses uncalibrated tangent-wedge pressures for the turbulent estimate. The design calculation uses Taylor-Maccoll pressures.

![Off-design lift coefficient and viscous L/D across Mach 4 to 6](figures/fig3_offdesign_mach_sweep.png)

### Effect of the leading-edge shape

Increasing the [power-law exponent](data/powerlaw_exponent_sweep.csv) from 0.50 to 1.00 straightens the leading edge. At fixed span and length, turbulent L/D rises from 6.90 to 7.64 and volumetric efficiency increases from 0.0896 to 0.0949. The resulting delta planform comes close to the cone-derived design in turbulent L/D but still has lower volumetric efficiency.

![Volumetric efficiency and lift-to-drag ratio versus power-law exponent](figures/fig4_powerlaw_exponent_sweep.png)

The [verification report](docs/verification_report.md) gives the derivations, solver settings and residuals for each grid.

## Usage

Run the following commands from the repository root with Python 3.10 or later. The geometry calculation uses `numpy.trapezoid`, which requires NumPy 2.0 or later.

```bash
python -m pip install -r requirements.txt "numpy>=2.0"
python src/waverider_aerodynamics.py
python scripts/verify_cfd_endpoints.py
```

The first script prints the freestream conditions, wedge and cone angles, and planform properties. Numerical integration gives a cone-derived planform area of 587.72 m². The CFD checks retain the original reference area of 587.70 m² so the coefficients match the exported data.

The second script checks all 13 stored Mach 5 records and reports convergence for the latest iteration on each grid. A `False` flag means the run missed the residual target. The script uses only the Python standard library and reads the exported forces and residuals directly. The repository does not include Fluent case files.

### Rebuilding the figures and table

```bash
python scripts/plot_verification_figures.py
python scripts/plot_verification_tables.py
```

The plots use Matplotlib with `pdflatex` when available and the Agg backend otherwise. The table requires `pdflatex` or `tectonic` on `PATH`. The [figures directory](figures/) also contains the surface meshes and startup animations. To rebuild the GIFs, [generate_flow_gifs.py](scripts/generate_flow_gifs.py) requires FFmpeg and the original Fluent recordings, which are not included.

## Contributors

- [Lioe Thompson Rafael Bunawan (@Thompy150605)](https://github.com/Thompy150605) **(Team Leader)**
- [Riflo Raffael Hutajulu (@FluidFloo)](https://github.com/FluidFloo)

---

## References

1. J. D. Anderson, *Modern Compressible Flow: With Historical Perspective*, 3rd ed. New York: McGraw-Hill, 2003.
2. J. D. Anderson, *Hypersonic and High-Temperature Gas Dynamics*, 2nd ed. Reston, VA: AIAA, 2006.
3. M. A. Moelyadi, *Design Method of Hypersonic Waveriders*, AE4012 High Speed Aerodynamics, Week 14, Institut Teknologi Bandung, 18 November 2026.
4. D. Küchemann, *The Aerodynamic Design of Aircraft*. Oxford: Pergamon Press, 1978.
5. T. R. F. Nonweiler, "Aerodynamic problems of manned space vehicles," *Journal of the Royal Aeronautical Society*, vol. 63, no. 585, pp. 521-528, 1959.
6. I. I. Mazhul and R. D. Rakhimov, "Numerical investigation of off-design regimes of flow past power-law waveriders based on the flows behind plane shocks," *Fluid Dynamics*, vol. 38, no. 5, pp. 806-814, 2003.
7. I. I. Mazhul and R. D. Rakhimov, "Hypersonic power-law shaped waveriders in off-design regimes," *Journal of Aircraft*, vol. 41, no. 4, pp. 839-845, 2004.
8. R. P. Starkey and M. J. Lewis, "Simple analytical model for parametric studies of hypersonic waveriders," *Journal of Spacecraft and Rockets*, vol. 36, no. 4, pp. 516-523, 1999.
9. J. G. Jones, K. C. Moore, J. Pike, and P. L. Roe, "A method for designing lifting configurations for high supersonic speeds, using axisymmetric flow fields," *Ingenieur-Archiv*, vol. 37, no. 1, pp. 56-72, 1968.
10. F. Ding, J. Liu, C.-B. Shen, Z. Liu, S.-H. Chen, and X. Fu, "An overview of research on waverider design methodology," *Acta Astronautica*, vol. 140, pp. 190-205, 2017.
11. NOAA, NASA, and USAF, *U.S. Standard Atmosphere, 1976*. Washington, DC: U.S. Government Printing Office, 1976.
12. E. R. G. Eckert, "Engineering relations for friction and heat transfer to surfaces in high velocity flow," *Journal of the Aeronautical Sciences*, vol. 22, no. 8, pp. 585-587, 1955.
13. P. J. Roache, *Verification and Validation in Computational Science and Engineering*. Albuquerque, NM: Hermosa Publishers, 1998.
14. I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman, and P. E. Raad, "Procedure for estimation and reporting of uncertainty due to discretization in CFD applications," *Journal of Fluids Engineering*, vol. 130, no. 7, 078001, 2008.
15. J. J. Bertin, *Hypersonic Aerothermodynamics*. Washington, DC: AIAA Education Series, 1994.
16. K. G. Bowcutt, J. D. Anderson, and D. Capriotti, "Viscous optimized hypersonic waveriders," *AIAA Paper 87-0272*, 1987.
17. E. Amalia, *Method of Characteristics*, AE4012 High Speed Aerodynamics, Week 10, Institut Teknologi Bandung, slides 68 and 82.
18. NASA Glenn Research Center, [Examining Spatial (Grid) Convergence](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html), Verification and Validation Tutorial, NPARC Alliance.
19. M. A. Moelyadi, *Oblique Shockwave and Expansion Waves*, AE4012 High Speed Aerodynamics, Institut Teknologi Bandung, 21 October 2026.
20. M. A. Moelyadi, *Hypersonic Inviscid and Blunt Body Aerodynamics*, AE4012 High Speed Aerodynamics, Institut Teknologi Bandung, 10-11 November 2026.
