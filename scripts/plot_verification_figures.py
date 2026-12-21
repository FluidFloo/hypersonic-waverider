# -*- coding: utf-8 -*-
"""
Generate LaTeX Computer Modern figures (vector PDF + 350 DPI PNG) from the
analytical solver and verified CFD CSV datasets.
"""

import shutil
import sys
from pathlib import Path
import pymupdf
import matplotlib as mpl

USE_PGF = shutil.which("pdflatex") is not None
if USE_PGF:
    mpl.use("pgf")
else:
    mpl.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT_DIR))
from src.waverider_aerodynamics import (
    cone_leading_edge,
    oblique_shock,
    taylor_maccoll,
    theta_from_beta,
)
from scripts.verify_cfd_endpoints import GRIDS, load_mach5_endpoints

DATA_DIR = ROOT_DIR / "data"
FIG_DIR = ROOT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

COL_BLACK = "#000000"
COL_DARK = "#333333"
COL_GRAY = "#666666"
COL_BLUE = "#1f77b4"
COL_RED = "#b22222"

PLOT_RC = {
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 9.5,
    "axes.titlesize": 9.8,
    "axes.labelsize": 10.0,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "axes.linewidth": 0.8,
    "axes.spines.top": True,
    "axes.spines.right": True,
    "axes.spines.left": True,
    "axes.spines.bottom": True,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "xtick.major.size": 4.0,
    "ytick.major.size": 4.0,
    "xtick.minor.size": 2.2,
    "ytick.minor.size": 2.2,
    "xtick.major.width": 0.75,
    "ytick.major.width": 0.75,
    "xtick.minor.width": 0.55,
    "ytick.minor.width": 0.55,
    "axes.grid": True,
    "grid.color": "#D4D4D4",
    "grid.linestyle": "-",
    "grid.linewidth": 0.45,
    "grid.alpha": 0.75,
    "legend.fancybox": False,
    "legend.edgecolor": "black",
    "legend.facecolor": "white",
    "legend.framealpha": 1.0,
}

if USE_PGF:
    PLOT_RC.update(
        {
            "pgf.texsystem": "pdflatex",
            "pgf.rcfonts": False,
            "pgf.preamble": "\n".join(
                [
                    r"\usepackage[utf8]{inputenc}",
                    r"\usepackage[T1]{fontenc}",
                    r"\usepackage{lmodern}",
                    r"\usepackage{amsmath,amssymb}",
                ]
            ),
        }
    )


def set_legend_border(leg):
    if leg is not None:
        leg.get_frame().set_linewidth(0.6)


def save_fig(fig, stem, dpi=350):
    pdf_path = FIG_DIR / f"{stem}.pdf"
    png_path = FIG_DIR / f"{stem}.png"
    fig.savefig(pdf_path, facecolor="white", bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)

    doc = pymupdf.open(str(pdf_path))
    zoom = dpi / 72.0
    pix = doc[0].get_pixmap(matrix=pymupdf.Matrix(zoom, zoom), alpha=False)
    pix.save(str(png_path))
    doc.close()
    print(f"Saved {pdf_path.name} and {png_path.name}")


def plot_fig1_shock_and_planform():
    m_inf = 5.0
    beta_des = 14.0
    sh = oblique_shock(m_inf, beta_des)
    tm = taylor_maccoll(m_inf, beta_des, 0.005)

    betas_rad = np.linspace(np.arcsin(1.0 / m_inf) + 1e-5, 0.5 * np.pi - 1e-5, 1200)
    betas_deg = np.degrees(betas_rad)
    thetas_wedge = np.degrees(theta_from_beta(m_inf, betas_rad))
    idx_max = int(np.argmax(thetas_wedge))

    cone_betas = np.linspace(11.8, 35.0, 26)
    cone_thetas = [taylor_maccoll(m_inf, float(b), 0.02)["theta_c_deg"] for b in cone_betas]

    cd_le = cone_leading_edge(30.0, beta_des, 0.62, n_pts=401)
    b_half = 0.5 * cd_le["W_m"]
    z_pl = np.linspace(-b_half, b_half, 401)
    x_pl = 30.0 * np.sqrt(np.abs(z_pl) / b_half)

    with mpl.rc_context(PLOT_RC):
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8), layout="constrained")

        axes[0].plot(thetas_wedge, betas_deg, "k-", lw=1.25, label=r"Planar wedge ($\theta$-$\beta$-$M$)")
        axes[0].plot(cone_thetas, cone_betas, "k--", lw=1.15, label=r"Circular cone (Taylor-Maccoll)")
        axes[0].axhline(beta_des, color=COL_GRAY, ls=":", lw=0.85)
        axes[0].plot(
            sh["theta_deg"],
            beta_des,
            "ko",
            ms=5.5,
            mfc="black",
            label=rf"Wedge design ($\theta_w = {sh['theta_deg']:.2f}^\circ$)",
        )
        axes[0].plot(
            tm["theta_c_deg"],
            beta_des,
            "s",
            color=COL_RED,
            ms=5.5,
            mfc="white",
            mew=1.15,
            label=rf"Cone design ($\theta_c = {tm['theta_c_deg']:.2f}^\circ$)",
        )
        axes[0].plot(
            thetas_wedge[idx_max],
            betas_deg[idx_max],
            "^",
            color=COL_BLUE,
            ms=5.4,
            mfc="white",
            mew=1.0,
            label=rf"Detachment ($\theta_{{\max}} = {thetas_wedge[idx_max]:.1f}^\circ$)",
        )
        axes[0].set(
            xlabel=r"Flow / surface deflection angle, $\theta$ ($^\circ$)",
            ylabel=r"Shock wave angle, $\beta$ ($^\circ$)",
            title=r"(a) Shock polars at $M_\infty = 5.0$ ($\beta_{\mathrm{des}} = 14^\circ$)",
            xlim=(0.0, 46.0),
            ylim=(10.0, 90.0),
        )
        set_legend_border(axes[0].legend(loc="upper left", bbox_to_anchor=(0.02, 0.86), fontsize=7.4))

        axes[1].plot(z_pl, x_pl, "k-", lw=1.35, label=r"Power-law ($n = 0.50$, $S_p = 308.9\ \mathrm{m}^2$)")
        axes[1].plot([-b_half, b_half], [30.0, 30.0], "k-", lw=1.0)
        axes[1].fill(
            np.append(z_pl, z_pl[0]),
            np.append(x_pl, 30.0),
            color=COL_GRAY,
            alpha=0.12,
        )
        axes[1].plot(
            cd_le["z_m"],
            cd_le["x_le_m"],
            "--",
            color=COL_RED,
            lw=1.35,
            label=r"Cone-derived ($d/R_s = 0.62$, $S_p = 587.7\ \mathrm{m}^2$)",
        )
        axes[1].plot([-b_half, b_half], [30.0, 30.0], "--", color=COL_RED, lw=0.9)
        axes[1].set_aspect("equal", adjustable="box")
        axes[1].invert_yaxis()
        axes[1].set(
            xlabel=r"Spanwise coordinate, $z$ ($\mathrm{m}$)",
            ylabel=r"Streamwise coordinate, $x$ ($\mathrm{m}$)",
            title=r"(b) Planform leading-edge traces ($L = 30\ \mathrm{m}$, $W = 30.89\ \mathrm{m}$)",
            xlim=(-19.0, 19.0),
            ylim=(37.0, -1.8),
        )
        set_legend_border(axes[1].legend(loc="lower center", fontsize=7.4))

        save_fig(fig, "fig1_shock_and_planform")


def plot_fig2_grid_and_residuals():
    endpoints, _ = load_mach5_endpoints()

    pl_cells = [endpoints[("powerlaw", g)]["cells"] / 1e3 for g in GRIDS]
    cd_cells = [endpoints[("cone", g)]["cells"] / 1e3 for g in GRIDS]
    pl_ld = [endpoints[("powerlaw", g)]["LD"] for g in GRIDS]
    cd_ld = [endpoints[("cone", g)]["LD"] for g in GRIDS]
    pl_rmax = [endpoints[("powerlaw", g)]["rmax"] for g in GRIDS]
    cd_rmax = [endpoints[("cone", g)]["rmax"] for g in GRIDS]

    uni = endpoints[("cone", "uniform")]

    with mpl.rc_context(PLOT_RC):
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.7), layout="constrained")

        axes[0].plot(pl_cells, pl_ld, "ko-", lw=1.25, ms=5.2, mfc="black", label=r"Power-law (CFD)")
        axes[0].axhline(15.9004, color="black", ls=":", lw=0.9, label=r"Power-law exact ($\cot\theta_w = 15.90$)")
        axes[0].plot(
            cd_cells,
            cd_ld,
            "s--",
            color=COL_RED,
            lw=1.25,
            ms=5.2,
            mfc="white",
            mew=1.1,
            label=r"Cone-derived (CFD)",
        )
        axes[0].axhline(12.4839, color=COL_RED, ls="-.", lw=0.9, label=r"Cone-derived exact ($12.48$)")
        axes[0].plot(
            [uni["cells"] / 1e3],
            [uni["LD"]],
            "D",
            color=COL_BLUE,
            ms=5.4,
            mfc="white",
            mew=1.1,
            label=r"Cone uniform-$\phi$ diagnostic",
        )
        axes[0].set(
            xlabel=r"Half-domain tetrahedral cell count ($\times 10^3$)",
            ylabel=r"Inviscid lift-to-drag ratio, $(L/D)_{\mathrm{inv}}$",
            title=r"(a) $(L/D)_{\mathrm{inv}}$ across grid levels ($M_\infty = 5.0$)",
            ylim=(11.8, 16.6),
        )
        set_legend_border(axes[0].legend(loc="center right", fontsize=7.4))

        x_idx = np.arange(len(GRIDS))
        grid_labels = [r"Coarse", r"Medium", r"Fine", r"\texttt{r4}"]
        axes[1].semilogy(x_idx, pl_rmax, "ko-", lw=1.25, ms=5.2, mfc="black", label=r"Power-law ($R_{\max}$)")
        axes[1].semilogy(
            x_idx,
            cd_rmax,
            "s--",
            color=COL_RED,
            lw=1.25,
            ms=5.2,
            mfc="white",
            mew=1.1,
            label=r"Cone-derived ($R_{\max}$)",
        )
        axes[1].semilogy(
            [3.18],
            [uni["rmax"]],
            "D",
            color=COL_BLUE,
            ms=5.5,
            mfc="white",
            mew=1.1,
            label=r"Cone uniform-$\phi$ ($305.9\mathrm{k}$)",
        )
        axes[1].axhline(1e-4, color=COL_GRAY, ls="--", lw=0.85, label=r"Four-order criterion ($10^{-4}$)")
        axes[1].axhline(1e-6, color="black", ls=":", lw=0.95, label=r"Solver journal target ($10^{-6}$)")
        axes[1].set_xticks(x_idx)
        axes[1].set_xticklabels(grid_labels)
        axes[1].xaxis.set_minor_locator(mpl.ticker.NullLocator())
        axes[1].set(
            xlabel=r"Grid refinement level",
            ylabel=r"Final maximum scaled residual, $R_{\max}$",
            title=r"(b) Iterative convergence across grids ($M_\infty = 5.0$)",
            xlim=(-0.25, 3.45),
            ylim=(1e-7, 5.0),
        )
        set_legend_border(axes[1].legend(loc="center left", fontsize=7.3))

        save_fig(fig, "fig2_grid_and_residuals")


def plot_fig3_offdesign_mach_sweep():
    df = pd.read_csv(DATA_DIR / "offdesign_mach_sweep.csv")
    pl = df[df["design"] == "powerlaw"].sort_values("Mach")
    cd = df[df["design"] == "cone"].sort_values("Mach")

    m_dense = np.linspace(3.8, 6.2, 120)
    kuch = 4.0 * (m_dense + 3.0) / m_dense

    with mpl.rc_context(PLOT_RC):
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.7), layout="constrained")

        axes[0].plot(pl["Mach"], pl["CL_inv_raw"], "k-", lw=1.25, label=r"Power-law (tangent-wedge)")
        pl_cfd = pl.dropna(subset=["CL_cfd_med"])
        axes[0].plot(pl_cfd["Mach"], pl_cfd["CL_cfd_med"], "ko", ms=5.4, mfc="black", label=r"Power-law (3D Euler CFD)")

        axes[0].plot(cd["Mach"], cd["CL_inv_raw"], "--", color=COL_GRAY, lw=1.0, label=r"Cone-derived (raw tangent-wedge)")
        axes[0].plot(cd["Mach"], cd["CL_inv_cal"], "-", color=COL_RED, lw=1.25, label=r"Cone-derived (bias-calibrated)")
        cd_cfd = cd.dropna(subset=["CL_cfd_med"])
        axes[0].plot(
            cd_cfd["Mach"],
            cd_cfd["CL_cfd_med"],
            "s",
            color=COL_RED,
            ms=5.4,
            mfc="white",
            mew=1.15,
            label=r"Cone-derived (3D Euler CFD)",
        )
        axes[0].set(
            xlabel=r"Freestream Mach number, $M_\infty$",
            ylabel=r"Lift coefficient, $C_L$",
            title=r"(a) Off-design lift coefficient ($H = 25\ \mathrm{km}$, $\alpha = 0^\circ$)",
        )
        set_legend_border(axes[0].legend(loc="upper right", fontsize=7.2))

        axes[1].plot(pl["Mach"], pl["LD_inv_raw"], "k-", lw=1.25, label=r"Power-law $(L/D)_{\mathrm{inv}}$")
        axes[1].plot(pl_cfd["Mach"], pl_cfd["LD_cfd_med"], "ko", ms=5.2, mfc="black")
        axes[1].plot(cd["Mach"], cd["LD_inv_cal"], "-", color=COL_RED, lw=1.25, label=r"Cone-derived $(L/D)_{\mathrm{inv}}$")
        axes[1].plot(cd_cfd["Mach"], cd_cfd["LD_cfd_med"], "s", color=COL_RED, ms=5.2, mfc="white", mew=1.1)

        axes[1].plot(pl["Mach"], pl["LD_turb"], "k--", lw=1.15, label=r"Power-law $(L/D)_{\mathrm{turb}}$")
        axes[1].plot(cd["Mach"], cd["LD_turb"], "--", color=COL_RED, lw=1.15, label=r"Cone-derived $(L/D)_{\mathrm{turb}}$")
        axes[1].plot(m_dense, kuch, ":", color=COL_BLUE, lw=1.15, label=r"K\"uchemann empirical bound")
        axes[1].set(
            xlabel=r"Freestream Mach number, $M_\infty$",
            ylabel=r"Lift-to-drag ratio, $L/D$",
            title=r"(b) Inviscid vs.\ turbulent $L/D$ ($H = 25\ \mathrm{km}$, $\alpha = 0^\circ$)",
            xlim=(3.9, 6.1),
            ylim=(5.2, 17.2),
        )
        set_legend_border(axes[1].legend(loc="center right", bbox_to_anchor=(0.98, 0.43), fontsize=7.1))

        save_fig(fig, "fig3_offdesign_mach_sweep")


def plot_fig4_powerlaw_exponent():
    df = pd.read_csv(DATA_DIR / "powerlaw_exponent_sweep.csv").sort_values("n")

    with mpl.rc_context(PLOT_RC):
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.7), layout="constrained")

        axes[0].plot(df["n"], df["eta"], "ko-", lw=1.25, ms=5.0, mfc="black", label=r"Power-law $\eta(n) = V^{2/3}/S_p$")
        axes[0].axhline(0.110271, color=COL_RED, ls="--", lw=1.1, label=r"Cone-derived benchmark ($\eta = 0.1103$)")
        axes[0].axvline(0.50, color=COL_GRAY, ls=":", lw=0.85, label=r"Baseline exponent ($n = 0.50$)")
        axes[0].set(
            xlabel=r"Power-law planform exponent, $n$",
            ylabel=r"Volumetric efficiency, $\eta = V^{2/3}/S_p$",
            title=r"(a) Volumetric efficiency across $n \in [0.20, 1.00]$",
            ylim=(0.074, 0.115),
        )
        set_legend_border(axes[0].legend(loc="lower right", fontsize=7.5))

        axes[1].plot(df["n"], df["LD_inv"], "k-", lw=1.2, label=r"Power-law $(L/D)_{\mathrm{inv}} = 15.90$")
        axes[1].plot(df["n"], df["LD_lam"], "ks--", lw=1.15, ms=4.6, mfc="white", mew=1.0, label=r"Power-law $(L/D)_{\mathrm{lam}}$")
        axes[1].plot(df["n"], df["LD_turb"], "ko-", lw=1.25, ms=4.8, mfc="black", label=r"Power-law $(L/D)_{\mathrm{turb}}$")
        axes[1].axhline(7.70986, color=COL_RED, ls="--", lw=1.1, label=r"Cone-derived exact + turb.\ ($7.71$)")
        axes[1].axhline(6.40, color=COL_BLUE, ls=":", lw=1.1, label=r"K\"uchemann bound at $M_\infty = 5$ ($6.40$)")
        axes[1].axvline(0.50, color=COL_GRAY, ls=":", lw=0.85)
        axes[1].set(
            xlabel=r"Power-law planform exponent, $n$",
            ylabel=r"Lift-to-drag ratio, $L/D$",
            title=r"(b) Viscous $L/D$ sensitivity to exponent $n$ ($M_\infty = 5.0$)",
            ylim=(4.5, 17.0),
        )
        set_legend_border(axes[1].legend(loc="center right", fontsize=7.3))

        save_fig(fig, "fig4_powerlaw_exponent_sweep")


if __name__ == "__main__":
    plot_fig1_shock_and_planform()
    plot_fig2_grid_and_residuals()
    plot_fig3_offdesign_mach_sweep()
    plot_fig4_powerlaw_exponent()
