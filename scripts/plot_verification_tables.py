# -*- coding: utf-8 -*-
"""
Build standalone LaTeX booktabs verification table (.tex, .pdf, and 400 DPI .png)
from data/mach5_cfd_endpoints.csv.
"""

import shutil
import subprocess
import sys
from pathlib import Path
import pymupdf

ROOT_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT_DIR))
from scripts.verify_cfd_endpoints import GRIDS, load_mach5_endpoints, signed_pct_change

FIG_DIR = ROOT_DIR / "figures"
BUILD_DIR = FIG_DIR / "_latex_build"
FIG_DIR.mkdir(parents=True, exist_ok=True)
BUILD_DIR.mkdir(parents=True, exist_ok=True)

PREAMBLE = r"""\documentclass[10pt,border=14pt,varwidth=26in]{standalone}
\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage{amsmath,amssymb,mathtools}
\usepackage[table]{xcolor}
\usepackage{array}
\usepackage{booktabs}
\usepackage{threeparttable}
\usepackage{caption}

\definecolor{hlrow}{gray}{0.92}

\captionsetup[table]{
  labelfont=bf,
  textfont=normalfont,
  labelsep=period,
  justification=raggedright,
  singlelinecheck=false,
  skip=5pt
}

\setlength{\aboverulesep}{0pt}
\setlength{\belowrulesep}{0pt}
\renewcommand{\arraystretch}{1.30}
"""


def fmt_sci_tex(val):
    if val is None or val == "":
        return "--"
    v = float(val)
    if v == 0.0:
        return "$0.00$"
    s = f"{v:.2e}"
    mant, exp = s.split("e")
    return f"${mant}\\times 10^{{{int(exp)}}}$"


def build_table1():
    endpoints, _ = load_mach5_endpoints()

    rows_tex = []
    for d_idx, (design, d_label, sp_val, cl_th, cd_th, ld_th) in enumerate(
        [
            ("powerlaw", "Power-law ($n = 0.50$)", "308.88", "0.030877", "0.001942", "15.9004"),
            ("cone", "Cone-derived ($d/R_s = 0.62$)", "587.70", "0.038818", "0.003109", "12.4839"),
        ]
    ):
        if d_idx > 0:
            rows_tex.append(r"\midrule")
        rows_tex.append(
            rf"\textit{{{d_label} analytical theory}} & -- & -- & -- & ${cl_th}$ & ${cd_th}$ & ${ld_th}$ & -- & -- & -- & -- & -- \\"
        )
        prev = None
        for g in (*GRIDS, "uniform"):
            if (design, g) not in endpoints:
                continue
            r = endpoints[(design, g)]
            g_disp = r"\texttt{r4}" if g == "r4" else (r"\texttt{uniform-}$\phi^{\mathrm{a}}$" if g == "uniform" else g.capitalize())
            if g in GRIDS and prev is not None:
                d_cl = signed_pct_change(prev, r)[0]
                d_str = f"${'+' if d_cl >= 0 else '-'}{abs(d_cl):.3f}$"
            else:
                d_str = "--"
            if g in GRIDS:
                prev = r

            oq = fmt_sci_tex(r.get("min_orthogonal_quality", ""))
            ar = fmt_sci_tex(r.get("max_aspect_ratio", ""))
            mb = fmt_sci_tex(r.get("abs_mass_net_pct_inlet", ""))
            conv = "Yes" if r["rmax"] <= 1e-6 else ("$10^{-4}$ only" if r["rmax"] <= 1e-4 else "No")
            hl = r"\rowcolor{hlrow}" if (g == "medium") else ""
            rows_tex.append(
                f"{hl}{d_label if g == 'coarse' else ''} & {g_disp} & ${int(r['cells']):,}$ & ${int(r['iterations']):,}$ & "
                f"${r['CL']:.6f}$ & ${r['CD']:.6f}$ & ${r['LD']:.4f}$ & {d_str} & "
                f"{fmt_sci_tex(r['rmax'])} & {conv} & {mb} & {ar} \\\\"
            )

    body = (
        PREAMBLE
        + r"""
\begin{document}
\begin{threeparttable}
\caption*{Table 1. Three-dimensional inviscid Euler grid-refinement and residual verification at $M_\infty = 5.0$, $H = 25\ \mathrm{km}$, $\alpha = 0^\circ$ (ANSYS Fluent 2024 R1, half-body symmetry mesh, $q_\infty = 44\,611.4\ \mathrm{Pa}$).}
\begin{tabular}{@{}llrrrrrrrrrr@{}}
\toprule
Configuration & Grid & Cells & Iter. & $C_L$ & $C_D$ & $(L/D)_{\mathrm{inv}}$ & $\delta C_L$ (\%) & $R_{\max}$ & Target $\le 10^{-6}$ & $|\dot{m}_{\mathrm{net}}|/\dot{m}_{\mathrm{in}}$ (\%) & $\mathrm{AR}_{\max}$ \\
\midrule
"""
        + "\n".join(rows_tex)
        + r"""
\bottomrule
\end{tabular}
\begin{tablenotes}[flushleft]\footnotesize
\item $\delta C_L = 100\,(C_{L,2} - C_{L,1}) / |C_{L,2}|$ denotes the signed change across consecutive levels in the systematic sequence (\texttt{Coarse} $\to$ \texttt{Medium} $\to$ \texttt{Fine} $\to$ \texttt{r4}). Highlighted rows denote the finest grid level where both designs simultaneously satisfy all five scaled residuals $\le 10^{-6}$.
\item $^{\mathrm{a}}$Diagnostic cone-derived mesh redistributing azimuthal stations uniformly ($\phi^{1.0}$ instead of wingtip-clustered $\phi^{1.5}$); minimum triangle area increases $48\times$ and $R_{\max}$ drops $3.4\times$ relative to \texttt{r4}, but minimum orthogonal quality remains $0.00$ along the zero-thickness 3D leading edge.
\end{tablenotes}
\end{threeparttable}
\end{document}
"""
    )

    stem = "table1_cfd_grid_verification"
    tex_path = FIG_DIR / f"{stem}.tex"
    tex_path.write_text(body, encoding="utf-8")

    pdflatex = shutil.which("pdflatex")
    tectonic = shutil.which("tectonic")
    if pdflatex:
        cmd = [pdflatex, "-interaction=nonstopmode", "-halt-on-error", f"-output-directory={BUILD_DIR}", str(tex_path)]
    elif tectonic:
        cmd = [tectonic, "-X", "compile", str(tex_path), "--outdir", str(BUILD_DIR)]
    else:
        raise RuntimeError("No LaTeX compiler (pdflatex or tectonic) found on PATH.")

    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"LaTeX table build failed:\n{res.stdout[-2000:]}\n{res.stderr[-1000:]}")

    built_pdf = BUILD_DIR / f"{stem}.pdf"
    out_pdf = FIG_DIR / f"{stem}.pdf"
    out_png = FIG_DIR / f"{stem}.png"
    shutil.copy2(built_pdf, out_pdf)

    doc = pymupdf.open(str(out_pdf))
    zoom = 400.0 / 72.0
    pix = doc[0].get_pixmap(matrix=pymupdf.Matrix(zoom, zoom), alpha=False)
    pix.save(str(out_png))
    doc.close()
    shutil.rmtree(BUILD_DIR, ignore_errors=True)
    print(f"Saved {tex_path.name}, {out_pdf.name}, and {out_png.name}")


if __name__ == "__main__":
    build_table1()
