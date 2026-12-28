# -*- coding: utf-8 -*-
"""
Analytical inverse design and aerodynamic evaluation for power-law wedge-derived
and cone-derived hypersonic waveriders (USSA 1976 atmosphere, planar oblique shock,
fourth-order Runge-Kutta Taylor-Maccoll integration, and streamline tracing).
"""

import numpy as np

GAMMA = 1.4
R_GAS = 287.0


def ussa76(altitude_m):
    """USSA 1976 temperature (K) and static pressure (Pa) for 11-47 km geometric altitude."""
    r0, g0, rs = 6356766.0, 9.80665, 287.0531
    h = r0 * altitude_m / (r0 + altitude_m)
    if h <= 20000.0:
        t_k = 216.65
        p_pa = 22632.06 * np.exp(-g0 * (h - 11000.0) / (rs * t_k))
    elif h > 32000.0:
        t_k = 228.65 + 0.0028 * (h - 32000.0)
        p_pa = 868.0187 * (t_k / 228.65) ** (-g0 / (rs * 0.0028))
    else:
        t_k = 216.65 + 0.001 * (h - 20000.0)
        p_pa = 5474.889 * (t_k / 216.65) ** (-g0 / (rs * 0.001))
    return t_k, p_pa


def freestream_state(mach, altitude_m, length_m):
    """Freestream thermodynamic and transport properties using Sutherland viscosity."""
    t_k, p_pa = ussa76(altitude_m)
    rho = p_pa / (R_GAS * t_k)
    a_ms = np.sqrt(GAMMA * R_GAS * t_k)
    u_ms = mach * a_ms
    mu = 1.716e-5 * (t_k / 273.15) ** 1.5 * (273.15 + 110.4) / (t_k + 110.4)
    return {
        "T": t_k,
        "p": p_pa,
        "rho": rho,
        "a": a_ms,
        "V": u_ms,
        "q": 0.5 * rho * u_ms**2,
        "mu": mu,
        "Re_unit": rho * u_ms / mu,
        "Re_L": rho * u_ms * length_m / mu,
    }


def theta_from_beta(mach, beta_rad):
    """Planar oblique shock deflection angle theta (rad) from shock angle beta (rad)."""
    num = (mach * np.sin(beta_rad)) ** 2 - 1.0
    den = mach**2 * (GAMMA + np.cos(2.0 * beta_rad)) + 2.0
    return np.arctan((2.0 / np.tan(beta_rad)) * (num / den))


def oblique_shock(mach, beta_deg):
    """Post-shock ratios and deflection angle across a planar oblique shock."""
    b = np.radians(beta_deg)
    th = theta_from_beta(mach, b)
    mn1 = mach * np.sin(b)
    p_rat = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (mn1**2 - 1.0)
    rho_rat = (GAMMA + 1.0) * mn1**2 / ((GAMMA - 1.0) * mn1**2 + 2.0)
    mn2 = np.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * mn1**2) / (GAMMA * mn1**2 - 0.5 * (GAMMA - 1.0)))
    m2 = mn2 / np.sin(b - th)
    p0_rat = rho_rat ** (GAMMA / (GAMMA - 1.0)) * (
        (GAMMA + 1.0) / (2.0 * GAMMA * mn1**2 - (GAMMA - 1.0))
    ) ** (1.0 / (GAMMA - 1.0))
    return {
        "theta_deg": float(np.degrees(th)),
        "M2": float(m2),
        "p2_pinf": float(p_rat),
        "T2_Tinf": float(p_rat / rho_rat),
        "rho2_rhoinf": float(rho_rat),
        "p02_p01": float(p0_rat),
        "Cp2": float(2.0 / (GAMMA * mach**2) * (p_rat - 1.0)),
        "mu_deg": float(np.degrees(np.arcsin(1.0 / mach))),
    }


def _tm_rhs(theta_rad, state):
    vr, vt = state
    a_term = 0.5 * (GAMMA - 1.0) * (1.0 - vr**2 - vt**2)
    dvt = (vr * vt**2 - a_term * (2.0 * vr + vt / np.tan(theta_rad))) / (a_term - vt**2)
    return np.array([vt, dvt])


def taylor_maccoll(mach, beta_deg, step_deg=0.005):
    """Integrate the Taylor-Maccoll conical flow equations inward from beta to V_theta = 0."""
    sh = oblique_shock(mach, beta_deg)
    b = np.radians(beta_deg)
    d = np.radians(sh["theta_deg"])
    v2 = (2.0 / ((GAMMA - 1.0) * sh["M2"] ** 2) + 1.0) ** (-0.5)
    y = np.array([v2 * np.cos(b - d), -v2 * np.sin(b - d)])
    h = -np.radians(step_deg)
    t = b
    thetas = [t]
    states = [y]
    while True:
        k1 = _tm_rhs(t, y)
        k2 = _tm_rhs(t + 0.5 * h, y + 0.5 * h * k1)
        k3 = _tm_rhs(t + 0.5 * h, y + 0.5 * h * k2)
        k4 = _tm_rhs(t + h, y + h * k3)
        yn = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        tn = t + h
        if yn[1] >= 0.0:
            frac = -y[1] / (yn[1] - y[1])
            tc = t + frac * h
            yc = y + frac * (yn - y)
            thetas.append(tc)
            states.append(np.array([yc[0], 0.0]))
            break
        t, y = tn, yn
        thetas.append(t)
        states.append(y)

    th_arr = np.array(thetas)
    st_arr = np.array(states)
    vr, vt = st_arr[:, 0], st_arr[:, 1]
    v_sq = vr**2 + vt**2
    m_local = np.sqrt(2.0 / (GAMMA - 1.0) * v_sq / (1.0 - v_sq))
    iso_m2 = 1.0 + 0.5 * (GAMMA - 1.0) * sh["M2"] ** 2
    iso_loc = 1.0 + 0.5 * (GAMMA - 1.0) * m_local**2
    t_rat = sh["T2_Tinf"] * (iso_m2 / iso_loc)
    p_rat = sh["p2_pinf"] * (iso_m2 / iso_loc) ** (GAMMA / (GAMMA - 1.0))
    return {
        "theta_c_deg": float(np.degrees(th_arr[-1])),
        "theta_deg": np.degrees(th_arr),
        "Vr": vr,
        "Vt": vt,
        "M": m_local,
        "p_pinf": p_rat,
        "T_Tinf": t_rat,
        "shock": sh,
    }


def powerlaw_closed_form(mach, beta_deg, length_m, span_m, n_exp):
    """Closed-form inviscid geometry and aerodynamic metrics for a power-law wedge waverider."""
    sh = oblique_shock(mach, beta_deg)
    tt = np.tan(np.radians(sh["theta_deg"]))
    b = 0.5 * span_m
    sp = 2.0 * b * length_m * n_exp / (n_exp + 1.0)
    ab = sp * tt
    vol = tt * length_m**2 * b * 2.0 * n_exp**2 / ((n_exp + 1.0) * (2.0 * n_exp + 1.0))
    eta = vol ** (2.0 / 3.0) / sp
    cl = sh["Cp2"]
    cd_w = cl * tt
    return {
        "theta_w_deg": sh["theta_deg"],
        "Sp_m2": sp,
        "Ab_m2": ab,
        "V_m3": vol,
        "eta": eta,
        "CL_inv": cl,
        "CD_inv": cd_w,
        "LD_inv": 1.0 / tt,
    }


def cone_leading_edge(length_m, beta_deg, d_over_rs, n_pts=301):
    """Analytical leading-edge trace (x_LE, z_LE) for a flat-top cone-derived waverider."""
    b_rad = np.radians(beta_deg)
    l_cone = length_m / (1.0 - d_over_rs)
    rs = l_cone * np.tan(b_rad)
    d = d_over_rs * rs
    half_span = rs * np.sqrt(1.0 - d_over_rs**2)
    z = np.linspace(-half_span, half_span, n_pts)
    x_le = (np.sqrt(z**2 + d**2) - d) / np.tan(b_rad)
    sp = float(np.trapezoid(length_m - x_le, z))
    return {"z_m": z, "x_le_m": x_le, "W_m": 2.0 * half_span, "Rs_m": rs, "d_m": d, "Sp_m2": sp}


if __name__ == "__main__":
    fs = freestream_state(5.0, 25000.0, 30.0)
    tm = taylor_maccoll(5.0, 14.0, 0.005)
    cd_le = cone_leading_edge(30.0, 14.0, 0.62, n_pts=2001)
    pl = powerlaw_closed_form(5.0, 14.0, 30.0, cd_le["W_m"], 0.50)
    print(f"Freestream M=5.0, H=25 km: p_inf={fs['p']:.2f} Pa, T_inf={fs['T']:.2f} K, q_inf={fs['q']:.1f} Pa")
    print(f"Oblique shock (beta=14 deg): theta_w={pl['theta_w_deg']:.4f} deg, Cp2={pl['CL_inv']:.6f}")
    print(f"Taylor-Maccoll (beta=14 deg): theta_c={tm['theta_c_deg']:.4f} deg, p_c/p_inf={tm['p_pinf'][-1]:.4f}")
    print(f"Power-law (n=0.50): Sp={pl['Sp_m2']:.2f} m^2, V={pl['V_m3']:.2f} m^3, eta={pl['eta']:.4f}, (L/D)_inv={pl['LD_inv']:.2f}")
    print(f"Cone-derived (d/Rs=0.62): W={cd_le['W_m']:.2f} m, Sp={cd_le['Sp_m2']:.2f} m^2")
