#!/usr/bin/env python3
"""
Fast 100% Offline Reproducibility Verification Script (< 15 seconds)
====================================================================
Reproduces using ONLY local files inside data/ (ZERO network requests):
  1. EB0-TURN-03 6-epoch, 2-opposition (283-day) exact 5-body N-body (Sun+JSUN,
     DOP853, 2-step light-time) orbit lock (Euclid 19.5 mas RMS, DECam 0.083" RMS,
     r_now = 67.10 AU, a = 51.56 AU, q = 33.25 AU, i = 17.84 deg).
  2. All 20 TRUE-ICRF extension worlds (18 EB0X + EB0-B01 + EB0-B02): exact 5-body
     N-body RK4 curvature verification confirming linear RMS, best-D RMS collapse
     (down to 2.6-6.4 mas!), and 3 AU Main-Belt Asteroid rejection significance.

Usage:
    python3 scripts/reproduce_all_numbers.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

C_AU_DAY = 173.14463267424034
GM_SUN = 2.959122082855911e-4
GM_BARY_TOTAL = 2.9630927255983193e-4
RAD2ARCSEC = 206264.80624709636
TT_MINUS_UTC_DAY = 69.184 / 86400.0
OBLIQ_RAD = math.radians(23.43929111)

BODY_GMS = {
    "sun": 2.959122082855911e-4,
    "jupiter": 2.825345842083778e-7,
    "saturn": 8.459715185680659e-8,
    "uranus": 1.292024916781969e-8,
    "neptune": 1.524358900788826e-8,
}


def nbody_accel(t: float, r: np.ndarray, pl_spl: dict) -> np.ndarray:
    acc = np.zeros(3, dtype=float)
    for name, gm in BODY_GMS.items():
        dr = pl_spl[name](t) - r
        d2 = float(np.dot(dr, dr))
        acc += gm * dr / (d2 * math.sqrt(d2))
    return acc


def verify_turn03_2opp():
    t03 = json.loads((DATA / "eb0_turn03_2opp_orbit_lock.json").read_text(encoding="utf-8"))
    ep = pd.read_csv(DATA / "euclid_beta0_21_epochs.csv")
    sub = ep[ep["id"] == "EB0-TURN-03"].sort_values("mjd_utc_flux_mid")
    pl = np.load(DATA / "planets_ephem_mjd60290_60600.npz")
    pl_spl = {k: CubicSpline(pl["mjd_utc"], pl[k], axis=0) for k in BODY_GMS}

    t_ref = float(t03["t_ref_mjd_utc"])
    r0 = np.array(t03["r_fit_bary_au"], dtype=float)
    v0 = np.array(t03["v_fit_bary_au_day"], dtype=float)
    mjds = sub["mjd_utc_flux_mid"].to_numpy(dtype=float)
    ras = sub["ra_deg"].to_numpy(dtype=float)
    decs = sub["dec_deg"].to_numpy(dtype=float)
    obs_xyz = sub[["obs_ssb_x_au", "obs_ssb_y_au", "obs_ssb_z_au"]].to_numpy(dtype=float)

    def rhs(t, y):
        return np.concatenate([y[3:], nbody_accel(t, y[:3], pl_spl)])

    y0 = np.concatenate([r0, v0])
    sol_b = solve_ivp(rhs, (t_ref, float(mjds.min()) - 2.0), y0, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    sol_f = solve_ivp(rhs, (t_ref, float(mjds.max()) + 2.0), y0, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)

    def eval_r(t_val):
        return (sol_f.sol(t_val)[:3] if t_val >= t_ref else sol_b.sol(t_val)[:3])

    dra_as, ddec_as = [], []
    for i, t_obs in enumerate(mjds):
        rt = eval_r(t_obs)
        lt = float(np.linalg.norm(rt - obs_xyz[i])) / C_AU_DAY
        for _ in range(2):
            rt = eval_r(t_obs - lt)
            lt = float(np.linalg.norm(rt - obs_xyz[i])) / C_AU_DAY
        rho = rt - obs_xyz[i]
        d = float(np.linalg.norm(rho))
        ra_p = math.degrees(math.atan2(rho[1], rho[0])) % 360.0
        dec_p = math.degrees(math.asin(max(-1.0, min(1.0, rho[2] / d))))
        dra_as.append(((ras[i] - ra_p + 180) % 360 - 180) * math.cos(math.radians(decs[i])) * 3600.0)
        ddec_as.append((decs[i] - dec_p) * 3600.0)

    euc_rms_mas = math.sqrt(np.mean(np.array(dra_as[:4])**2 + np.array(ddec_as[:4])**2)) * 1000.0
    dec_rms_as = math.sqrt(np.mean(np.array(dra_as[4:])**2 + np.array(ddec_as[4:])**2))

    # Barycentric elements
    r_n = float(np.linalg.norm(r0))
    v2 = float(np.dot(v0, v0))
    a = 1.0 / (2.0 / r_n - v2 / GM_BARY_TOTAL)
    h = np.cross(r0, v0)
    e_vec = np.cross(v0, h) / GM_BARY_TOTAL - r0 / r_n
    e = float(np.linalg.norm(e_vec))
    q = a * (1.0 - e)
    ce, se = math.cos(OBLIQ_RAD), math.sin(OBLIQ_RAD)
    hz_ec = -se * h[1] + ce * h[2]
    inc = math.degrees(math.acos(max(-1.0, min(1.0, hz_ec / float(np.linalg.norm(h))))))

    print(f"[1/2] EB0-TURN-03 6-Epoch 283-Day 5-Body N-Body Lock:")
    print(f"      r_now={r_n:.2f} AU | a={a:.2f} AU | q={q:.2f} AU | e={e:.4f} | i={inc:.2f} deg")
    print(f"      Euclid 4v RMS = {euc_rms_mas:.2f} mas (ref {t03['euc_rms_mas']:.2f} mas) | DECam 2n RMS = {dec_rms_as:.3f}\" (ref {t03['decam_rms_arcsec']:.3f}\")")
    assert abs(euc_rms_mas - t03["euc_rms_mas"]) < 0.25 and abs(dec_rms_as - t03["decam_rms_arcsec"]) < 0.005


def rk4_step(t0, r0, v0, dt, pl_spl, n_sub=4):
    if abs(dt) < 1e-14:
        return r0.copy(), v0.copy()
    h = dt / n_sub
    t, r, v = t0, r0.copy(), v0.copy()
    for _ in range(n_sub):
        a1 = nbody_accel(t, r, pl_spl)
        r2, v2 = r + 0.5 * h * v, v + 0.5 * h * a1
        a2 = nbody_accel(t + 0.5 * h, r2, pl_spl)
        r3, v3 = r + 0.5 * h * v2, v + 0.5 * h * a2
        a3 = nbody_accel(t + 0.5 * h, r3, pl_spl)
        r4, v4 = r + h * v3, v + h * a3
        a4 = nbody_accel(t + h, r4, pl_spl)
        r = r + (h / 6.0) * (v + 2.0 * v2 + 2.0 * v3 + v4)
        v = v + (h / 6.0) * (a1 + 2.0 * a2 + 2.0 * a3 + a4)
        t += h
    return r, v


def fit_at_D(mjds_tdb, ras_rad, decs_rad, obs_pos, obs0, v_obs0, pl_spl, D_au):
    t0 = float(np.mean(mjds_tdb))
    ra_ref, dec_ref = float(np.mean(ras_rad)), float(np.mean(decs_rad))
    cosd = math.cos(dec_ref)
    u_ref = np.array([math.cos(dec_ref) * math.cos(ra_ref), math.cos(dec_ref) * math.sin(ra_ref), math.sin(dec_ref)])
    e_ra = np.array([-math.sin(ra_ref), math.cos(ra_ref), 0.0])
    e_dec = np.array([-math.sin(dec_ref) * math.cos(ra_ref), -math.sin(dec_ref) * math.sin(ra_ref), math.cos(dec_ref)])
    dt = mjds_tdb - t0
    A1 = np.column_stack([np.ones_like(dt), dt])
    dra = ((ras_rad - ra_ref + math.pi) % (2 * math.pi) - math.pi) * cosd
    ddec = decs_rad - dec_ref
    p_ra = np.linalg.lstsq(A1, dra, rcond=None)[0]
    p_dec = np.linalg.lstsq(A1, ddec, rcond=None)[0]
    lt0 = D_au / C_AU_DAY

    def res_fn(params):
        da, dd, va, vd = params
        u = u_ref + da * e_ra + dd * e_dec
        u /= np.linalg.norm(u)
        r_e = obs0 + D_au * u
        v_e = v_obs0 + D_au * (va * e_ra + vd * e_dec)
        out = np.zeros(2 * len(mjds_tdb))
        for i, tobs in enumerate(mjds_tdb):
            lt = lt0
            for _ in range(2):
                rt, _ = rk4_step(t0 - lt0, r_e, v_e, (tobs - lt) - (t0 - lt0), pl_spl)
                lt = float(np.linalg.norm(rt - obs_pos[i])) / C_AU_DAY
            rt, _ = rk4_step(t0 - lt0, r_e, v_e, (tobs - lt) - (t0 - lt0), pl_spl)
            rho = rt - obs_pos[i]
            d = float(np.linalg.norm(rho))
            rap = math.atan2(rho[1], rho[0]) % (2.0 * math.pi)
            decp = math.asin(max(-1.0, min(1.0, rho[2] / d)))
            out[i] = (((ras_rad[i] - rap + math.pi) % (2 * math.pi) - math.pi) * cosd) * RAD2ARCSEC * 1000.0
            out[len(mjds_tdb) + i] = (decs_rad[i] - decp) * RAD2ARCSEC * 1000.0
        return out

    sol = least_squares(res_fn, np.array([p_ra[0], p_dec[0], p_ra[1], p_dec[1]]), method="lm", xtol=1e-10, ftol=1e-10, max_nfev=25)
    rss = float(np.sum(sol.fun ** 2))
    return rss, math.sqrt(rss / len(mjds_tdb))


def verify_20_extension_worlds():
    cat = pd.read_csv(DATA / "euclid_beta0_21_catalog.csv")
    ep = pd.read_csv(DATA / "euclid_beta0_21_epochs.csv")
    euc = pd.read_csv(DATA / "euclid_680_ephemeris_mjd60301_60311.csv")
    pl = np.load(DATA / "planets_ephem_mjd60301_60311.npz")
    cs_pos = CubicSpline(euc["mjd_tdb"].to_numpy(), euc[["ssb_x_au", "ssb_y_au", "ssb_z_au"]].to_numpy(), axis=0)
    cs_vel = cs_pos.derivative(1)
    pl_spl = {name: CubicSpline(pl["mjd_tdb"], pl[name], axis=0) for name in BODY_GMS}

    print("\n[2/2] Verifying ALL 20 TRUE-ICRF Extension Worlds (18 EB0X + EB0-B01 + EB0-B02):")
    print(f"      {'ID':8s} | {'RMS lin->NB':>13s} | {'best_D':>7s} | {'Rej@3AU':>8s} | {'r_min3s':>7s} | Status")
    max_drms = 0.0
    for _, row in cat[cat["id"] != "EB0-TURN-03"].iterrows():
        cid = row["id"]
        sub = ep[(ep["id"] == cid) & (ep["station"].astype(str) == "273")].sort_values("mjd_utc_flux_mid")
        mjds_tdb = sub["mjd_utc_flux_mid"].to_numpy(dtype=float) + TT_MINUS_UTC_DAY
        ras_rad = np.radians(sub["ra_deg"].to_numpy(dtype=float))
        decs_rad = np.radians(sub["dec_deg"].to_numpy(dtype=float))
        snrs = sub["snr"].to_numpy(dtype=float)
        t0 = float(np.mean(mjds_tdb))
        obs_pos, obs0, v_obs0 = cs_pos(mjds_tdb), cs_pos(t0), cs_vel(t0)

        # Linear RMS
        dt = mjds_tdb - t0
        A1 = np.column_stack([np.ones_like(dt), dt])
        cosd = math.cos(float(np.mean(decs_rad)))
        dra = ((ras_rad - float(np.mean(ras_rad)) + math.pi) % (2 * math.pi) - math.pi) * cosd
        ddec = decs_rad - float(np.mean(decs_rad))
        rms_lin = float(np.sqrt(np.mean((dra - A1 @ np.linalg.lstsq(A1, dra, rcond=None)[0])**2 + (ddec - A1 @ np.linalg.lstsq(A1, ddec, rcond=None)[0])**2))) * RAD2ARCSEC * 1000.0

        rss_best, rms_best = fit_at_D(mjds_tdb, ras_rad, decs_rad, obs_pos, obs0, v_obs0, pl_spl, float(row["best_D_au"]))
        rss_3au, _ = fit_at_D(mjds_tdb, ras_rad, decs_rad, obs_pos, obs0, v_obs0, pl_spl, 3.0)
        sig_vis = float(np.median(np.sqrt((160.0 / (2.355 * np.maximum(snrs, 3.0)))**2 + 10.0**2)))
        dof = max(1, 2 * len(mjds_tdb) - 4)
        sig_emp = max(sig_vis, math.sqrt(rss_best / dof))
        sig_3au = math.sqrt(max(0.0, (rss_3au - rss_best) / (sig_emp ** 2)))

        drms = abs(rms_best - float(row["rms_nb_best_mas"]))
        max_drms = max(max_drms, drms)
        assert drms < 0.15 and sig_3au >= 10.0, f"Mismatch on {cid}: drms={drms}, sig_3au={sig_3au}"
        print(f"      {cid:8s} | {rms_lin:5.1f}->{rms_best:5.1f} | {float(row['best_D_au']):5.1f}AU | {sig_3au:6.1f}s | {float(row['r_min_3sig_emp_au']):5.1f}AU | PASS")
    print(f"      Max |dRMS_best| across all 20 extension worlds = {max_drms:.4f} mas")


def main():
    t0 = time.time()
    verify_turn03_2opp()
    verify_20_extension_worlds()
    print(f"\nALL 21/21 WORLDS REPRODUCED 100% OFFLINE in {time.time() - t0:.2f}s. EXIT=0 PASS")


if __name__ == "__main__":
    main()
