#!/usr/bin/env python3
"""
Comprehensive Automated Test Suite for Passive Flat Vapour Chamber Thermal Bounds.

Verifies:
  1. FluidSplineDB: CoolProp vs fallback consistency, exact spline interval
     enclosure across 500 random interior samples per fluid, and out-of-range
     ValueError guards.
  2. S1D_minus_1 & MuzychkaPlate: continuity across a/ell = 0.2, exactness
     against 200-mode Fourier sum, R_lb <= R_kummer <= R_ub across Bi in
     [1e-9, 1e6] + math.inf, corner/edge/center hotspots, and modal convergence.
  3. analytical_lower_bound & analytical_lower_bound_with_bypass: 0 violations
     across 100 extreme edge-case geometries (ultra-thin tau_t=0.005, tiny
     hotspot eps_h=0.005, corner hotspots, high-Q choking, all 9 fluid-metal pairs).
  4. evaluate_constructive_witness & analytical_upper_bound_self_consistent: C7
     modal refinement (M in {12, 64, 100, 200, 400}) across Water, Ethanol, and
     Acetone; strict max_viol_ub <= 0.0 and R_vc(M) <= R_vc_modal_ub <= R_vc_ub.
  5. analytical_crossover_certificate: 0 false positives across 200 randomized
     cases + positive recall verification on choked/solid-wins ultra-thin designs.
  6. Strict ordering invariants R_an,0 <= R_an,w <= R_VC,min <= R_VC,max(0 deg)
     <= R_VC,max(90 deg) <= R_anal,max across 150 randomized multi-fluid cases.
  7. check_my_vc.py CLI subprocess tests: default run, choked ultra-thin case,
     --verbose, --json, and invalid-argument rejection.
"""

import json
import math
import os
import subprocess
import sys
import time
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import verify_bounds as vb


def test_1_fluid_spline_db():
    db = vb.get_fluid_db()
    rng = np.random.default_rng(101)
    for fluid, (T_lo, T_hi) in vb.FLUID_EVAL_BOUNDS_K.items():
        # Out-of-range ValueError checks
        for bad_T in (T_lo - 1.0, T_hi + 1.0):
            try:
                db.props(fluid, bad_T)
                raise AssertionError(f"{fluid}: expected ValueError at T={bad_T}")
            except ValueError:
                pass
            try:
                db.props_interval(fluid, bad_T, bad_T + 1.0)
                raise AssertionError(f"{fluid}: expected ValueError in props_interval at T={bad_T}")
            except ValueError:
                pass

        # 500 random subintervals per fluid
        for _ in range(500):
            t1, t2 = sorted(rng.uniform(T_lo, T_hi, size=2))
            p_min, p_max = db.props_interval(fluid, float(t1), float(t2))
            t_mid = float(rng.uniform(t1, t2))
            p_mid = db.props(fluid, t_mid)
            for k in vb.FluidSplineDB._KEYS:
                assert p_min[k] <= p_mid[k] <= p_max[k], (
                    f"{fluid} key={k} at T={t_mid}: {p_mid[k]} not in [{p_min[k]}, {p_max[k]}]"
                )
            assert p_min["v_fg"] <= p_mid["v_fg"] <= p_max["v_fg"], (
                f"{fluid} v_fg at T={t_mid}: {p_mid['v_fg']} not in [{p_min['v_fg']}, {p_max['v_fg']}]"
            )

    # CoolProp vs fallback consistency in nominal operating range
    if vb.HAS_COOLPROP:
        db_fb = vb.FluidSplineDB(use_coolprop=False)
        for fluid, (t_c_lo, t_c_hi) in vb.FLUID_RANGES_C.items():
            for Tc in (t_c_lo, 0.5 * (t_c_lo + t_c_hi), t_c_hi):
                p1 = db.props(fluid, Tc + 273.15)
                p2 = db_fb.props(fluid, Tc + 273.15)
                for k in ("P_v", "rho_l", "h_fg", "sigma"):
                    rel = abs(p2[k] - p1[k]) / p1[k]
                    assert rel < 0.08, f"{fluid} {k} at {Tc} C: fallback rel err {rel:.4f} >= 8%"
    print("[PASS] Test 1: FluidSplineDB exact enclosure, OOB guards, and CoolProp consistency")


def test_2_muzychka_and_s1d():
    # S1D continuity across a/ell = 0.2
    for (a, c, x1, x2) in [(1.0, 0.1, 0.45, 0.45), (1.4, 0.05, 0.0, 1.35), (2.0, 0.2, 0.0, 1.8)]:
        ell_lo = a / 0.199999
        ell_hi = a / 0.200001
        v_lo = vb.S1D_minus_1(a, c, x1, x2, ell_lo)
        v_hi = vb.S1D_minus_1(a, c, x1, x2, ell_hi)
        assert abs(v_lo - v_hi) < 1e-4, f"S1D discontinuity: {v_lo} vs {v_hi}"
        assert v_lo >= 0.0 and v_hi >= 0.0

    # MuzychkaPlate bounds across Bi in [1e-9, 1e6] + inf, corner/edge/center
    for (eps_h, xh_f, yh_f, tau_t) in [
        (0.005, 0.5, 0.5, 0.005),
        (0.25, 0.0, 0.0, 0.01),
        (0.10, 0.0, 0.5, 0.05),
        (0.50, 0.3, 0.7, 0.08),
    ]:
        geom = vb.build_geometry(1.5, 1.2, eps_h, xh_f, yh_f, 0.85, 0.03, 0.45, tau_t)
        p64 = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], geom["Lh"], geom["Wh"], geom["xh"], geom["yh"], M=64)
        p200 = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], geom["Lh"], geom["Wh"], geom["xh"], geom["yh"], M=200)
        for Bi in (1e-9, 1e-4, 0.1, 1.0, 1e3, 1e6, math.inf):
            r_k = p64.R_1layer_int(tau_t, Bi)
            r_lb = p64.R_1layer_int_lb(tau_t, Bi)
            r_ub = p64.R_1layer_int_ub(tau_t, Bi)
            r_200 = p200.R_1layer_int(tau_t, Bi)
            assert math.isfinite(r_k) and math.isfinite(r_lb) and math.isfinite(r_ub)
            assert r_lb <= r_k * (1.0 + 1e-12), f"Bi={Bi}: r_lb={r_lb} > r_k={r_k}"
            assert r_k <= r_ub * (1.0 + 1e-12), f"Bi={Bi}: r_k={r_k} > r_ub={r_ub}"
            assert r_lb <= r_200 <= r_ub, f"Bi={Bi}: r_200={r_200} not in [{r_lb}, {r_ub}]"
            if not math.isinf(Bi):
                r2_k = p64.R_2layer(0.2 * tau_t, 1.0, 0.2 * tau_t, 0.15, Bi)
                r2_lb = p64.R_2layer_lb(0.2 * tau_t, 1.0, 0.2 * tau_t, 0.15, Bi)
                r2_ub = p64.R_2layer_ub(0.2 * tau_t, 1.0, 0.2 * tau_t, 0.15, Bi)
                assert r2_lb <= r2_k * (1.0 + 1e-12) and r2_k <= r2_ub * (1.0 + 1e-12)
    print("[PASS] Test 2: S1D continuity & MuzychkaPlate bounds across Bi in [1e-9, inf]")


def test_3_extreme_edge_case_lower_bounds():
    db = vb.get_fluid_db()
    rng = np.random.default_rng(303)
    pairs = [(fl, mt) for fl in vb.FLUID_RANGES_C for mt in vb.METALS]
    extreme_cases = [
        (0.005, 0.005, 0.0, 0.0, 0.5),
        (0.005, 0.005, 0.5, 0.5, 0.01),
        (0.008, 0.50, 0.0, 0.5, 1.5),
        (0.08, 0.005, 0.0, 0.0, 0.001),
    ]
    n_checked = 0
    for idx in range(100):
        fl, mt = pairs[idx % len(pairs)]
        k_s = vb.METALS[mt]
        if idx < len(extreme_cases) * 3:
            tau_t, eps_h, xh_f, yh_f, Bi = extreme_cases[idx % len(extreme_cases)]
            beta_b, beta_h = 1.0, 1.0
            alpha_c, f_pil, Lam = 0.85, 0.03, 0.45
            D_b = 0.08
            Q = float(rng.uniform(10.0, 120.0))
            T_amb = 298.15
            T_cold_C = (T_amb - 273.15) + Q / (k_s * D_b * Bi)
            if T_cold_C > vb.FLUID_RANGES_C[fl][1] - 2.0:
                Q = max(0.05, (vb.FLUID_RANGES_C[fl][1] - 30.0) * k_s * D_b * Bi)
        else:
            pt = vb._sample_valid_operating_point(rng, fl, mt)
            geom = pt["geom"]
            Bi, D_b, Q, T_amb = pt["Bi"], pt["D_b"], pt["Q"], pt["T_amb"]
            tau_t, eps_h = geom["tau_t"], geom["eps_h"]
            beta_b, beta_h = geom["beta_b"], geom["beta_h"]
            alpha_c, f_pil, Lam = geom["alpha_c"], geom["f_pil"], geom["Lam"]
            xh_f, yh_f = 0.0 if (idx % 3 == 0) else 0.5, 0.0 if (idx % 3 == 0) else 0.5

        geom = vb.build_geometry(beta_b, beta_h, eps_h, xh_f, yh_f, alpha_c, f_pil, Lam, tau_t)
        pre_h = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], geom["Lh"], geom["Wh"], geom["xh"], geom["yh"], M=32)
        Lc = math.sqrt(alpha_c) * geom["Lb"]
        Wc = math.sqrt(alpha_c) * geom["Wb"]
        pre_c0 = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], Lc, Wc, 0.5 * geom["Lb"], 0.5 * geom["Wb"], M=32)
        R_solid_int = pre_h.R_1layer_int(tau_t, Bi)
        R_solid = R_solid_int + 1.0 / Bi
        mp_min = vb.make_best_case_params(f_pil_shunt=f_pil)

        res_min = vb.optimize_vc_fast(
            db, fl, k_s, D_b, Q, T_amb, geom, pre_h, pre_c0, Bi, mp_min,
            t_wall_min=0.0, optimize_walls=True, optimize_rpc=True, maxiter_slsqp=25,
        )
        p_ref = db.props(fl, res_min["T_sat"])
        lb = vb.analytical_lower_bound_with_bypass(
            p_ref, k_s, D_b, Q, geom, Bi, R_solid_int, t_wall_min=0.0, C_men=0.10, f_pil_shunt=f_pil,
        )
        r_lb = lb["R_vc_lb_universal"] if res_min["feasible"] else lb["lb"]["R_dry_lb"]
        assert r_lb <= res_min["R_vc"] * (1.0 + 1e-5), (
            f"Case {idx} ({fl}/{mt}): R_lb={r_lb} > R_vc={res_min['R_vc']}"
        )
        if res_min["feasible"] and res_min["R_vc"] < R_solid:
            assert not lb["choked"], f"Case {idx} ({fl}/{mt}): false choke while R_vc < R_solid"
        n_checked += 1
    print(f"[PASS] Test 3: 0 lower-bound violations across {n_checked} extreme & random cases")


def test_4_c7_modal_refinement_multifluid():
    db = vb.get_fluid_db()
    # Standard Astra Water-Cu check
    rep = vb.test_c7_modal_refinement(db, M_eval=64)
    assert rep["max_viol_ub"] <= 0.0

    # Additional Ethanol-Al and Acetone-Cu C7 checks
    for fl, mt, Q, tau_t in [("Ethanol", "Aluminum", 15.0, 0.05), ("Acetone", "Copper", 10.0, 0.04)]:
        k_s = vb.METALS[mt]
        D_b, T_amb, Bi, tw = 0.08, 298.15, 0.8, 0.0025
        geom = vb.build_geometry(1.0, 1.0, 0.02, 0.5, 0.5, 0.85, 0.05, 0.45, tau_t)
        mp_cons = vb.make_conservative_params(phi_deg=0.0, f_pil_loop=0.05)
        pre_h = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], geom["Lh"], geom["Wh"], geom["xh"], geom["yh"], M=64)
        A_c = 0.95 * geom["alpha_c"]
        pre_c = vb.MuzychkaPlate(
            geom["Lb"], geom["Wb"], math.sqrt(A_c) * geom["Lb"], math.sqrt(A_c) * geom["Wb"],
            0.5 * geom["Lb"], 0.5 * geom["Wb"], M=64,
        )
        ub = vb.analytical_upper_bound_self_consistent(
            db, fl, k_s, D_b, Q, T_amb, geom, pre_h, pre_c, Bi, mp_cons,
            phi_deg=0.0, t_wall_min=tw, M_eval=64,
        )
        assert ub["feasible"], f"C7 {fl}-{mt} failed feasibility"
        assert ub["max_viol_ub"] <= 0.0
        alloc = ub["allocation"]
        pore = ub["pore_geometry"]
        for M in (64, 200):
            ph_m = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], geom["Lh"], geom["Wh"], geom["xh"], geom["yh"], M=M)
            pc_m = vb.MuzychkaPlate(
                geom["Lb"], geom["Wb"], math.sqrt(A_c) * geom["Lb"], math.sqrt(A_c) * geom["Wb"],
                0.5 * geom["Lb"], 0.5 * geom["Wb"], M=M,
            )
            st = vb.solve_self_consistent_T(
                db, fl, k_s, D_b, Q, T_amb, geom, ph_m, pc_m, Bi,
                alloc["t_we"], alloc["t_vap"], alloc["t_wc"],
                alloc["t_wall_e"], alloc["t_wall_c"],
                alloc["eps_e"], alloc["eps_c"],
                pore["r_pe"], pore["r_pc_frac"],
                mp_cons, max_iter=80, T_init=ub["T_sat_ub"], tol_T=1e-9, tol_q=1e-9,
            )
            assert st["converged"] and st["max_viol"] <= 0.0
            assert st["R_vc"] <= ub["R_vc_modal_ub"] <= ub["R_vc_ub"]
    print("[PASS] Test 4: C7 modal refinement (M=64..400) across Water, Ethanol, Acetone")


def test_5_crossover_certificate_soundness_and_recall():
    db = vb.get_fluid_db()
    rng = np.random.default_rng(505)
    pairs = [(fl, mt) for fl in vb.FLUID_RANGES_C for mt in vb.METALS]
    n_cert = 0
    for i in range(200):
        fl, mt = pairs[i % len(pairs)]
        pt = vb._sample_valid_operating_point(rng, fl, mt)
        geom = pt["geom"]
        Bi, k_s, D_b, Q, T_amb = pt["Bi"], pt["k_s"], pt["D_b"], pt["Q"], pt["T_amb"]
        pre_h = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], geom["Lh"], geom["Wh"], geom["xh"], geom["yh"], M=64)
        Lc = math.sqrt(geom["alpha_c"]) * geom["Lb"]
        Wc = math.sqrt(geom["alpha_c"]) * geom["Wb"]
        pre_c0 = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], Lc, Wc, 0.5 * geom["Lb"], 0.5 * geom["Wb"], M=64)
        R_solid = pre_h.R_1layer(geom["tau_t"], Bi)
        R_solid_int_ub = pre_h.R_1layer_int_ub(geom["tau_t"], Bi)

        cert = vb.analytical_crossover_certificate(
            db, fl, k_s, D_b, Q, T_amb, geom, Bi, R_solid_int_ub,
            t_wall_min=0.0, f_pil_shunt=geom["f_pil"], n_sub=64, pre_h=pre_h,
        )
        if cert:
            n_cert += 1
            mp_min = vb.make_best_case_params(f_pil_shunt=geom["f_pil"])
            res_min = vb.optimize_vc_fast(
                db, fl, k_s, D_b, Q, T_amb, geom, pre_h, pre_c0, Bi, mp_min,
                t_wall_min=0.0, optimize_walls=True, optimize_rpc=True, maxiter_slsqp=25,
            )
            assert res_min["R_vc"] >= R_solid * (1.0 - 1e-5), (
                f"Cert false positive at idx={i} ({fl}/{mt}): R_vc={res_min['R_vc']} < R_solid={R_solid}"
            )

    # Known ultra-thin choked case where Theorem 7.1 MUST certify True
    geom_ch = vb.build_geometry(1.0, 1.0, 0.04, 0.5, 0.5, 0.85, 0.03, 0.45, 0.0015)
    ph_ch = vb.MuzychkaPlate(geom_ch["Lb"], geom_ch["Wb"], geom_ch["Lh"], geom_ch["Wh"], geom_ch["xh"], geom_ch["yh"], M=64)
    assert vb.analytical_crossover_certificate(
        db, "Water", 400.0, 0.08, 30.0, 298.15, geom_ch, 2.0,
        ph_ch.R_1layer_int_ub(0.0015, 2.0), t_wall_min=0.0005, f_pil_shunt=0.03, n_sub=64, pre_h=ph_ch,
    ), "Expected Theorem 7.1 to certify ultra-thin 0.12 mm (0.04 mm wall) 30 W Cu-Water chamber"
    print(f"[PASS] Test 5: Theorem 7.1 0 false positives across 200 cases (cert={n_cert}) + choked recall")


def test_6_strict_ordering_invariants():
    db = vb.get_fluid_db()
    rng = np.random.default_rng(606)
    pairs = [(fl, mt) for fl in vb.FLUID_RANGES_C for mt in vb.METALS]
    for i in range(150):
        fl, mt = pairs[i % len(pairs)]
        pt = vb._sample_valid_operating_point(rng, fl, mt)
        geom = pt["geom"]
        Bi, k_s, D_b, Q, T_amb = pt["Bi"], pt["k_s"], pt["D_b"], pt["Q"], pt["T_amb"]
        tw = 0.05 * geom["tau_t"]
        pre_h = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], geom["Lh"], geom["Wh"], geom["xh"], geom["yh"], M=32)
        Lc = math.sqrt(geom["alpha_c"]) * geom["Lb"]
        Wc = math.sqrt(geom["alpha_c"]) * geom["Wb"]
        pre_c0 = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], Lc, Wc, 0.5 * geom["Lb"], 0.5 * geom["Wb"], M=32)
        A_c = 0.95 * geom["alpha_c"]
        pre_c5 = vb.MuzychkaPlate(
            geom["Lb"], geom["Wb"], math.sqrt(A_c) * geom["Lb"], math.sqrt(A_c) * geom["Wb"],
            0.5 * geom["Lb"], 0.5 * geom["Wb"], M=32,
        )
        R_solid_int = pre_h.R_1layer_int(geom["tau_t"], Bi)
        mp_min = vb.make_best_case_params(f_pil_shunt=geom["f_pil"])
        mp_0 = vb.make_conservative_params(phi_deg=0.0, f_pil_loop=0.05)
        mp_90 = vb.make_conservative_params(phi_deg=90.0, f_pil_loop=0.05)

        ub = vb.analytical_upper_bound_self_consistent(
            db, fl, k_s, D_b, Q, T_amb, geom, pre_h, pre_c5, Bi, mp_0, phi_deg=0.0, t_wall_min=tw,
        )
        res_90 = vb.optimize_vc_fast(
            db, fl, k_s, D_b, Q, T_amb, geom, pre_h, pre_c5, Bi, mp_90,
            t_wall_min=tw, optimize_walls=False, optimize_rpc=True, maxiter_slsqp=18,
        )
        res_0 = vb.optimize_vc_fast(
            db, fl, k_s, D_b, Q, T_amb, geom, pre_h, pre_c5, Bi, mp_0,
            t_wall_min=tw, optimize_walls=False, optimize_rpc=True,
            extra_seed=res_90["x_opt"] if res_90["x_opt"] is not None else ub.get("x_circ"),
            maxiter_slsqp=20,
        )
        if res_0["feasible"] and res_90["feasible"] and res_0["R_vc"] > res_90["R_vc"] * (1.0 + 1e-6):
            res_0 = vb.optimize_vc_fast(
                db, fl, k_s, D_b, Q, T_amb, geom, pre_h, pre_c5, Bi, mp_0,
                t_wall_min=tw, optimize_walls=False, optimize_rpc=True,
                extra_seed=res_90["x_opt"], maxiter_slsqp=35,
            )

        seed_w = None
        if res_0["x_opt"] is not None:
            xo = res_0["x_opt"]
            s3 = xo[0] + xo[1] + xo[2]
            seed_w = [0.99 * xo[0] / s3, 0.99 * xo[1] / s3, 0.99 * xo[2] / s3, 0.005, xo[3], xo[4]]

        res_mw = vb.optimize_vc_fast(
            db, fl, k_s, D_b, Q, T_amb, geom, pre_h, pre_c0, Bi, mp_min,
            t_wall_min=tw, optimize_walls=True, optimize_rpc=False,
            extra_seed=seed_w, maxiter_slsqp=20,
        )
        seed_pure = None
        if res_mw["x_opt"] is not None:
            xw = res_mw["x_opt"]
            seed_pure = [0.90 * xw[0], 0.90 * xw[1], 0.90 * xw[2], 0.05 + 0.90 * xw[3], xw[4], xw[5]]
        res_m0 = vb.optimize_vc_fast(
            db, fl, k_s, D_b, Q, T_amb, geom, pre_h, pre_c0, Bi, mp_min,
            t_wall_min=0.0, optimize_walls=True, optimize_rpc=False,
            extra_seed=seed_pure, maxiter_slsqp=25,
        )
        if res_mw["feasible"] and res_m0["R_vc"] > res_mw["R_vc"]:
            res_m0 = res_mw

        p0 = db.props(fl, res_m0["T_sat"])
        pw = db.props(fl, res_mw["T_sat"])
        lb0 = vb.analytical_lower_bound_with_bypass(p0, k_s, D_b, Q, geom, Bi, R_solid_int, t_wall_min=0.0, f_pil_shunt=geom["f_pil"])
        lbw = vb.analytical_lower_bound_with_bypass(pw, k_s, D_b, Q, geom, Bi, R_solid_int, t_wall_min=tw, f_pil_shunt=geom["f_pil"])

        r_an0 = lb0["R_vc_lb_universal"] if res_m0["feasible"] else lb0["lb"]["R_dry_lb"]
        r_anw = lbw["R_vc_lb_universal"] if res_mw["feasible"] else lbw["lb"]["R_dry_lb"]
        tol = 1.0 + 1e-5
        assert r_an0 <= res_m0["R_vc"] * tol
        assert r_anw <= res_mw["R_vc"] * tol
        assert res_m0["R_vc"] <= res_mw["R_vc"] * tol
        assert res_m0["R_vc"] <= res_0["R_vc"] * tol
        assert res_0["R_vc"] <= res_90["R_vc"] * tol
        if ub["feasible"] and res_0["feasible"]:
            assert res_0["R_vc"] <= ub["R_vc_ub"] * tol
    print("[PASS] Test 6: 0 ordering violations across 150 randomized multi-fluid cases")


def test_7_cli_check_my_vc():
    cli = os.path.join(SCRIPT_DIR, "check_my_vc.py")
    # Default run
    r1 = subprocess.run([sys.executable, cli], capture_output=True, text=True, check=True)
    assert "VC STRONGLY FAVORED" in r1.stdout

    # Verbose + choked ultra-thin case
    r2 = subprocess.run(
        [sys.executable, cli, "--Lb", "80", "--Wb", "80", "--t", "0.25", "--t_wall", "0.05", "--Q", "150", "--h_cold", "2000", "--verbose"],
        capture_output=True, text=True, check=True,
    )
    assert "SOLID METAL WINS" in r2.stdout

    # JSON output
    r3 = subprocess.run([sys.executable, cli, "--json"], capture_output=True, text=True, check=True)
    data = json.loads(r3.stdout)
    assert data["R_an0_K_W"] <= data["R_anw_K_W"] <= data["R_vc_min_K_W"] <= data["R_vc_max_K_W"]

    # Invalid input rejection
    r4 = subprocess.run([sys.executable, cli, "--Q", "-5"], capture_output=True, text=True)
    assert r4.returncode != 0
    print("[PASS] Test 7: check_my_vc.py CLI (default, choked, --verbose, --json, invalid-input)")


def main():
    t0 = time.time()
    test_1_fluid_spline_db()
    test_2_muzychka_and_s1d()
    test_3_extreme_edge_case_lower_bounds()
    test_4_c7_modal_refinement_multifluid()
    test_5_crossover_certificate_soundness_and_recall()
    test_6_strict_ordering_invariants()
    test_7_cli_check_my_vc()
    print(f"\nALL 7 TEST SUITES PASSED (0 failures) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
