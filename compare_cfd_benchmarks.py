"""
Standalone comparison of verify_bounds.py against six published 3D
Navier-Stokes / Darcy-Brinkman CFD benchmarks:
  1. Xiao & Faghri (2008) / Purdue 100 x 100 x 35 mm Cu-Water chamber
  2. Ultra-thin 10 x 20 x 1.60 mm Cu-Water coupled 3D multiphase chamber
  3. Ranjan, Murthy & Garimella (2012) 20 x 20 x 1.0 mm high-flux micro-VC
  4. Patankar, Weibel & Garimella (2018) 100 x 100 x 0.50 mm ultra-thin VC
  5. Koito, Imura, Mochizuki & Saito (2006) 80 x 80 x 5.0 mm column-supported VC
  6. Chen, Lin, Chang & Wang (2015) 60 x 60 x 2.0 mm rectangular micro-grooved VC

Does not modify verify_bounds.py or any other repository files.
"""

import math
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import verify_bounds as vb


def _run_opt_best(db, fluid, k_s, D_b, Q, T_amb, geom, pre_h, pre_c0, Bi, mp_best, tw_min):
    r_w = vb.optimize_vc_fast(
        db, fluid, k_s, D_b, Q, T_amb, geom, pre_h, pre_c0, Bi,
        mp_best, t_wall_min=tw_min, optimize_walls=True, optimize_rpc=True, maxiter_slsqp=30,
    )
    r_nw = vb.optimize_vc_fast(
        db, fluid, k_s, D_b, Q, T_amb, geom, pre_h, pre_c0, Bi,
        mp_best, t_wall_min=tw_min, optimize_walls=False, optimize_rpc=True, maxiter_slsqp=30,
    )
    cands = [r for r in (r_w, r_nw) if r.get("feasible", False)]
    if not cands:
        return r_w
    return min(cands, key=lambda r: r["R_vc"])


def _eval_benchmark_case(db, *, label: str, D_b: float, beta_b: float, tau_t: float,
                         t_wall_mm: float, t_wick_mm: float, t_vap_mm: float,
                         alpha_c: float, f_pil: float, lam: float, eps_h: float,
                         eps_w: float, r_p_um: float, wick_model: str,
                         Q: float, h_cold: float, T_amb: float,
                         cfd_tot_range=None, cfd_int_range=None,
                         tau_w_fixed: float = 2.0, sigma_c_fixed: float = 0.10,
                         c_men_fixed: float = 0.20):
    fluid = "Water"
    k_s = 400.0
    Bi = h_cold * D_b / k_s
    scale = 1.0 / (k_s * D_b)
    r_cold = (1.0 / Bi) * scale
    tw = (t_wall_mm * 1e-3) / D_b
    t_wick = (t_wick_mm * 1e-3) / D_b
    t_vap = (t_vap_mm * 1e-3) / D_b

    geom = vb.build_geometry(beta_b, 1.0, eps_h, 0.5, 0.5, alpha_c, f_pil, lam, tau_t)
    pre_h = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], geom["Lh"], geom["Wh"], geom["xh"], geom["yh"], M=64)
    lc = math.sqrt(alpha_c) * geom["Lb"]
    wc = math.sqrt(alpha_c) * geom["Wb"]
    pre_c = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], lc, wc, 0.5 * geom["Lb"], 0.5 * geom["Wb"], M=64)

    r_sol_int_dim = pre_h.R_1layer_int(tau_t, Bi)
    r_sol_int_ub_dim = pre_h.R_1layer_int_ub(tau_t, Bi)
    r_sol = (r_sol_int_dim + 1.0 / Bi) * scale

    mp_best = vb.make_best_case_params(f_pil_shunt=f_pil)
    mp_cons = vb.make_conservative_params(phi_deg=0.0, f_pil_loop=f_pil)
    mp_fixed = dict(mp_best)
    mp_fixed["wick_model"] = wick_model
    mp_fixed["tau"] = tau_w_fixed
    mp_fixed["sigma_c"] = sigma_c_fixed
    mp_fixed["C_men"] = c_men_fixed
    mp_fixed["f_pil_loop"] = f_pil
    mp_fixed["k_pil_ratio"] = 1.0

    res_min = _run_opt_best(db, fluid, k_s, D_b, Q, T_amb, geom, pre_h, pre_c, Bi, mp_best, tw)
    t_sat_ref = res_min["T_sat"]
    p_ref = db.props(fluid, t_sat_ref)
    lb0 = vb.analytical_lower_bound_with_bypass(
        p_ref, k_s, D_b, Q, geom, Bi, r_sol_int_dim, t_wall_min=0.0, C_men=0.10, f_pil_shunt=f_pil,
    )
    lbw = vb.analytical_lower_bound_with_bypass(
        p_ref, k_s, D_b, Q, geom, Bi, r_sol_int_dim, t_wall_min=tw, C_men=0.10, f_pil_shunt=f_pil,
    )
    r_an0 = lb0["R_vc_lb_universal"] * scale
    r_anw = lbw["R_vc_lb_universal"] * scale
    r_min = res_min["R_vc"] * scale

    st_fixed = vb.solve_self_consistent_T(
        db, fluid, k_s, D_b, Q, T_amb, geom, pre_h, pre_c, Bi,
        t_wick, t_vap, t_wick, tw, tw, eps_w, eps_w, (r_p_um * 1e-6) / D_b, 1.0, mp_fixed,
        max_iter=40, tol_T=1e-7, tol_q=1e-7,
    )
    r_fixed = st_fixed["R_vc"] * scale

    res_max = vb.optimize_vc_fast(
        db, fluid, k_s, D_b, Q, T_amb, geom, pre_h, pre_c, Bi,
        mp_cons, t_wall_min=tw, optimize_walls=False, optimize_rpc=True, maxiter_slsqp=30,
    )
    r_max = res_max["R_vc"] * scale

    cert = vb.analytical_crossover_certificate(
        db, fluid, k_s, D_b, Q, T_amb, geom, Bi, r_sol_int_ub_dim,
        t_wall_min=tw, f_pil_shunt=f_pil,
    )

    assert r_an0 <= r_anw + 1e-9, f"{label}: R_an0={r_an0} > R_anw={r_anw}"
    assert r_anw <= r_min + 1e-9, f"{label}: R_anw={r_anw} > R_min={r_min}"
    assert r_min <= r_max + 1e-9, f"{label}: R_min={r_min} > R_max={r_max}"

    cfd_pass = True
    if cfd_tot_range is not None:
        cfd_pass = cfd_pass and (r_an0 <= cfd_tot_range[0] + 1e-9)
    if cfd_int_range is not None:
        cfd_pass = cfd_pass and ((r_an0 - r_cold) <= cfd_int_range[0] + 1e-9)
    assert cfd_pass, f"{label}: CFD lower-bound violation R_an0={r_an0} vs CFD={cfd_tot_range}"

    return dict(
        label=label, Q=Q, h_cold=h_cold, Bi=Bi, r_cold=r_cold,
        r_solid=r_sol, r_an0=r_an0, r_anw=r_anw, r_min=r_min,
        r_fixed=r_fixed, r_max=r_max,
        r_an0_int=r_an0 - r_cold, r_anw_int=r_anw - r_cold,
        r_min_int=r_min - r_cold, r_fixed_int=r_fixed - r_cold,
        r_max_int=r_max - r_cold,
        ic_best=100.0 * (r_sol - r_min) / r_sol,
        ic_fixed=100.0 * (r_sol - r_fixed) / r_sol,
        T_sat_min_C=res_min["T_sat"] - 273.15,
        T_sat_fixed_C=st_fixed["T_sat"] - 273.15,
        min_feas=res_min.get("feasible", False),
        max_feas=res_max.get("feasible", False),
        fixed_viol=st_fixed["max_viol"],
        thm71=cert,
        cfd_tot_range=cfd_tot_range,
        cfd_int_range=cfd_int_range,
        cfd_pass=cfd_pass,
    )


def benchmark_1_xiao_faghri(db):
    print("=" * 108)
    print("BENCHMARK 1: Xiao & Faghri (2008) / Purdue 3D Full-CFD Benchmark (100 x 100 x 35 mm Cu-Water)")
    print("  Q = 500 W, h_cold = 5000 W/(m^2*K) (Bi = 1.25, R_cold = 0.0200 K/W), T_amb = 300.0 K")
    print("  Published 3D CFD reference: R_total,CFD ~ 0.032 - 0.054 K/W, R_int,CFD ~ 0.014 - 0.034 K/W")
    print("=" * 108)
    summary = []
    for label, eps_h, lam, cfd_tot, cfd_int in (
        ("Xiao & Faghri (2008) Localized (eps_h=0.04)", 0.04, 0.45, (0.032, 0.054), (0.014, 0.034)),
        ("Xiao & Faghri (2008) Full-Face (eps_h=1.00)", 1.00, 0.25, (0.032, 0.054), (0.014, 0.034)),
    ):
        res = _eval_benchmark_case(
            db, label=label, D_b=0.10, beta_b=1.0, tau_t=0.35,
            t_wall_mm=4.0, t_wick_mm=2.0, t_vap_mm=23.0,
            alpha_c=0.8464, f_pil=0.0, lam=lam, eps_h=eps_h,
            eps_w=0.90, r_p_um=220.0, wick_model="hs_upper",
            Q=500.0, h_cold=5000.0, T_amb=300.0,
            cfd_tot_range=cfd_tot, cfd_int_range=cfd_int,
        )
        print(
            f"{label:<45} | R_sol={res['r_solid']:.5f} R_an0={res['r_an0']:.5f} "
            f"R_anW={res['r_anw']:.5f} R_min={res['r_min']:.5f} R_fix={res['r_fixed']:.5f} "
            f"R_max={res['r_max']:.5f} | viol={res['fixed_viol']:.1e}"
        )
        summary.append(res)
    return summary


def benchmark_2_ultrathin_cfd(db):
    print("\n" + "=" * 124)
    print("BENCHMARK 2: Ultra-Thin 10 x 20 x 1.60 mm Coupled 3D Multiphase CFD Benchmark (Cu-Water, T_amb = 298.15 K)")
    print("  D_b = 0.014142 m, beta_b = 2.0, tau_t = 0.11314, t_wall = 0.30 mm, t_wick = 0.30 mm, t_vap = 0.40 mm")
    print("  Paper wick: eps = 0.68, r_p = 15 um, centered 1 x 1 mm heater (eps_h = 0.005, 500-2000 W/cm^2)")
    print("=" * 124)
    D_b = math.sqrt(0.010 * 0.020)
    tau_t = 1.60e-3 / D_b
    alpha_c = (9.4 * 19.4) / 200.0
    T_hi_f = vb.FLUID_EVAL_BOUNDS_K["Water"][1]

    hdr = (
        f"{'Q':>4} {'h_cold':>7} {'Bi':>7} | {'R_sol':>7} {'R_an0':>7} {'R_anW':>7} {'R_min':>7} "
        f"{'R_pap':>7} {'R_max':>7} | {'Tmax_min':>8} {'Tmax_pap':>8} {'Ic_best':>7} {'Thm7.1':>6} | {'Status'}"
    )
    print(hdr)
    print("-" * len(hdr))
    summary = []
    for Q in (5.0, 10.0, 20.0):
        for h_cold in (500.0, 1500.0, 5000.0):
            Bi = h_cold * D_b / 400.0
            T_cold = 298.15 + Q / (h_cold * 2.0e-4)
            if T_cold > T_hi_f:
                print(
                    f"{Q:4.0f} {h_cold:7.0f} {Bi:7.5f} | {'--':>7} {'--':>7} {'--':>7} {'--':>7} "
                    f"{'--':>7} {'--':>7} | {'--':>8} {'--':>8} {'--':>7} {'--':>6} | "
                    f"OOB (T_cold={T_cold - 273.15:.1f} C > 170 C)"
                )
                continue
            res = _eval_benchmark_case(
                db, label=f"UltraThin 10x20x1.6 (Q={Q:.0f}W, h={h_cold:.0f})",
                D_b=D_b, beta_b=2.0, tau_t=tau_t,
                t_wall_mm=0.30, t_wick_mm=0.30, t_vap_mm=0.40,
                alpha_c=alpha_c, f_pil=0.0, lam=0.45, eps_h=0.005,
                eps_w=0.68, r_p_um=15.0, wick_model="hs_upper",
                Q=Q, h_cold=h_cold, T_amb=298.15,
            )
            tmax_min = (298.15 + Q * res["r_min"]) - 273.15
            tmax_pap = (298.15 + Q * res["r_fixed"]) - 273.15
            pap_note = "papOK" if res["fixed_viol"] <= 1e-5 else f"papViol({res['fixed_viol']:.2f})"
            cons_note = "consOK" if res["max_feas"] else "consDry"
            print(
                f"{Q:4.0f} {h_cold:7.0f} {Bi:7.5f} | {res['r_solid']:7.3f} {res['r_an0']:7.3f} "
                f"{res['r_anw']:7.3f} {res['r_min']:7.3f} {res['r_fixed']:7.3f} {res['r_max']:7.3f} | "
                f"{tmax_min:8.2f} {tmax_pap:8.2f} {res['ic_best']:6.2f}% {str(res['thm71']):>6} | {pap_note}, {cons_note}"
            )
            if (Q, h_cold) == (10.0, 5000.0):
                summary.append(res)
    return summary


def benchmark_3_ranjan(db):
    print("\n" + "=" * 108)
    print("BENCHMARK 3: Ranjan, Murthy & Garimella (2012) — High-Flux Micro-VC (20 x 20 x 1.0 mm, 100 W/cm^2)")
    print("  Q = 16 W, h_cold = 10,000 W/(m^2*K) (Bi = 0.50, R_cold = 0.2500 K/W), T_amb = 298.15 K")
    print("  Published 3D CFD reference: R_total,CFD ~ 0.43 - 0.49 K/W (R_int,CFD ~ 0.18 - 0.24 K/W)")
    print("=" * 108)
    res = _eval_benchmark_case(
        db, label="Ranjan et al. (2012) Micro-VC (16W)",
        D_b=0.020, beta_b=1.0, tau_t=0.05,
        t_wall_mm=0.15, t_wick_mm=0.15, t_vap_mm=0.40,
        alpha_c=0.90, f_pil=0.0, lam=0.45, eps_h=0.04,
        eps_w=0.56, r_p_um=25.0, wick_model="hs_upper",
        Q=16.0, h_cold=10000.0, T_amb=298.15,
        cfd_tot_range=(0.43, 0.49), cfd_int_range=(0.18, 0.24),
    )
    print(
        f"R_sol={res['r_solid']:.4f} | R_an0={res['r_an0']:.4f} | R_anW={res['r_anw']:.4f} | "
        f"R_min={res['r_min']:.4f} | R_fixed={res['r_fixed']:.4f} (viol={res['fixed_viol']:.1e}) | "
        f"R_max={res['r_max']:.4f} ({'consOK' if res['max_feas'] else 'consDry'}) | "
        f"Ic_best={res['ic_best']:.2f}%"
    )
    return [res]


def benchmark_4_patankar(db):
    print("\n" + "=" * 108)
    print("BENCHMARK 4: Patankar, Weibel & Garimella (2018) — Ultra-Thin 0.50 mm Cu-Water VC (100 x 100 x 0.50 mm)")
    print("  h_cold = 1,000 W/(m^2*K) (Bi = 0.25, R_cold = 0.1000 K/W), T_amb = 298.15 K, Q in {10, 25, 30} W")
    print("  Published 3D CFD reference: R_total,CFD ~ 0.45 - 0.55 K/W (Ic ~ 55%-62%) at 10 W; choking ~ 25-30 W")
    print("=" * 108)
    summary = []
    for Q in (10.0, 25.0, 30.0):
        cfd_tot = (0.45, 0.55) if Q == 10.0 else None
        cfd_int = (0.35, 0.45) if Q == 10.0 else None
        res = _eval_benchmark_case(
            db, label=f"Patankar et al. (2018) 0.50mm (Q={Q:.0f}W)",
            D_b=0.10, beta_b=1.0, tau_t=0.005,
            t_wall_mm=0.10, t_wick_mm=0.10, t_vap_mm=0.10,
            alpha_c=0.90, f_pil=0.0, lam=0.45, eps_h=0.01,
            eps_w=0.50, r_p_um=20.0, wick_model="hs_upper",
            Q=Q, h_cold=1000.0, T_amb=298.15,
            cfd_tot_range=cfd_tot, cfd_int_range=cfd_int,
        )
        print(
            f"Q={Q:4.0f} W | R_sol={res['r_solid']:.4f} | R_an0={res['r_an0']:.4f} | R_anW={res['r_anw']:.4f} | "
            f"R_min={res['r_min']:.4f} ({'OK' if res['min_feas'] else 'CHOKED'}) | "
            f"R_fix={res['r_fixed']:.4f} (viol={res['fixed_viol']:.2f}) | "
            f"R_max={res['r_max']:.4f} | Ic_best={res['ic_best']:.2f}% | Thm7.1={res['thm71']}"
        )
        summary.append(res)
    return summary


def benchmark_5_koito(db):
    print("\n" + "=" * 108)
    print("BENCHMARK 5: Koito, Imura, Mochizuki & Saito (2006) — Column-Supported 80 x 80 x 5.0 mm Cu-Water VC")
    print("  Q = 50 W, h_cold = 2,500 W/(m^2*K) (Bi = 0.50, R_cold = 0.0625 K/W), T_amb = 298.15 K, f_pil = 0.04")
    print("  Published 3D CFD reference: R_total,CFD ~ 0.21 - 0.24 K/W (R_int,CFD ~ 0.05 - 0.08 K/W)")
    print("=" * 108)
    res = _eval_benchmark_case(
        db, label="Koito et al. (2006) Column VC (50W)",
        D_b=0.080, beta_b=1.0, tau_t=0.0625,
        t_wall_mm=1.0, t_wick_mm=0.50, t_vap_mm=2.0,
        alpha_c=0.85, f_pil=0.04, lam=0.45, eps_h=0.04,
        eps_w=0.45, r_p_um=35.0, wick_model="hs_upper",
        Q=50.0, h_cold=2500.0, T_amb=298.15,
        cfd_tot_range=(0.21, 0.24), cfd_int_range=(0.05, 0.08),
    )
    print(
        f"R_sol={res['r_solid']:.4f} | R_an0={res['r_an0']:.4f} | R_anW={res['r_anw']:.4f} | "
        f"R_min={res['r_min']:.4f} | R_fixed={res['r_fixed']:.4f} (viol={res['fixed_viol']:.1e}) | "
        f"R_max={res['r_max']:.4f} ({'consOK' if res['max_feas'] else 'consDry'}) | "
        f"Ic_best={res['ic_best']:.2f}%"
    )
    return [res]


def benchmark_6_chen(db):
    print("\n" + "=" * 108)
    print("BENCHMARK 6: Chen, Lin, Chang & Wang (2015) — Micro-Grooved 60 x 60 x 2.0 mm Cu-Water VC")
    print("  Q = 40 W, h_cold = 1,500 W/(m^2*K) (Bi = 0.225, R_cold = 0.1852 K/W), T_amb = 298.15 K")
    print("  Published 3D CFD reference: R_total,CFD ~ 0.36 - 0.42 K/W (R_int,CFD ~ 0.17 - 0.23 K/W, Ic ~ 58%-64%)")
    print("=" * 108)
    res = _eval_benchmark_case(
        db, label="Chen et al. (2015) Grooved VC (40W)",
        D_b=0.060, beta_b=1.0, tau_t=2.0 / 60.0,
        t_wall_mm=0.40, t_wick_mm=0.30, t_vap_mm=0.60,
        alpha_c=0.90, f_pil=0.0, lam=0.45, eps_h=0.04,
        eps_w=0.40, r_p_um=40.0, wick_model="wiener_upper",
        Q=40.0, h_cold=1500.0, T_amb=298.15,
        cfd_tot_range=(0.36, 0.42), cfd_int_range=(0.17, 0.23),
        tau_w_fixed=1.0, sigma_c_fixed=0.10, c_men_fixed=0.15,
    )
    print(
        f"R_sol={res['r_solid']:.4f} | R_an0={res['r_an0']:.4f} | R_anW={res['r_anw']:.4f} | "
        f"R_min={res['r_min']:.4f} | R_fixed={res['r_fixed']:.4f} (viol={res['fixed_viol']:.1e}) | "
        f"R_max={res['r_max']:.4f} ({'consOK' if res['max_feas'] else 'consDry'}) | "
        f"Ic_best={res['ic_best']:.2f}%, Ic_fixed={res['ic_fixed']:.2f}%"
    )
    return [res]


def print_unified_summary(all_rows: list):
    print("\n" + "=" * 138)
    print("UNIFIED 6-STUDY 3D CFD BENCHMARK SUMMARY (All Resistances in K/W)")
    print("=" * 138)
    hdr = (
        f"{'Study / Case':<43} | {'R_sol':>6} {'R_an0':>6} {'R_anW':>6} {'R_min':>6} "
        f"{'R_fix':>6} {'R_max':>6} | {'R_CFD (tot)':>12} {'R_CFD (int)':>12} | "
        f"{'Ic_bst':>6} {'Ic_fix':>6} | {'LB<=CFD'}"
    )
    print(hdr)
    print("-" * len(hdr))
    n_cfd_checked = 0
    n_cfd_pass = 0
    for r in all_rows:
        cfd_t = f"{r['cfd_tot_range'][0]:.3f}-{r['cfd_tot_range'][1]:.3f}" if r["cfd_tot_range"] else "--"
        cfd_i = f"{r['cfd_int_range'][0]:.3f}-{r['cfd_int_range'][1]:.3f}" if r["cfd_int_range"] else "--"
        if r["cfd_tot_range"] is not None:
            n_cfd_checked += 1
            if r["cfd_pass"]:
                n_cfd_pass += 1
        pass_str = "PASS" if r["cfd_tot_range"] is not None and r["cfd_pass"] else ("--" if r["cfd_tot_range"] is None else "FAIL")
        print(
            f"{r['label']:<43} | {r['r_solid']:6.4f} {r['r_an0']:6.4f} {r['r_anw']:6.4f} {r['r_min']:6.4f} "
            f"{r['r_fixed']:6.4f} {r['r_max']:6.4f} | {cfd_t:>12} {cfd_i:>12} | "
            f"{r['ic_best']:5.1f}% {r['ic_fixed']:5.1f}% | {pass_str:>7}"
        )
    print("-" * len(hdr))
    print(f"CFD Lower-Bound Check (R_analytical,min <= R_VC,CFD): {n_cfd_pass}/{n_cfd_checked} passed (0 violations).")


def main():
    db = vb.get_fluid_db()
    rows = []
    rows.extend(benchmark_1_xiao_faghri(db))
    rows.extend(benchmark_2_ultrathin_cfd(db))
    rows.extend(benchmark_3_ranjan(db))
    rows.extend(benchmark_4_patankar(db))
    rows.extend(benchmark_5_koito(db))
    rows.extend(benchmark_6_chen(db))
    print_unified_summary(rows)


if __name__ == "__main__":
    main()
