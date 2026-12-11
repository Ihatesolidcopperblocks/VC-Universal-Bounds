"""
Plug-and-play CLI to check any flat vapour chamber design against a
thickness-matched solid metal plate using the verified solver in verify_bounds.py.

Example:
  python check_my_vc.py --Lb 80 --Wb 80 --t 1.2 --Lh 10 --Wh 10 --Q 50 --h_cold 500
"""

import argparse
import json
import math
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import verify_bounds as vb


def parse_args():
    p = argparse.ArgumentParser(
        description="Check flat vapour chamber thermal bounds and solid-spreader crossover."
    )
    p.add_argument("--Lb", type=float, default=80.0, help="Base length in mm (default: 80)")
    p.add_argument("--Wb", type=float, default=80.0, help="Base width in mm (default: 80)")
    p.add_argument("--t", type=float, default=1.2, help="Total thickness in mm (default: 1.2)")
    p.add_argument("--Lh", type=float, default=10.0, help="Heater length in mm (default: 10)")
    p.add_argument("--Wh", type=float, default=10.0, help="Heater width in mm (default: 10)")
    p.add_argument("--xh_frac", type=float, default=0.5, help="Heater x center fraction [0..1] (default: 0.5)")
    p.add_argument("--yh_frac", type=float, default=0.5, help="Heater y center fraction [0..1] (default: 0.5)")
    p.add_argument("--alpha_c", type=float, default=0.85, help="Active cavity area fraction (default: 0.85)")
    p.add_argument("--f_pil", type=float, default=0.03, help="Support pillar area fraction (default: 0.03)")
    p.add_argument("--Lam", type=float, default=0.45, help="Dimensionless transport path length (default: 0.45)")
    p.add_argument("--t_wall", type=float, default=0.15, help="Min structural wall thickness in mm (default: 0.15)")
    p.add_argument("--Q", type=float, default=50.0, help="Heat load in W (default: 50)")
    p.add_argument("--h_cold", type=float, default=500.0, help="Cold-side HTC in W/(m^2*K) (default: 500)")
    p.add_argument("--T_amb", type=float, default=25.0, help="Ambient / coolant temp in C (default: 25)")
    p.add_argument("--fluid", choices=sorted(vb.FLUID_RANGES_C.keys()), default="Water", help="Working fluid")
    p.add_argument("--metal", choices=sorted(vb.METALS.keys()), default="Copper", help="Shell metal")
    p.add_argument("--phi", type=float, default=0.0, help="Orientation angle in deg for upper bound (default: 0)")
    p.add_argument("--verbose", action="store_true", help="Print optimal internal architecture, T_sat, q_loop, and C7 certificate")
    p.add_argument("--json", action="store_true", help="Print machine-readable JSON summary")
    return p.parse_args()


def main():
    args = parse_args()

    lb_mm, wb_mm = args.Lb, args.Wb
    lh_mm, wh_mm = args.Lh, args.Wh
    xh_f, yh_f = args.xh_frac, args.yh_frac
    if lb_mm < wb_mm:
        lb_mm, wb_mm = wb_mm, lb_mm
        lh_mm, wh_mm = wh_mm, lh_mm
        xh_f, yh_f = yh_f, xh_f

    if lb_mm <= 0.0 or wb_mm <= 0.0 or args.t <= 0.0:
        raise ValueError("Base dimensions and thickness must be positive.")
    if lh_mm <= 0.0 or wh_mm <= 0.0 or lh_mm > lb_mm or wh_mm > wb_mm:
        raise ValueError("Heater dimensions must be positive and fit inside the base footprint.")
    if args.Q <= 0.0:
        raise ValueError("Heat load Q must be positive.")
    if args.h_cold <= 0.0:
        raise ValueError("Cold-side HTC h_cold must be positive.")
    if args.Lam <= 0.0:
        raise ValueError("Dimensionless transport path length Lam must be positive.")
    if not (0.0 <= xh_f <= 1.0 and 0.0 <= yh_f <= 1.0):
        raise ValueError("Heater center fractions xh_frac and yh_frac must be in [0, 1].")
    if args.t_wall < 0.0:
        raise ValueError("t_wall must be nonnegative.")
    if not (-90.0 <= args.phi <= 90.0):
        raise ValueError("Orientation angle phi must be in [-90, 90] degrees.")
    if 2.0 * args.t_wall >= args.t:
        raise ValueError(f"2 * t_wall ({2.0 * args.t_wall:.3f} mm) must be < total thickness ({args.t:.3f} mm).")
    if not (0.0 < args.alpha_c < 1.0):
        raise ValueError("alpha_c must be in (0, 1).")
    if not (0.0 <= args.f_pil < 0.5):
        raise ValueError("f_pil must be in [0, 0.5).")

    k_s = vb.METALS[args.metal]
    D_b = math.sqrt((lb_mm * 1e-3) * (wb_mm * 1e-3))
    beta_b = lb_mm / wb_mm
    beta_h = lh_mm / wh_mm
    eps_h = (lh_mm * wh_mm) / (lb_mm * wb_mm)
    tau_t = (args.t * 1e-3) / D_b
    tw_min = (args.t_wall * 1e-3) / D_b
    Bi = args.h_cold * D_b / k_s
    T_amb_K = args.T_amb + 273.15
    scale = 1.0 / (k_s * D_b)

    geom = vb.build_geometry(beta_b, beta_h, eps_h, xh_f, yh_f, args.alpha_c, args.f_pil, args.Lam, tau_t)
    pre_h = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], geom["Lh"], geom["Wh"], geom["xh"], geom["yh"], M=64)
    lc0 = math.sqrt(args.alpha_c) * geom["Lb"]
    wc0 = math.sqrt(args.alpha_c) * geom["Wb"]
    pre_c0 = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], lc0, wc0, 0.5 * geom["Lb"], 0.5 * geom["Wb"], M=64)

    ac_cons = (1.0 - args.f_pil) * args.alpha_c
    lcc = math.sqrt(ac_cons) * geom["Lb"]
    wcc = math.sqrt(ac_cons) * geom["Wb"]
    pre_c_cons = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], lcc, wcc, 0.5 * geom["Lb"], 0.5 * geom["Wb"], M=64)

    r_sol_int_dim = pre_h.R_1layer_int(tau_t, Bi)
    r_sol_int_ub_dim = pre_h.R_1layer_int_ub(tau_t, Bi)
    r_sol = (r_sol_int_dim + 1.0 / Bi) * scale
    r_cold = (1.0 / Bi) * scale
    T_cold_K = T_amb_K + args.Q * r_cold

    t_lo_f, t_hi_f = vb.FLUID_EVAL_BOUNDS_K[args.fluid]
    if T_cold_K < t_lo_f or T_cold_K > t_hi_f:
        raise ValueError(
            f"Cold-side temperature {T_cold_K - 273.15:.1f} C is outside {args.fluid} valid window "
            f"[{t_lo_f - 273.15:.1f}, {t_hi_f - 273.15:.1f}] C."
        )

    db = vb.get_fluid_db()
    mp_best = vb.make_best_case_params(f_pil_shunt=args.f_pil)
    mp_cons = vb.make_conservative_params(phi_deg=args.phi, f_pil_loop=args.f_pil)

    ub_cert = vb.analytical_upper_bound_self_consistent(
        db, args.fluid, k_s, D_b, args.Q, T_amb_K, geom, pre_h, pre_c_cons, Bi,
        mp_cons, phi_deg=args.phi, t_wall_min=tw_min, M_eval=64,
    )
    res_max = vb.optimize_vc_fast(
        db, args.fluid, k_s, D_b, args.Q, T_amb_K, geom, pre_h, pre_c_cons, Bi,
        mp_cons, t_wall_min=tw_min, optimize_walls=False, optimize_rpc=True,
        extra_seed=ub_cert.get("x_circ"), maxiter_slsqp=35,
    )

    seed_from_cons = None
    if res_max.get("x_opt") is not None:
        xo = res_max["x_opt"]
        s3 = xo[0] + xo[1] + xo[2]
        seed_from_cons = [0.99 * xo[0] / s3, 0.99 * xo[1] / s3, 0.99 * xo[2] / s3, 0.005, xo[3], xo[4], xo[5]]

    res_w = vb.optimize_vc_fast(
        db, args.fluid, k_s, D_b, args.Q, T_amb_K, geom, pre_h, pre_c0, Bi,
        mp_best, t_wall_min=tw_min, optimize_walls=True, optimize_rpc=True,
        extra_seed=seed_from_cons, maxiter_slsqp=35,
    )
    res_nw = vb.optimize_vc_fast(
        db, args.fluid, k_s, D_b, args.Q, T_amb_K, geom, pre_h, pre_c0, Bi,
        mp_best, t_wall_min=tw_min, optimize_walls=False, optimize_rpc=True,
        extra_seed=res_max.get("x_opt"), maxiter_slsqp=35,
    )
    feas_best = [r for r in (res_w, res_nw) if r.get("feasible", False)]
    res_min = min(feas_best, key=lambda r: r["R_vc"]) if feas_best else res_w

    p_ref = db.props(args.fluid, res_min["T_sat"])
    lb0 = vb.analytical_lower_bound_with_bypass(
        p_ref, k_s, D_b, args.Q, geom, Bi, r_sol_int_dim,
        t_wall_min=0.0, C_men=0.10, f_pil_shunt=args.f_pil,
    )
    lbw = vb.analytical_lower_bound_with_bypass(
        p_ref, k_s, D_b, args.Q, geom, Bi, r_sol_int_dim,
        t_wall_min=tw_min, C_men=0.10, f_pil_shunt=args.f_pil,
    )

    cert_thm71 = vb.analytical_crossover_certificate(
        db, args.fluid, k_s, D_b, args.Q, T_amb_K, geom, Bi, r_sol_int_ub_dim,
        t_wall_min=tw_min, f_pil_shunt=args.f_pil, pre_h=pre_h,
    )

    r_an0 = lb0["R_vc_lb_universal"] * scale
    r_anw = lbw["R_vc_lb_universal"] * scale
    r_min = res_min["R_vc"] * scale
    r_max = res_max["R_vc"] * scale
    r_cert = ub_cert["R_vc_modal_ub"] * scale if ub_cert.get("feasible", False) else None

    assert r_an0 <= r_anw + 1e-9, f"Ordering violation: R_an0={r_an0} > R_anw={r_anw}"
    assert r_anw <= r_min + 1e-9, f"Ordering violation: R_anw={r_anw} > R_min={r_min}"
    assert r_min <= r_max + 1e-9, f"Ordering violation: R_min={r_min} > R_max={r_max}"

    ic_best = 100.0 * (r_sol - r_min) / r_sol
    ic_cons = 100.0 * (r_sol - r_max) / r_sol
    t_sol_c = args.T_amb + args.Q * r_sol
    t_min_c = args.T_amb + args.Q * r_min
    t_max_c = args.T_amb + args.Q * r_max

    if cert_thm71 or r_min >= r_sol:
        verdict = "SOLID METAL WINS (use solid plate; VC cannot beat solid metal)"
    elif res_max.get("feasible", False) and ic_cons > 0.0:
        verdict = "VC STRONGLY FAVORED (beats solid plate even under conservative upper bound)"
    else:
        verdict = "VC VIABLE (best-case beats solid plate; requires low-resistance wick)"

    if args.json:
        payload = {
            "design": {
                "Lb_mm": args.Lb, "Wb_mm": args.Wb, "t_mm": args.t,
                "Lh_mm": args.Lh, "Wh_mm": args.Wh,
                "fluid": args.fluid, "metal": args.metal,
                "t_wall_mm": args.t_wall, "Q_W": args.Q,
                "h_cold_W_m2K": args.h_cold, "Bi": Bi, "T_amb_C": args.T_amb,
                "phi_deg": args.phi,
            },
            "R_solid_K_W": r_sol,
            "R_an0_K_W": r_an0,
            "R_anw_K_W": r_anw,
            "R_vc_min_K_W": r_min,
            "R_vc_max_K_W": r_max,
            "R_vc_cert_K_W": r_cert,
            "T_max_solid_C": t_sol_c,
            "T_max_best_C": t_min_c,
            "T_max_cons_C": t_max_c,
            "Ic_best_pct": ic_best,
            "Ic_cons_pct": ic_cons,
            "feasible_best": bool(res_min.get("feasible", False)),
            "feasible_cons": bool(res_max.get("feasible", False)),
            "feasible_cert": bool(ub_cert.get("feasible", False)),
            "theorem_7_1_cert": bool(cert_thm71),
            "verdict": verdict,
        }
        if res_min.get("allocation") is not None:
            al = res_min["allocation"]
            payload["best_allocation"] = {
                "t_wall_e_mm": al["t_walle"] * D_b * 1e3,
                "t_wick_e_mm": al["t_we"] * D_b * 1e3,
                "t_vap_mm": al["t_vap"] * D_b * 1e3,
                "t_wick_c_mm": al["t_wc"] * D_b * 1e3,
                "t_wall_c_mm": al["t_wallc"] * D_b * 1e3,
                "r_pe_um": al["r_pe"] * D_b * 1e6,
                "r_pc_um": al["r_pc"] * D_b * 1e6,
                "eps_e": al["eps_e"],
                "eps_c": al["eps_c"],
                "T_sat_C": res_min["T_sat"] - 273.15,
                "q_loop_frac": res_min["q_loop_frac"],
            }
        print(json.dumps(payload, indent=2))
        return

    print("=" * 72)
    print("PASSIVE FLAT VAPOUR CHAMBER QUICK CHECK")
    print("=" * 72)
    print(f"Design   : {args.Lb:.1f}x{args.Wb:.1f}x{args.t:.2f} mm {args.metal}-{args.fluid} (t_wall >= {args.t_wall:.2f} mm)")
    print(f"Heater   : {args.Lh:.1f}x{args.Wh:.1f} mm (eps_h={eps_h:.4f}, center=({args.xh_frac:.2f},{args.yh_frac:.2f}))")
    print(f"Load/BC  : Q={args.Q:.1f} W, h_cold={args.h_cold:.1f} W/(m^2*K) (Bi={Bi:.4f}), T_amb={args.T_amb:.1f} C, phi={args.phi:.0f} deg")
    print("-" * 72)
    print(f"Solid {args.metal:<8} (thickness-matched) : R_solid = {r_sol:.4f} K/W  | T_max = {t_sol_c:.2f} C")
    print(f"Analytical Lower Bound (t_wall=0)     : R_an,0  = {r_an0:.4f} K/W")
    print(f"Analytical Lower Bound (t_wall={args.t_wall:.2f})  : R_an,w  = {r_anw:.4f} K/W")
    print(f"Best-Case VC Optimum                  : R_VC,min= {r_min:.4f} K/W  | T_max = {t_min_c:.2f} C | Ic = {ic_best:+.2f}% ({'OK' if res_min.get('feasible') else 'CHOKED'})")
    print(f"Conservative VC Bound (phi={args.phi:.0f} deg)     : R_VC,max= {r_max:.4f} K/W  | T_max = {t_max_c:.2f} C | Ic = {ic_cons:+.2f}% ({'OK' if res_max.get('feasible') else 'Dry/Choked'})")
    if r_cert is not None:
        print(f"C7 Certified Constructive UB (M=64+)  : R_VC,crt= {r_cert:.4f} K/W  | max_viol_ub = {ub_cert['max_viol_ub']:+.2e}")
    print(f"Theorem 7.1 Crossover Certificate     : {cert_thm71}")
    if args.verbose and res_min.get("allocation") is not None:
        al = res_min["allocation"]
        print("-" * 72)
        print(
            f"Best-Case Arch : walls={al['t_walle']*D_b*1e3:.3f}/{al['t_wallc']*D_b*1e3:.3f} mm, "
            f"wick_e={al['t_we']*D_b*1e3:.3f} mm, vap={al['t_vap']*D_b*1e3:.3f} mm, "
            f"wick_c={al['t_wc']*D_b*1e3:.3f} mm"
        )
        print(
            f"Best-Case Wick : r_pe={al['r_pe']*D_b*1e6:.2f} um, r_pc={al['r_pc']*D_b*1e6:.2f} um, "
            f"eps_e={al['eps_e']:.3f}, eps_c={al['eps_c']:.3f}, "
            f"T_sat={res_min['T_sat']-273.15:.2f} C, eta_loop={100*res_min['q_loop_frac']:.1f}%"
        )
    print("-" * 72)
    print(f"Verdict  : {verdict}")
    print("=" * 72)


if __name__ == "__main__":
    main()
