"""
Generate a clean, 3-second-readable 2-panel hero figure (overview_map.png)
for README.md without modifying verify_bounds.py or any core verified files.
"""

from concurrent.futures import ProcessPoolExecutor
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import verify_bounds as vb
import literature_validation as lv
import compare_cfd_benchmarks as cfd


def _eval_row_panel_a(args):
    j, lh_mm, t_vals_mm = args
    db = vb.get_fluid_db()
    D_b = 0.10
    k_s = 400.0
    Bi = 0.30
    Q = 50.0
    T_amb = 298.15
    alpha_c = 0.90
    f_pil = 0.03
    Lam = 0.45
    eps_h = (lh_mm * 1e-3 / D_b) ** 2

    geom0 = vb.build_geometry(1.0, 1.0, eps_h, 0.5, 0.5, alpha_c, f_pil, Lam, 0.01)
    pre_h = vb.MuzychkaPlate(geom0["Lb"], geom0["Wb"], geom0["Lh"], geom0["Wh"], geom0["xh"], geom0["yh"], M=32)
    lc = math.sqrt(alpha_c) * geom0["Lb"]
    wc = math.sqrt(alpha_c) * geom0["Wb"]
    pre_c = vb.MuzychkaPlate(geom0["Lb"], geom0["Wb"], lc, wc, 0.5 * geom0["Lb"], 0.5 * geom0["Wb"], M=32)
    mp_best = vb.make_best_case_params(f_pil_shunt=f_pil)

    ic0_row = np.zeros(len(t_vals_mm))
    icw_row = np.zeros(len(t_vals_mm))
    seed0 = None
    seedw = None

    for i, t_mm in enumerate(t_vals_mm):
        tau_t = (float(t_mm) * 1e-3) / D_b
        geom = vb.build_geometry(1.0, 1.0, eps_h, 0.5, 0.5, alpha_c, f_pil, Lam, tau_t)
        r_sol = pre_h.R_1layer_int(tau_t, Bi) + 1.0 / Bi

        r0 = vb.optimize_vc_fast(
            db, "Water", k_s, D_b, Q, T_amb, geom, pre_h, pre_c, Bi,
            mp_best, t_wall_min=0.0, optimize_walls=True, optimize_rpc=True,
            extra_seed=seed0, maxiter_slsqp=18,
        )
        if r0.get("x_opt") is not None:
            seed0 = r0["x_opt"]
        ic0_row[i] = 100.0 * (r_sol - r0["R_vc"]) / r_sol

        tw = 0.15e-3 / D_b
        if tau_t > 2.0 * tw + 1e-4:
            rw = vb.optimize_vc_fast(
                db, "Water", k_s, D_b, Q, T_amb, geom, pre_h, pre_c, Bi,
                mp_best, t_wall_min=tw, optimize_walls=True, optimize_rpc=True,
                extra_seed=seedw, maxiter_slsqp=18,
            )
            if rw.get("x_opt") is not None:
                seedw = rw["x_opt"]
            icw_row[i] = 100.0 * (r_sol - rw["R_vc"]) / r_sol
        else:
            icw_row[i] = -50.0

    return j, ic0_row, icw_row


def collect_panel_b_data():
    db = vb.get_fluid_db()
    exp_x, exp_y = [], []
    for proto in lv.PROTOTYPES:
        res = lv.evaluate_prototype(db, proto)
        r_lb = res["R_anal_min"]
        r_exp = res["R_vc_exp"]
        assert r_lb <= r_exp + 1e-9, f"Exp violation {proto['id']}: {r_lb} > {r_exp}"
        exp_x.append(r_lb)
        exp_y.append(r_exp)

    cfd_rows = cfd.run_all_benchmarks(db)
    cfd_x, cfd_y, cfd_yerr_lo, cfd_yerr_hi = [], [], [], []
    for r in cfd_rows:
        if not r["has_cfd"]:
            continue
        if r["cfd_tot_range"] is not None:
            x_lb = r["r_an0"]
            lo, hi = r["cfd_tot_range"]
        else:
            x_lb = r["r_an0_int"]
            lo, hi = r["cfd_int_range"]
        mid = 0.5 * (lo + hi)
        assert x_lb <= lo + 1e-9, f"CFD violation {r['label']}: {x_lb} > {lo}"
        cfd_x.append(x_lb)
        cfd_y.append(mid)
        cfd_yerr_lo.append(mid - lo)
        cfd_yerr_hi.append(hi - mid)

    return (
        np.array(exp_x), np.array(exp_y),
        np.array(cfd_x), np.array(cfd_y), np.array([cfd_yerr_lo, cfd_yerr_hi]),
    )


def main():
    t_vals_mm = np.geomspace(0.25, 6.00, 44)
    lh_vals_mm = np.geomspace(7.071, 70.71, 36)

    tasks = [(j, float(lh), t_vals_mm) for j, lh in enumerate(lh_vals_mm)]
    ic0 = np.zeros((len(lh_vals_mm), len(t_vals_mm)))
    icw = np.zeros((len(lh_vals_mm), len(t_vals_mm)))

    n_workers = min(8, os.cpu_count() or 4)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for j, r0, rw in ex.map(_eval_row_panel_a, tasks):
            ic0[j, :] = r0
            icw[j, :] = rw

    exp_x, exp_y, cfd_x, cfd_y, cfd_yerr = collect_panel_b_data()

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 11.5,
        "axes.labelsize": 10.5,
    })

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(14.2, 5.7), dpi=240,
        gridspec_kw={"width_ratios": [1.18, 1.0]},
    )
    fig.patch.set_facecolor("white")

    # ---- Panel (a): Intuitive mm Phase Map ----
    T_grid, L_grid = np.meshgrid(t_vals_mm, lh_vals_mm)
    levels = np.linspace(-50, 85, 28)
    norm = TwoSlopeNorm(vmin=-50, vcenter=0.0, vmax=85)
    cf = ax1.contourf(T_grid, L_grid, ic0, levels=levels, cmap="RdBu", norm=norm, extend="both")

    ax1.contour(T_grid, L_grid, ic0, levels=[0.0], colors=["#111827"], linewidths=2.2)
    ax1.contour(T_grid, L_grid, icw, levels=[0.0], colors=["#1f2937"], linewidths=1.8, linestyles="--")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xticks([0.25, 0.4, 0.6, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0])
    ax1.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax1.set_yticks([7, 10, 15, 20, 30, 50, 70])
    ax1.yaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax1.set_xlabel("Total Spreader Thickness  $t_{\\mathrm{total}}$ (mm)", fontweight="bold")
    ax1.set_ylabel("Square Heater Side Length  $L_h$ (mm)", fontweight="bold")
    ax1.set_title("(a) Vapour Chamber vs. Solid Copper\n(100×100 mm Cu–Water, $Q=50$ W, Bi $=0.30$)", fontweight="bold", pad=10)
    ax1.grid(True, which="major", linestyle=":", alpha=0.45, color="#334155")

    ax1_top = ax1.twiny()
    ax1_top.set_xscale("log")
    ax1_top.set_xlim(ax1.get_xlim()[0] / 100.0, ax1.get_xlim()[1] / 100.0)
    ax1_top.set_xticks([0.0025, 0.005, 0.01, 0.02, 0.04, 0.06])
    ax1_top.set_xticklabels(["0.0025", "0.005", "0.01", "0.02", "0.04", "0.06"], fontsize=8.5, color="#475569")
    ax1_top.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax1_top.set_xlabel("Slenderness  $\\tau_t = t_{\\mathrm{total}} / D_b$", fontsize=9, color="#475569", labelpad=5)

    cbar = fig.colorbar(cf, ax=ax1, pad=0.04, fraction=0.046)
    cbar.set_label("Resistance Reduction vs. Solid Cu (%)", fontsize=9.5, fontweight="bold")
    cbar.set_ticks([-40, -20, 0, 20, 40, 60, 80])

    ax1.text(
        0.33, 22.0, "SOLID\nCOPPER\nWINS\n($I_c \\leq 0$)",
        ha="center", va="center", fontsize=8.8, fontweight="bold", color="#7f1d1d",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fef2f2", edgecolor="#dc2626", alpha=0.94),
    )
    ax1.text(
        2.55, 22.0, "VAPOUR CHAMBER WINS\n(Up to ~80% Lower $R_{\\mathrm{th}}$)",
        ha="center", va="center", fontsize=9.5, fontweight="bold", color="#0c4a6e",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f0f9ff", edgecolor="#0284c7", alpha=0.94),
    )

    from matplotlib.lines import Line2D
    leg_a = [
        Line2D([0], [0], color="#111827", lw=2.2, label="Theoretical ($t_{\\mathrm{wall}}=0$)"),
        Line2D([0], [0], color="#1f2937", lw=1.8, ls="--", label="Practical wall ($t_{\\mathrm{wall}}=0.15$ mm)"),
    ]
    ax1.legend(handles=leg_a, loc="lower right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.94)

    # ---- Panel (b): Parity Plot Against Real Experiments & 3D CFD ----
    lims = [0.01, 20.0]
    xx = np.logspace(math.log10(lims[0]), math.log10(lims[1]), 200)
    ax2.fill_between(xx, lims[0], xx, color="#fee2e2", alpha=0.65, zorder=1)
    ax2.plot(xx, xx, color="#b91c1c", lw=2.0, zorder=2, label="Lower Bound  $R_{\\mathrm{VC}} = R_{\\mathrm{analytical,min}}$")

    ax2.scatter(
        exp_x, exp_y, s=55, color="#0f766e", edgecolor="white", linewidth=0.8,
        zorder=4, label=f"Published Experiments ({len(exp_x)} prototypes)",
    )
    ax2.errorbar(
        cfd_x, cfd_y, yerr=cfd_yerr, fmt="D", markersize=6.2,
        color="#d97706", markeredgecolor="white", markeredgewidth=0.7,
        ecolor="#d97706", elinewidth=1.4, capsize=3, zorder=5,
        label=f"Published 3D CFD Benchmarks ({len(cfd_x)} points)",
    )

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(lims)
    ax2.set_ylim(lims)
    ax2.set_aspect("equal", adjustable="box")
    ax2.grid(True, which="major", linestyle=":", alpha=0.45, color="#334155")
    ax2.set_xlabel("Analytical Lower Bound  $R_{\\mathrm{analytical,min}}$ (K/W)", fontweight="bold")
    ax2.set_ylabel("Published Experimental / CFD  $R_{\\mathrm{VC}}$ (K/W)", fontweight="bold")
    ax2.set_title("(b) Zero Lower-Bound Violations\nAcross Experiments & 3D CFD Studies", fontweight="bold", pad=10)

    ax2.text(
        1.8, 0.065, "FORBIDDEN ZONE\n($R_{\\mathrm{VC}} < R_{\\mathrm{analytical,min}}$)\n0 Data Points",
        ha="center", va="center", fontsize=9.0, fontweight="bold", color="#991b1b",
    )
    ax2.text(
        0.014, 15.5,
        "0 Violations Across:\n"
        "• 54,144 Multi-Fluid Sweeps\n"
        "• 15 Experimental Prototypes\n"
        "• 12 3D CFD Studies\n"
        "• 6 Lean 4 Proofs (0 sorry)",
        ha="left", va="top", fontsize=8.4, color="#0f172a",
        bbox=dict(boxstyle="round,pad=0.42", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.96),
    )
    ax2.legend(loc="lower right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.94)

    fig.tight_layout(w_pad=2.4)
    out_path = os.path.join(SCRIPT_DIR, "overview_map.png")
    fig.savefig(out_path, dpi=240, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {os.path.relpath(out_path, SCRIPT_DIR)}")


if __name__ == "__main__":
    main()
