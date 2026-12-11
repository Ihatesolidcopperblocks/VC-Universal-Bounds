"""
Generate a clean, 3-second-readable hero figure (overview_map.png)
for README.md without modifying verify_bounds.py or any core verified files.
"""

from concurrent.futures import ProcessPoolExecutor
import math
import os
import sys
import tempfile
os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import verify_bounds as vb


def _eval_row(args):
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


def main():
    t_vals_mm = np.geomspace(0.25, 6.00, 44)
    lh_vals_mm = np.geomspace(7.071, 70.71, 36)

    tasks = [(j, float(lh), t_vals_mm) for j, lh in enumerate(lh_vals_mm)]
    ic0 = np.zeros((len(lh_vals_mm), len(t_vals_mm)))
    icw = np.zeros((len(lh_vals_mm), len(t_vals_mm)))

    n_workers = min(8, os.cpu_count() or 4)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for j, r0, rw in ex.map(_eval_row, tasks):
            ic0[j, :] = r0
            icw[j, :] = rw

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.titlesize": 12.5,
        "axes.labelsize": 11.0,
    })

    fig, ax = plt.subplots(figsize=(9.4, 5.5), dpi=240)
    fig.patch.set_facecolor("white")

    T_grid, L_grid = np.meshgrid(t_vals_mm, lh_vals_mm)
    levels = np.linspace(-50, 85, 28)
    norm = TwoSlopeNorm(vmin=-50, vcenter=0.0, vmax=85)
    cf = ax.contourf(T_grid, L_grid, ic0, levels=levels, cmap="RdBu", norm=norm, extend="both")

    ax.contour(T_grid, L_grid, ic0, levels=[0.0], colors=["#111827"], linewidths=2.4)
    ax.contour(T_grid, L_grid, icw, levels=[0.0], colors=["#1f2937"], linewidths=1.9, linestyles="--")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([0.25, 0.4, 0.6, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0])
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_yticks([7, 10, 15, 20, 30, 50, 70])
    ax.yaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("Total Spreader Thickness  $t_{\\mathrm{total}}$ (mm)", fontweight="bold")
    ax.set_ylabel("Square Heater Side Length  $L_h$ (mm)", fontweight="bold")
    ax.set_title(
        "Vapour Chamber vs. Solid Copper Crossover Map\n"
        "(100×100 mm Cu–Water, $Q = 50$ W, Bi $= 0.30$)",
        fontweight="bold", pad=12,
    )
    ax.grid(True, which="major", linestyle=":", alpha=0.45, color="#334155")

    ax_top = ax.twiny()
    ax_top.set_xscale("log")
    ax_top.set_xlim(ax.get_xlim()[0] / 100.0, ax.get_xlim()[1] / 100.0)
    ax_top.set_xticks([0.0025, 0.005, 0.01, 0.02, 0.04, 0.06])
    ax_top.set_xticklabels(["0.0025", "0.005", "0.01", "0.02", "0.04", "0.06"], fontsize=9, color="#475569")
    ax_top.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax_top.set_xlabel("Slenderness  $\\tau_t = t_{\\mathrm{total}} / D_b$", fontsize=9.5, color="#475569", labelpad=5)

    cbar = fig.colorbar(cf, ax=ax, pad=0.04, fraction=0.045)
    cbar.set_label("Resistance Reduction vs. Solid Cu (%)", fontsize=10, fontweight="bold")
    cbar.set_ticks([-40, -20, 0, 20, 40, 60, 80])

    ax.text(
        0.33, 22.0, "SOLID\nCOPPER\nWINS\n($I_c \\leq 0$)",
        ha="center", va="center", fontsize=9.5, fontweight="bold", color="#7f1d1d",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fef2f2", edgecolor="#dc2626", alpha=0.95),
    )
    ax.text(
        2.45, 22.0, "VAPOUR CHAMBER WINS\n(Up to ~80% Lower $R_{\\mathrm{th}}$)",
        ha="center", va="center", fontsize=10.5, fontweight="bold", color="#0c4a6e",
        bbox=dict(boxstyle="round,pad=0.40", facecolor="#f0f9ff", edgecolor="#0284c7", alpha=0.95),
    )

    leg = [
        Line2D([0], [0], color="#111827", lw=2.4, label="Theoretical ($t_{\\mathrm{wall}}=0$)"),
        Line2D([0], [0], color="#1f2937", lw=1.9, ls="--", label="Practical wall ($t_{\\mathrm{wall}}=0.15$ mm)"),
    ]
    ax.legend(
        handles=leg, loc="lower right", bbox_to_anchor=(0.97, 0.03),
        fontsize=8.6, frameon=True, facecolor="white", framealpha=0.95,
    )

    fig.tight_layout()
    out_path = os.path.join(SCRIPT_DIR, "overview_map.png")
    fig.savefig(out_path, dpi=240, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {os.path.relpath(out_path, SCRIPT_DIR)}")


if __name__ == "__main__":
    main()
