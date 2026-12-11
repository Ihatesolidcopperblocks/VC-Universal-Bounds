#!/usr/bin/env python3
"""
Empirical Literature Validation of Universal Analytical Vapour Chamber Bounds
and Solid-Spreader Crossover Criteria.

Benchmarks 15 verified peer-reviewed metallic experimental vapour chamber / UTFHP
operating points across 4 physical regimes (plus 2 out-of-scope polymer/organic-wick
boundary checks) against:
  1. Universal analytical lower bound R_analytical,min (t_wall,min = 0 and wall-bounded)
  2. Numerical constrained optimum R_VC,min and conservative upper bound R_VC,max
  3. Muzychka 3D off-center solid metal reference R_solid,model
  4. Five coupled transport dryout limits (Q_max,exp vs [Q_max,cons, Q_max,best])
  5. Theorem 7.1 subinterval-enclosed crossover certificate (analytical_crossover_certificate)
"""

import os
import json
import math
import numpy as np

import verify_bounds as vb


# =============================================================================
# 1. VERIFIED EXPERIMENTAL DATASET (15 Metallic + 2 Out-of-Scope Boundary Checks)
# =============================================================================

PROTOTYPES = [
    # --- REGIME 1: Standard & Thin Copper-Water Vapour Chambers ---
    {
        "id": "Tsai2013_CuW",
        "regime": "1_Std_CuWater",
        "citation": "Tsai, Kang & de Paiva (2013), Appl. Therm. Eng. 56(1-2), 38-44",
        "doi": "10.1016/j.applthermaleng.2013.02.034",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 90.0,
        "Wb_mm": 90.0,
        "t_total_mm": 3.5,
        "t_wall_mm": 0.50,
        "Lh_mm": 12.7,
        "Wh_mm": 8.9,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.80,
        "f_pil": 0.03,
        "Lam": 0.45,
        "Q": 50.0,
        "T_amb_C": 25.0,
        "h_cold": 1500.0,
        "phi_deg": 0.0,
        "r_def": "total",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.893,
        "R_solid_exp": None,
        "Q_max_exp": None,
        "Q_max_phi_deg": 0.0,
        "notes_reported": "90x90x3.5 mm Cu-Water sintered Cu powder (~250 um) + posts; 12.7x8.9 mm heater; R_tot=0.893 K/W at 50 W (includes Al heater/condenser block contact).",
        "notes_inferred": "t_wall=0.50 mm, alpha_c=0.80, f_pil=0.03, Lam=0.45, T_amb=25 C, h_cold=1500 W/(m^2*K) (water-cooled Cu plate).",
    },
    {
        "id": "Wang2011_LED_6W",
        "regime": "1_Std_CuWater",
        "citation": "Wang (2011), Int. Comm. Heat Mass Transf. 38(9), 1206-1212",
        "doi": "10.1016/j.icheatmasstransfer.2011.07.002",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 90.0,
        "Wb_mm": 90.0,
        "t_total_mm": 3.0,
        "t_wall_mm": 0.40,
        "Lh_mm": 36.0,
        "Wh_mm": 34.0,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.80,
        "f_pil": 0.02,
        "Lam": 0.40,
        "Q": 6.0,
        "T_amb_C": 25.0,
        "h_cold": 400.0,
        "phi_deg": 0.0,
        "r_def": "total",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.380,
        "R_solid_exp": 0.410,
        "Q_max_exp": None,
        "Q_max_phi_deg": 0.0,
        "notes_reported": "LED VC vs solid Cu plate at 6 W: R_VC=0.38 C/W, R_solid=0.41 C/W; VC outperforms solid Cu only above 5 W.",
        "notes_inferred": "90x90x3.0 mm footprint & 36x34 mm LED footprint from Wang LED VC series; t_wall=0.40 mm, alpha_c=0.80, f_pil=0.02, h_cold=400 W/(m^2*K) matched to finned LED heat sink.",
    },
    {
        "id": "Zhou2023_Grad_CuW",
        "regime": "1_Std_CuWater",
        "citation": "Zhou, Zhou, Zhou, Jia & Huai (2023), Appl. Therm. Eng. 230, 120749",
        "doi": "10.1016/j.applthermaleng.2023.120749",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 50.0,
        "Wb_mm": 30.0,
        "t_total_mm": 2.0,
        "t_wall_mm": 0.30,
        "Lh_mm": 10.0,
        "Wh_mm": 10.0,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.80,
        "f_pil": 0.02,
        "Lam": 0.45,
        "Q": 80.0,
        "T_amb_C": 25.0,
        "h_cold": 5000.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.052,
        "R_solid_exp": 0.1176,
        "Q_max_exp": None,
        "Q_max_phi_deg": 0.0,
        "notes_reported": "2 mm radial-gradient sintered Cu powder VC; R_VC=0.052 C/W, 55.8% reduction vs identical solid Cu plate (R_solid_exp = 0.052/(1-0.558) = 0.1176 C/W).",
        "notes_inferred": "50x30 mm active footprint from group companion rig; 10x10 mm heater; t_wall=0.30 mm, alpha_c=0.80, Q=80 W, h_cold=5000 W/(m^2*K).",
    },
    {
        "id": "Tang2013_MultiArtery",
        "regime": "1_Std_CuWater",
        "citation": "Tang, Yuan, Lu & Wang (2013), Appl. Therm. Eng. 60(1-2), 15-23",
        "doi": "10.1016/j.applthermaleng.2013.06.014",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 90.0,
        "Wb_mm": 90.0,
        "t_total_mm": 3.0,
        "t_wall_mm": 0.40,
        "Lh_mm": 10.0,
        "Wh_mm": 10.0,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.82,
        "f_pil": 0.05,
        "Lam": 0.45,
        "Q": 300.0,
        "T_amb_C": 25.0,
        "h_cold": 4000.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.080,
        "R_solid_exp": None,
        "Q_max_exp": 300.0,
        "Q_max_phi_deg": 0.0,
        "is_true_dryout": False,
        "notes_reported": "3 mm thick multi-artery sintered Cu VC; 1 cm^2 (10x10 mm) heater; sustained 300 W/cm^2 (300 W) without dryout; R'' <= 0.08 K*cm^2/W => R=0.080 K/W.",
        "notes_inferred": "90x90 mm footprint, t_wall=0.40 mm, alpha_c=0.82, f_pil=0.05, h_cold=4000 W/(m^2*K).",
    },
    {
        "id": "Ji2012_CuFoam",
        "regime": "1_Std_CuWater",
        "citation": "Ji, Xu, Abanda & Xue (2012), Exp. Therm. Fluid Sci. 40, 93-102",
        "doi": "10.1016/j.expthermflusci.2012.02.004",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 88.62,
        "Wb_mm": 88.62,
        "t_total_mm": 8.0,
        "t_wall_mm": 1.20,
        "Lh_mm": 8.86,
        "Wh_mm": 8.86,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.85,
        "f_pil": 0.05,
        "Lam": 0.45,
        "Q": 170.0,
        "T_amb_C": 25.0,
        "h_cold": 3000.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.090,
        "R_solid_exp": None,
        "Q_max_exp": 170.0,
        "Q_max_phi_deg": 0.0,
        "is_true_dryout": False,
        "notes_reported": "Circular dia 100 mm x 8 mm Cu foam VC (area-eq square 88.62x88.62 mm); 1.2 mm walls; dia 10 mm heater (8.86x8.86 mm eq); R_min=0.090 K/W at 170 W (216 W/cm^2).",
        "notes_inferred": "alpha_c=0.85, f_pil=0.05, Lam=0.45, h_cold=3000 W/(m^2*K).",
    },

    # --- REGIME 2: Grooved / Microchannel Copper-Water Vapour Chambers ---
    {
        "id": "Wong2010_Groove_21mm",
        "regime": "2_Grooved_CuWater",
        "citation": "Wong, Hsieh, Wu & Han (2010), Int. J. Heat Mass Transf. 53(11-12), 2377-2384",
        "doi": "10.1016/j.ijheatmasstransfer.2010.02.001",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 100.0,
        "Wb_mm": 89.0,
        "t_total_mm": 1.5,
        "t_wall_mm": 0.30,
        "Lh_mm": 21.0,
        "Wh_mm": 21.0,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.85,
        "f_pil": 0.0,
        "Lam": 0.45,
        "Q": 240.0,
        "T_amb_C": 25.0,
        "h_cold": 4000.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.060,
        "R_solid_exp": None,
        "Q_max_exp": 240.0,
        "Q_max_phi_deg": 90.0,
        "is_true_dryout": True,
        "notes_reported": "100x89x1.5 mm Cu-Water; parallel V-grooves on top + sintered mesh/powder bottom; 21x21 mm heater; R=0.04-0.08 K/W (mid 0.060 K/W); vertical partial dryout at 240 W (horiz up to 460 W).",
        "notes_inferred": "t_wall=0.30 mm, alpha_c=0.85, f_pil=0.0, h_cold=4000 W/(m^2*K).",
    },
    {
        "id": "Wong2010_Groove_11mm",
        "regime": "2_Grooved_CuWater",
        "citation": "Wong, Hsieh, Wu & Han (2010), Int. J. Heat Mass Transf. 53(11-12), 2377-2384",
        "doi": "10.1016/j.ijheatmasstransfer.2010.02.001",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 100.0,
        "Wb_mm": 89.0,
        "t_total_mm": 1.5,
        "t_wall_mm": 0.30,
        "Lh_mm": 11.0,
        "Wh_mm": 11.0,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.85,
        "f_pil": 0.0,
        "Lam": 0.45,
        "Q": 145.2,
        "T_amb_C": 25.0,
        "h_cold": 4000.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.1157,
        "R_solid_exp": None,
        "Q_max_exp": None,
        "Q_max_phi_deg": 0.0,
        "notes_reported": "Same 100x89x1.5 mm grooved Cu-Water VC with 11x11 mm (1.21 cm^2) heater; R''_min = 0.14 K*cm^2/W at 145.2 W => R_VC = 0.1157 K/W.",
        "notes_inferred": "t_wall=0.30 mm, alpha_c=0.85, f_pil=0.0, h_cold=4000 W/(m^2*K).",
    },
    {
        "id": "Wang2021_DURM_Groove",
        "regime": "2_Grooved_CuWater",
        "citation": "Wang, Li, Zhang, Hu, Zhang & Wang (2021), AIP Advances 11, 085319",
        "doi": "10.1063/5.0060145",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 50.0,
        "Wb_mm": 50.0,
        "t_total_mm": 5.0,
        "t_wall_mm": 1.50,
        "Lh_mm": 10.0,
        "Wh_mm": 10.0,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.7744,
        "f_pil": 0.0,
        "Lam": 0.45,
        "Q": 40.0,
        "T_amb_C": 25.0,
        "h_cold": 1500.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.450,
        "R_solid_exp": None,
        "Q_max_exp": None,
        "Q_max_phi_deg": 0.0,
        "notes_reported": "50x50x5.0 mm Cu-Water DURM VC (1.5 mm top/bottom plates, 44x44x2.0 mm inner cavity => alpha_c=0.7744; 10x10 mm heater; d/w in [0.67, 2.93], 4 deg angle); R_VC >= 0.45 C/W.",
        "notes_inferred": "f_pil=0.0, Lam=0.45, Q=40 W, h_cold=1500 W/(m^2*K).",
    },
    {
        "id": "Hsieh2008_FlatVC",
        "regime": "2_Grooved_CuWater",
        "citation": "Hsieh, Lee, Shyu & Chen (2008), Energy Convers. Manag. 49(6), 1774-1784",
        "doi": "10.1016/j.enconman.2007.10.024",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 100.0,
        "Wb_mm": 100.0,
        "t_total_mm": 3.0,
        "t_wall_mm": 0.50,
        "Lh_mm": 44.31,
        "Wh_mm": 44.31,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.85,
        "f_pil": 0.02,
        "Lam": 0.40,
        "Q": 100.0,
        "T_amb_C": 25.0,
        "h_cold": 2500.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.200,
        "R_solid_exp": None,
        "Q_max_exp": None,
        "Q_max_phi_deg": 0.0,
        "notes_reported": "Cu-Water flat VC with dia 50 mm heater (44.31x44.31 mm area-eq); tested up to 150 W; R_spread_min = 0.20 C/W.",
        "notes_inferred": "100x100x3.0 mm footprint, t_wall=0.50 mm, alpha_c=0.85, f_pil=0.02, Q=100 W, h_cold=2500 W/(m^2*K).",
    },

    # --- REGIME 3: Ultra-Thin Vapour Chambers / UTFHPs (0.32 - 1.00 mm) ---
    {
        "id": "Zhang2024_UTVC_039mm",
        "regime": "3_UltraThin",
        "citation": "Zhang, Huang, Luo et al. (2024), Micromachines 15(5), 627",
        "doi": "10.3390/mi15050627",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 82.0,
        "Wb_mm": 58.0,
        "t_total_mm": 0.39,
        "t_wall_mm": 0.095,
        "Lh_mm": 25.0,
        "Wh_mm": 58.0,
        "xh_f": 0.0,
        "yh_f": 0.5,
        "alpha_c": 0.8856,
        "f_pil": 0.03,
        "Lam": 0.55,
        "Q": 20.0,
        "T_amb_C": 30.0,
        "h_cold": 3000.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "end-to-end",
        "R_vc_exp": 0.560,
        "R_solid_exp": None,
        "Q_max_exp": 26.0,
        "Q_max_phi_deg": 0.0,
        "is_true_dryout": True,
        "notes_reported": "82x58x0.39 mm Cu-Water; cavity 78x54x0.20 mm (alpha_c=0.8856); 58x25 mm heater block; T_water=30 C; R_min=0.56 C/W; Q_max=26 W.",
        "notes_inferred": "Mean wall t_wall=0.095 mm (0.19 mm total shell leaving 0.20 mm cavity), f_pil=0.03, Lam=0.55, Q_nom=20 W, h_cold=3000 W/(m^2*K).",
    },
    {
        "id": "Chen2019_UTVC_040mm",
        "regime": "3_UltraThin",
        "citation": "Chen, Li, Zhou, Deng & Yan (2019), Energy Convers. Manag. 187, 221-231",
        "doi": "10.1016/j.enconman.2019.03.038",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 104.0,
        "Wb_mm": 14.0,
        "t_total_mm": 0.40,
        "t_wall_mm": 0.08,
        "Lh_mm": 10.0,
        "Wh_mm": 14.0,
        "xh_f": 0.0,
        "yh_f": 0.5,
        "alpha_c": 0.80,
        "f_pil": 0.04,
        "Lam": 0.65,
        "Q": 4.50,
        "T_amb_C": 25.0,
        "h_cold": 1500.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "end-to-end",
        "R_vc_exp": 1.056,
        "R_solid_exp": None,
        "Q_max_exp": 4.50,
        "Q_max_phi_deg": 0.0,
        "is_true_dryout": True,
        "notes_reported": "104x14x0.40 mm Cu-Water channel-separated micropillar/mesh UTVC; Q_max=4.50 W at dT=4.75 C => R_VC=1.056 K/W.",
        "notes_inferred": "t_wall=0.08 mm, alpha_c=0.80, f_pil=0.04, heater 10x14 mm at end, Lam=0.65, h_cold=1500 W/(m^2*K).",
    },
    {
        "id": "Zhang2024_UTVC_032mm",
        "regime": "3_UltraThin",
        "citation": "Zhang, Liu, Huang, Nie, Tang, Yuan & Chen (2024), Appl. Therm. Eng. 241, 122318",
        "doi": "10.1016/j.applthermaleng.2023.122318",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 100.0,
        "Wb_mm": 15.0,
        "t_total_mm": 0.32,
        "t_wall_mm": 0.07,
        "Lh_mm": 10.0,
        "Wh_mm": 10.0,
        "xh_f": 0.0,
        "yh_f": 0.5,
        "alpha_c": 0.80,
        "f_pil": 0.04,
        "Lam": 0.65,
        "Q": 3.0,
        "T_amb_C": 25.0,
        "h_cold": 1000.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "end-to-end",
        "R_vc_exp": 1.701,
        "R_solid_exp": None,
        "Q_max_exp": 3.0,
        "Q_max_phi_deg": 0.0,
        "is_true_dryout": True,
        "notes_reported": "0.32 mm Cu-Water UTVC; R=1.701 C/W at Q_max=3.0 W.",
        "notes_inferred": "100x15 mm strip UTVC footprint from group platform; 10x10 mm heater at end; t_wall=0.07 mm, alpha_c=0.80, f_pil=0.04, h_cold=1000 W/(m^2*K).",
    },
    {
        "id": "Ding2010_TiW_060mm",
        "regime": "3_UltraThin",
        "citation": "Ding, Soni, Bozorgi, Piorek, Meinhart & MacDonald (2010), JMEMS 19(4), 878-884",
        "doi": "10.1109/JMEMS.2010.2051019",
        "fluid": "Water",
        "metal": "Titanium",
        "k_s": 22.0,
        "Lb_mm": 30.0,
        "Wb_mm": 30.0,
        "t_total_mm": 0.60,
        "t_wall_mm": 0.15,
        "Lh_mm": 10.0,
        "Wh_mm": 10.0,
        "xh_f": 0.0,
        "yh_f": 0.5,
        "alpha_c": 0.80,
        "f_pil": 0.02,
        "Lam": 0.55,
        "Q": 7.2,
        "T_amb_C": 25.0,
        "h_cold": 1000.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "end-to-end",
        "R_vc_exp": 2.690,
        "R_solid_exp": None,
        "Q_max_exp": 7.2,
        "Q_max_phi_deg": 0.0,
        "is_true_dryout": True,
        "notes_reported": "30x30x0.60 mm Ti-Water TGP; 5 um pillars; R_tot=7.19 K/W minus 2x2.25 K/W contact => R_VC=2.69 K/W at Q_max=7.2 W.",
        "notes_inferred": "t_wall=0.15 mm laser-welded Ti foil, alpha_c=0.80, f_pil=0.02, 10x10 mm heater at end, h_cold=1000 W/(m^2*K).",
    },

    # --- REGIME 4: Alternative Working Fluids (Acetone in Aluminum) ---
    {
        "id": "Chen2013_Al_Acetone",
        "regime": "4_AltFluid",
        "citation": "Chen, Kang, Hung, Huang & Chien (2013), Appl. Therm. Eng. 51(1-2), 864-870",
        "doi": "10.1016/j.applthermaleng.2012.10.035",
        "fluid": "Acetone",
        "metal": "Aluminum_6061",
        "k_s": 167.0,
        "Lb_mm": 58.0,
        "Wb_mm": 58.0,
        "t_total_mm": 6.0,
        "t_wall_mm": 1.00,
        "Lh_mm": 15.0,
        "Wh_mm": 15.0,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.78,
        "f_pil": 0.02,
        "Lam": 0.45,
        "Q": 30.0,
        "T_amb_C": 25.0,
        "h_cold": 1200.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.690,
        "R_solid_exp": None,
        "Q_max_exp": None,
        "Q_max_phi_deg": 0.0,
        "notes_reported": "58x58x6.0 mm Al 6061-Acetone sintered powder / radial grooved VC; R_min = 0.69 K/W.",
        "notes_inferred": "t_wall=1.0 mm, 15x15 mm heater, alpha_c=0.78, f_pil=0.02, Q=30 W, h_cold=1200 W/(m^2*K).",
    },
    {
        "id": "Han2020_Al_Acetone",
        "regime": "4_AltFluid",
        "citation": "Han, Yang, Tian, Yuan & Lu (2020), Entropy 22(1), 35",
        "doi": "10.3390/e22010035",
        "fluid": "Acetone",
        "metal": "Aluminum",
        "k_s": 205.0,
        "Lb_mm": 120.0,
        "Wb_mm": 100.0,
        "t_total_mm": 2.0,
        "t_wall_mm": 0.40,
        "Lh_mm": 30.0,
        "Wh_mm": 25.0,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.82,
        "f_pil": 0.04,
        "Lam": 0.45,
        "Q": 50.0,
        "T_amb_C": 25.0,
        "h_cold": 1000.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.200,
        "R_solid_exp": None,
        "Q_max_exp": None,
        "Q_max_phi_deg": 0.0,
        "notes_reported": "120x100x2.0 mm Al-Acetone; 0.3 mm sintered Al powder wick + columns; R_avg=0.20 K/W (2 heater blocks, 40% fill).",
        "notes_inferred": "t_wall=0.40 mm, eq heater 30x25 mm, alpha_c=0.82, f_pil=0.04, Q=50 W, h_cold=1000 W/(m^2*K).",
    },
]

# Out-of-scope material boundary checks (polymer shell / organic cotton-yarn wick outside 0 < kappa < 1)
OUT_OF_SCOPE_PROTOTYPES = [
    {
        "id": "Oshman2012_FPHP_1mm",
        "regime": "OOS_PolymerShell",
        "citation": "Oshman, Li, Liew, Yang, Lee, Peterson, Bright et al. (2012), JMM 22(4), 045018",
        "doi": "10.1088/0960-1317/22/4/045018",
        "fluid": "Water",
        "metal": "Copper",
        "k_s": 400.0,
        "Lb_mm": 30.0,
        "Wb_mm": 30.0,
        "t_total_mm": 1.0,
        "t_wall_mm": 0.15,
        "Lh_mm": 8.0,
        "Wh_mm": 8.0,
        "xh_f": 0.0,
        "yh_f": 0.5,
        "alpha_c": 0.80,
        "f_pil": 0.02,
        "Lam": 0.55,
        "Q": 30.0,
        "T_amb_C": 25.0,
        "h_cold": 2000.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "end-to-end",
        "R_vc_exp": 1.200,
        "R_solid_exp": 4.600,
        "Q_max_exp": None,
        "Q_max_phi_deg": 0.0,
        "notes_reported": "30x30x1.0 mm FPHP (LCP polymer-clad Cu shell + Cu mesh); 8x8 mm heater; 20-40 W; R_th=1.20 K/W vs end-to-end solid Cu 4.60 K/W.",
        "notes_inferred": "Benchmarked against metallic Cu reference (k_s=400); actual LCP shell wall has polymer thermal resistance.",
    },
    {
        "id": "Zhou2023_Al_Ethanol",
        "regime": "OOS_OrganicWick",
        "citation": "Zhou, Wang & Zhou (2023), Materials 16(12), 4482",
        "doi": "10.3390/ma16124482",
        "fluid": "Ethanol",
        "metal": "Aluminum_6061",
        "k_s": 167.0,
        "Lb_mm": 160.0,
        "Wb_mm": 80.0,
        "t_total_mm": 4.0,
        "t_wall_mm": 1.00,
        "Lh_mm": 20.0,
        "Wh_mm": 20.0,
        "xh_f": 0.5,
        "yh_f": 0.5,
        "alpha_c": 0.85,
        "f_pil": 0.0,
        "Lam": 0.45,
        "Q": 5.8,
        "T_amb_C": 25.0,
        "h_cold": 200.0,
        "phi_deg": 0.0,
        "r_def": "internal",
        "rig_type": "bottom-to-top",
        "R_vc_exp": 0.390,
        "R_solid_exp": None,
        "Q_max_exp": None,
        "Q_max_phi_deg": 0.0,
        "notes_reported": "160x80x4.0 mm Al 6061-Ethanol (two 1 mm plates + 2 mm frame) leaf-vein cotton-yarn wick; R=0.39 C/W at 5.8 W (0.019 MPa; 1.10 C/W at 0.1 MPa NCG).",
        "notes_inferred": "Cotton-yarn organic wick sits below metallic Wiener bound; 20x20 mm heater, alpha_c=0.85, h_cold=200 W/(m^2*K).",
    },
]

# Boundary probe prototype for Theorem 7.1 critical thickness stress test
PATANKAR_2016_PROBE = {
    "id": "Patankar2016_UTVC_080mm",
    "citation": "Patankar, Mancin, Weibel, Garimella & MacDonald (2016), J. Electron. Packag. 138(1), 010903",
    "doi": "10.1115/1.4032345",
    "fluid": "Water",
    "metal": "Copper",
    "k_s": 400.0,
    "Lb_mm": 90.0,
    "Wb_mm": 50.0,
    "t_total_mm": 0.80,
    "t_wall_mm": 0.20,
    "Lh_mm": 10.0,
    "Wh_mm": 10.0,
    "xh_f": 0.5,
    "yh_f": 0.5,
    "alpha_c": 0.85,
    "f_pil": 0.03,
    "Lam": 0.50,
    "Q": 10.0,
    "T_amb_C": 25.0,
    "h_cold": 20.0,  # Natural convection
}


# =============================================================================
# 2. GEOMETRY & BOUND EVALUATION HELPERS
# =============================================================================

def map_prototype(proto: dict, t_total_override_mm=None, t_wall_override_mm=None) -> dict:
    """Map physical prototype specs to dimensionless geometry and MuzychkaPlate objects."""
    Lb_mm = proto["Lb_mm"]
    Wb_mm = proto["Wb_mm"]
    Lh_mm = proto["Lh_mm"]
    Wh_mm = proto["Wh_mm"]
    xh_f = proto["xh_f"]
    yh_f = proto["yh_f"]

    if Lb_mm < Wb_mm:
        Lb_mm, Wb_mm = Wb_mm, Lb_mm
        Lh_mm, Wh_mm = Wh_mm, Lh_mm
        xh_f, yh_f = yh_f, xh_f

    Lb_m = Lb_mm * 1e-3
    Wb_m = Wb_mm * 1e-3
    A_base = Lb_m * Wb_m
    D_b = math.sqrt(A_base)
    beta_b = Lb_m / Wb_m
    beta_h = Lh_mm / Wh_mm
    eps_h = (Lh_mm * Wh_mm) / (Lb_mm * Wb_mm)

    t_tot_mm = proto["t_total_mm"] if t_total_override_mm is None else t_total_override_mm
    t_wall_mm = proto["t_wall_mm"] if t_wall_override_mm is None else t_wall_override_mm
    tau_t = (t_tot_mm * 1e-3) / D_b
    t_wall_dimless = (t_wall_mm * 1e-3) / D_b

    k_s = proto["k_s"]
    Bi = proto["h_cold"] * D_b / k_s
    R0_scale = 1.0 / (k_s * D_b)

    geom = vb.build_geometry(
        beta_b, beta_h, eps_h, xh_f, yh_f,
        proto["alpha_c"], proto["f_pil"], proto["Lam"], tau_t,
    )
    pre_h = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], geom["Lh"], geom["Wh"], geom["xh"], geom["yh"], M=40)
    Lc = math.sqrt(geom["alpha_c"]) * geom["Lb"]
    Wc_d = math.sqrt(geom["alpha_c"]) * geom["Wb"]
    pre_c0 = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], Lc, Wc_d, 0.5 * geom["Lb"], 0.5 * geom["Wb"], M=40)
    f_pil_cons = max(0.05, proto["f_pil"])
    A_c_cons = (1.0 - f_pil_cons) * geom["alpha_c"]
    Lc_cons = math.sqrt(A_c_cons) * geom["Lb"]
    Wc_cons = math.sqrt(A_c_cons) * geom["Wb"]
    pre_c_cons = vb.MuzychkaPlate(geom["Lb"], geom["Wb"], Lc_cons, Wc_cons, 0.5 * geom["Lb"], 0.5 * geom["Wb"], M=40)

    T_amb = proto["T_amb_C"] + 273.15
    T_cold = T_amb + proto["Q"] / (proto["h_cold"] * A_base)
    return dict(
        D_b=D_b, A_base=A_base, tau_t=tau_t, t_wall_dimless=t_wall_dimless,
        Bi=Bi, R0_scale=R0_scale, geom=geom, pre_h=pre_h, pre_c0=pre_c0,
        pre_c_cons=pre_c_cons, f_pil_cons=f_pil_cons, T_amb=T_amb, T_cold=T_cold,
    )


def _to_target_resistance(R_dimless_tot: float, Bi: float, R0_scale: float, r_def: str) -> float:
    """Convert dimensionless total R to physical K/W matching internal vs total definition."""
    if not math.isfinite(R_dimless_tot):
        return math.inf
    if r_def == "internal":
        return max(0.0, R_dimless_tot - 1.0 / Bi) * R0_scale
    return R_dimless_tot * R0_scale


def evaluate_prototype(db: vb.FluidSplineDB, proto: dict) -> dict:
    """Evaluate all bounds, solid control, and Theorem 7.1 certificate for one prototype."""
    m = map_prototype(proto)
    fluid = proto["fluid"]
    k_s = proto["k_s"]
    D_b = m["D_b"]
    Q = proto["Q"]
    T_amb = m["T_amb"]
    T_cold = m["T_cold"]
    geom = m["geom"]
    Bi = m["Bi"]
    R0_scale = m["R0_scale"]
    tw = m["t_wall_dimless"]
    r_def = proto["r_def"]

    T_lo_f, T_hi_f = vb.FLUID_EVAL_BOUNDS_K[fluid]
    if T_cold < T_lo_f or T_cold > T_hi_f:
        raise ValueError(f"{proto['id']}: T_cold={T_cold:.2f} K outside {fluid} range [{T_lo_f}, {T_hi_f}]")

    R_solid = m["pre_h"].R_1layer(geom["tau_t"], Bi)
    R_solid_int = R_solid - 1.0 / Bi
    R_solid_int_ub = m["pre_h"].R_1layer_int_ub(geom["tau_t"], Bi)

    mp_best = vb.make_best_case_params(f_pil_shunt=proto["f_pil"])
    res_min = vb.optimize_vc_fast(
        db, fluid, k_s, D_b, Q, T_amb, geom, m["pre_h"], m["pre_c0"], Bi,
        mp_best, t_wall_min=0.0, optimize_walls=True, maxiter_slsqp=25,
    )
    res_min_wall_6d = vb.optimize_vc_fast(
        db, fluid, k_s, D_b, Q, T_amb, geom, m["pre_h"], m["pre_c0"], Bi,
        mp_best, t_wall_min=tw, optimize_walls=True, maxiter_slsqp=25,
    )
    res_min_wall_3d = vb.optimize_vc_fast(
        db, fluid, k_s, D_b, Q, T_amb, geom, m["pre_h"], m["pre_c0"], Bi,
        mp_best, t_wall_min=tw, optimize_walls=False, optimize_rpc=True, maxiter_slsqp=25,
    )
    if res_min_wall_3d["feasible"] and (not res_min_wall_6d["feasible"] or res_min_wall_3d["R_vc"] < res_min_wall_6d["R_vc"]):
        res_min_wall = res_min_wall_3d
    else:
        res_min_wall = res_min_wall_6d

    # Strict analytical lower bound over [T_cold, T_cap] (including res_min["T_sat"])
    T_hi_grid = min(T_hi_f - 0.5, max(T_cold + 1.0, res_min["T_sat"] + 20.0))
    T_grid = np.unique(np.append(np.linspace(T_cold, T_hi_grid, 32), res_min["T_sat"]))

    R_anal_min_dim = math.inf
    R_anal_min_wall_dim = math.inf
    for T_eval in T_grid:
        p_eval = db.props(fluid, float(T_eval))
        lb0 = vb.analytical_lower_bound_with_bypass(
            p_eval, k_s, D_b, Q, geom, Bi, R_solid_int, t_wall_min=0.0,
            C_men=0.10, f_pil_shunt=proto["f_pil"],
        )
        R_anal_min_dim = min(R_anal_min_dim, lb0["R_vc_lb_universal"])

        lbw = vb.analytical_lower_bound_with_bypass(
            p_eval, k_s, D_b, Q, geom, Bi, R_solid_int, t_wall_min=tw,
            C_men=0.10, f_pil_shunt=proto["f_pil"],
        )
        R_anal_min_wall_dim = min(R_anal_min_wall_dim, lbw["R_vc_lb_universal"])

    mp_cons = vb.make_conservative_params(phi_deg=proto["phi_deg"], f_pil_loop=m["f_pil_cons"])
    ub_anal = vb.analytical_upper_bound_self_consistent(
        db, fluid, k_s, D_b, Q, T_amb, geom, m["pre_h"], m["pre_c_cons"], Bi,
        mp_cons, phi_deg=proto["phi_deg"], t_wall_min=tw,
    )
    res_max = vb.optimize_vc_fast(
        db, fluid, k_s, D_b, Q, T_amb, geom, m["pre_h"], m["pre_c_cons"], Bi,
        mp_cons, t_wall_min=tw, optimize_walls=False, optimize_rpc=True,
        extra_seed=ub_anal.get("x_circ"), maxiter_slsqp=25,
    )

    cert_7_1 = vb.analytical_crossover_certificate(
        db, fluid, k_s, D_b, Q, T_amb, geom, Bi, R_solid_int_ub,
        t_wall_min=0.0, f_pil_shunt=proto["f_pil"], n_sub=64, pre_h=m["pre_h"],
    )
    cert_7_1_wall = vb.analytical_crossover_certificate(
        db, fluid, k_s, D_b, Q, T_amb, geom, Bi, R_solid_int_ub,
        t_wall_min=tw, f_pil_shunt=proto["f_pil"], n_sub=64, pre_h=m["pre_h"],
    )

    R_anal_min_kw = _to_target_resistance(R_anal_min_dim, Bi, R0_scale, r_def)
    R_anal_min_wall_kw = _to_target_resistance(R_anal_min_wall_dim, Bi, R0_scale, r_def)
    R_vc_min_kw = _to_target_resistance(res_min["R_vc"], Bi, R0_scale, r_def)
    R_vc_min_wall_kw = _to_target_resistance(res_min_wall["R_vc"], Bi, R0_scale, r_def)
    R_vc_max_kw = _to_target_resistance(res_max["R_vc"], Bi, R0_scale, r_def)
    R_anal_max_kw = _to_target_resistance(ub_anal["R_vc_ub"], Bi, R0_scale, r_def) if ub_anal["feasible"] else math.inf
    R_solid_mod_kw = _to_target_resistance(R_solid, Bi, R0_scale, r_def)

    R_vc_exp = proto["R_vc_exp"]
    R_solid_exp = proto["R_solid_exp"]

    Ic_exp = ((R_solid_exp - R_vc_exp) / R_solid_exp) if R_solid_exp is not None else None
    Ic_mod_best = (R_solid_mod_kw - R_vc_min_kw) / R_solid_mod_kw
    Ic_mod_cons = (R_solid_mod_kw - R_vc_max_kw) / R_solid_mod_kw

    bound_pass = (R_vc_exp >= R_anal_min_kw - 1e-12)
    bound_pass_wall = (R_vc_exp >= R_anal_min_wall_kw - 1e-12)
    cert_pass = True
    if cert_7_1 and R_solid_exp is not None and R_vc_exp < R_solid_exp:
        cert_pass = False

    return dict(
        id=proto["id"],
        regime=proto["regime"],
        fluid=fluid,
        metal=proto["metal"],
        t_total_mm=proto["t_total_mm"],
        Q=Q,
        r_def=r_def,
        rig_type=proto["rig_type"],
        Bi=Bi,
        tau_t=geom["tau_t"],
        eps_h=geom["eps_h"],
        R_anal_min=R_anal_min_kw,
        R_anal_min_wall=R_anal_min_wall_kw,
        R_vc_min=R_vc_min_kw,
        R_vc_min_wall=R_vc_min_wall_kw,
        R_vc_exp=R_vc_exp,
        R_vc_max=R_vc_max_kw,
        R_anal_max=R_anal_max_kw,
        R_solid_exp=R_solid_exp,
        R_solid_model=R_solid_mod_kw,
        Ic_exp=Ic_exp,
        Ic_mod_best=Ic_mod_best,
        Ic_mod_cons=Ic_mod_cons,
        ratio_exp_anal_min=R_vc_exp / max(1e-12, R_anal_min_kw),
        ratio_exp_vc_min=R_vc_exp / max(1e-12, R_vc_min_kw),
        cert_7_1=cert_7_1,
        cert_7_1_wall=cert_7_1_wall,
        bound_pass=bound_pass,
        bound_pass_wall=bound_pass_wall,
        cert_pass=cert_pass,
        T_sat_min_C=res_min["T_sat"] - 273.15,
        T_sat_max_C=res_max["T_sat"] - 273.15,
        feasible_min=res_min["feasible"],
        feasible_max=res_max["feasible"],
    )


# =============================================================================
# 3. DRYOUT / MAXIMUM HEAT LOAD VALIDATION
# =============================================================================

def _constraint_margins_at_Q(db: vb.FluidSplineDB, proto: dict, m: dict, Q_val: float,
                             phi_deg: float, mode_params: dict) -> dict:
    """Evaluate individual 5-limit margins at Q_val using conservative optimizer allocation."""
    fluid = proto["fluid"]
    k_s = proto["k_s"]
    D_b = m["D_b"]
    geom = m["geom"]
    Bi = m["Bi"]
    tw = m["t_wall_dimless"]
    T_amb = m["T_amb"]
    # Adjust h_cold upward if needed solely to keep T_cold inside fluid spline range at extreme Q
    T_lo_f, T_hi_f = vb.FLUID_EVAL_BOUNDS_K[fluid]
    T_cold_raw = T_amb + Q_val / (proto["h_cold"] * m["A_base"])
    if T_cold_raw > T_hi_f - 15.0:
        h_eff = Q_val / (m["A_base"] * max(5.0, (T_hi_f - 25.0) - T_amb))
        Bi_eff = h_eff * D_b / k_s
    else:
        Bi_eff = Bi

    res = vb.optimize_vc_fast(
        db, fluid, k_s, D_b, Q_val, T_amb, geom, m["pre_h"], m["pre_c_cons"], Bi_eff,
        mode_params, t_wall_min=tw, optimize_walls=False, optimize_rpc=True, maxiter_slsqp=20,
    )
    if res["x_opt"] is None:
        return dict(feasible=False, dominant="unfeasible_design", margins={})

    x = res["x_opt"]
    tau_rem = geom["tau_t"] - 2.0 * tw
    s = x[0] + x[1] + x[2]
    t_we, t_vap, t_wc = tau_rem * x[0] / s, tau_rem * x[1] / s, tau_rem * x[2] / s
    eps_e, eps_c, rpc_f = x[3], x[4], x[5]
    st = vb.solve_self_consistent_T(
        db, fluid, k_s, D_b, Q_val, T_amb, geom, m["pre_h"], m["pre_c_cons"], Bi_eff,
        t_we, t_vap, t_wc, tw, tw, eps_e, eps_c, None, rpc_f, mode_params, max_iter=15,
    )
    g = st["g"]
    f_pil_loop = mode_params["f_pil_loop"]
    Wc_eff = (1.0 - f_pil_loop) * math.sqrt(geom["alpha_c"] / geom["beta_b"])
    xi_pil = vb.sangani_acrivos_xi(f_pil_loop, gamma_pil=1.0)
    G_e = (geom["M_conv"] / (4.0 * math.pi)) * math.log(1.0 / geom["eps_h"]) + geom["Lam"] / (2.0 * Wc_eff)
    G_c = geom["Lam"] / (2.0 * Wc_eff)
    if mode_params["wick_model"] == "wiener_upper":
        k_e = vb.k_eff_wiener_upper(eps_e, g["kappa"])
    else:
        k_e = vb.k_eff_hs_lower(eps_e, g["kappa"])
    r_pe, r_pc = st["r_pe"], st["r_pc"]
    Kn = g["lam_mfp"] / t_vap

    c_sonic = g["N_sonic"] / (Wc_eff * t_vap) - 1.0
    c_visc = (g["N_visc"] * geom["Lam"]) / (Wc_eff * t_vap**3) - 1.0
    c_ent = (g["N_ent"] * math.sqrt(r_pe)) / (Wc_eff * t_vap) - 1.0
    c_boil = (g["N_boil"] * t_we) / (geom["eps_h"] * k_e) - 1.0
    dp_e = 8.0 * mode_params["tau"] * g["N_cap"] * G_e / (eps_e * r_pe**2 * t_we)
    dp_c = 8.0 * mode_params["tau"] * g["N_cap"] * G_c / (eps_c * r_pc**2 * t_wc)
    dp_forch = 0.0
    if mode_params["c_F"] > 0.0:
        dp_forch = mode_params["c_F"] * g["We_l"] * (
            (math.sqrt(8.0 * mode_params["tau"]) / (math.sqrt(eps_e) * r_pe * t_we**2))
            * ((geom["M_conv"]**2) / (4.0 * (math.pi**2) * geom["rh"]) + geom["Lam"] / (2.0 * Wc_eff**2))
            + (math.sqrt(8.0 * mode_params["tau"]) / (math.sqrt(eps_c) * r_pc * t_wc**2))
            * (geom["Lam"] / (2.0 * Wc_eff**2))
        )
    dp_vap = (12.0 * g["N_vap_cap"] * geom["Lam"] / (Wc_eff * t_vap**3)) * (
        1.0 / (1.0 + 6.0 * Kn) + xi_pil
    ) + 0.5 * mode_params["C_inert"] * g["We_v"] / (Wc_eff**2 * t_vap**2)
    dp_grav = g["Bo_L_unit"] * geom["Lam"] * mode_params["sin_phi"]
    c_cap = (dp_e + dp_c + dp_forch + dp_vap + dp_grav) * r_pe / (2.0 * mode_params["cos_th"]) - 1.0

    margins = dict(capillary=c_cap, boiling=c_boil, viscous=c_visc, sonic=c_sonic, entrainment=c_ent)
    dom = max(margins, key=lambda k: margins[k])
    return dict(feasible=res["feasible"], dominant=dom, margins=margins)


def _bisect_Q_max(db: vb.FluidSplineDB, proto: dict, m: dict, phi_deg: float,
                  mode_params: dict, optimize_walls: bool, Q_hi: float = 2000.0) -> float:
    """Bisect maximum feasible heat load Q_max (W) under given physical assumptions."""
    fluid = proto["fluid"]
    k_s = proto["k_s"]
    D_b = m["D_b"]
    geom = m["geom"]
    T_amb = m["T_amb"]
    tw = m["t_wall_dimless"]
    T_lo_f, T_hi_f = vb.FLUID_EVAL_BOUNDS_K[fluid]

    def is_feas(Q_val: float) -> bool:
        T_cold_raw = T_amb + Q_val / (proto["h_cold"] * m["A_base"])
        if T_cold_raw > T_hi_f - 15.0:
            h_eff = Q_val / (m["A_base"] * max(5.0, (T_hi_f - 25.0) - T_amb))
            Bi_eff = h_eff * D_b / k_s
        else:
            Bi_eff = m["Bi"]
        pre_c = m["pre_c0"] if mode_params["wick_model"] == "wiener_upper" else m["pre_c_cons"]
        res = vb.optimize_vc_fast(
            db, fluid, k_s, D_b, Q_val, T_amb, geom, m["pre_h"], pre_c, Bi_eff,
            mode_params, t_wall_min=tw, optimize_walls=optimize_walls,
            optimize_rpc=(not optimize_walls), maxiter_slsqp=16,
        )
        return bool(res["feasible"])

    if not is_feas(0.1):
        return 0.0
    lo, hi = 0.1, Q_hi
    if is_feas(hi):
        return hi
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if is_feas(mid):
            lo = mid
        else:
            hi = mid
    return lo


def evaluate_dryout_limits(db: vb.FluidSplineDB, proto: dict) -> dict:
    """Validate Q_max,exp against [Q_max,cons, Q_max,best] and identify binding limit."""
    m = map_prototype(proto)
    phi_dry = proto["Q_max_phi_deg"]
    mp_best = vb.make_best_case_params(f_pil_shunt=proto["f_pil"])
    mp_cons = vb.make_conservative_params(phi_deg=phi_dry, f_pil_loop=m["f_pil_cons"])

    Q_max_best = _bisect_Q_max(db, proto, m, phi_dry, mp_best, optimize_walls=False, Q_hi=2500.0)
    Q_max_cons = _bisect_Q_max(db, proto, m, phi_dry, mp_cons, optimize_walls=False, Q_hi=2500.0)
    Q_diag = min(proto["Q_max_exp"], 0.99 * Q_max_cons) if Q_max_cons > 0.0 else proto["Q_max_exp"]
    diag = _constraint_margins_at_Q(db, proto, m, Q_diag, phi_dry, mp_cons)

    Q_exp = proto["Q_max_exp"]
    ceiling_pass = (Q_exp <= Q_max_best + 1e-6)
    return dict(
        id=proto["id"],
        fluid=proto["fluid"],
        metal=proto["metal"],
        t_total_mm=proto["t_total_mm"],
        phi_deg=phi_dry,
        Q_max_exp=Q_exp,
        Q_max_cons=Q_max_cons,
        Q_max_best=Q_max_best,
        dominant_limit=diag["dominant"],
        margins=diag["margins"],
        ceiling_pass=ceiling_pass,
    )


# =============================================================================
# 4. THEOREM 7.1 ULTRA-THIN CROSSOVER BOUNDARY PROBE
# =============================================================================

def find_theorem_7_1_critical_thickness(db: vb.FluidSplineDB, proto: dict) -> dict:
    """Bisect exact thickness t_crit (mm) below which Theorem 7.1 certifies I_c <= 0."""
    def is_cert(t_mm: float) -> bool:
        t_wall_mm = min(proto["t_wall_mm"], 0.20 * t_mm)
        m = map_prototype(proto, t_total_override_mm=t_mm, t_wall_override_mm=t_wall_mm)
        R_solid_int_ub = m["pre_h"].R_1layer_int_ub(m["tau_t"], m["Bi"])
        return vb.analytical_crossover_certificate(
            db, proto["fluid"], proto["k_s"], m["D_b"], proto["Q"], m["T_amb"],
            m["geom"], m["Bi"], R_solid_int_ub, t_wall_min=0.0,
            f_pil_shunt=proto["f_pil"], n_sub=64, pre_h=m["pre_h"],
        )

    lo, hi = 0.02, 2.0
    if not is_cert(lo):
        t_crit_0 = 0.0
    elif is_cert(hi):
        t_crit_0 = hi
    else:
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            if is_cert(mid):
                lo = mid
            else:
                hi = mid
        t_crit_0 = lo

    # Also check with realistic structural wall floor t_wall = proto["t_wall_mm"]
    def is_cert_wall(t_mm: float) -> bool:
        if t_mm <= 2.0 * proto["t_wall_mm"] + 1e-4:
            return True
        m = map_prototype(proto, t_total_override_mm=t_mm, t_wall_override_mm=proto["t_wall_mm"])
        R_solid_int_ub = m["pre_h"].R_1layer_int_ub(m["tau_t"], m["Bi"])
        return vb.analytical_crossover_certificate(
            db, proto["fluid"], proto["k_s"], m["D_b"], proto["Q"], m["T_amb"],
            m["geom"], m["Bi"], R_solid_int_ub, t_wall_min=m["t_wall_dimless"],
            f_pil_shunt=proto["f_pil"], n_sub=64, pre_h=m["pre_h"],
        )

    lo_w, hi_w = 0.05, 2.5
    if is_cert_wall(hi_w):
        t_crit_wall = hi_w
    else:
        for _ in range(18):
            mid = 0.5 * (lo_w + hi_w)
            if is_cert_wall(mid):
                lo_w = mid
            else:
                hi_w = mid
        t_crit_wall = lo_w

    return dict(
        id=proto["id"],
        t_actual_mm=proto["t_total_mm"],
        Q=proto["Q"],
        t_crit_0_mm=t_crit_0,
        t_crit_wall_mm=t_crit_wall,
        cert_at_actual_0=is_cert(proto["t_total_mm"]),
        cert_at_actual_wall=is_cert_wall(proto["t_total_mm"]),
    )


# =============================================================================
# 5. MAIN EXECUTION & CONSOLE REPORT
# =============================================================================

def main():
    db = vb.get_fluid_db()
    print(f"CoolProp active: {db.use_coolprop}")
    print("=" * 136)
    print(f"EMPIRICAL LITERATURE VALIDATION: {len(PROTOTYPES)} METALLIC EXPERIMENTAL OPERATING POINTS (4 REGIMES)")
    print("=" * 136)

    results = [evaluate_prototype(db, p) for p in PROTOTYPES]
    oos_results = [evaluate_prototype(db, p) for p in OUT_OF_SCOPE_PROTOTYPES]

    hdr = (
        f"{'Prototype':<22} {'Fluid/Metal':<15} {'t(mm)':>5} {'Q(W)':>6} {'Def':<4} "
        f"{'R_an,min':>8} {'R_VC,min':>8} {'R_VC,exp':>8} {'R_VC,max':>8} "
        f"{'R_sol,ex':>8} {'R_sol,md':>8} {'Ic_exp/mod':>11} {'Th7.1':>5} {'Pass':>5}"
    )
    print(hdr)
    print("-" * len(hdr))
    for r in results:
        fm = f"{r['fluid'][:3]}/{r['metal'][:4]}"
        r_sol_ex = f"{r['R_solid_exp']:8.4f}" if r["R_solid_exp"] is not None else f"{'--':>8}"
        r_max_s = f"{r['R_vc_max']:8.4f}" if math.isfinite(r["R_vc_max"]) else f"{'inf':>8}"
        if r["Ic_exp"] is not None:
            ic_str = f"{r['Ic_exp']*100:+4.0f}%/{r['Ic_mod_best']*100:+3.0f}%"
        else:
            ic_str = f"{'--':>4}/{r['Ic_mod_best']*100:+4.0f}%"
        cert_s = "YES" if r["cert_7_1"] else "NO"
        pass_s = "PASS" if (r["bound_pass"] and r["cert_pass"]) else "FAIL"
        print(
            f"{r['id']:<22} {fm:<15} {r['t_total_mm']:5.2f} {r['Q']:6.1f} {r['r_def'][:3]:<4} "
            f"{r['R_anal_min']:8.4f} {r['R_vc_min']:8.4f} {r['R_vc_exp']:8.4f} {r_max_s} "
            f"{r_sol_ex} {r['R_solid_model']:8.4f} {ic_str:>11} {cert_s:>5} {pass_s:>5}"
        )

    print("\n" + "=" * len(hdr))
    print(f"OUT-OF-SCOPE MATERIAL BOUNDARY CHECK ({len(OUT_OF_SCOPE_PROTOTYPES)} Polymer / Organic-Wick Prototypes)")
    print("=" * len(hdr))
    for r in oos_results:
        fm = f"{r['fluid'][:3]}/{r['metal'][:4]}"
        r_sol_ex = f"{r['R_solid_exp']:8.4f}" if r["R_solid_exp"] is not None else f"{'--':>8}"
        r_max_s = f"{r['R_vc_max']:8.4f}" if math.isfinite(r["R_vc_max"]) else f"{'inf':>8}"
        ic_str = f"{r['Ic_exp']*100:+4.0f}%/{r['Ic_mod_best']*100:+3.0f}%" if r["Ic_exp"] is not None else f"{'--':>4}/{r['Ic_mod_best']*100:+4.0f}%"
        print(
            f"{r['id']:<22} {fm:<15} {r['t_total_mm']:5.2f} {r['Q']:6.1f} {r['r_def'][:3]:<4} "
            f"{r['R_anal_min']:8.4f} {r['R_vc_min']:8.4f} {r['R_vc_exp']:8.4f} {r_max_s} "
            f"{r_sol_ex} {r['R_solid_model']:8.4f} {ic_str:>11} {'YES' if r['cert_7_1'] else 'NO':>5} "
            f"{'PASS' if (r['bound_pass'] and r['cert_pass']) else 'FAIL':>5}"
        )

    # Dryout vs Sustained High-Flux tables
    dry_protos = [p for p in PROTOTYPES if p["Q_max_exp"] is not None and p.get("is_true_dryout", True)]
    sust_protos = [p for p in PROTOTYPES if p["Q_max_exp"] is not None and not p.get("is_true_dryout", True)]
    dry_results = [evaluate_dryout_limits(db, p) for p in dry_protos]
    sust_results = [evaluate_dryout_limits(db, p) for p in sust_protos]

    print("\n" + "=" * 100)
    print(f"TRUE OBSERVED DRYOUT / RUNAWAY LIMITS ({len(dry_results)} Prototypes vs Coupled 5-Limit Envelope)")
    print("=" * 100)
    print(f"{'Prototype':<22} {'phi(deg)':>8} {'Q_max,exp':>10} {'Q_max,cons':>11} {'Q_max,best':>11} {'Dominant Limit':<16} {'Pass':>6}")
    print("-" * 100)
    for d in dry_results:
        print(
            f"{d['id']:<22} {d['phi_deg']:8.1f} {d['Q_max_exp']:10.2f} "
            f"{d['Q_max_cons']:11.2f} {d['Q_max_best']:11.2f} "
            f"{d['dominant_limit']:<16} {'PASS' if d['ceiling_pass'] else 'FAIL':>6}"
        )

    print("\n" + "=" * 100)
    print(f"NON-DRYOUT SUSTAINED HIGH-FLUX BENCHMARKS ({len(sust_results)} Prototypes, Q_sust,exp <= Q_max,best)")
    print("=" * 100)
    print(f"{'Prototype':<22} {'phi(deg)':>8} {'Q_sust,exp':>10} {'Q_max,cons':>11} {'Q_max,best':>11} {'Dominant Limit':<16} {'Pass':>6}")
    print("-" * 100)
    for d in sust_results:
        print(
            f"{d['id']:<22} {d['phi_deg']:8.1f} {d['Q_max_exp']:10.2f} "
            f"{d['Q_max_cons']:11.2f} {d['Q_max_best']:11.2f} "
            f"{d['dominant_limit']:<16} {'PASS' if d['ceiling_pass'] else 'FAIL':>6}"
        )

    # Theorem 7.1 ultra-thin crossover stress test
    ut_ids = {"Zhang2024_UTVC_032mm", "Chen2019_UTVC_040mm", "Zhang2024_UTVC_039mm"}
    probe_list = [p for p in PROTOTYPES if p["id"] in ut_ids] + [PATANKAR_2016_PROBE]
    crit_results = [find_theorem_7_1_critical_thickness(db, p) for p in probe_list]
    print("\n" + "=" * 95)
    print("THEOREM 7.1 CRITICAL CHOKING THICKNESS PROBE (Ultra-Thin Vapour Chambers)")
    print("=" * 95)
    print(f"{'Prototype':<24} {'t_act(mm)':>10} {'Q(W)':>7} {'t_crit(tw=0)':>13} {'t_crit(tw_act)':>15} {'Cert_act(tw=0)':>15}")
    print("-" * 95)
    for c in crit_results:
        print(
            f"{c['id']:<24} {c['t_actual_mm']:10.2f} {c['Q']:7.2f} "
            f"{c['t_crit_0_mm']:13.3f} {c['t_crit_wall_mm']:15.3f} "
            f"{'YES' if c['cert_at_actual_0'] else 'NO':>15}"
        )

    # Summary scorecard
    n_bound_fail = sum(1 for r in results if not r["bound_pass"])
    n_bound_wall_fail = sum(1 for r in results if not r["bound_pass_wall"])
    n_cert_fail = sum(1 for r in results if not r["cert_pass"])
    n_dry_fail = sum(1 for d in dry_results if not d["ceiling_pass"])
    n_sust_fail = sum(1 for d in sust_results if not d["ceiling_pass"])
    n_oos_fail = sum(1 for r in oos_results if not (r["bound_pass"] and r["cert_pass"]))
    ratios = [r["ratio_exp_anal_min"] for r in results]
    print("\n" + "=" * 80)
    print("HARD FALSIFICATION SCORECARD")
    print("=" * 80)
    print(f"  Primary metallic points benchmarked : {len(results)}")
    print(f"  Violations of R_VC,exp >= R_an,min  : {n_bound_fail} / {len(results)}")
    print(f"  Violations of R_VC,exp >= R_an,wall : {n_bound_wall_fail} / {len(results)}")
    print(f"  Theorem 7.1 false positives         : {n_cert_fail} / {len(results)}")
    print(f"  True dryout ceiling violations      : {n_dry_fail} / {len(dry_results)}")
    print(f"  Sustained high-flux violations      : {n_sust_fail} / {len(sust_results)}")
    print(f"  Out-of-scope material check fails   : {n_oos_fail} / {len(oos_results)}")
    print(f"  R_VC,exp / R_anal,min range         : [{min(ratios):.2f}x, {max(ratios):.2f}x] (median {np.median(ratios):.2f}x)")

    scratch_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "scratch")
    os.makedirs(scratch_dir, exist_ok=True)
    out_json = os.path.join(scratch_dir, "lit_val_results.json")
    def _json_safe(o):
        if isinstance(o, (bool, np.bool_)):
            return bool(o)
        if isinstance(o, (int, np.integer)):
            return int(o)
        if isinstance(o, (float, np.floating)):
            v = float(o)
            return None if not math.isfinite(v) else v
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, dict):
            return {k: _json_safe(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [_json_safe(v) for v in o]
        return o

    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(
            _json_safe(dict(
                results=results, out_of_scope=oos_results,
                dryout=dry_results, sustained=sust_results,
                critical_thickness=crit_results,
            )),
            f, indent=2,
        )
    print(f"  Saved JSON artifact                : {out_json}")


if __name__ == "__main__":
    main()
