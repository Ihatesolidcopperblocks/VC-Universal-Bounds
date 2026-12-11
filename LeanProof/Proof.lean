import LeanProof.Statement
import Mathlib.Tactic

/-!
# Machine-Checked Proofs: Analytical Lower Bounds and Crossover Criteria

Complete tactic proofs for all theorems specified in `LeanProof/Statement.lean`.
Zero `sorry`s and zero custom axioms; `#print axioms` at the bottom verifies dependence
strictly on Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
-/

namespace VCResearch

open scoped BigOperators

/-- **Theorem 2.3 (Modal Factorization Lower Bound):**
Separable product majorization `(1 + a + b) ≤ (1 + a)(1 + b)` and finite-sum preservation. -/
theorem modal_factorization_lower_bound : modal_factorization_lower_bound_stmt := by
  refine ⟨?_, ?_⟩
  · intro a b R₀ ℓ ha hb hR₀ _hℓ
    refine ⟨by nlinarith, ?_⟩
    have hden : 0 < 1 + ℓ ^ 2 * (a + b) := by positivity
    have hmul : 1 + ℓ ^ 2 * (a + b) ≤ (1 + ℓ ^ 2 * a) * (1 + ℓ ^ 2 * b) := by
      have hpa : 0 ≤ ℓ ^ 2 * a := mul_nonneg (sq_nonneg ℓ) ha
      have hpb : 0 ≤ ℓ ^ 2 * b := mul_nonneg (sq_nonneg ℓ) hb
      nlinarith [mul_nonneg hpa hpb]
    exact div_le_div_of_nonneg_left hR₀ hden hmul
  · intro ι S w α β R₀ ℓ hR₀ _hℓ hS
    refine Finset.sum_le_sum ?_
    intro i hi
    rcases hS i hi with ⟨hw, hα, hβ⟩
    have hden : 0 < 1 + ℓ ^ 2 * (α i + β i) := by positivity
    have hmul : 1 + ℓ ^ 2 * (α i + β i) ≤ (1 + ℓ ^ 2 * α i) * (1 + ℓ ^ 2 * β i) := by
      have hpa : 0 ≤ ℓ ^ 2 * α i := mul_nonneg (sq_nonneg ℓ) hα
      have hpb : 0 ≤ ℓ ^ 2 * β i := mul_nonneg (sq_nonneg ℓ) hβ
      nlinarith [mul_nonneg hpa hpb]
    exact mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_left hR₀ hden hmul) hw

/-- **Proposition 5.1 Knudsen Cubic Lower Bound:**
`(t + 2 lambda_mfp)³ ≥ t³ (1 + 6 lambda_mfp / t)` for all `t > 0` and `lambda_mfp ≥ 0`. -/
theorem knudsen_cubic_lower_bound : knudsen_cubic_lower_bound_stmt := by
  intro t lambda_mfp ht hl
  have ht0 : t ≠ 0 := ne_of_gt ht
  have h1 : t ^ 3 * (1 + 6 * (lambda_mfp / t)) = t ^ 3 + 6 * t ^ 2 * lambda_mfp := by
    field_simp
  have h2 : (t + 2 * lambda_mfp) ^ 3 - (t ^ 3 + 6 * t ^ 2 * lambda_mfp) =
      12 * t * lambda_mfp ^ 2 + 8 * lambda_mfp ^ 3 := by
    ring
  have hpos : 0 ≤ 12 * t * lambda_mfp ^ 2 + 8 * lambda_mfp ^ 3 := by positivity
  linarith

/-- **AM–GM Pore-Radius Elimination Helper (`Eq. 5.5`):**
From `A / r + (B_c + B_v) * r ≤ 2` with `A, B_c, B_v, r > 0`, deduce `A * B_c < 1` and `A * B_v < 1`. -/
private lemma am_gm_capillary_elimination {A B_c B_v r : ℝ}
    (hA : 0 < A) (hBc : 0 < B_c) (hBv : 0 < B_v) (hr : 0 < r)
    (hcap : A / r + (B_c + B_v) * r ≤ 2) :
    A * B_c < 1 ∧ A * B_v < 1 := by
  have hmul : A + (B_c + B_v) * r ^ 2 ≤ 2 * r := by
    have h1 := mul_le_mul_of_nonneg_right hcap hr.le
    have hr0 : r ≠ 0 := ne_of_gt hr
    calc
      A + (B_c + B_v) * r ^ 2 = (A / r + (B_c + B_v) * r) * r := by
        field_simp
      _ ≤ 2 * r := h1
  have hprod : A * (B_c + B_v) ≤ 1 := by
    have hsq : 0 ≤ (2 * (B_c + B_v) * r - 2) ^ 2 := sq_nonneg _
    nlinarith
  have hABc : A * B_c < 1 := by nlinarith [mul_pos hA hBv]
  have hABv : A * B_v < 1 := by nlinarith [mul_pos hA hBc]
  exact ⟨hABc, hABv⟩

/-- **Proposition 5.1 & Theorem 5.2 (Wick Thickness, Vapour Core, and Condenser Resistance Lower Bounds):**
Complete machine-checked proof of `Eqs. (5.7)`, `(5.9)`, and `(5.15)`. -/
theorem wick_thickness_and_resistance_lower_bound :
    wick_thickness_and_resistance_lower_bound_stmt := by
  intro s
  -- Positivity of all derived quantities
  have hk_lt : 0 < 1 - s.props.κ := by
    unfold ThermophysicalProps.κ
    have hks := s.props.hk_s
    have hlt := s.props.hk_lt
    rw [sub_pos, div_lt_one hks]
    exact hlt
  have hκ_pos : 0 < s.props.κ := div_pos s.props.hk_l s.props.hk_s
  have hMl_pos : 0 < s.props.M_l := by
    unfold ThermophysicalProps.M_l
    exact div_pos (mul_pos (mul_pos s.props.hρ_l s.props.hσ) s.props.hh_fg) s.props.hμ_l
  have hNcap_pos : 0 < s.props.N_cap s.Q s.D_b := by
    unfold ThermophysicalProps.N_cap
    exact div_pos s.hQ (mul_pos hMl_pos (pow_pos s.hD_b 2))
  have hNvc_pos : 0 < s.props.N_vap_cap s.Q s.D_b := by
    unfold ThermophysicalProps.N_vap_cap
    exact div_pos (mul_pos s.props.hμ_v s.hQ)
      (mul_pos (mul_pos (mul_pos s.props.hρ_v s.props.hσ) s.props.hh_fg) (pow_pos s.hD_b 2))
  have hl_nonneg : 0 ≤ s.props.lambda_mfp s.D_b := by
    unfold ThermophysicalProps.lambda_mfp
    have h1 : 0 ≤ s.props.μ_v / s.props.P_v := div_nonneg s.props.hμ_v.le s.props.hP_v.le
    have h2 : 0 ≤ Real.sqrt (Real.pi * s.props.R_v * s.props.T_sat / 2) := Real.sqrt_nonneg _
    exact div_nonneg (mul_nonneg h1 h2) s.hD_b.le
  have hAe_pos : 0 < s.A_e := by
    unfold FeasibleOperatingState.A_e
    exact div_pos (mul_pos (mul_pos (by norm_num) hNcap_pos) s.geom.hG_e)
      (mul_pos s.hε_e_pos s.geom.ht_wick_e)
  have hBc_pos : 0 < s.B_c := by
    unfold FeasibleOperatingState.B_c
    exact div_pos (mul_pos (mul_pos (by norm_num) hNcap_pos) s.geom.hG_c)
      (mul_pos (mul_pos s.hε_c_pos (pow_pos s.hr_pc_pos 2)) s.geom.ht_wick_c)
  have hKn_den_pos : 0 < 1 + 6 * (s.props.lambda_mfp s.D_b / s.geom.t_vap) := by
    have h : 0 ≤ s.props.lambda_mfp s.D_b / s.geom.t_vap := div_nonneg hl_nonneg s.geom.ht_vap.le
    linarith
  have hBv_pos : 0 < s.B_v := by
    unfold FeasibleOperatingState.B_v
    exact div_pos (mul_pos (mul_pos (by norm_num) hNvc_pos) s.geom.hΛ)
      (mul_pos (mul_pos s.geom.hW_c (pow_pos s.geom.ht_vap 3)) hKn_den_pos)
  have hcap_AB : s.A_e * s.B_c < 1 ∧ s.A_e * s.B_v < 1 :=
    am_gm_capillary_elimination hAe_pos hBc_pos hBv_pos s.hr_pe_pos s.h_capillary
  have hABc : s.A_e * s.B_c < 1 := hcap_AB.1
  have hABv : s.A_e * s.B_v < 1 := hcap_AB.2
  -- Key intermediate inequality: 256 * N_cap^2 * G_e * G_c < ε_e * ε_c * t_we * t_wc^3
  have h_prod_wick :
      256 * (s.props.N_cap s.Q s.D_b) ^ 2 * s.geom.G_liq_e * s.geom.G_liq_c <
        s.ε_e * s.ε_c * s.geom.t_wick_e * s.geom.t_wick_c ^ 3 := by
    have hrpc4 : 4 * s.r_pc ^ 2 ≤ s.geom.t_wick_c ^ 2 := by
      have h := s.hpore_c
      nlinarith [s.hr_pc_pos]
    have h_eq : s.A_e * s.B_c =
        (64 * (s.props.N_cap s.Q s.D_b) ^ 2 * s.geom.G_liq_e * s.geom.G_liq_c) /
          (s.ε_e * s.ε_c * s.geom.t_wick_e * s.r_pc ^ 2 * s.geom.t_wick_c) := by
      unfold FeasibleOperatingState.A_e FeasibleOperatingState.B_c
      ring
    have h_den1_pos : 0 < s.ε_e * s.ε_c * s.geom.t_wick_e * s.r_pc ^ 2 * s.geom.t_wick_c := by
      exact mul_pos (mul_pos (mul_pos (mul_pos s.hε_e_pos s.hε_c_pos) s.geom.ht_wick_e)
        (pow_pos s.hr_pc_pos 2)) s.geom.ht_wick_c
    rw [h_eq, div_lt_one h_den1_pos] at hABc
    have h4 : 256 * (s.props.N_cap s.Q s.D_b) ^ 2 * s.geom.G_liq_e * s.geom.G_liq_c <
        s.ε_e * s.ε_c * s.geom.t_wick_e * (4 * s.r_pc ^ 2) * s.geom.t_wick_c := by
      linarith
    have h_step : s.ε_e * s.ε_c * s.geom.t_wick_e * (4 * s.r_pc ^ 2) * s.geom.t_wick_c ≤
        s.ε_e * s.ε_c * s.geom.t_wick_e * s.geom.t_wick_c ^ 2 * s.geom.t_wick_c := by
      have hpre : 0 ≤ s.ε_e * s.ε_c * s.geom.t_wick_e :=
        mul_nonneg (mul_nonneg s.hε_e_pos.le s.hε_c_pos.le) s.geom.ht_wick_e.le
      have h_mul1 := mul_le_mul_of_nonneg_left hrpc4 hpre
      exact mul_le_mul_of_nonneg_right h_mul1 s.geom.ht_wick_c.le
    calc
      256 * (s.props.N_cap s.Q s.D_b) ^ 2 * s.geom.G_liq_e * s.geom.G_liq_c
        < s.ε_e * s.ε_c * s.geom.t_wick_e * (4 * s.r_pc ^ 2) * s.geom.t_wick_c := h4
      _ ≤ s.ε_e * s.ε_c * s.geom.t_wick_e * s.geom.t_wick_c ^ 2 * s.geom.t_wick_c := h_step
      _ = s.ε_e * s.ε_c * s.geom.t_wick_e * s.geom.t_wick_c ^ 3 := by ring
  -- Part 1: Total wick thickness lower bound (Eq. 5.7)
  have part1 :
      (16 / (3 : ℝ) ^ (3 / 4 : ℝ)) * (s.props.N_cap s.Q s.D_b) ^ (1 / 2 : ℝ) *
          (s.geom.G_liq_e * s.geom.G_liq_c) ^ (1 / 4 : ℝ) <
        s.geom.t_wick_e + s.geom.t_wick_c := by
    have h_no_eps :
        256 * (s.props.N_cap s.Q s.D_b) ^ 2 * s.geom.G_liq_e * s.geom.G_liq_c <
          s.geom.t_wick_e * s.geom.t_wick_c ^ 3 := by
      have h_eps_prod : s.ε_e * s.ε_c ≤ 1 := by nlinarith [s.hε_e_pos, s.hε_e_le, s.hε_c_pos, s.hε_c_le]
      have h_tw : 0 ≤ s.geom.t_wick_e * s.geom.t_wick_c ^ 3 :=
        mul_nonneg s.geom.ht_wick_e.le (pow_nonneg s.geom.ht_wick_c.le 3)
      have h_le : s.ε_e * s.ε_c * s.geom.t_wick_e * s.geom.t_wick_c ^ 3 ≤
          s.geom.t_wick_e * s.geom.t_wick_c ^ 3 := by
        calc
          s.ε_e * s.ε_c * s.geom.t_wick_e * s.geom.t_wick_c ^ 3
            = (s.ε_e * s.ε_c) * (s.geom.t_wick_e * s.geom.t_wick_c ^ 3) := by ring
          _ ≤ 1 * (s.geom.t_wick_e * s.geom.t_wick_c ^ 3) :=
            mul_le_mul_of_nonneg_right h_eps_prod h_tw
          _ = s.geom.t_wick_e * s.geom.t_wick_c ^ 3 := one_mul _
      exact lt_of_lt_of_le h_prod_wick h_le
    have h_amgm4 :
        256 * (s.geom.t_wick_e * s.geom.t_wick_c ^ 3) ≤
          27 * (s.geom.t_wick_e + s.geom.t_wick_c) ^ 4 := by
      have hid :
          27 * (s.geom.t_wick_e + s.geom.t_wick_c) ^ 4 -
              256 * (s.geom.t_wick_e * s.geom.t_wick_c ^ 3) =
            (3 * s.geom.t_wick_e - s.geom.t_wick_c) ^ 2 *
              (3 * s.geom.t_wick_e ^ 2 + 14 * s.geom.t_wick_e * s.geom.t_wick_c +
                27 * s.geom.t_wick_c ^ 2) := by
        ring
      have hnonneg :
          0 ≤ (3 * s.geom.t_wick_e - s.geom.t_wick_c) ^ 2 *
            (3 * s.geom.t_wick_e ^ 2 + 14 * s.geom.t_wick_e * s.geom.t_wick_c +
              27 * s.geom.t_wick_c ^ 2) := by
        exact mul_nonneg (sq_nonneg _)
          (by nlinarith [s.geom.ht_wick_e, s.geom.ht_wick_c])
      linarith
    have h_pow4_strict :
        (65536 / 27 : ℝ) * (s.props.N_cap s.Q s.D_b) ^ 2 * s.geom.G_liq_e * s.geom.G_liq_c <
          (s.geom.t_wick_e + s.geom.t_wick_c) ^ 4 := by
      linarith
    have h_lhs_pow4 :
        ((16 / (3 : ℝ) ^ (3 / 4 : ℝ)) * (s.props.N_cap s.Q s.D_b) ^ (1 / 2 : ℝ) *
            (s.geom.G_liq_e * s.geom.G_liq_c) ^ (1 / 4 : ℝ)) ^ 4 =
          (65536 / 27 : ℝ) * (s.props.N_cap s.Q s.D_b) ^ 2 * s.geom.G_liq_e * s.geom.G_liq_c := by
      have h3 : ((3 : ℝ) ^ (3 / 4 : ℝ)) ^ (4 : ℕ) = (27 : ℝ) := by
        rw [← Real.rpow_natCast ((3 : ℝ) ^ (3 / 4 : ℝ)) 4, ← Real.rpow_mul (by norm_num)]
        norm_num
      have hN : ((s.props.N_cap s.Q s.D_b) ^ (1 / 2 : ℝ)) ^ (4 : ℕ) =
          (s.props.N_cap s.Q s.D_b) ^ 2 := by
        rw [← Real.rpow_natCast ((s.props.N_cap s.Q s.D_b) ^ (1 / 2 : ℝ)) 4,
          ← Real.rpow_mul hNcap_pos.le]
        norm_num
      have hG : ((s.geom.G_liq_e * s.geom.G_liq_c) ^ (1 / 4 : ℝ)) ^ (4 : ℕ) =
          s.geom.G_liq_e * s.geom.G_liq_c := by
        rw [← Real.rpow_natCast ((s.geom.G_liq_e * s.geom.G_liq_c) ^ (1 / 4 : ℝ)) 4,
          ← Real.rpow_mul (mul_pos s.geom.hG_e s.geom.hG_c).le]
        norm_num
      calc
        ((16 / (3 : ℝ) ^ (3 / 4 : ℝ)) * (s.props.N_cap s.Q s.D_b) ^ (1 / 2 : ℝ) *
            (s.geom.G_liq_e * s.geom.G_liq_c) ^ (1 / 4 : ℝ)) ^ 4
          = ((16 : ℝ) ^ 4 / ((3 : ℝ) ^ (3 / 4 : ℝ)) ^ (4 : ℕ)) *
              ((s.props.N_cap s.Q s.D_b) ^ (1 / 2 : ℝ)) ^ (4 : ℕ) *
              ((s.geom.G_liq_e * s.geom.G_liq_c) ^ (1 / 4 : ℝ)) ^ (4 : ℕ) := by
            ring
        _ = ((16 : ℝ) ^ 4 / 27) * (s.props.N_cap s.Q s.D_b) ^ 2 *
              (s.geom.G_liq_e * s.geom.G_liq_c) := by rw [h3, hN, hG]
        _ = (65536 / 27 : ℝ) * (s.props.N_cap s.Q s.D_b) ^ 2 *
              s.geom.G_liq_e * s.geom.G_liq_c := by ring
    rw [← h_lhs_pow4] at h_pow4_strict
    exact lt_of_pow_lt_pow_left₀ 4 (add_nonneg s.geom.ht_wick_e.le s.geom.ht_wick_c.le) h_pow4_strict
  -- Part 2: Knudsen-tightened vapour core lower bound (Eq. 5.9)
  have part2 :
      s.C_cv ^ (1 / 3 : ℝ) - 2 * s.props.lambda_mfp s.D_b < s.geom.t_vap ∧
        s.props.N_sonic s.Q s.D_b / s.geom.W_c ≤ s.geom.t_vap ∧
        (s.props.N_visc s.Q s.D_b * s.geom.Λ / s.geom.W_c) ^ (1 / 3 : ℝ) ≤ s.geom.t_vap := by
    refine ⟨?_, s.h_sonic, s.h_visc⟩
    have hCcv_pos : 0 < s.C_cv := by
      unfold FeasibleOperatingState.C_cv
      exact div_pos
        (mul_pos (mul_pos (mul_pos (mul_pos (by norm_num) hNcap_pos) hNvc_pos) s.geom.hG_e) s.geom.hΛ)
        (mul_pos s.geom.hW_c s.h_et_bar_pos)
    have h_eq : s.A_e * s.B_v =
        (96 * s.props.N_cap s.Q s.D_b * s.props.N_vap_cap s.Q s.D_b *
          s.geom.G_liq_e * s.geom.Λ) /
          (s.geom.W_c * (s.ε_e * s.geom.t_wick_e) * s.geom.t_vap ^ 3 *
            (1 + 6 * (s.props.lambda_mfp s.D_b / s.geom.t_vap))) := by
      unfold FeasibleOperatingState.A_e FeasibleOperatingState.B_v
      have hε0 : s.ε_e ≠ 0 := ne_of_gt s.hε_e_pos
      have htwe0 : s.geom.t_wick_e ≠ 0 := ne_of_gt s.geom.ht_wick_e
      have hWc0 : s.geom.W_c ≠ 0 := ne_of_gt s.geom.hW_c
      have htv0 : s.geom.t_vap ≠ 0 := ne_of_gt s.geom.ht_vap
      have hkn0 : 1 + 6 * (s.props.lambda_mfp s.D_b / s.geom.t_vap) ≠ 0 := ne_of_gt hKn_den_pos
      field_simp
      ring
    have hden_pos : 0 < s.geom.W_c * (s.ε_e * s.geom.t_wick_e) * s.geom.t_vap ^ 3 *
        (1 + 6 * (s.props.lambda_mfp s.D_b / s.geom.t_vap)) := by
      exact mul_pos (mul_pos (mul_pos s.geom.hW_c (mul_pos s.hε_e_pos s.geom.ht_wick_e))
        (pow_pos s.geom.ht_vap 3)) hKn_den_pos
    rw [h_eq, div_lt_one hden_pos] at hABv
    have h_et_prod :
        s.geom.W_c * (s.ε_e * s.geom.t_wick_e) * s.geom.t_vap ^ 3 *
            (1 + 6 * (s.props.lambda_mfp s.D_b / s.geom.t_vap)) ≤
          s.geom.W_c * s.ε_t_we_bar *
            (s.geom.t_vap ^ 3 * (1 + 6 * (s.props.lambda_mfp s.D_b / s.geom.t_vap))) := by
      have h1 := mul_le_mul_of_nonneg_left s.h_et_bar s.geom.hW_c.le
      have h2 := mul_le_mul_of_nonneg_right h1
        (mul_nonneg (pow_nonneg s.geom.ht_vap.le 3) hKn_den_pos.le)
      linarith
    have h_strict :
        96 * s.props.N_cap s.Q s.D_b * s.props.N_vap_cap s.Q s.D_b *
            s.geom.G_liq_e * s.geom.Λ <
          s.geom.W_c * s.ε_t_we_bar *
            (s.geom.t_vap ^ 3 * (1 + 6 * (s.props.lambda_mfp s.D_b / s.geom.t_vap))) :=
      lt_of_lt_of_le hABv h_et_prod
    have hCcv_lt :
        s.C_cv < s.geom.t_vap ^ 3 * (1 + 6 * (s.props.lambda_mfp s.D_b / s.geom.t_vap)) := by
      unfold FeasibleOperatingState.C_cv
      rw [div_lt_iff₀ (mul_pos s.geom.hW_c s.h_et_bar_pos)]
      linarith
    have hknud := knudsen_cubic_lower_bound s.geom.t_vap (s.props.lambda_mfp s.D_b)
      s.geom.ht_vap hl_nonneg
    have h_cube : s.C_cv < (s.geom.t_vap + 2 * s.props.lambda_mfp s.D_b) ^ 3 :=
      lt_of_lt_of_le hCcv_lt hknud
    have hCcv_pow3 : (s.C_cv ^ (1 / 3 : ℝ)) ^ 3 = s.C_cv := by
      rw [← Real.rpow_natCast (s.C_cv ^ (1 / 3 : ℝ)) 3, ← Real.rpow_mul hCcv_pos.le]
      norm_num
    rw [← hCcv_pow3] at h_cube
    have h_rpow_lt : s.C_cv ^ (1 / 3 : ℝ) < s.geom.t_vap + 2 * s.props.lambda_mfp s.D_b :=
      lt_of_pow_lt_pow_left₀ 3
        (add_nonneg s.geom.ht_vap.le (mul_nonneg (by norm_num) hl_nonneg)) h_cube
    linarith
  -- Auxiliary condenser wick inequality: C_c < ε_c * t_wick_c ^ 3
  have hCc_pos : 0 < s.C_c := by
    unfold FeasibleOperatingState.C_c
    exact div_pos (mul_pos (mul_pos (mul_pos (by norm_num) (pow_pos hNcap_pos 2)) s.geom.hG_e)
      s.geom.hG_c) s.h_et_bar_pos
  have hCc_lt : s.C_c < s.ε_c * s.geom.t_wick_c ^ 3 := by
    unfold FeasibleOperatingState.C_c
    rw [div_lt_iff₀ s.h_et_bar_pos]
    have h_step : s.ε_e * s.ε_c * s.geom.t_wick_e * s.geom.t_wick_c ^ 3 ≤
        (s.ε_c * s.geom.t_wick_c ^ 3) * s.ε_t_we_bar := by
      have h1 := mul_le_mul_of_nonneg_left s.h_et_bar
        (mul_nonneg s.hε_c_pos.le (pow_nonneg s.geom.ht_wick_c.le 3))
      linarith
    exact lt_of_lt_of_le h_prod_wick h_step
  have hRwc_pos : 0 < s.R_wick_c := by
    unfold FeasibleOperatingState.R_wick_c
    exact div_pos s.geom.ht_wick_c (mul_pos s.hk_eff_c_pos s.geom.hα_c_pos)
  -- Part 3: Universal optimal-porosity condenser wick resistance bound (Eq. 5.15, κ ≤ 3/4 branch)
  have part3 :
      ((4 : ℝ) ^ (4 / 3 : ℝ) / (3 * s.geom.α_c)) * (1 - s.props.κ) ^ (1 / 3 : ℝ) *
          s.C_c ^ (1 / 3 : ℝ) <
        s.R_wick_c := by
    have hu_bound : s.ε_c * (1 - s.props.κ) * (1 - s.ε_c * (1 - s.props.κ)) ^ 3 ≤ 27 / 256 := by
      set u := s.ε_c * (1 - s.props.κ)
      have hid : 27 / 256 - u * (1 - u) ^ 3 =
          (4 * u - 1) ^ 2 * ((4 * u - 5) ^ 2 + 2) / 256 := by
        ring
      have hnonneg : 0 ≤ (4 * u - 1) ^ 2 * ((4 * u - 5) ^ 2 + 2) / 256 := by positivity
      linarith
    have h_prod_keff :
        s.ε_c * s.k_eff_c ^ 3 ≤ 27 / (256 * (1 - s.props.κ)) := by
      have h_wiener : s.k_eff_c ≤ 1 - s.ε_c * (1 - s.props.κ) := s.hwiener_c
      have h_cube_le : s.k_eff_c ^ 3 ≤ (1 - s.ε_c * (1 - s.props.κ)) ^ 3 :=
        pow_le_pow_left₀ s.hk_eff_c_pos.le h_wiener 3
      have h1 : s.ε_c * s.k_eff_c ^ 3 ≤ s.ε_c * (1 - s.ε_c * (1 - s.props.κ)) ^ 3 :=
        mul_le_mul_of_nonneg_left h_cube_le s.hε_c_pos.le
      have h2 : s.ε_c * (1 - s.ε_c * (1 - s.props.κ)) ^ 3 ≤ 27 / (256 * (1 - s.props.κ)) := by
        rw [le_div_iff₀ (mul_pos (by norm_num) hk_lt)]
        linarith
      exact le_trans h1 h2
    have h_R3_lt :
        ((256 / 27 : ℝ) * (1 - s.props.κ) * s.C_c) / s.geom.α_c ^ 3 < s.R_wick_c ^ 3 := by
      have h_inner :
          (256 / 27 : ℝ) * (1 - s.props.κ) * s.C_c <
            (s.geom.t_wick_c / s.k_eff_c) ^ 3 := by
        have h_denom_pos : 0 < s.ε_c * s.k_eff_c ^ 3 :=
          mul_pos s.hε_c_pos (pow_pos s.hk_eff_c_pos 3)
        have h_inv_le : 1 / (27 / (256 * (1 - s.props.κ))) ≤ 1 / (s.ε_c * s.k_eff_c ^ 3) :=
          one_div_le_one_div_of_le h_denom_pos h_prod_keff
        have h_c_le : (256 / 27 : ℝ) * (1 - s.props.κ) * s.C_c ≤
            s.C_c / (s.ε_c * s.k_eff_c ^ 3) := by
          have h1 := mul_le_mul_of_nonneg_left h_inv_le hCc_pos.le
          have h_l : s.C_c * (1 / (27 / (256 * (1 - s.props.κ)))) =
              (256 / 27 : ℝ) * (1 - s.props.κ) * s.C_c := by
            field_simp
          have h_r : s.C_c * (1 / (s.ε_c * s.k_eff_c ^ 3)) =
              s.C_c / (s.ε_c * s.k_eff_c ^ 3) := by
            ring
          linarith
        have h_c_lt : s.C_c / (s.ε_c * s.k_eff_c ^ 3) < (s.geom.t_wick_c / s.k_eff_c) ^ 3 := by
          have h_eq : (s.ε_c * s.geom.t_wick_c ^ 3) / (s.ε_c * s.k_eff_c ^ 3) =
              (s.geom.t_wick_c / s.k_eff_c) ^ 3 := by
            have hε0 : s.ε_c ≠ 0 := ne_of_gt s.hε_c_pos
            field_simp
          rw [← h_eq]
          exact div_lt_div_of_pos_right hCc_lt h_denom_pos
        exact lt_of_le_of_lt h_c_le h_c_lt
      have h_div_α := div_lt_div_of_pos_right h_inner (pow_pos s.geom.hα_c_pos 3)
      have h_rw : ((s.geom.t_wick_c / s.k_eff_c) ^ 3) / s.geom.α_c ^ 3 = s.R_wick_c ^ 3 := by
        unfold FeasibleOperatingState.R_wick_c
        ring
      linarith
    have h_lhs_pow3 :
        (((4 : ℝ) ^ (4 / 3 : ℝ) / (3 * s.geom.α_c)) * (1 - s.props.κ) ^ (1 / 3 : ℝ) *
            s.C_c ^ (1 / 3 : ℝ)) ^ 3 =
          ((256 / 27 : ℝ) * (1 - s.props.κ) * s.C_c) / s.geom.α_c ^ 3 := by
      have h4 : ((4 : ℝ) ^ (4 / 3 : ℝ)) ^ (3 : ℕ) = (256 : ℝ) := by
        rw [← Real.rpow_natCast ((4 : ℝ) ^ (4 / 3 : ℝ)) 3, ← Real.rpow_mul (by norm_num)]
        norm_num
      have h1k : ((1 - s.props.κ) ^ (1 / 3 : ℝ)) ^ (3 : ℕ) = 1 - s.props.κ := by
        rw [← Real.rpow_natCast ((1 - s.props.κ) ^ (1 / 3 : ℝ)) 3, ← Real.rpow_mul hk_lt.le]
        norm_num
      have hCc3 : (s.C_c ^ (1 / 3 : ℝ)) ^ (3 : ℕ) = s.C_c := by
        rw [← Real.rpow_natCast (s.C_c ^ (1 / 3 : ℝ)) 3, ← Real.rpow_mul hCc_pos.le]
        norm_num
      calc
        (((4 : ℝ) ^ (4 / 3 : ℝ) / (3 * s.geom.α_c)) * (1 - s.props.κ) ^ (1 / 3 : ℝ) *
            s.C_c ^ (1 / 3 : ℝ)) ^ 3
          = (((4 : ℝ) ^ (4 / 3 : ℝ)) ^ (3 : ℕ) / (27 * s.geom.α_c ^ 3)) *
              ((1 - s.props.κ) ^ (1 / 3 : ℝ)) ^ (3 : ℕ) * (s.C_c ^ (1 / 3 : ℝ)) ^ (3 : ℕ) := by
            ring
        _ = ((256 : ℝ) / (27 * s.geom.α_c ^ 3)) * (1 - s.props.κ) * s.C_c := by
            rw [h4, h1k, hCc3]
        _ = ((256 / 27 : ℝ) * (1 - s.props.κ) * s.C_c) / s.geom.α_c ^ 3 := by ring
    rw [← h_lhs_pow3] at h_R3_lt
    exact lt_of_pow_lt_pow_left₀ 3 hRwc_pos.le h_R3_lt
  -- Part 4: Tighter κ > 3/4 branch of Eq. (5.15)
  have part4 :
      (3 / 4 : ℝ) < s.props.κ →
        s.C_c ^ (1 / 3 : ℝ) / (s.props.κ * s.geom.α_c) < s.R_wick_c := by
    intro hκ_34
    set d := 1 - s.props.κ
    set δ := 1 / 4 - d
    set r := 1 - s.ε_c
    have hδ_pos : 0 < δ := by
      dsimp [δ, d]
      linarith
    have hr_nonneg : 0 ≤ r := by
      dsimp [r]
      linarith [s.hε_c_le]
    have h_poly : s.ε_c * (1 - s.ε_c * d) ^ 3 ≤ s.props.κ ^ 3 := by
      have hid : s.props.κ ^ 3 - s.ε_c * (1 - s.ε_c * d) ^ 3 =
          r * (r * (17 + 10 * r + s.ε_c ^ 2) / 64 +
            δ * (3 * (9 + 2 * s.ε_c + 7 * s.ε_c * r + s.ε_c ^ 3) / 16 +
              δ * (3 * (3 + 3 * s.ε_c + 2 * s.ε_c ^ 2 + s.ε_c ^ 2 * r) / 4 +
                δ * (1 + s.ε_c + s.ε_c ^ 2 + s.ε_c ^ 3)))) := by
        dsimp [r, δ, d]
        ring
      have hnonneg : 0 ≤
          r * (r * (17 + 10 * r + s.ε_c ^ 2) / 64 +
            δ * (3 * (9 + 2 * s.ε_c + 7 * s.ε_c * r + s.ε_c ^ 3) / 16 +
              δ * (3 * (3 + 3 * s.ε_c + 2 * s.ε_c ^ 2 + s.ε_c ^ 2 * r) / 4 +
                δ * (1 + s.ε_c + s.ε_c ^ 2 + s.ε_c ^ 3)))) := by
        have hε0 := s.hε_c_pos.le
        exact mul_nonneg hr_nonneg
          (add_nonneg (by positivity)
            (mul_nonneg hδ_pos.le
              (add_nonneg (by positivity)
                (mul_nonneg hδ_pos.le
                  (add_nonneg (by positivity) (by positivity))))))
      linarith
    have h_keff_cube : s.ε_c * s.k_eff_c ^ 3 ≤ s.props.κ ^ 3 := by
      have h_wiener : s.k_eff_c ≤ 1 - s.ε_c * d := s.hwiener_c
      have h_c : s.k_eff_c ^ 3 ≤ (1 - s.ε_c * d) ^ 3 :=
        pow_le_pow_left₀ s.hk_eff_c_pos.le h_wiener 3
      exact le_trans (mul_le_mul_of_nonneg_left h_c s.hε_c_pos.le) h_poly
    have h_R3_lt : s.C_c / (s.props.κ * s.geom.α_c) ^ 3 < s.R_wick_c ^ 3 := by
      have h_denom_pos : 0 < s.ε_c * s.k_eff_c ^ 3 :=
        mul_pos s.hε_c_pos (pow_pos s.hk_eff_c_pos 3)
      have h_inner : s.C_c / s.props.κ ^ 3 < (s.geom.t_wick_c / s.k_eff_c) ^ 3 := by
        have h1 : s.C_c / s.props.κ ^ 3 ≤ s.C_c / (s.ε_c * s.k_eff_c ^ 3) :=
          div_le_div_of_nonneg_left hCc_pos.le h_denom_pos h_keff_cube
        have h2 : s.C_c / (s.ε_c * s.k_eff_c ^ 3) < (s.geom.t_wick_c / s.k_eff_c) ^ 3 := by
          have h_eq : (s.ε_c * s.geom.t_wick_c ^ 3) / (s.ε_c * s.k_eff_c ^ 3) =
              (s.geom.t_wick_c / s.k_eff_c) ^ 3 := by
            have hε0 : s.ε_c ≠ 0 := ne_of_gt s.hε_c_pos
            field_simp
          rw [← h_eq]
          exact div_lt_div_of_pos_right hCc_lt h_denom_pos
        exact lt_of_le_of_lt h1 h2
      have h_div := div_lt_div_of_pos_right h_inner (pow_pos s.geom.hα_c_pos 3)
      have h_l : (s.C_c / s.props.κ ^ 3) / s.geom.α_c ^ 3 =
          s.C_c / (s.props.κ * s.geom.α_c) ^ 3 := by ring
      have h_r : ((s.geom.t_wick_c / s.k_eff_c) ^ 3) / s.geom.α_c ^ 3 = s.R_wick_c ^ 3 := by
        unfold FeasibleOperatingState.R_wick_c
        ring
      linarith
    have h_lhs_pow3 :
        (s.C_c ^ (1 / 3 : ℝ) / (s.props.κ * s.geom.α_c)) ^ 3 =
          s.C_c / (s.props.κ * s.geom.α_c) ^ 3 := by
      have hCc3 : (s.C_c ^ (1 / 3 : ℝ)) ^ (3 : ℕ) = s.C_c := by
        rw [← Real.rpow_natCast (s.C_c ^ (1 / 3 : ℝ)) 3, ← Real.rpow_mul hCc_pos.le]
        norm_num
      calc
        (s.C_c ^ (1 / 3 : ℝ) / (s.props.κ * s.geom.α_c)) ^ 3
          = (s.C_c ^ (1 / 3 : ℝ)) ^ (3 : ℕ) / (s.props.κ * s.geom.α_c) ^ 3 := by ring
        _ = s.C_c / (s.props.κ * s.geom.α_c) ^ 3 := by rw [hCc3]
    rw [← h_lhs_pow3] at h_R3_lt
    exact lt_of_pow_lt_pow_left₀ 3 hRwc_pos.le h_R3_lt
  exact ⟨part1, part2, part3, part4⟩

/-- **Theorem 3.1 Shunt Ratio Positivity (`ρ_shunt > 1`):**
For `γ ∈ (0, 1)`, `x > 0`, and `u ∈ (0, 1)`, `shuntRatioRho γ x u > 1`. -/
theorem shunt_ratio_gt_one : shunt_ratio_gt_one_stmt := by
  intro γ x u hγ0 hγ1 hx hu0 hu1
  unfold shuntRatioRho
  have hden_pos : 0 < γ * (x + u) * (1 + γ * x * u) := by positivity
  rw [one_lt_div hden_pos]
  have hid :
      (γ * x + u) * (1 + x * u) - γ * (x + u) * (1 + γ * x * u) =
        (1 - γ) * u * (1 + γ * x ^ 2 + (1 + γ) * x * u) := by
    ring
  have hdiff_pos : 0 < (1 - γ) * u * (1 + γ * x ^ 2 + (1 + γ) * x * u) := by
    have h1γ : 0 < 1 - γ := sub_pos.mpr hγ1
    positivity
  linarith

/-- **Theorem 7.1 (Parallel Structural Shunt Crossover):**
If across the self-consistent saturation envelope `[T_lo, T_hi]`,
`R_shunt T ≥ ρ_shunt T * R_solid_int` with `ρ_shunt T > 1` and
`R_loop T ≥ (ρ_shunt T / (ρ_shunt T - 1)) * R_solid_int`, then at `T_sat ∈ [T_lo, T_hi]`,
`R_VC ≥ R_solid` and `I_c = (R_solid - R_VC) / R_solid ≤ 0`. -/
theorem parallel_shunt_crossover : parallel_shunt_crossover_stmt := by
  intro T_lo T_hi T_sat R_solid_int R_cold R_loop R_shunt ρ_shunt
    hRsi hRcold hTlo hThi hEnv
  rcases hEnv T_sat hTlo hThi with ⟨hρ_gt1, hShunt, hLoop⟩
  set ρ := ρ_shunt T_sat
  set RL := R_loop T_sat
  set RS := R_shunt T_sat
  have hρ_pos : 0 < ρ := by linarith
  have hρ_sub_pos : 0 < ρ - 1 := sub_pos.mpr hρ_gt1
  have hRS_pos : 0 < RS := lt_of_lt_of_le (mul_pos hρ_pos hRsi) hShunt
  have hRL_pos : 0 < RL :=
    lt_of_lt_of_le (mul_pos (div_pos hρ_pos hρ_sub_pos) hRsi) hLoop
  have hInv_S : RS⁻¹ ≤ (1 / ρ) * R_solid_int⁻¹ := by
    have h1 : RS⁻¹ ≤ (ρ * R_solid_int)⁻¹ :=
      inv_anti₀ (mul_pos hρ_pos hRsi) hShunt
    have h2 : (ρ * R_solid_int)⁻¹ = (1 / ρ) * R_solid_int⁻¹ := by
      field_simp
    linarith
  have hInv_L : RL⁻¹ ≤ ((ρ - 1) / ρ) * R_solid_int⁻¹ := by
    have h1 : RL⁻¹ ≤ ((ρ / (ρ - 1)) * R_solid_int)⁻¹ :=
      inv_anti₀ (mul_pos (div_pos hρ_pos hρ_sub_pos) hRsi) hLoop
    have h2 : ((ρ / (ρ - 1)) * R_solid_int)⁻¹ = ((ρ - 1) / ρ) * R_solid_int⁻¹ := by
      field_simp
    linarith
  have hInv_sum : RL⁻¹ + RS⁻¹ ≤ R_solid_int⁻¹ := by
    have hsum : ((ρ - 1) / ρ) * R_solid_int⁻¹ + (1 / ρ) * R_solid_int⁻¹ = R_solid_int⁻¹ := by
      have hρ0 : ρ ≠ 0 := ne_of_gt hρ_pos
      field_simp
      ring
    linarith
  have hInv_sum_pos : 0 < RL⁻¹ + RS⁻¹ := add_pos (inv_pos.mpr hRL_pos) (inv_pos.mpr hRS_pos)
  have hPar : R_solid_int ≤ parallelR RL RS := by
    unfold parallelR
    calc
      R_solid_int = (R_solid_int⁻¹)⁻¹ := (inv_inv R_solid_int).symm
      _ ≤ (RL⁻¹ + RS⁻¹)⁻¹ := inv_anti₀ hInv_sum_pos hInv_sum
  have hRvc : R_solid_int + R_cold ≤ parallelR RL RS + R_cold := by linarith
  have hIc : (R_solid_int + R_cold - (parallelR RL RS + R_cold)) / (R_solid_int + R_cold) ≤ 0 := by
    apply div_nonpos_of_nonpos_of_nonneg
    · linarith
    · linarith
  exact ⟨hRvc, hIc⟩

/-- **Branch-Bypass Minimum Flow Lemma (`C4`):**
If `parallelR R_loop R_shunt < R_solid_int` and `R_shunt ≥ ρ_shunt * R_solid_int` with `ρ_shunt > 1`,
then `R_shunt / (R_loop + R_shunt) > (ρ_shunt - 1) / ρ_shunt`. -/
theorem branch_bypass_floor : branch_bypass_floor_stmt := by
  intro R_solid_int R_loop R_shunt ρ_shunt hRsi hRL hρ_gt1 hShunt hBeat
  have hρ_pos : 0 < ρ_shunt := by linarith
  have hRS_pos : 0 < R_shunt := lt_of_lt_of_le (mul_pos hρ_pos hRsi) hShunt
  have hSum_pos : 0 < R_loop + R_shunt := add_pos hRL hRS_pos
  have hPar_eq : parallelR R_loop R_shunt = R_loop * R_shunt / (R_loop + R_shunt) := by
    unfold parallelR
    have h1 : R_loop ≠ 0 := ne_of_gt hRL
    have h2 : R_shunt ≠ 0 := ne_of_gt hRS_pos
    have h3 : R_loop + R_shunt ≠ 0 := ne_of_gt hSum_pos
    field_simp
    ring
  have hFrac_eq : R_shunt / (R_loop + R_shunt) = 1 - parallelR R_loop R_shunt / R_shunt := by
    rw [hPar_eq]
    have h2 : R_shunt ≠ 0 := ne_of_gt hRS_pos
    have h3 : R_loop + R_shunt ≠ 0 := ne_of_gt hSum_pos
    field_simp
    ring
  have hPar_div_lt : parallelR R_loop R_shunt / R_shunt < R_solid_int / R_shunt :=
    div_lt_div_of_pos_right hBeat hRS_pos
  have hRsi_div_le : R_solid_int / R_shunt ≤ 1 / ρ_shunt := by
    rw [div_le_div_iff₀ hRS_pos hρ_pos]
    linarith
  have hSub : 1 - 1 / ρ_shunt = (ρ_shunt - 1) / ρ_shunt := by
    have hρ0 : ρ_shunt ≠ 0 := ne_of_gt hρ_pos
    field_simp
  linarith

#print axioms modal_factorization_lower_bound
#print axioms knudsen_cubic_lower_bound
#print axioms wick_thickness_and_resistance_lower_bound
#print axioms shunt_ratio_gt_one
#print axioms parallel_shunt_crossover
#print axioms branch_bypass_floor

end VCResearch
