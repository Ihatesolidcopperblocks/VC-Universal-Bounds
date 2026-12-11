import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-!
# Formal Specification: Analytical Lower Bounds and Solid-Spreader Crossover Criteria

This file contains **only** definitions, physical parameter bundles, feasibility constraints,
and proposition statements (`..._stmt : Prop`). All tactic proofs live in `LeanProof/Proof.lean`.
Zero `sorry`s and zero custom axioms are permitted anywhere in this project.
-/

namespace VCResearch

/-- Saturated thermophysical properties of the working fluid and solid shell.
All dimensional properties are strictly positive, and `k_l < k_s` (`κ < 1`). -/
structure ThermophysicalProps where
  k_s : ℝ
  k_l : ℝ
  ρ_l : ℝ
  ρ_v : ℝ
  μ_l : ℝ
  μ_v : ℝ
  σ : ℝ
  h_fg : ℝ
  P_v : ℝ
  v_fg : ℝ
  T_sat : ℝ
  R_v : ℝ
  γ_v : ℝ
  hk_s : 0 < k_s
  hk_l : 0 < k_l
  hρ_l : 0 < ρ_l
  hρ_v : 0 < ρ_v
  hμ_l : 0 < μ_l
  hμ_v : 0 < μ_v
  hσ : 0 < σ
  hh_fg : 0 < h_fg
  hP_v : 0 < P_v
  hv_fg : 0 < v_fg
  hT_sat : 0 < T_sat
  hR_v : 0 < R_v
  hγ_v : 0 < γ_v
  hk_lt : k_l < k_s

namespace ThermophysicalProps

/-- Liquid-to-solid thermal conductivity ratio `κ = k_l / k_s ∈ (0, 1)`. -/
noncomputable def κ (p : ThermophysicalProps) : ℝ :=
  p.k_l / p.k_s

/-- Liquid Merit number `M_l = ρ_l * σ * h_fg / μ_l`. -/
noncomputable def M_l (p : ThermophysicalProps) : ℝ :=
  p.ρ_l * p.σ * p.h_fg / p.μ_l

/-- Capillary number `N_cap = Q / (M_l * D_b^2)`. -/
noncomputable def N_cap (p : ThermophysicalProps) (Q D_b : ℝ) : ℝ :=
  Q / (p.M_l * D_b ^ 2)

/-- Vapour-capillary viscous number `N_vap_cap = μ_v * Q / (ρ_v * σ * h_fg * D_b^2)`. -/
noncomputable def N_vap_cap (p : ThermophysicalProps) (Q D_b : ℝ) : ℝ :=
  p.μ_v * Q / (p.ρ_v * p.σ * p.h_fg * D_b ^ 2)

/-- Sonic choking number `N_sonic`. -/
noncomputable def N_sonic (p : ThermophysicalProps) (Q D_b : ℝ) : ℝ :=
  Q / (p.ρ_v * p.h_fg * D_b ^ 2 *
    Real.sqrt (p.γ_v * p.R_v * p.T_sat / (2 * (p.γ_v + 1))))

/-- Viscous vapour (Busse) number `N_visc`. -/
noncomputable def N_visc (p : ThermophysicalProps) (Q D_b : ℝ) : ℝ :=
  24 * p.μ_v * Q / (p.ρ_v * p.P_v * p.h_fg * D_b ^ 3)

/-- Entrainment shear number `N_ent`. -/
noncomputable def N_ent (p : ThermophysicalProps) (Q D_b : ℝ) : ℝ :=
  Q / (p.h_fg * D_b ^ 2 * Real.sqrt (p.σ * p.ρ_v / (2 * D_b)))

/-- Boiling (film-crisis) number `N_boil`. -/
noncomputable def N_boil (p : ThermophysicalProps) (Q D_b r_n : ℝ) : ℝ :=
  Q * p.h_fg * p.ρ_v * r_n / (2 * p.σ * p.T_sat * p.k_s * D_b)

/-- Dimensionless vapour mean free path `lambda_mfp / D_b`. -/
noncomputable def lambda_mfp (p : ThermophysicalProps) (D_b : ℝ) : ℝ :=
  (p.μ_v / p.P_v) * Real.sqrt (Real.pi * p.R_v * p.T_sat / 2) / D_b

end ThermophysicalProps

/-- Dimensionless geometric ratios and axial thickness budget of a flat vapour chamber. -/
structure GeometryParams where
  β_b : ℝ
  β_h : ℝ
  ε_h : ℝ
  α_c : ℝ
  f_pil : ℝ
  Λ : ℝ
  τ_t : ℝ
  W_c : ℝ
  G_liq_e : ℝ
  G_liq_c : ℝ
  Bi : ℝ
  t_wall_min : ℝ
  t_wall_e : ℝ
  t_wick_e : ℝ
  t_vap : ℝ
  t_wick_c : ℝ
  t_wall_c : ℝ
  hβ_b : 1 ≤ β_b
  hβ_h : 0 < β_h
  hε_h_pos : 0 < ε_h
  hε_h_le : ε_h ≤ 1
  hα_c_pos : 0 < α_c
  hα_c_lt : α_c < 1
  hf_pil_nonneg : 0 ≤ f_pil
  hf_pil_lt : f_pil < 1
  hΛ : 0 < Λ
  hτ_t : 0 < τ_t
  hW_c : 0 < W_c
  hG_e : 0 < G_liq_e
  hG_c : 0 < G_liq_c
  hBi : 0 < Bi
  ht_wall_min : 0 ≤ t_wall_min
  ht_wall_e : t_wall_min ≤ t_wall_e
  ht_wall_c : t_wall_min ≤ t_wall_c
  ht_wick_e : 0 < t_wick_e
  ht_vap : 0 < t_vap
  ht_wick_c : 0 < t_wick_c
  h_budget : t_wall_e + t_wick_e + t_vap + t_wick_c + t_wall_c = τ_t

/-- Wiener parallel upper bound on dimensionless effective wick conductivity `k_eff / k_s`. -/
noncomputable def wienerUpper (κ ε : ℝ) : ℝ :=
  1 - ε * (1 - κ)

/-- Hashin–Shtrikman lower bound on dimensionless effective wick conductivity `k_eff / k_s`. -/
noncomputable def hashinShtrikmanLower (κ ε : ℝ) : ℝ :=
  κ + (1 - ε) / (1 / (1 - κ) + ε / (3 * κ))

/-- Exact Theorem 3.1 structural shunt amplification factor `ρ_shunt > 1`. -/
noncomputable def shuntRatioRho (γ x u : ℝ) : ℝ :=
  ((γ * x + u) * (1 + x * u)) / (γ * (x + u) * (1 + γ * x * u))

/-- Parallel resistance combination `(R_loop⁻¹ + R_shunt⁻¹)⁻¹`. -/
noncomputable def parallelR (R_loop R_shunt : ℝ) : ℝ :=
  (R_loop⁻¹ + R_shunt⁻¹)⁻¹

/-- An admissible vapour chamber design satisfying all five physical transport limits
(capillary, sonic, viscous, entrainment, boiling) and Wiener/Hashin–Shtrikman material bounds. -/
structure FeasibleOperatingState where
  props : ThermophysicalProps
  geom : GeometryParams
  Q : ℝ
  D_b : ℝ
  r_n : ℝ
  ε_e : ℝ
  ε_c : ℝ
  r_pe : ℝ
  r_pc : ℝ
  k_eff_e : ℝ
  k_eff_c : ℝ
  ε_t_we_bar : ℝ
  hQ : 0 < Q
  hD_b : 0 < D_b
  hr_n : 0 < r_n
  hε_e_pos : 0 < ε_e
  hε_e_le : ε_e ≤ 1
  hε_c_pos : 0 < ε_c
  hε_c_le : ε_c ≤ 1
  hr_pe_pos : 0 < r_pe
  hr_pc_pos : 0 < r_pc
  hpore_e : 2 * r_pe ≤ geom.t_wick_e
  hpore_c : 2 * r_pc ≤ geom.t_wick_c
  hk_eff_e_pos : 0 < k_eff_e
  hk_eff_c_pos : 0 < k_eff_c
  hwiener_e : k_eff_e ≤ wienerUpper props.κ ε_e
  hwiener_c : k_eff_c ≤ wienerUpper props.κ ε_c
  hhs_e : hashinShtrikmanLower props.κ ε_e ≤ k_eff_e
  hhs_c : hashinShtrikmanLower props.κ ε_c ≤ k_eff_c
  h_et_bar_pos : 0 < ε_t_we_bar
  h_et_bar : ε_e * geom.t_wick_e ≤ ε_t_we_bar
  /-- Limit 1: Reduced capillary loop inequality `A_e / r_pe + (B_c + B_v) * r_pe ≤ 2`. -/
  h_capillary :
    (8 * props.N_cap Q D_b * geom.G_liq_e / (ε_e * geom.t_wick_e)) / r_pe +
      (8 * props.N_cap Q D_b * geom.G_liq_c / (ε_c * r_pc ^ 2 * geom.t_wick_c) +
        12 * props.N_vap_cap Q D_b * geom.Λ /
          (geom.W_c * geom.t_vap ^ 3 * (1 + 6 * (props.lambda_mfp D_b / geom.t_vap)))) * r_pe ≤ 2
  /-- Limit 2: Sonic choking limit. -/
  h_sonic : props.N_sonic Q D_b / geom.W_c ≤ geom.t_vap
  /-- Limit 3: Viscous vapour (Busse) limit. -/
  h_visc : (props.N_visc Q D_b * geom.Λ / geom.W_c) ^ (1 / 3 : ℝ) ≤ geom.t_vap
  /-- Limit 4: Entrainment shear limit. -/
  h_ent : (props.N_ent Q D_b / geom.W_c) * Real.sqrt r_pe ≤ geom.t_vap
  /-- Limit 5: Boiling (film-crisis) limit. -/
  h_boil : geom.t_wick_e ≤ geom.ε_h * k_eff_e / props.N_boil Q D_b r_n

namespace FeasibleOperatingState

noncomputable def A_e (s : FeasibleOperatingState) : ℝ :=
  8 * s.props.N_cap s.Q s.D_b * s.geom.G_liq_e / (s.ε_e * s.geom.t_wick_e)

noncomputable def B_c (s : FeasibleOperatingState) : ℝ :=
  8 * s.props.N_cap s.Q s.D_b * s.geom.G_liq_c / (s.ε_c * s.r_pc ^ 2 * s.geom.t_wick_c)

noncomputable def B_v (s : FeasibleOperatingState) : ℝ :=
  12 * s.props.N_vap_cap s.Q s.D_b * s.geom.Λ /
    (s.geom.W_c * s.geom.t_vap ^ 3 * (1 + 6 * (s.props.lambda_mfp s.D_b / s.geom.t_vap)))

noncomputable def C_c (s : FeasibleOperatingState) : ℝ :=
  256 * (s.props.N_cap s.Q s.D_b) ^ 2 * s.geom.G_liq_e * s.geom.G_liq_c / s.ε_t_we_bar

noncomputable def C_cv (s : FeasibleOperatingState) : ℝ :=
  96 * s.props.N_cap s.Q s.D_b * s.props.N_vap_cap s.Q s.D_b *
    s.geom.G_liq_e * s.geom.Λ / (s.geom.W_c * s.ε_t_we_bar)

noncomputable def R_wick_c (s : FeasibleOperatingState) : ℝ :=
  s.geom.t_wick_c / (s.k_eff_c * s.geom.α_c)

end FeasibleOperatingState

/-!
## Formal Theorem Statements
-/

/-- **Theorem 2.3 (Modal Factorization Lower Bound):**
For nonnegative `a, b, R₀, ℓ`, `(1 + a + b) ≤ (1 + a)(1 + b)` holds, hence every
Rayleigh–Ritz modal impedance satisfies `R₀ / (1 + ℓ²(a + b)) ≥ R₀ / ((1 + ℓ² a)(1 + ℓ² b))`,
and any nonnegative weighted finite sum preserves the inequality. -/
def modal_factorization_lower_bound_stmt : Prop :=
  (∀ (a b R₀ ℓ : ℝ), 0 ≤ a → 0 ≤ b → 0 ≤ R₀ → 0 ≤ ℓ →
    1 + a + b ≤ (1 + a) * (1 + b) ∧
    R₀ / ((1 + ℓ ^ 2 * a) * (1 + ℓ ^ 2 * b)) ≤ R₀ / (1 + ℓ ^ 2 * (a + b))) ∧
  (∀ {ι : Type*} (S : Finset ι) (w α β : ι → ℝ) (R₀ ℓ : ℝ),
    0 ≤ R₀ → 0 ≤ ℓ →
    (∀ i ∈ S, 0 ≤ w i ∧ 0 ≤ α i ∧ 0 ≤ β i) →
    ∑ i ∈ S, w i * (R₀ / ((1 + ℓ ^ 2 * α i) * (1 + ℓ ^ 2 * β i))) ≤
      ∑ i ∈ S, w i * (R₀ / (1 + ℓ ^ 2 * (α i + β i))))

/-- **Proposition 5.1 Knudsen Cubic Lower Bound:**
For `t > 0` and `lambda_mfp ≥ 0`, `(t + 2 lambda_mfp)³ ≥ t³ (1 + 6 lambda_mfp / t)`. -/
def knudsen_cubic_lower_bound_stmt : Prop :=
  ∀ (t lambda_mfp : ℝ), 0 < t → 0 ≤ lambda_mfp →
    t ^ 3 * (1 + 6 * (lambda_mfp / t)) ≤ (t + 2 * lambda_mfp) ^ 3

/-- **Proposition 5.1 & Theorem 5.2 (Wick Thickness, Vapour Core, and Condenser Resistance Lower Bounds):**
Every `FeasibleOperatingState` satisfies the pore- and porosity-eliminated lower bounds on
total wick thickness `t_wick_e + t_wick_c`, Knudsen-tightened vapour core thickness `t_vap`,
and optimal-porosity condenser wick resistance `R_wick_c` (`Eqs. 5.7, 5.9, 5.15`). -/
def wick_thickness_and_resistance_lower_bound_stmt : Prop :=
  ∀ (s : FeasibleOperatingState),
    let N_cap := s.props.N_cap s.Q s.D_b
    let G_e := s.geom.G_liq_e
    let G_c := s.geom.G_liq_c
    let l_mfp := s.props.lambda_mfp s.D_b
    let κ := s.props.κ
    let α_c := s.geom.α_c
    let C_c := s.C_c
    let C_cv := s.C_cv
    ((16 / (3 : ℝ) ^ (3 / 4 : ℝ)) * N_cap ^ (1 / 2 : ℝ) * (G_e * G_c) ^ (1 / 4 : ℝ) <
      s.geom.t_wick_e + s.geom.t_wick_c) ∧
    (C_cv ^ (1 / 3 : ℝ) - 2 * l_mfp < s.geom.t_vap ∧
      s.props.N_sonic s.Q s.D_b / s.geom.W_c ≤ s.geom.t_vap ∧
      (s.props.N_visc s.Q s.D_b * s.geom.Λ / s.geom.W_c) ^ (1 / 3 : ℝ) ≤ s.geom.t_vap) ∧
    (((4 : ℝ) ^ (4 / 3 : ℝ) / (3 * α_c)) * (1 - κ) ^ (1 / 3 : ℝ) * C_c ^ (1 / 3 : ℝ) <
      s.R_wick_c) ∧
    ((3 / 4 : ℝ) < κ → C_c ^ (1 / 3 : ℝ) / (κ * α_c) < s.R_wick_c)

/-- **Theorem 3.1 Shunt Ratio Positivity (`ρ_shunt > 1`):**
For `γ ∈ (0, 1)`, `x > 0`, and `u ∈ (0, 1)`, `shuntRatioRho γ x u > 1`. -/
def shunt_ratio_gt_one_stmt : Prop :=
  ∀ (γ x u : ℝ), 0 < γ → γ < 1 → 0 < x → 0 < u → u < 1 →
    1 < shuntRatioRho γ x u

/-- **Theorem 7.1 (Parallel Structural Shunt Crossover):**
If across the self-consistent saturation envelope `[T_lo, T_hi]`, the structural shunt satisfies
`R_shunt T ≥ ρ_shunt T * R_solid_int` with `ρ_shunt T > 1` and the two-phase loop satisfies
`R_loop T ≥ (ρ_shunt T / (ρ_shunt T - 1)) * R_solid_int`, then at any operating `T_sat ∈ [T_lo, T_hi]`
we have `R_VC ≥ R_solid` and `I_c = (R_solid - R_VC) / R_solid ≤ 0`. -/
def parallel_shunt_crossover_stmt : Prop :=
  ∀ (T_lo T_hi T_sat R_solid_int R_cold : ℝ)
    (R_loop R_shunt ρ_shunt : ℝ → ℝ),
    0 < R_solid_int →
    0 < R_cold →
    T_lo ≤ T_sat →
    T_sat ≤ T_hi →
    (∀ T : ℝ, T_lo ≤ T → T ≤ T_hi →
      1 < ρ_shunt T ∧
      ρ_shunt T * R_solid_int ≤ R_shunt T ∧
      (ρ_shunt T / (ρ_shunt T - 1)) * R_solid_int ≤ R_loop T) →
    let R_solid := R_solid_int + R_cold
    let R_VC := parallelR (R_loop T_sat) (R_shunt T_sat) + R_cold
    R_solid ≤ R_VC ∧ (R_solid - R_VC) / R_solid ≤ 0

/-- **Branch-Bypass Minimum Flow Lemma (`C4`):**
Any candidate design that outperforms the thickness-matched solid plate
(`parallelR R_loop R_shunt < R_solid_int`) with `R_shunt ≥ ρ_shunt * R_solid_int` (`ρ_shunt > 1`)
must carry at least the minimum two-phase loop heat fraction `(ρ_shunt - 1) / ρ_shunt`. -/
def branch_bypass_floor_stmt : Prop :=
  ∀ (R_solid_int R_loop R_shunt ρ_shunt : ℝ),
    0 < R_solid_int →
    0 < R_loop →
    1 < ρ_shunt →
    ρ_shunt * R_solid_int ≤ R_shunt →
    parallelR R_loop R_shunt < R_solid_int →
    (ρ_shunt - 1) / ρ_shunt < R_shunt / (R_loop + R_shunt)

end VCResearch
