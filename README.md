# Passive Flat Vapour Chamber Thermal Resistance Bounds & Solid-Spreader Crossover Criteria

Rigorous **symbolic analytical lower and upper bounds** on the total thermal resistance $`R_{\text{VC}}`$ of an ideally sealed, properly charged passive flat vapour chamber, **exact closed-form crossover criteria** against a thickness-matched solid metal spreader ($`R_{\text{solid}}`$), **54,144+ randomized multi-fluid numerical audits**, and **machine-checked Lean 4 / Mathlib proofs** of the core lower-bound and crossover theorems.

---

## 1. Formulation & Physical Scope

Under zero non-condensable gases (NCG), zero external TIM contact resistance, and zero wick-to-wall contact defects, all theorems govern the **11-resistance orthotropic-shunt / Robin-plate thermal network model** (rather than full 3D conjugate Navier–Stokes / multiphase CFD) in dimensionless form across arbitrary base aspect ratios $`\beta_b = L_b / W_b \in [1, 5]`$, heater aspect ratios $`\beta_h \in [0.2, 5]`$, heater-to-base area fractions $`\epsilon_h \in [0.005, 0.50]`$ at arbitrary off-center/edge/corner coordinates $`(x_h, y_h)`$, cavity fractions $`\alpha_c \in [0.50, 0.98]`$, pillar fractions $`f_{\text{pil}} \in [0, 0.15]`$, slenderness $`\tau_t = t_{\text{total}}/\sqrt{A_{\text{base}}} \in [0.005, 0.08]`$, and cooling Biot numbers $\text{Bi} \in [10^{-4}, 2.0]$:

$$R_{\text{VC}} = R_{\text{int, VC}} + R_{\text{cold}}, \qquad \frac{1}{R_{\text{int, VC}}} = \frac{1}{R_{\text{loop}}} + \frac{1}{R_{\text{shunt}}},$$
$$R_{\text{loop}} = R_{\text{evap, 2-layer}} + R_{\text{men, e}} + R_{\text{int, e}} + R_{\text{vap}} + R_{\text{int, c}} + R_{\text{film, c}} + R_{\text{wick, c}} + R_{\text{spread, c}},$$

coupled to:
1. **Exact 3D off-center Muzychka/Yovanovich Fourier cosine series** for $`R_{\text{solid}}`$, two-layer composite evaporator spreading, condenser wall spreading, and Dirichlet-consistent orthotropic structural shunt $`R_{\text{shunt}}`$.
2. **Self-consistent saturation temperature $`T_{\text{sat}}`$** solved from the condenser-to-ambient energy balance $`T_{\text{sat}} = T_{\text{amb}} + Q R_{\text{cold}} + Q_{\text{loop}} R_{\text{cond, tot}}`$.
3. **Wiener parallel upper bound** ($`R_{\text{VC, min}}`$) and **Hashin–Shtrikman lower bound** ($`R_{\text{VC, max}}`$) on porous wick conductivity $`k_{\text{eff}}`$.
4. **Five coupled physical transport limits:** 2D radial-convergence Darcy + Forchheimer + gravity capillary limit, sonic choking, viscous vapour (Busse) limit, entrainment shear, and film-boiling crisis.

---

## 2. Key Analytical Theorems

| Theorem / Section | Result Summary | Reference |
| :--- | :--- | :--- |
| **Theorems 2.3–2.4** | Rayleigh–Ritz modal factorization $`\tilde{Z}(\tilde{\zeta}) \ge R_0 / (1 + \tilde{\ell}^2 \tilde{\zeta}^2)`$ into 1D closed-form products $`S_{1\text{D}}^{(x)} S_{1\text{D}}^{(y)}`$ and exact thickness-minimized length scale $`\tilde{\ell}_*`$. | [`derivation.md`](./derivation.md) |
| **Theorem 3.1 & Cor. 3.1a** | Strict Dirichlet structural shunt ratio floor $`\tilde{R}_{\text{shunt}} \ge \rho_{\text{shunt}} \tilde{R}_{\text{solid, int}}`$ ($`\rho_{\text{shunt}} > 1`$) and uniform wall-dominated dry floor $`\rho_{\text{dry}}(\phi, c) > 1`$. | [`derivation.md`](./derivation.md) |
| **Theorem 3.2** | Unconditional saturation temperature envelope $`\mathcal{I}_{\text{cross}} = [T_{\text{cold}}, T_{\text{amb}} + Q R_{\text{solid, UB}}]`$ via Parseval tail enclosure (`Eq. 2.19`). | [`derivation.md`](./derivation.md) |
| **Lemma 4.1 & Prop. 5.1** | Branch-bypass minimum flow floor $`\eta_{\text{loop, min}} = (\rho_{\text{shunt}}-1)/\rho_{\text{shunt}}`$, AM–GM pore/porosity elimination $`\tilde{t}_{\text{wick, e}} + \tilde{t}_{\text{wick, c}} > \frac{16}{3^{3/4}}\sqrt{N_{\text{cap}}}(G_{\text{liq, e}} G_{\text{liq, c}})^{1/4}`$, and Knudsen cubic vapour floor $`\tilde{t}_{\text{vap}} > C_{cv}^{1/3} - 2\tilde{\lambda}_{\text{mfp}}`$. | [`derivation.md`](./derivation.md) |
| **Theorem 5.2** | Master closed-form analytical lower bound $`\tilde{R}_{\text{analytical, min}} \le \tilde{R}_{\text{VC, min}}`$ and optimal-porosity condenser wick bound $`\tilde{R}_{\text{wick, c}} > \frac{\chi(\kappa) C_c^{1/3}}{\alpha_c}`$. | [`derivation.md`](./derivation.md) |
| **Section 6** | Constructive regime-adaptive allocation $`x^\circ \in \mathcal{F}_{\text{cons}}`$ with independent self-consistent $`T_{\text{sat, max}}`$ fixed point yielding $`\tilde{R}_{\text{VC, max}} \le \tilde{R}_{\text{analytical, max}}`$. | [`derivation.md`](./derivation.md) |
| **Theorem 7.1** | Unconditional subinterval-enclosed crossover ($`I_c \le 0`$): if choking (Eq. 5.10 at $`\eta_{\text{loop, min}} Q`$) or $`\tilde{R}_{\text{loop, LB}} \ge \frac{\rho_{\text{shunt}}}{\rho_{\text{shunt}}-1}\tilde{R}_{\text{solid, int, UB}}`$ holds on all $N \ge 64$ subintervals of $`\mathcal{I}_{\text{cross}} \subset [T_{\min}, T_{\max}]`$, then $`R_{\text{VC, min}} \ge R_{\text{solid}}`$. | [`derivation.md`](./derivation.md) |

Full line-by-line adversarial verification of every algebraic step, exponent, and inequality is documented in [`audit_notes.md`](./audit_notes.md).

---

## 3. Numerical Verification Summary

Verified via [`verify_bounds.py`](./verify_bounds.py) using `CoolProp` Helmholtz EOS (plus NIST/Vargaftik/Faghri transport correlations for Acetone) across **Water** ($25\text{–}95^\circ\text{C}$), **Ethanol** ($25\text{–}75^\circ\text{C}$), and **Acetone** ($20\text{–}55^\circ\text{C}$) paired with **Copper** ($400$), **Aluminum** ($205$), and **Titanium** ($22\text{ W/(m}\cdot\text{K)}$):

| Verification Metric | Result ([`verification_summary.json`](./verification_summary.json)) |
| :--- | :--- |
| Total randomized parameter states | **54,144** (48,577 feasible best-case) |
| Analytical LB violations ($`\tilde{R}_{\text{analytical, min}} > \tilde{R}_{\text{VC, min}}`$) | **0 / 54,144 (0.0000%)** |
| Analytical LB violations with structural wall floor | **0 / 54,144 (0.0000%)** |
| Ordering violations ($`\tilde{R}_{\text{VC, min}} > \tilde{R}_{\text{VC, max}}`$, $0^\circ$ & $+90^\circ$) | **0 / 54,144 (0.0000%)** |
| Horizontal vs. gravity ordering ($`\tilde{R}_{\text{VC, max}}(0^\circ) > \tilde{R}_{\text{VC, max}}(90^\circ)`$) | **0 / 54,144 (0.0000%)** |
| Analytical UB violations ($`\tilde{R}_{\text{VC, max}} > \tilde{R}_{\text{analytical, max}}`$) | **0 / 36,750 (0.0000%)** |
| Theorem 7.1 crossover certificate false positives | **0 / 12 (0.0000%)** |
| Full 8D `differential_evolution` + `SLSQP` global audits | **352** runs (327 feasible) — **0 violations** |
| Lower-bound tightness (# Passive Flat Vapour Chamber Thermal Resistance Bounds & Solid-Spreader Crossover Criteria

Rigorous **symbolic analytical lower and upper bounds** on the total thermal resistance $`R_{\text{VC}}`$ of an ideally sealed, properly charged passive flat vapour chamber, **exact closed-form crossover criteria** against a thickness-matched solid metal spreader ($`R_{\text{solid}}`$), **54,144+ randomized multi-fluid numerical audits**, and **machine-checked Lean 4 / Mathlib proofs** of the core lower-bound and crossover theorems.

---

## 1. Formulation & Physical Scope

Under zero non-condensable gases (NCG), zero external TIM contact resistance, and zero wick-to-wall contact defects, all theorems govern the **11-resistance orthotropic-shunt / Robin-plate thermal network model** (rather than full 3D conjugate Navier–Stokes / multiphase CFD) in dimensionless form across arbitrary base aspect ratios $`\beta_b = L_b / W_b \in [1, 5]`$, heater aspect ratios $`\beta_h \in [0.2, 5]`$, heater-to-base area fractions $`\epsilon_h \in [0.005, 0.50]`$ at arbitrary off-center/edge/corner coordinates $`(x_h, y_h)`$, cavity fractions $`\alpha_c \in [0.50, 0.98]`$, pillar fractions $`f_{\text{pil}} \in [0, 0.15]`$, slenderness $`\tau_t = t_{\text{total}}/\sqrt{A_{\text{base}}} \in [0.005, 0.08]`$, and cooling Biot numbers $\text{Bi} \in [10^{-4}, 2.0]$:

$$R_{\text{VC}} = R_{\text{int, VC}} + R_{\text{cold}}, \qquad \frac{1}{R_{\text{int, VC}}} = \frac{1}{R_{\text{loop}}} + \frac{1}{R_{\text{shunt}}},$$
$$R_{\text{loop}} = R_{\text{evap, 2-layer}} + R_{\text{men, e}} + R_{\text{int, e}} + R_{\text{vap}} + R_{\text{int, c}} + R_{\text{film, c}} + R_{\text{wick, c}} + R_{\text{spread, c}},$$

coupled to:
1. **Exact 3D off-center Muzychka/Yovanovich Fourier cosine series** for $`R_{\text{solid}}`$, two-layer composite evaporator spreading, condenser wall spreading, and Dirichlet-consistent orthotropic structural shunt $`R_{\text{shunt}}`$.
2. **Self-consistent saturation temperature $`T_{\text{sat}}`$** solved from the condenser-to-ambient energy balance $`T_{\text{sat}} = T_{\text{amb}} + Q R_{\text{cold}} + Q_{\text{loop}} R_{\text{cond, tot}}`$.
3. **Wiener parallel upper bound** ($`R_{\text{VC, min}}`$) and **Hashin–Shtrikman lower bound** ($`R_{\text{VC, max}}`$) on porous wick conductivity $`k_{\text{eff}}`$.
4. **Five coupled physical transport limits:** 2D radial-convergence Darcy + Forchheimer + gravity capillary limit, sonic choking, viscous vapour (Busse) limit, entrainment shear, and film-boiling crisis.

---

## 2. Key Analytical Theorems

| Theorem / Section | Result Summary | Reference |
| :--- | :--- | :--- |
| **Theorems 2.3–2.4** | Rayleigh–Ritz modal factorization $`\tilde{Z}(\tilde{\zeta}) \ge R_0 / (1 + \tilde{\ell}^2 \tilde{\zeta}^2)`$ into 1D closed-form products $`S_{1\text{D}}^{(x)} S_{1\text{D}}^{(y)}`$ and exact thickness-minimized length scale $`\tilde{\ell}_*`$. | [`derivation.md`](./derivation.md) |
| **Theorem 3.1 & Cor. 3.1a** | Strict Dirichlet structural shunt ratio floor $`\tilde{R}_{\text{shunt}} \ge \rho_{\text{shunt}} \tilde{R}_{\text{solid, int}}`$ ($`\rho_{\text{shunt}} > 1`$) and uniform wall-dominated dry floor $`\rho_{\text{dry}}(\phi, c) > 1`$. | [`derivation.md`](./derivation.md) |
| **Theorem 3.2** | Unconditional saturation temperature envelope $`\mathcal{I}_{\text{cross}} = [T_{\text{cold}}, T_{\text{amb}} + Q R_{\text{solid, UB}}]`$ via Parseval tail enclosure (`Eq. 2.19`). | [`derivation.md`](./derivation.md) |
| **Lemma 4.1 & Prop. 5.1** | Branch-bypass minimum flow floor $`\eta_{\text{loop, min}} = (\rho_{\text{shunt}}-1)/\rho_{\text{shunt}}`$, AM–GM pore/porosity elimination $`\tilde{t}_{\text{wick, e}} + \tilde{t}_{\text{wick, c}} > \frac{16}{3^{3/4}}\sqrt{N_{\text{cap}}}(G_{\text{liq, e}} G_{\text{liq, c}})^{1/4}`$, and Knudsen cubic vapour floor $`\tilde{t}_{\text{vap}} > C_{cv}^{1/3} - 2\tilde{\lambda}_{\text{mfp}}`$. | [`derivation.md`](./derivation.md) |
| **Theorem 5.2** | Master closed-form analytical lower bound $`\tilde{R}_{\text{analytical, min}} \le \tilde{R}_{\text{VC, min}}`$ and optimal-porosity condenser wick bound $`\tilde{R}_{\text{wick, c}} > \frac{\chi(\kappa) C_c^{1/3}}{\alpha_c}`$. | [`derivation.md`](./derivation.md) |
| **Section 6** | Constructive regime-adaptive allocation $`x^\circ \in \mathcal{F}_{\text{cons}}`$ with independent self-consistent $`T_{\text{sat, max}}`$ fixed point yielding $`\tilde{R}_{\text{VC, max}} \le \tilde{R}_{\text{analytical, max}}`$. | [`derivation.md`](./derivation.md) |
| **Theorem 7.1** | Unconditional subinterval-enclosed crossover ($`I_c \le 0`$): if choking (Eq. 5.10 at $`\eta_{\text{loop, min}} Q`$) or $`\tilde{R}_{\text{loop, LB}} \ge \frac{\rho_{\text{shunt}}}{\rho_{\text{shunt}}-1}\tilde{R}_{\text{solid, int, UB}}`$ holds on all $N \ge 64$ subintervals of $`\mathcal{I}_{\text{cross}} \subset [T_{\min}, T_{\max}]`$, then $`R_{\text{VC, min}} \ge R_{\text{solid}}`$. | [`derivation.md`](./derivation.md) |

Full line-by-line adversarial verification of every algebraic step, exponent, and inequality is documented in [`audit_notes.md`](./audit_notes.md).

---

## 3. Numerical Verification Summary

Verified via [`verify_bounds.py`](./verify_bounds.py) using `CoolProp` Helmholtz EOS (plus NIST/Vargaftik/Faghri transport correlations for Acetone) across **Water** ($25\text{–}95^\circ\text{C}$), **Ethanol** ($25\text{–}75^\circ\text{C}$), and **Acetone** ($20\text{–}55^\circ\text{C}$) paired with **Copper** ($400$), **Aluminum** ($205$), and **Titanium** ($22\text{ W/(m}\cdot\text{K)}$):

| Verification Metric | Result ([`verification_summary.json`](./verification_summary.json)) |
| :--- | :--- |
| Total randomized parameter states | **54,144** (48,577 feasible best-case) |
| Analytical LB violations ($`\tilde{R}_{\text{analytical, min}} > \tilde{R}_{\text{VC, min}}`$) | **0 / 54,144 (0.0000%)** |
| Analytical LB violations with structural wall floor | **0 / 54,144 (0.0000%)** |
| Ordering violations ($`\tilde{R}_{\text{VC, min}} > \tilde{R}_{\text{VC, max}}`$, $0^\circ$ & $+90^\circ$) | **0 / 54,144 (0.0000%)** |
| Horizontal vs. gravity ordering ($`\tilde{R}_{\text{VC, max}}(0^\circ) > \tilde{R}_{\text{VC, max}}(90^\circ)`$) | **0 / 54,144 (0.0000%)** |
| Analytical UB violations ($`\tilde{R}_{\text{VC, max}} > \tilde{R}_{\text{analytical, max}}`$) | **0 / 36,750 (0.0000%)** |
| Theorem 7.1 crossover certificate false positives | **0 / 12 (0.0000%)** |
| Full 8D `differential_evolution` + `SLSQP` global audits | **352** runs (327 feasible) — **0 violations** |
| Lower-bound tightness (\tilde{R}_{\text{analytical, min}} / \tilde{R}_{\text{VC, min}}`$) | **0.9915 median**, **0.999999 max** |

### Per Fluid–Metal Tightness (# Passive Flat Vapour Chamber Thermal Resistance Bounds & Solid-Spreader Crossover Criteria

Rigorous **symbolic analytical lower and upper bounds** on the total thermal resistance $`R_{\text{VC}}`$ of an ideally sealed, properly charged passive flat vapour chamber, **exact closed-form crossover criteria** against a thickness-matched solid metal spreader ($`R_{\text{solid}}`$), **54,144+ randomized multi-fluid numerical audits**, and **machine-checked Lean 4 / Mathlib proofs** of the core lower-bound and crossover theorems.

---

## 1. Formulation & Physical Scope

Under zero non-condensable gases (NCG), zero external TIM contact resistance, and zero wick-to-wall contact defects, all theorems govern the **11-resistance orthotropic-shunt / Robin-plate thermal network model** (rather than full 3D conjugate Navier–Stokes / multiphase CFD) in dimensionless form across arbitrary base aspect ratios $`\beta_b = L_b / W_b \in [1, 5]`$, heater aspect ratios $`\beta_h \in [0.2, 5]`$, heater-to-base area fractions $`\epsilon_h \in [0.005, 0.50]`$ at arbitrary off-center/edge/corner coordinates $`(x_h, y_h)`$, cavity fractions $`\alpha_c \in [0.50, 0.98]`$, pillar fractions $`f_{\text{pil}} \in [0, 0.15]`$, slenderness $`\tau_t = t_{\text{total}}/\sqrt{A_{\text{base}}} \in [0.005, 0.08]`$, and cooling Biot numbers $\text{Bi} \in [10^{-4}, 2.0]$:

$$R_{\text{VC}} = R_{\text{int, VC}} + R_{\text{cold}}, \qquad \frac{1}{R_{\text{int, VC}}} = \frac{1}{R_{\text{loop}}} + \frac{1}{R_{\text{shunt}}},$$
$$R_{\text{loop}} = R_{\text{evap, 2-layer}} + R_{\text{men, e}} + R_{\text{int, e}} + R_{\text{vap}} + R_{\text{int, c}} + R_{\text{film, c}} + R_{\text{wick, c}} + R_{\text{spread, c}},$$

coupled to:
1. **Exact 3D off-center Muzychka/Yovanovich Fourier cosine series** for $`R_{\text{solid}}`$, two-layer composite evaporator spreading, condenser wall spreading, and Dirichlet-consistent orthotropic structural shunt $`R_{\text{shunt}}`$.
2. **Self-consistent saturation temperature $`T_{\text{sat}}`$** solved from the condenser-to-ambient energy balance $`T_{\text{sat}} = T_{\text{amb}} + Q R_{\text{cold}} + Q_{\text{loop}} R_{\text{cond, tot}}`$.
3. **Wiener parallel upper bound** ($`R_{\text{VC, min}}`$) and **Hashin–Shtrikman lower bound** ($`R_{\text{VC, max}}`$) on porous wick conductivity $`k_{\text{eff}}`$.
4. **Five coupled physical transport limits:** 2D radial-convergence Darcy + Forchheimer + gravity capillary limit, sonic choking, viscous vapour (Busse) limit, entrainment shear, and film-boiling crisis.

---

## 2. Key Analytical Theorems

| Theorem / Section | Result Summary | Reference |
| :--- | :--- | :--- |
| **Theorems 2.3–2.4** | Rayleigh–Ritz modal factorization $`\tilde{Z}(\tilde{\zeta}) \ge R_0 / (1 + \tilde{\ell}^2 \tilde{\zeta}^2)`$ into 1D closed-form products $`S_{1\text{D}}^{(x)} S_{1\text{D}}^{(y)}`$ and exact thickness-minimized length scale $`\tilde{\ell}_*`$. | [`derivation.md`](./derivation.md) |
| **Theorem 3.1 & Cor. 3.1a** | Strict Dirichlet structural shunt ratio floor $`\tilde{R}_{\text{shunt}} \ge \rho_{\text{shunt}} \tilde{R}_{\text{solid, int}}`$ ($`\rho_{\text{shunt}} > 1`$) and uniform wall-dominated dry floor $`\rho_{\text{dry}}(\phi, c) > 1`$. | [`derivation.md`](./derivation.md) |
| **Theorem 3.2** | Unconditional saturation temperature envelope $`\mathcal{I}_{\text{cross}} = [T_{\text{cold}}, T_{\text{amb}} + Q R_{\text{solid, UB}}]`$ via Parseval tail enclosure (`Eq. 2.19`). | [`derivation.md`](./derivation.md) |
| **Lemma 4.1 & Prop. 5.1** | Branch-bypass minimum flow floor $`\eta_{\text{loop, min}} = (\rho_{\text{shunt}}-1)/\rho_{\text{shunt}}`$, AM–GM pore/porosity elimination $`\tilde{t}_{\text{wick, e}} + \tilde{t}_{\text{wick, c}} > \frac{16}{3^{3/4}}\sqrt{N_{\text{cap}}}(G_{\text{liq, e}} G_{\text{liq, c}})^{1/4}`$, and Knudsen cubic vapour floor $`\tilde{t}_{\text{vap}} > C_{cv}^{1/3} - 2\tilde{\lambda}_{\text{mfp}}`$. | [`derivation.md`](./derivation.md) |
| **Theorem 5.2** | Master closed-form analytical lower bound $`\tilde{R}_{\text{analytical, min}} \le \tilde{R}_{\text{VC, min}}`$ and optimal-porosity condenser wick bound $`\tilde{R}_{\text{wick, c}} > \frac{\chi(\kappa) C_c^{1/3}}{\alpha_c}`$. | [`derivation.md`](./derivation.md) |
| **Section 6** | Constructive regime-adaptive allocation $`x^\circ \in \mathcal{F}_{\text{cons}}`$ with independent self-consistent $`T_{\text{sat, max}}`$ fixed point yielding $`\tilde{R}_{\text{VC, max}} \le \tilde{R}_{\text{analytical, max}}`$. | [`derivation.md`](./derivation.md) |
| **Theorem 7.1** | Unconditional subinterval-enclosed crossover ($`I_c \le 0`$): if choking (Eq. 5.10 at $`\eta_{\text{loop, min}} Q`$) or $`\tilde{R}_{\text{loop, LB}} \ge \frac{\rho_{\text{shunt}}}{\rho_{\text{shunt}}-1}\tilde{R}_{\text{solid, int, UB}}`$ holds on all $N \ge 64$ subintervals of $`\mathcal{I}_{\text{cross}} \subset [T_{\min}, T_{\max}]`$, then $`R_{\text{VC, min}} \ge R_{\text{solid}}`$. | [`derivation.md`](./derivation.md) |

Full line-by-line adversarial verification of every algebraic step, exponent, and inequality is documented in [`audit_notes.md`](./audit_notes.md).

---

## 3. Numerical Verification Summary

Verified via [`verify_bounds.py`](./verify_bounds.py) using `CoolProp` Helmholtz EOS (plus NIST/Vargaftik/Faghri transport correlations for Acetone) across **Water** ($25\text{–}95^\circ\text{C}$), **Ethanol** ($25\text{–}75^\circ\text{C}$), and **Acetone** ($20\text{–}55^\circ\text{C}$) paired with **Copper** ($400$), **Aluminum** ($205$), and **Titanium** ($22\text{ W/(m}\cdot\text{K)}$):

| Verification Metric | Result ([`verification_summary.json`](./verification_summary.json)) |
| :--- | :--- |
| Total randomized parameter states | **54,144** (48,577 feasible best-case) |
| Analytical LB violations ($`\tilde{R}_{\text{analytical, min}} > \tilde{R}_{\text{VC, min}}`$) | **0 / 54,144 (0.0000%)** |
| Analytical LB violations with structural wall floor | **0 / 54,144 (0.0000%)** |
| Ordering violations ($`\tilde{R}_{\text{VC, min}} > \tilde{R}_{\text{VC, max}}`$, $0^\circ$ & $+90^\circ$) | **0 / 54,144 (0.0000%)** |
| Horizontal vs. gravity ordering ($`\tilde{R}_{\text{VC, max}}(0^\circ) > \tilde{R}_{\text{VC, max}}(90^\circ)`$) | **0 / 54,144 (0.0000%)** |
| Analytical UB violations ($`\tilde{R}_{\text{VC, max}} > \tilde{R}_{\text{analytical, max}}`$) | **0 / 36,750 (0.0000%)** |
| Theorem 7.1 crossover certificate false positives | **0 / 12 (0.0000%)** |
| Full 8D `differential_evolution` + `SLSQP` global audits | **352** runs (327 feasible) — **0 violations** |
| Lower-bound tightness ($`\tilde{R}_{\text{analytical, min}} / \tilde{R}_{\text{VC, min}}`$) | **0.9915 median**, **0.999999 max** |

### Per Fluid–Metal Tightness (\tilde{R}_{\text{analytical, min}} / \tilde{R}_{\text{VC, min}}`$)

| Fluid \| Metal | Feasible States | Median Tightness | Max Tightness |
| :--- | :---: | :---: | :---: |
| Acetone \| Aluminum | 5,339 | 0.9932 | 0.999990 |
| Acetone \| Copper | 5,188 | 0.9947 | 0.999994 |
| Acetone \| Titanium | 5,910 | 0.9797 | 0.999913 |
| Ethanol \| Aluminum | 5,004 | 0.9954 | 0.999993 |
| Ethanol \| Copper | 4,732 | 0.9959 | 0.999996 |
| Ethanol \| Titanium | 5,690 | 0.9860 | 0.999968 |
| Water \| Aluminum | 5,460 | 0.9955 | 0.999997 |
| Water \| Copper | 5,323 | 0.9959 | 0.999999 |
| Water \| Titanium | 5,931 | 0.9885 | 0.999982 |

Regime phase diagrams across $`(\tau_t, \epsilon_h, \text{Bi})`$ space are plotted in [`crossover_map.png`](./crossover_map.png).

---

## 4. Machine-Checked Lean 4 Formalization (`LeanProof/`)

The core analytical lower bounds and crossover theorem are formally proved in **Lean 4 (`v4.36.0`)** with **Mathlib (`v4.36.0`)**, strictly separating pure specifications from tactic proofs:

* [`LeanProof/Statement.lean`](./LeanProof/Statement.lean) — imports only `Mathlib`; defines `ThermophysicalProps`, `GeometryParams`, `FeasibleOperatingState` (all 5 coupled physical limits + Wiener/Hashin–Shtrikman material bounds), and pure `Prop` theorem statements (`0` proofs, `0` `sorry`s).
* [`LeanProof/Proof.lean`](./LeanProof/Proof.lean) — proves every theorem with **zero `sorry`s** and **zero custom axioms**:
  1. `VCResearch.modal_factorization_lower_bound` (`Theorem 2.3`)
  2. `VCResearch.knudsen_cubic_lower_bound` (`Proposition 5.1`)
  3. `VCResearch.wick_thickness_and_resistance_lower_bound` (`Proposition 5.1` & `Theorem 5.2`, `Eqs. 5.7, 5.9, 5.15`)
  4. `VCResearch.shunt_ratio_gt_one` (`Theorem 3.1`)
  5. `VCResearch.parallel_shunt_crossover` (`Theorem 7.1`)
  6. `VCResearch.branch_bypass_floor` (`Lemma 4.1`)

Verified `#print axioms` output for all six theorems: `[propext, Classical.choice, Quot.sound]`.

---

## 5. Reproduction Commands

### Numerical Verification & Phase Diagram
Requires Python 3.10+ with `numpy`, `scipy`, `matplotlib`, and `CoolProp`:
```bash
python verify_bounds.py
```

### Lean 4 Proof Verification
Requires `elan` / Lean `v4.36.0`:
```bash
lake update
lake exe cache get
lake build
```
