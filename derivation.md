# Rigorous Analytical Lower and Upper Bounds on the Thermal Resistance of Passive Flat Vapour Chambers and Exact Crossover Criteria Against Solid Metal Spreaders

---

## 0. Scope, Standing Hypotheses, and Proof Discipline

This document establishes completely symbolic, closed-form **analytical lower bounds** ($`R_{\text{analytical, min}} \le R_{\text{VC, min}}`$) and **analytical upper bounds** ($`R_{\text{VC, max}} \le R_{\text{analytical, max}}`$) on the total junction-to-ambient thermal resistance $`R_{\text{VC}}`$ of an ideally sealed, properly charged passive flat vapour chamber, together with **exact closed-form crossover criteria** proving when $`R_{\text{VC, min}} \ge R_{\text{solid}}`$ (equivalently, crossover index $`I_c \equiv (R_{\text{solid}} - R_{\text{VC}})/R_{\text{solid}} \le 0`$) is guaranteed against a thickness-matched solid metal plate under identical thermal boundary conditions.

**Standing physical assumptions & model scope:**
1. **Network scope (`11-resistance orthotropic-shunt / Robin-plate model`):** All theorems govern the exact 11-resistance two-phase loop + Dirichlet-consistent orthotropic structural shunt network (exact 3D two-layer/one-layer Muzychka spreading with Robin meniscus/Schrage interface, 1D/2D Darcy–Forchheimer–Poiseuille–Knudsen loop limits, and orthotropic wall/frame/pillar shunt) rather than full 3D conjugate Navier–Stokes / multiphase CFD.
2. Zero non-condensable gases (NCG), zero external thermal interface material (TIM) resistance, and zero wick-to-wall contact defects.
3. Steady-state heat input $Q > 0$ applied uniformly over a rectangular heater footprint $`A_{\text{heat}} = L_h W_h`$ at arbitrary center $`(x_h, y_h)`$ on the evaporator face $z = 0$, adiabatic outer side walls and unheated top area, and uniform convective heat transfer coefficient $`h_{\text{cold}} > 0`$ to ambient temperature $`T_{\text{amb}}`$ over the entire cold face $`A_{\text{base}} = L_b W_b`$ at $`z = t_{\text{total}}`$.
4. All thermophysical properties ($`k_s, k_{\text{pil}}, \rho_l, \rho_v, \mu_l, \mu_v, \sigma, h_{fg}, P_v, v_{fg}, k_l, T_{\text{sat}}, R_v, \gamma_v > 0`$, with $`v_{fg} = \rho_v^{-1} - \rho_l^{-1} > 0`$ and $`R_v = R_u / M_w`$) are kept **strictly symbolic** throughout every proof.
5. **Inequality preservation discipline:** Every algebraic simplification ($\tanh x$ bounds, AM–GM, Cauchy–Schwarz, Hölder, variational comparison, series truncation, and fixed-point tightening) preserves inequality direction strictly so that $`R_{\text{analytical, min}} \le R_{\text{VC, min}}`$ can never be violated for any positive combination of parameters.

---

## 1. General Thermophysical and Dimensionless Geometric Formulation

### 1.1 Arbitrary Rectangular Geometry and Characteristic Scales

Let the base footprint be the rectangle $`\Omega_{\text{base}} = [0, L_b] \times [0, W_b]`$ of area $`A_{\text{base}} = L_b W_b`$, and define the universal characteristic length and conduction resistance scales:
$$D_b \equiv \sqrt{A_{\text{base}}}, \qquad R_0 \equiv \frac{1}{k_s D_b}.$$
Every thermal resistance $R$ is nondimensionalized by $`R_0`$, and every length $\ell$ by $`D_b`$:
$$\tilde{R} \equiv k_s D_b R = \frac{R}{R_0}, \qquad \tilde{\ell} \equiv \frac{\ell}{D_b}.$$

All geometric quantities are parameterized exclusively via dimensionless ratios:

| Quantity | Definition | Domain | Dimensionless Dimensions |
| :--- | :--- | :--- | :--- |
| Base aspect ratio | $`\beta_b = L_b / W_b`$ | $[1, 5]$ | $`\tilde{L}_b = \sqrt{\beta_b},\; \tilde{W}_b = \beta_b^{-1/2}`$ |
| Heater aspect ratio | $`\beta_h = L_h / W_h`$ | $[0.2, 5]$ | $`\tilde{L}_h = \sqrt{\epsilon_h \beta_h},\; \tilde{W}_h = \sqrt{\epsilon_h / \beta_h}`$ |
| Heater area fraction | $`\epsilon_h = A_{\text{heat}} / A_{\text{base}}`$ | $[0.005, 0.50]$ | $`\tilde{L}_h \tilde{W}_h = \epsilon_h`$, center $`(\tilde{x}_h, \tilde{y}_h)`$ |
| Heater edge clearances | $`\tilde{x}_1 = \tilde{x}_h - \tfrac{1}{2}\tilde{L}_h,\; \tilde{x}_2 = \tilde{L}_b - \tilde{x}_h - \tfrac{1}{2}\tilde{L}_h`$ | $`[0, \tilde{L}_b - \tilde{L}_h]`$ | Analogously $`\tilde{y}_1, \tilde{y}_2 \in [0, \tilde{W}_b - \tilde{W}_h]`$ |
| Cavity area fraction | $`\alpha_c = A_{\text{cond}} / A_{\text{base}}`$ | $[0.50, 0.98]$ | Concentric $`\tilde{L}_c = \sqrt{\alpha_c}\tilde{L}_b,\; \tilde{W}_c = \sqrt{\alpha_c}\tilde{W}_b`$ |
| Perimeter frame area | $`A_{\text{frame}} = (1 - \alpha_c) A_{\text{base}}`$ | $`[0.02, 0.50]\,A_{\text{base}}`$ | $`\tilde{A}_{\text{frame}} = 1 - \alpha_c`$ |
| Support pillar fraction | $`f_{\text{pil}} = A_{\text{pil}} / A_{\text{cond}}`$ | $[0, 0.15]$ | Active condenser $`\tilde{A}_{\text{cond, eff}} = (1 - f_{\text{pil}})\alpha_c`$ |
| Effective vapour width | $`\tilde{W}_{c,\text{eff}} = (1 - f_{\text{pil}})\tilde{W}_c`$ | $(0, 1)$ | $`\tilde{W}_{c,\text{eff}} = (1 - f_{\text{pil}})\sqrt{\alpha_c / \beta_b}`$ |
| Transport path length | $`\Lambda = L_{\text{eff}} / D_b`$ | $[0.1, 1.0]$ | $`L_{\text{eff}} = \Lambda D_b`$ |
| Slenderness ratio | $`\tau_t = t_{\text{total}} / D_b`$ | $[0.005, 0.08]$ | $`\sum_i \tilde{t}_i = \tau_t`$ |

The axial thickness budget in dimensionless form is:
$$\tilde{t}_{\text{wall, e}} + \tilde{t}_{\text{wick, e}} + \tilde{t}_{\text{vap}} + \tilde{t}_{\text{wick, c}} + \tilde{t}_{\text{wall, c}} = \tau_t, \qquad \tilde{t}_{\text{wall, e}}, \tilde{t}_{\text{wall, c}} \ge \tilde{t}_{\text{wall, min}} \ge 0,$$
leaving available core thickness $`\tau_{\text{core}} \equiv \tau_t - 2\tilde{t}_{\text{wall, min}}`$.

For arbitrary heater placement $`(\tilde{x}_h, \tilde{y}_h)`$ (covering centered, edge, and corner hotspots), let $`\tilde{r}_h = \sqrt{\epsilon_h/\pi}`$ be the equivalent heater radius. By two-dimensional method of images against the four adiabatic walls, the effective radial liquid convergence angle $`\Omega_{\text{conv}} \in [\pi/2, 2\pi]`$ is parameterized by the smooth wall-proximity amplification factor $`M_{\text{conv}} \in [1, 4]`$:
$$M_{\text{conv}} \equiv \left(1 + e^{-\min(\tilde{x}_1, \tilde{x}_2)/\tilde{r}_h}\right)\left(1 + e^{-\min(\tilde{y}_1, \tilde{y}_2)/\tilde{r}_h}\right), \qquad \Omega_{\text{conv}} \equiv \frac{2\pi}{M_{\text{conv}}}.$$
This recovers the exact canonical convergence angles: $`\Omega_{\text{conv}} \to 2\pi`$ ($`M_{\text{conv}} \to 1`$) for an interior/centered hotspot, $`\Omega_{\text{conv}} \to \pi`$ ($`M_{\text{conv}} \to 2`$) for an edge hotspot, and $`\Omega_{\text{conv}} = \pi/2`$ ($`M_{\text{conv}} = 4`$) for a corner hotspot.

### 1.2 Dimensionless Thermophysical Groups

All fluid, solid, and operating load parameters collapse into thirteen strictly dimensionless groups (plus the liquid Merit number $`M_l = \frac{\rho_l \sigma h_{fg}}{\mu_l}`$ with units $\text{W/m}^2$):

| Group | Symbolic Formula | Physical Interpretation |
| :--- | :--- | :--- |
| Conductivity ratio | $`\kappa \equiv \dfrac{k_l}{k_s}`$ | Liquid-to-shell conductivity contrast ($0 < \kappa < 1$) |
| Cooling Biot number | $`\text{Bi} \equiv \dfrac{h_{\text{cold}} D_b}{k_s}`$ | Cold-side convection vs. solid conduction ($`\tilde{R}_{\text{cold}} = \text{Bi}^{-1}`$) |
| Interfacial Biot number | $`\text{Bi}_{\text{int}} \equiv \dfrac{h_{\text{int}} D_b}{k_s}`$ | Schrage phase-change conductance vs. solid conduction |
| Vapour viscous transport group | $`\Pi_v \equiv \dfrac{k_s \mu_v T_{\text{sat}} v_{fg}}{\rho_v h_{fg}^2 D_b^2}`$ | Clausius–Clapeyron Poiseuille vapour resistance scale |
| Vapour inertial transport group | $`\Pi_{\text{inert}} \equiv \dfrac{k_s T_{\text{sat}} v_{fg} Q}{\rho_v h_{fg}^3 D_b^3}`$ | Clausius–Clapeyron dynamic head vapour resistance scale |
| Capillary load number | $`N_{\text{cap}} \equiv \dfrac{Q}{M_l D_b^2} = \dfrac{\mu_l Q}{\rho_l \sigma h_{fg} D_b^2}`$ | Ratio of applied heat load to liquid Merit-number scale |
| Vapour capillary load number | $`N_{\text{vap, cap}} \equiv \dfrac{\mu_v Q}{\rho_v \sigma h_{fg} D_b^2} = \dfrac{\nu_v}{\nu_l} N_{\text{cap}}`$ | Vapour Poiseuille pressure drop vs. capillary scale |
| Sonic load number | $`N_{\text{sonic}} \equiv \dfrac{Q}{\rho_v h_{fg} D_b^2}\sqrt{\dfrac{2(\gamma_v + 1)}{\gamma_v R_v T_{\text{sat}}}}`$ | Minimum dimensionless vapour area for Mach-1 choking |
| Viscous vapour load number | $`N_{\text{visc}} \equiv \dfrac{24 \mu_v Q}{\rho_v P_v h_{fg} D_b^3}`$ | Compressible Busse laminar vapour choking group |
| Entrainment load number | $`N_{\text{ent}} \equiv \dfrac{Q}{h_{fg} D_b^2}\sqrt{\dfrac{2 D_b}{\sigma \rho_v}}`$ | Interfacial Kelvin–Helmholtz shear entrainment group |
| Boiling crisis number | $`N_{\text{boil}} \equiv \dfrac{Q h_{fg} \rho_v r_n}{2 \sigma T_{\text{sat}} k_s D_b}`$ | Superheat nucleation boiling limit group |
| Dimensionless mean free path | $`\tilde{\lambda}_{\text{mfp}} \equiv \dfrac{\mu_v}{P_v D_b}\sqrt{\dfrac{\pi R_v T_{\text{sat}}}{2}}`$ | Rarefied vapour slip length ($`\text{Kn} = \tilde{\lambda}_{\text{mfp}}/\tilde{t}_{\text{vap}}`$) |
| Macroscopic Bond number | $`\text{Bo}_L \equiv \dfrac{\rho_l g L_{\text{eff}} D_b}{\sigma}`$ | Gravity head parameter ($`\text{Bo} = \text{Bo}_L \tilde{r}_{p,e}`$) |

Here the Schrage interfacial heat transfer coefficient is:
$$h_{\text{int}} = \frac{2\sigma_c}{2 - \sigma_c} \frac{h_{fg}^2}{T_{\text{sat}} v_{fg}} \sqrt{\frac{M_w}{2\pi R_u T_{\text{sat}}}}, \qquad \sigma_c \in (0, 1].$$

*Dimensional verification:* $`[M_l] = \frac{(\text{kg/m}^3)(\text{N/m})(\text{J/kg})}{\text{Pa}\cdot\text{s}} = \text{W/m}^2 \implies [N_{\text{cap}}] = 1`$; $`[\Pi_v] = \frac{(\text{W/(m}\cdot\text{K)})(\text{Pa}\cdot\text{s})(\text{K})(\text{m}^3/\text{kg})}{(\text{kg/m}^3)(\text{J/kg})^2 \text{m}^2} = 1`$; $`[\Pi_{\text{inert}}] = [\Pi_v / \mu_v]\cdot[Q / (h_{fg} D_b)] = (\text{m}\cdot\text{s/kg})(\text{kg/(s}\cdot\text{m)}) = 1`$; $`[N_{\text{visc}}] = \frac{(\text{Pa}\cdot\text{s})(\text{W})}{(\text{kg/m}^3)(\text{Pa})(\text{J/kg})\text{m}^3} = 1`$; $`[N_{\text{boil}}] = \frac{(\text{W})(\text{J/kg})(\text{kg/m}^3)(\text{m})}{(\text{J/m}^2)(\text{K})(\text{W/(m}\cdot\text{K)})(\text{m})} = 1`$.

---

## 2. Exact 3D Multi-Layer Spreading Theory and Variational Bounds

### 2.1 Exact Off-Center Rectangular Fourier Cosine Solution (1-Layer, 2-Layer, and Orthotropic)

Consider steady 3D conduction in a layered rectangular plate $(x, y, z) \in [0, a] \times [0, b] \times [0, L]$ with adiabatic lateral walls $`\partial_n T = 0`$, uniform heat flux $q'' = Q/(c d)$ over $`[x_c - c/2, x_c + c/2] \times [y_c - d/2, y_c + d/2]`$ at $z = 0$, and uniform Robin condition $`-k(L)\partial_z T(x, y, L) = h\,T(x, y, L)`$ (relative to sink temperature $`T_{\text{sink}} = 0`$) at $z = L$.

Expanding in the complete Neumann eigenbasis $`\cos(\delta_m x)\cos(\lambda_n y)`$ with $`\delta_m = m\pi/a`$, $`\lambda_n = n\pi/b`$, and $`\beta_{mn} = \sqrt{\delta_m^2 + \lambda_n^2}`$, the normalized mode-coupling weights are:
$$I_m = \cos(\delta_m x_c)\,\frac{\sin(\delta_m c/2)}{\delta_m c/2} \;\;(m \ge 1), \quad I_0 = 1, \qquad J_n = \cos(\lambda_n y_c)\,\frac{\sin(\lambda_n d/2)}{\lambda_n d/2} \;\;(n \ge 1), \quad J_0 = 1.$$
Define the non-negative 1D weights $`w_0^{(x)} = 1`$, $`w_m^{(x)} = 2 I_m^2`$ ($m \ge 1$) and $`w_0^{(y)} = 1`$, $`w_n^{(y)} = 2 J_n^2`$ ($n \ge 1$), and $`w_{mn} = w_m^{(x)} w_n^{(y)}`$. By Parseval's identity for the boxcar flux distribution:
$$\sum_{m=0}^\infty w_m^{(x)} = \frac{a}{c}, \qquad \sum_{n=0}^\infty w_n^{(y)} = \frac{b}{d}, \qquad \sum_{m=0}^\infty \sum_{n=0}^\infty w_{mn} = \frac{a b}{c d} = \frac{1}{\epsilon}. \tag{2.1}$$

For each transverse wavenumber $`\zeta = \beta_{mn}`$, the modal thermal impedance $Z(\zeta) \equiv \hat{T}(0) / (-k(0)\hat{T}'(0))$ satisfies the exact transmission-line recursion across any uniform layer $(t, k)$ terminated by back-face impedance $`Z_{\text{out}}`$:
$$Z_{\text{in}}(\zeta) = \frac{Z_{\text{out}} + \frac{\tanh(\zeta t)}{k\zeta}}{1 + k\zeta Z_{\text{out}}\tanh(\zeta t)} \qquad (\zeta > 0), \qquad Z_{\text{in}}(0) = Z_{\text{out}} + \frac{t}{k}. \tag{2.2}$$
Applying (2.2) yields the three exact dimensionless modal impedances (normalized by $`D_b / k_s`$, with dimensionless wavenumber $`\tilde{\zeta} = \zeta D_b`$ and dimensionless conductivities $`\tilde{k}_i = k_i / k_s`$):

1. **Single homogeneous layer ($\tilde{t}, \tilde{k} = 1$, Robin $\text{Bi}$):**
   $$\tilde{Z}_1(\tilde{\zeta}; \tilde{t}, \text{Bi}) = \frac{1}{\tilde{\zeta}}\cdot\frac{\tilde{\zeta}/\text{Bi} + \tanh(\tilde{\zeta}\tilde{t})}{1 + (\tilde{\zeta}/\text{Bi})\tanh(\tilde{\zeta}\tilde{t})}, \qquad \tilde{Z}_1(0) = \tilde{t} + \frac{1}{\text{Bi}}. \tag{2.3}$$
2. **Two-layer composite ($`\tilde{t}_1, \tilde{k}_1 = 1`$; $`\tilde{t}_2, \tilde{k}_2`$; Robin $`\text{Bi}_e`$):**
   $$\tilde{Z}_{\text{mid}}(\tilde{\zeta}) = \frac{1}{\tilde{k}_2\tilde{\zeta}}\cdot\frac{\tilde{k}_2\tilde{\zeta}/\text{Bi}_e + \tanh(\tilde{\zeta}\tilde{t}_2)}{1 + (\tilde{k}_2\tilde{\zeta}/\text{Bi}_e)\tanh(\tilde{\zeta}\tilde{t}_2)}, \qquad \tilde{Z}_{\text{2-layer}}(\tilde{\zeta}) = \frac{\tilde{Z}_{\text{mid}}(\tilde{\zeta}) + \frac{\tanh(\tilde{\zeta}\tilde{t}_1)}{\tilde{\zeta}}}{1 + \tilde{\zeta}\tilde{Z}_{\text{mid}}(\tilde{\zeta})\tanh(\tilde{\zeta}\tilde{t}_1)}. \tag{2.4}$$
3. **Orthotropic homogeneous layer ($`\tilde{t}, \tilde{k}_{xy}, \tilde{k}_z`$, Robin $\text{Bi}$):**
   Under the exact axial rescaling $`\hat{z} = z\sqrt{\tilde{k}_{xy}/\tilde{k}_z}`$, the orthotropic Laplace equation $`\tilde{k}_{xy}\nabla_{xy}^2 T + \tilde{k}_z T_{zz} = 0`$ transforms identically into an isotropic plate with equivalent conductivity $`\tilde{k}_{\text{eq}} = \sqrt{\tilde{k}_{xy}\tilde{k}_z}`$ and equivalent thickness $`\tilde{t}_{\text{eq}} = \tilde{t}\sqrt{\tilde{k}_{xy}/\tilde{k}_z}`$:
   $$\tilde{Z}_{\text{ortho}}(\tilde{\zeta}; \tilde{t}, \tilde{k}_{xy}, \tilde{k}_z, \text{Bi}) = \frac{1}{\tilde{k}_{\text{eq}}} \tilde{Z}_1\!\left(\tilde{\zeta};\, \tilde{t}_{\text{eq}},\, \frac{\text{Bi}}{\tilde{k}_{\text{eq}}}\right), \qquad \tilde{Z}_{\text{ortho}}(0) = \frac{\tilde{t}}{\tilde{k}_z} + \frac{1}{\text{Bi}}. \tag{2.5}$$

Averaging $T(x, y, 0)$ over the heater rectangle yields the exact Muzychka–Yovanovich total dimensionless resistance:
$$\tilde{R}_{\text{total}} = \sum_{m=0}^\infty \sum_{n=0}^\infty w_{mn} \tilde{Z}(\tilde{\beta}_{mn}) = \tilde{Z}(0) + 2\sum_{m=1}^\infty I_m^2 \tilde{Z}(\tilde{\delta}_m) + 2\sum_{n=1}^\infty J_n^2 \tilde{Z}(\tilde{\lambda}_n) + 4\sum_{m=1}^\infty\sum_{n=1}^\infty I_m^2 J_n^2 \tilde{Z}(\tilde{\beta}_{mn}). \tag{2.6}$$
Every summand in (2.6) is strictly non-negative.

### 2.2 Fundamental Variational Lemmas (Monotonicity and Exact Closed-Form Lower & Upper Bounds)

**Lemma 2.1 (Dirichlet Variational Characterization and Exact Monotonicity).**
*For any piecewise-positive orthotropic conductivity profile $`(\tilde{k}_{xy}(z), \tilde{k}_z(z))`$ on $z \in [0, \tilde{L}]$ with Robin boundary conductance $\text{Bi} > 0$, define the strictly convex quadratic energy functional:*
$$\mathcal{J}[T; \tilde{\zeta}^2] \equiv \frac{1}{2}\int_0^{\tilde{L}} \left[\tilde{k}_z(z)(T'(z))^2 + \tilde{k}_{xy}(z)\tilde{\zeta}^2 T(z)^2\right] dz + \frac{\text{Bi}}{2} T(\tilde{L})^2 - T(0). \tag{2.7}$$
*Its unique Euler–Lagrange minimizer $`T_{\tilde{\zeta}}(z)`$ satisfies $`\mathcal{J}[T_{\tilde{\zeta}}; \tilde{\zeta}^2] = -\frac{1}{2}\tilde{Z}(\tilde{\zeta})`$. Consequently:*
1. *(Spectral decay)* $`\dfrac{d\tilde{Z}}{d\tilde{\zeta}} = -2\tilde{\zeta}\int_0^{\tilde{L}} \tilde{k}_{xy}(z) T_{\tilde{\zeta}}(z)^2\,dz < 0`$ *for all $\tilde{\zeta} > 0$.*
2. *(Conductivity and Biot monotonicity)* *Increasing $`\tilde{k}_{xy}(z)`$, $`\tilde{k}_z(z)`$, or $\text{Bi}$ pointwise strictly increases $\mathcal{J}[T]$ for every $T$, hence strictly decreases $\tilde{Z}(\tilde{\zeta})$ for every $\tilde{\zeta} \ge 0$ and strictly decreases $`\tilde{R}_{\text{total}}`$.*
3. *(Primal lower bound)* *For any admissible trial function $T(z)$, $\tilde{Z}(\tilde{\zeta}) \ge -2\mathcal{J}[T; \tilde{\zeta}^2]$.*

*Proof.* Integrating the Euler–Lagrange ODE $`-(\tilde{k}_z T')' + \tilde{k}_{xy}\tilde{\zeta}^2 T = 0`$ against $T$ with $`-\tilde{k}_z(0)T'(0) = 1`$ and $`-\tilde{k}_z(\tilde{L})T'(\tilde{L}) = \text{Bi}\,T(\tilde{L})`$ gives $`\int_0^{\tilde{L}}[\tilde{k}_z (T')^2 + \tilde{k}_{xy}\tilde{\zeta}^2 T^2]\,dz + \text{Bi}\,T(\tilde{L})^2 = T(0) = \tilde{Z}(\tilde{\zeta})`$, hence $`\mathcal{J}[T_{\tilde{\zeta}}] = -\frac{1}{2}\tilde{Z}(\tilde{\zeta})`$. Statement (1) follows immediately from the Envelope Theorem $`\frac{d}{d(\tilde{\zeta}^2)}\min_T \mathcal{J} = \frac{\partial \mathcal{J}}{\partial(\tilde{\zeta}^2)}\big|_{T_{\tilde{\zeta}}}`$; statements (2) and (3) follow directly from $`\mathcal{J}[T_{\tilde{\zeta}}] \le \mathcal{J}[T]`$. $\square$

**Lemma 2.2 (Exact Variational Rational Lower Bound on Modal Impedance).**
*Taking the scaled 1D conduction profile $`T(z) = c\,T_0(z)`$ in Lemma 2.1, where $`T_0(z) = \text{Bi}^{-1} + \int_z^{\tilde{L}} \tilde{k}_z(s)^{-1} ds`$ satisfies $`T_0(0) = R_0 \equiv \tilde{Z}(0)`$, and optimizing over $c \in \mathbb{R}$ yields:*
$$\tilde{Z}(\tilde{\zeta}) \;\ge\; \frac{R_0}{1 + \tilde{\ell}^2 \tilde{\zeta}^2} \qquad \forall \tilde{\zeta} \ge 0, \qquad \tilde{\ell}^2 \equiv \frac{1}{R_0}\int_0^{\tilde{L}} \tilde{k}_{xy}(z) T_0(z)^2\,dz. \tag{2.8}$$
*Explicitly:*
* *Single homogeneous layer ($\tilde{t}, \tilde{k} = 1, \text{Bi}$):* $`R_0 = \tilde{t} + \text{Bi}^{-1}`$ and
  $$\tilde{\ell}_1^2(\tilde{t}, \text{Bi}) = \frac{\tilde{t}}{R_0}\left(\frac{1}{\text{Bi}^2} + \frac{\tilde{t}}{\text{Bi}} + \frac{\tilde{t}^2}{3}\right) = \frac{\tilde{t}}{\text{Bi}} + \frac{\tilde{t}^3}{3(\tilde{t} + \text{Bi}^{-1})}. \tag{2.9}$$
  *Moreover, $`\frac{\partial(\tilde{\ell}_1^2)}{\partial \tilde{t}} = \text{Bi}^{-1} + \frac{\tilde{t}^2(3\text{Bi}^{-1} + 2\tilde{t})}{3(\tilde{t} + \text{Bi}^{-1})^2} > 0`$, so $`\tilde{\ell}_1(\tilde{t}, \text{Bi})`$ is strictly increasing in $\tilde{t} \ge 0$.*
* *Orthotropic layer ($`\tilde{t}, \tilde{k}_{xy}, \tilde{k}_z, \text{Bi}`$):* $`R_0 = \tilde{t}/\tilde{k}_z + \text{Bi}^{-1}`$ and
  $$\tilde{\ell}_{\text{ortho}}^2 = \frac{\tilde{k}_{xy}\tilde{t}}{R_0}\left(\frac{1}{\text{Bi}^2} + \frac{\tilde{t}}{\tilde{k}_z \text{Bi}} + \frac{\tilde{t}^2}{3\tilde{k}_z^2}\right). \tag{2.10}$$
* *Two-layer composite ($`\tilde{t}_1, \tilde{k}_1; \tilde{t}_2, \tilde{k}_2; \text{Bi}_e`$):* $`T_{\text{mid}} = \text{Bi}_e^{-1} + \tilde{t}_2/\tilde{k}_2`$, $`R_0 = T_{\text{mid}} + \tilde{t}_1/\tilde{k}_1`$, and
  $$\tilde{\ell}_{\text{2-layer}}^2 = \frac{1}{R_0}\left[\tilde{k}_1\tilde{t}_1\!\left(T_{\text{mid}}^2 + \frac{\tilde{t}_1 T_{\text{mid}}}{\tilde{k}_1} + \frac{\tilde{t}_1^2}{3\tilde{k}_1^2}\right) + \tilde{k}_2\tilde{t}_2\!\left(\frac{1}{\text{Bi}_e^2} + \frac{\tilde{t}_2}{\tilde{k}_2 \text{Bi}_e} + \frac{\tilde{t}_2^2}{3\tilde{k}_2^2}\right)\right]. \tag{2.11}$$

**Theorem 2.3 (Exact Separable 1D Fin-Factorization Closed-Form Lower Bound).**
*For any layered/orthotropic rectangular plate with $`(R_0, \tilde{\ell})`$ from Lemma 2.2, every mode satisfies $`(1 + \tilde{\ell}^2 \tilde{\delta}_m^2)(1 + \tilde{\ell}^2 \tilde{\lambda}_n^2) = 1 + \tilde{\ell}^2(\tilde{\delta}_m^2 + \tilde{\lambda}_n^2) + \tilde{\ell}^4 \tilde{\delta}_m^2 \tilde{\lambda}_n^2 \ge 1 + \tilde{\ell}^2 \tilde{\beta}_{mn}^2`$, hence:*
$$\tilde{R}_{\text{total}} \;\ge\; R_0 \, S_{1\text{D}}\!\left(\tilde{L}_b, \tilde{L}_h, \tilde{x}_1, \tilde{x}_2; \tilde{\ell}\right) \, S_{1\text{D}}\!\left(\tilde{W}_b, \tilde{W}_h, \tilde{y}_1, \tilde{y}_2; \tilde{\ell}\right), \tag{2.12}$$
*where $`S_{1\text{D}}(a, c, x_1, x_2; \ell) \equiv \sum_{m=0}^\infty \frac{w_m^{(x)}}{1 + \ell^2 \delta_m^2} \ge 1`$ is evaluated in exact elementary closed form via the 1D Neumann Green's function of $`-\ell^2 u'' + u = (a/c)\mathbf{1}_{[x_1, x_1+c]}`$ on $[0, a]$:*
$$S_{1\text{D}}(a, c, x_1, x_2; \ell) = \frac{a}{c}\left[1 - \frac{\ell}{c}\cdot\frac{\left(1 - e^{-c/\ell}\right)\left[(1 - e^{-2x_1/\ell})(1 + e^{-(c+2x_2)/\ell}) + (1 - e^{-2x_2/\ell})(1 + e^{-(c+2x_1)/\ell})\right]}{2\left(1 - e^{-2a/\ell}\right)}\right]. \tag{2.13}$$

*Remarks:*
1. Expression (2.13) contains exclusively non-positive exponentials (overflow-free across all $\ell \in (0, \infty)$), is strictly decreasing in $\ell > 0$, satisfies $`\lim_{\ell \to 0^+} S_{1\text{D}} = a/c`$ (exact zero-spreading 1D limit) and $`\lim_{\ell \to \infty} S_{1\text{D}} = 1`$ (exact isothermal-plate limit), and automatically reproduces the exact $1\times$ (centered), $2\times$ (edge, $`x_1 = 0`$), and $4\times$ (corner, $`x_1 = y_1 = 0`$) hotspot penalties when $c \ll \ell \ll a$.
2. Because $`\tilde{Z}(\tilde{\beta}_{mn}) - \frac{R_0}{(1 + \tilde{\ell}^2\tilde{\delta}_m^2)(1 + \tilde{\ell}^2\tilde{\lambda}_n^2)} \ge 0`$ for every $(m, n)$, subtracting the closed-form baseline (2.12) yields a **Kummer-accelerated exact solver** whose residual series is strictly non-negative and rapidly convergent, guaranteeing that finite truncation $M$ can never fall below the closed-form lower bound (2.12).

**Theorem 2.4 (Thickness-Minimized Closed-Form Spreading Lower Bound).**
*For a homogeneous layer ($\tilde{k} = 1$) with fixed Robin conductance $\text{Bi} > 0$ and arbitrary unknown thickness $`\tilde{t} \in [\tilde{t}_{\min}, \tilde{t}_{\max}]`$ (including $`\tilde{t}_{\min} = 0`$):*
$$\min_{\tilde{t} \in [\tilde{t}_{\min}, \tilde{t}_{\max}]} \tilde{R}_1(\tilde{t}, \text{Bi}) \;\ge\; R_{0,\min} \, S_{1\text{D}}\!\left(\tilde{L}_b, \tilde{L}_h, \tilde{x}_1, \tilde{x}_2; \tilde{\ell}_*\right) \, S_{1\text{D}}\!\left(\tilde{W}_b, \tilde{W}_h, \tilde{y}_1, \tilde{y}_2; \tilde{\ell}_*\right), \tag{2.14}$$
*where $`R_{0,\min} = \tilde{t}_{\min} + \text{Bi}^{-1}`$ and:*
$$\tilde{\ell}_* \equiv \max\!\left(\tilde{\ell}_1(\tilde{t}_{\min}, \text{Bi}), \;\; \min\!\left(\frac{R_{0,\min}}{2}, \;\; \tilde{\ell}_1(\tilde{t}_{\max}, \text{Bi})\right)\right). \tag{2.15}$$

*Proof.* Differentiating (2.3) with respect to $\tilde{t}$ gives $`\frac{\partial \tilde{Z}_1}{\partial \tilde{t}} = \frac{(b^2 - 1)\operatorname{sech}^2(\tilde{\zeta}\tilde{t})}{(b + \tanh(\tilde{\zeta}\tilde{t}))^2}`$ where $b = \text{Bi}/\tilde{\zeta}$.
* For $\tilde{\zeta} \le \text{Bi}$ ($b \ge 1$): $`\tilde{Z}_1`$ is non-decreasing in $\tilde{t}$, so $`\tilde{Z}_1(\tilde{\zeta}; \tilde{t}) \ge \tilde{Z}_1(\tilde{\zeta}; \tilde{t}_{\min}) \ge \frac{R_{0,\min}}{1 + \tilde{\ell}_1(\tilde{t}_{\min})^2\tilde{\zeta}^2} \ge \frac{R_{0,\min}}{1 + \tilde{\ell}_*^2\tilde{\zeta}^2}`$ since $`\tilde{\ell}_* \ge \tilde{\ell}_1(\tilde{t}_{\min})`$.
* For $\tilde{\zeta} > \text{Bi}$ ($b < 1$): $`\tilde{Z}_1`$ is strictly decreasing in $\tilde{t}$, so $`\tilde{Z}_1(\tilde{\zeta}; \tilde{t}) \ge \tilde{Z}_1(\tilde{\zeta}; \tilde{t}_{\max}) \ge \max\!\left(\frac{1}{\tilde{\zeta}},\, \frac{R_{0,\max}}{1 + \tilde{\ell}_1(\tilde{t}_{\max})^2\tilde{\zeta}^2}\right)`$.
  - If $`\frac{1}{2} R_{0,\min} \le \tilde{\ell}_1(\tilde{t}_{\max})`$, then $`\tilde{\ell}_* \ge \frac{1}{2} R_{0,\min}`$. Because $`(1 - \frac{1}{2} R_{0,\min}\tilde{\zeta})^2 \ge 0 \iff 1 + \frac{1}{4} R_{0,\min}^2\tilde{\zeta}^2 \ge R_{0,\min}\tilde{\zeta}`$, we have $`\frac{1}{\tilde{\zeta}} \ge \frac{R_{0,\min}}{1 + (R_{0,\min}/2)^2\tilde{\zeta}^2} \ge \frac{R_{0,\min}}{1 + \tilde{\ell}_*^2\tilde{\zeta}^2}`$.
  - If $`\tilde{\ell}_1(\tilde{t}_{\max}) < \frac{1}{2} R_{0,\min}`$, then since $`\tilde{\ell}_1(\tilde{t}_{\min}) \le \tilde{\ell}_1(\tilde{t}_{\max})`$, we have $`\tilde{\ell}_* = \tilde{\ell}_1(\tilde{t}_{\max})`$, and using $`R_{0,\max} \ge R_{0,\min}`$ gives $`\frac{R_{0,\max}}{1 + \tilde{\ell}_1(\tilde{t}_{\max})^2\tilde{\zeta}^2} \ge \frac{R_{0,\min}}{1 + \tilde{\ell}_*^2\tilde{\zeta}^2}`$.

Hence $`\tilde{Z}_1(\tilde{\zeta}; \tilde{t}, \text{Bi}) \ge \frac{R_{0,\min}}{1 + \tilde{\ell}_*^2 \tilde{\zeta}^2}`$ holds pointwise for every $\tilde{\zeta} \ge 0$ and every $`\tilde{t} \in [\tilde{t}_{\min}, \tilde{t}_{\max}]`$. Applying Theorem 2.3 completes the proof. $\square$

**Lemma 2.5 (Exact Closed-Form Upper Bounds on Multi-Layer Spreading).**
*For any single-layer or two-layer rectangular plate with lowest non-zero mode $`\tilde{\beta}_{\min}`$ ($`\tilde{\beta}_{\min} = \pi/\sqrt{\beta_b}`$ for arbitrary heater placement; $`\tilde{\beta}_{\min} = 2\pi/\sqrt{\beta_b}`$ for a centered symmetric source where odd modes vanish):*
1. *(Fundamental-mode Parseval upper bound)* By Lemma 2.1(1), $`\tilde{Z}(\tilde{\beta}_{mn}) \le \tilde{Z}(\tilde{\beta}_{\min})`$ for all $(m, n) \ne (0, 0)$. Using (2.1):
   $$\tilde{R}_{\text{total}} \;\le\; \tilde{Z}(0) + \left(\frac{1}{\epsilon} - 1\right)\tilde{Z}(\tilde{\beta}_{\min}) \;\le\; \frac{\tilde{Z}(0)}{\epsilon}. \tag{2.16}$$
2. *(Tight algebraic upper bound for small $`\epsilon_h`$ via Cauchy–Schwarz and Hölder)* For a 1-layer plate ($\tilde{t}, \tilde{k}=1, \text{Bi}$), every mode $\tilde{\zeta} > 0$ satisfies:
   $$\tilde{Z}_1(\tilde{\zeta}; \tilde{t}, \text{Bi}) = \frac{1}{\text{Bi} + \tilde{\zeta}\tanh(\tilde{\zeta}\tilde{t})} + \frac{\text{Bi}}{\text{Bi} + \tilde{\zeta}\tanh(\tilde{\zeta}\tilde{t})}\frac{\tanh(\tilde{\zeta}\tilde{t})}{\tilde{\zeta}} \;\le\; \frac{1}{\text{Bi} + \tilde{\zeta}^2 \tilde{t}} + \frac{1}{\text{Bi} + \tilde{\zeta}} + \frac{\tilde{t}}{\sqrt{1 + \tfrac{2}{3}\tilde{\zeta}^2\tilde{t}^2}}, \tag{2.17}$$
   using $\tanh x \ge \frac{x}{1 + x}$ (since $e^{2x} \ge 1 + 2x$) and the exact hyperbolic inequality $x^2 \coth^2 x \ge 1 + \frac{2}{3}x^2$ for all $x > 0$. *(Exact proof of $x^2\coth^2 x \ge 1 + \frac{2}{3}x^2$: using $\cosh^2 x = \frac{\cosh 2x + 1}{2}$ and $\sinh^2 x = \frac{\cosh 2x - 1}{2}$, $`x^2\cosh^2 x - (1 + \frac{2}{3}x^2)\sinh^2 x = \frac{1}{2}[(\frac{1}{3}x^2 - 1)\cosh(2x) + (1 + \frac{5}{3}x^2)] = \frac{1}{2}\sum_{n=3}^\infty \frac{2^{2n-2}}{(2n)!}\big[\frac{2n(2n-1)}{3} - 4\big] x^{2n} > 0`$, since the $n = 0, 1, 2$ Taylor coefficients vanish identically and every term for $n \ge 3$ is strictly positive!)* Applying the exact algebraic identity $(1 + a + b)^2 - (1 + 2a)(1 + 2b) = (a - b)^2 \ge 0$ together with Cauchy–Schwarz and Hölder ($p = 4, q = 4/3$) reduces each term in (2.17) to elementary functions of $`S_{1\text{D}}`$:
   $$\sum_{m,n} \frac{w_{mn}}{1 + \ell^2\tilde{\beta}_{mn}^2} \le \sqrt{\frac{1}{\epsilon_h}\,S_{1\text{D}}^{(x)}(\sqrt{2}\,\ell)\,S_{1\text{D}}^{(y)}(\sqrt{2}\,\ell)}, \qquad \sum_{m,n} \frac{w_{mn}}{\sqrt{1 + \ell^2\tilde{\beta}_{mn}^2}} \le \epsilon_h^{-3/4}\left[S_{1\text{D}}^{(x)}(\sqrt{2}\,\ell)\,S_{1\text{D}}^{(y)}(\sqrt{2}\,\ell)\right]^{1/4}. \tag{2.18}$$
3. *(Direct Positive-Mode + Parseval Tail Upper Bound for Numerical Evaluation)* When the exact series (2.6) is truncated at $M$ modes per axis, let $`S_x^{(M)} = 2\sum_{m=1}^M I_m^2`$, $`S_y^{(M)} = 2\sum_{n=1}^M J_n^2`$, $`W_{x,\text{tail}} = (\frac{\tilde{L}_b}{\tilde{L}_h} - 1) - S_x^{(M)}`$, $`W_{y,\text{tail}} = (\frac{\tilde{W}_b}{\tilde{W}_h} - 1) - S_y^{(M)}`$, and $`W_{2\text{D, tail}} = (\frac{\tilde{L}_b}{\tilde{L}_h} - 1)(\frac{\tilde{W}_b}{\tilde{W}_h} - 1) - S_x^{(M)} S_y^{(M)}`$ be the exact nonnegative Parseval tail weights. Summing the raw nonnegative cosine modes directly (without Kummer subtraction) and bounding all omitted modes by monotonicity of $`\tilde{Z}_1(\tilde{\zeta})`$ yields:
   $$\tilde{R}_{\text{1, int}}(\tilde{t}, \text{Bi}) \;\le\; \tilde{R}_{\text{1, int, UB}}^{(M)}(\tilde{t}, \text{Bi}) \equiv \tilde{t} + 2\sum_{m=1}^M I_m^2\tilde{Z}_1(\tilde{\delta}_m) + 2\sum_{n=1}^M J_n^2\tilde{Z}_1(\tilde{\lambda}_n) + 4\sum_{m=1}^M\sum_{n=1}^M I_m^2 J_n^2 \tilde{Z}_1(\tilde{\beta}_{mn}) + W_{x,\text{tail}}\tilde{Z}_1(\tilde{\delta}_{M+1}) + W_{y,\text{tail}}\tilde{Z}_1(\tilde{\lambda}_{M+1}) + W_{2\text{D, tail}}\tilde{Z}_1\!\left(\min\!\left\{\sqrt{\tilde{\delta}_{M+1}^2 + \tilde{\lambda}_1^2},\,\sqrt{\tilde{\delta}_1^2 + \tilde{\lambda}_{M+1}^2}\right\}\right). \tag{2.19}$$
   This gives the exact series-enclosing internal upper bound $`\tilde{R}_{\text{solid, int, UB}} \equiv \tilde{R}_{\text{1, int, UB}}^{(M)}(\tau_t, \text{Bi})`$ (free of $\text{Bi}^{-1}$ subtraction cancellation) and $`\tilde{R}_{\text{solid, UB}} \equiv \tilde{R}_{\text{solid, int, UB}} + \text{Bi}^{-1}`$.

---

## 3. Complete Thermal Network, Parallel Structural Shunt, and Self-Consistent Energy Balance

### 3.1 Solid Metal Reference ($`R_{\text{solid}}`$)

For a homogeneous solid plate of conductivity $`k_s`$, thickness $`t_{\text{total}} = \tau_t D_b`$, footprint $`L_b \times W_b`$, heater $`L_h \times W_h`$ at $`(x_h, y_h)`$, and cold-side convection $`h_{\text{cold}}`$, equation (2.6) gives the exact dimensionless junction-to-ambient resistance:
$$\tilde{R}_{\text{solid}} = \tilde{R}_{\text{solid, int}} + \tilde{R}_{\text{cold}}, \qquad \tilde{R}_{\text{cold}} = \frac{1}{\text{Bi}}, \qquad \tilde{R}_{\text{solid, int}} = \tau_t + \sum_{(m,n)\ne(0,0)} w_{mn}^{(h)} \tilde{Z}_1(\tilde{\beta}_{mn}; \tau_t, \text{Bi}). \tag{3.1}$$

### 3.2 Complete Vapour Chamber Thermal Network ($`R_{\text{VC}}`$)

Because both the primary two-phase loop ($`R_{\text{loop}}`$) and the parallel solid structural shunt ($`R_{\text{shunt}}`$) reject heat across the same external cold face $`A_{\text{base}}`$ into ambient through $`R_{\text{cold}} = (h_{\text{cold}} A_{\text{base}})^{-1}`$, the unique thermodynamically consistent junction-to-ambient network is:
$$\tilde{R}_{\text{VC}} = \tilde{R}_{\text{int, VC}} + \tilde{R}_{\text{cold}}, \qquad \frac{1}{\tilde{R}_{\text{int, VC}}} = \frac{1}{\tilde{R}_{\text{loop}}} + \frac{1}{\tilde{R}_{\text{shunt}}}. \tag{3.2}$$
*(Verification of physical limits: as $`\tilde{R}_{\text{loop}} \to 0`$, $`\tilde{R}_{\text{VC}} \to \tilde{R}_{\text{cold}}`$; as $`\tilde{R}_{\text{loop}} \to \infty`$, $`\tilde{R}_{\text{VC}} \to \tilde{R}_{\text{shunt}} + \tilde{R}_{\text{cold}} > \tilde{R}_{\text{solid}}`$; as $`\alpha_c \to 0`$, $`\tilde{R}_{\text{loop}} \to \infty`$ and $`\tilde{R}_{\text{shunt}} \to \tilde{R}_{\text{solid, int}}`$, recovering $`\tilde{R}_{\text{VC}} \to \tilde{R}_{\text{solid}}`$ identically.)*

#### A. Primary Two-Phase Loop ($`\tilde{R}_{\text{loop}}`$)
$$\tilde{R}_{\text{loop}} = \underbrace{\left(\tilde{R}_{\text{evap, 2-layer}} + \tilde{R}_{\text{men, e}} + \tilde{R}_{\text{int, e}}\right)}_{\tilde{R}_{\text{evap, total}}} + \tilde{R}_{\text{vap}} + \tilde{R}_{\text{int, c}} + \tilde{R}_{\text{film, c}} + \tilde{R}_{\text{wick, c}} + \tilde{R}_{\text{spread, c}}. \tag{3.3}$$

1. **Coupled Two-Layer Evaporator Spreading, Micro-Meniscus, and Schrage Interface ($`\tilde{R}_{\text{evap, total}}`$):**
   At the evaporating vapour–wick interface $`z = t_{\text{wall, e}} + t_{\text{wick, e}}`$, the micro-meniscus conduction film $`R_{\text{men, e}}'' = C_{\text{men}} r_{p,e} / k_l`$ and the kinetic Schrage resistance $`R_{\text{int, e}}'' = h_{\text{int}}^{-1}`$ act locally in series across the active non-pillar surface fraction $`(1 - f_{\text{pil}})`$, defining the local Robin interfacial Biot number:
   $$\text{Bi}_e = (1 - f_{\text{pil}})\left(\frac{C_{\text{men}}\tilde{r}_{p,e}}{\kappa} + \frac{1}{\text{Bi}_{\text{int}}}\right)^{-1}. \tag{3.4}$$
   Evaluating the exact two-layer composite Muzychka series (2.4), (2.6) with Layer 1 $`(\tilde{t}_{\text{wall, e}}, 1)`$, Layer 2 $`(\tilde{t}_{\text{wick, e}}, \tilde{k}_{\text{eff, e}})`$, and Robin conductance $`\text{Bi}_e`$ captures lateral conduction along both shell and wick together with coupled meniscus and kinetic evaporation resistance with zero double-counting (converging continuously to $`(\tilde{R}_{\text{men, e}}'' + \tilde{R}_{\text{int, e}}'') / [(1-f_{\text{pil}})\epsilon_h]`$ as $`\tilde{t}_{\text{wall, e}}, \tilde{t}_{\text{wick, e}} \to 0`$).
2. **Effective Wick Thermal Conductivity ($`\tilde{k}_{\text{eff, i}} = k_{\text{eff, i}} / k_s`$):**
   Bounded universally across all isotropic and anisotropic porous architectures by:
   $$\tilde{k}_{\text{eff, W+}}(\varepsilon) = 1 - \varepsilon(1 - \kappa) \;\; (\text{Wiener upper}), \qquad \tilde{k}_{\text{eff, HS+}}(\varepsilon) = \frac{2 + \kappa - 2\varepsilon(1 - \kappa)}{2 + \kappa + \varepsilon(1 - \kappa)} \;\; (\text{HS upper}),$$
   $$\tilde{k}_{\text{eff, HS-}}(\varepsilon) = \kappa\,\frac{2\kappa + 1 + 2(1 - \varepsilon)(1 - \kappa)}{2\kappa + 1 - (1 - \varepsilon)(1 - \kappa)} \;\; (\text{HS lower}). \tag{3.5}$$
   For all $\varepsilon \in (0, 1)$ and $\kappa \in (0, 1)$, $`\kappa < \tilde{k}_{\text{eff, HS-}}(\varepsilon) < \tilde{k}_{\text{eff, HS+}}(\varepsilon) < \tilde{k}_{\text{eff, W+}}(\varepsilon) < 1`$.
3. **Vapour Core Transport Resistance ($`\tilde{R}_{\text{vap}}`$):**
   By the Clausius–Clapeyron relation $`\Delta T_{\text{vap}} = \frac{T_{\text{sat}} v_{fg}}{h_{fg}} \Delta P_{\text{vap}}`$ with total vapour pressure drop $`\Delta P_{\text{vap}} = \Delta P_{\text{visc, Poiseuille}} + \Delta P_{\text{pillars, drag}} + \Delta P_{\text{inertia}}`$:
   * Parallel-plate laminar Poiseuille flow with first-order Maxwell Knudsen slip $(1 + 6\,\text{Kn})$, $`\text{Kn} = \tilde{\lambda}_{\text{mfp}} / \tilde{t}_{\text{vap}}`$:
     $$\Delta P_{\text{visc, Poiseuille}} = \frac{12 \mu_v Q L_{\text{eff}}}{\rho_v h_{fg} W_{c,\text{eff}} t_{\text{vap}}^3 (1 + 6\,\text{Kn})}.$$
   * Transverse Stokes/Hele-Shaw drag across cylindrical support pillars of area fraction $`f_{\text{pil}}`$ and buckling-constrained diameter $`d_{\text{pil}} = \gamma_{\text{pil}} t_{\text{vap}}`$ ($`\gamma_{\text{pil}} \ge 1`$, Sangani–Acrivos periodic square array):
     $$\Delta P_{\text{pillars, drag}} = \xi_{\text{pil}}\,\frac{12 \mu_v Q L_{\text{eff}}}{\rho_v h_{fg} W_{c,\text{eff}} t_{\text{vap}}^3}, \qquad \xi_{\text{pil}}(f_{\text{pil}}, \gamma_{\text{pil}}) = \begin{cases} 0, & f_{\text{pil}} = 0 \\ \dfrac{4 f_{\text{pil}}}{3 \gamma_{\text{pil}}^2 \Phi(f_{\text{pil}})}, & f_{\text{pil}} > 0 \end{cases}$$
     where $\Phi(f) = -\frac{1}{2}\ln f - 0.738 + f - 0.887 f^2 + 2.038 f^3 > 0$ for all $f \in (0, 0.25]$.
   * Net dynamic acceleration/deceleration pressure loss $`\Delta P_{\text{inertia}} = C_{\text{inert}} \frac{\rho_v u_v^2}{2} = \frac{C_{\text{inert}} Q^2}{2 \rho_v h_{fg}^2 W_{c,\text{eff}}^2 t_{\text{vap}}^2}`$, where $`C_{\text{inert}} = 2\beta_m(1 - \eta_{\text{rec}}) \in [0, 2.4]`$ ($`C_{\text{inert}} = 0`$ for ideal reversible recovery; $`C_{\text{inert}} = 2.4`$ for zero recovery of parabolic momentum flux $`\beta_m = 6/5`$).

   In dimensionless form:
   $$\tilde{R}_{\text{vap}} = \frac{12 \Pi_v \Lambda}{\tilde{W}_{c,\text{eff}} \tilde{t}_{\text{vap}}^3}\left(\frac{1}{1 + 6\,\text{Kn}} + \xi_{\text{pil}}\right) + \frac{C_{\text{inert}} \Pi_{\text{inert}}}{2 \tilde{W}_{c,\text{eff}}^2 \tilde{t}_{\text{vap}}^2}. \tag{3.6}$$
4. **Condenser Phase-Change, Film, Wick, and Wall Spreading Resistances:**
   $$\tilde{R}_{\text{int, c}} = \frac{1}{\text{Bi}_{\text{int}}\,(1 - f_{\text{pil}})\alpha_c}, \qquad \tilde{R}_{\text{film, c}} = \frac{\tilde{\delta}_{\text{film, c}}}{\kappa\,(1 - f_{\text{pil}})\alpha_c}, \qquad \tilde{R}_{\text{wick, c}} = \frac{\tilde{t}_{\text{wick, c}}}{\tilde{k}_{\text{eff, c}}\,(1 - f_{\text{pil}})\alpha_c}. \tag{3.7}$$
   The condenser wall conduction + 3D spreading from the active condenser footprint $`\tilde{A}_{\text{cond, eff}} = (1 - f_{\text{pil}})\alpha_c`$ (concentric rectangle $`\sqrt{(1-f_{\text{pil}})\alpha_c}\,\tilde{L}_b \times \sqrt{(1-f_{\text{pil}})\alpha_c}\,\tilde{W}_b`$) to the full base $`\tilde{L}_b \times \tilde{W}_b`$ under $\text{Bi}$ is:
   $$\tilde{R}_{\text{spread, c}} = \tilde{R}_1^{(c)}\!\left(\tilde{t}_{\text{wall, c}}, \text{Bi}\right) - \frac{1}{\text{Bi}} = \tilde{t}_{\text{wall, c}} + \sum_{(m,n)\ne(0,0)} w_{mn}^{(c)} \tilde{Z}_1\!\left(\tilde{\beta}_{mn}; \tilde{t}_{\text{wall, c}}, \text{Bi}\right). \tag{3.8}$$

#### B. Dirichlet-Consistent 3D Parallel Solid Structural Shunt ($`\tilde{R}_{\text{shunt}}`$)

In the absence of working-fluid transport ($`\tilde{R}_{\text{loop}} = \infty`$), heat conducts from $`A_{\text{heat}}`$ to the cold face through the hollow solid structural skeleton (evaporator and condenser walls, perimeter frame $`A_{\text{frame}}`$, and internal support pillars $`f_{\text{pil}} A_{\text{cond}}`$ with conductivity $`k_{\text{pil}} \le k_s`$).
* **Through-plane effective conductivity** (exact parallel sum of $`R_{\text{frame}} = \frac{t_{\text{total}}}{k_s A_{\text{frame}}}`$ and $`R_{\text{pil}} = \frac{t_{\text{total}}}{k_{\text{pil}} f_{\text{pil}} A_{\text{cond}}}`$):
  $$\tilde{k}_{z,\text{shunt}} = \phi_{\text{shunt}} \equiv (1 - \alpha_c) + \frac{k_{\text{pil}}}{k_s} f_{\text{pil}} \alpha_c \in (0, 1), \qquad \tilde{R}_{\text{shunt, 1D}} = \frac{\tau_t}{\phi_{\text{shunt}}} = \left(\frac{1}{\tilde{R}_{\text{frame}}} + \frac{1}{\tilde{R}_{\text{pil}}}\right)^{-1}. \tag{3.9}$$
* **In-plane effective conductivity** (Wiener upper bound for continuous wall + frame lateral paths across $`t_{\text{total}}`$):
  $$\tilde{k}_{xy,\text{shunt}} = \frac{\tilde{t}_{\text{wall, e}} + \tilde{t}_{\text{wall, c}}}{\tau_t} + (1 - \alpha_c)\left(1 - \frac{\tilde{t}_{\text{wall, e}} + \tilde{t}_{\text{wall, c}}}{\tau_t}\right) = 1 - \alpha_c\left(1 - \frac{\tilde{t}_{\text{wall, e}} + \tilde{t}_{\text{wall, c}}}{\tau_t}\right) < 1. \tag{3.10}$$

Applying the exact orthotropic Muzychka transformation (2.5)–(2.6) gives:
$$\tilde{R}_{\text{shunt}} = \tilde{R}_{\text{ortho}}\!\left(\tau_t, \tilde{k}_{xy,\text{shunt}}, \phi_{\text{shunt}}, \text{Bi}\right) - \frac{1}{\text{Bi}}. \tag{3.11}$$
*Remark (Resolution of the 1D Frame-Shortcut Paradox):* If bare 1D $`(R_{\text{frame}}^{-1} + R_{\text{pil}}^{-1})^{-1}`$ were placed directly in parallel with $`R_{\text{loop}}`$ for a localized hotspot ($`\epsilon_h \ll 1`$), a hollow evacuated box would falsely exhibit $`R_{\text{VC}} \ll R_{\text{solid}}`$ by orders of magnitude, violating Dirichlet's principle of heat conduction. Formulation (3.11) reduces identically to $`R_{\text{frame}} \parallel R_{\text{pil}}`$ at $`\epsilon_h = 1`$, converges continuously to $`\tilde{R}_{\text{solid, int}}`$ as $`\alpha_c \to 0`$, and obeys the strict Dirichlet inequality proved next.

**Theorem 3.1 (Strict Structural Shunt Ratio Floor).**
*Under the base orientation convention $`\beta_b = L_b / W_b \ge 1`$ (so $`\tilde{\beta}_{\min} = \pi/\sqrt{\beta_b}`$), let $`\gamma_{\text{shunt}} \equiv \max(\tilde{k}_{xy,\text{shunt}}, \phi_{\text{shunt}}) \in (0, 1)`$. For every geometry, heater position, $`\tau_t > 0`$, and $\text{Bi} > 0$:*
$$\tilde{R}_{\text{shunt}} \;\ge\; \rho_{\text{shunt}}\,\tilde{R}_{\text{solid, int}}, \qquad \rho_{\text{shunt}} \equiv \frac{(\gamma_{\text{shunt}} x_* + u_{\min})(1 + x_* u_{\min})}{\gamma_{\text{shunt}}(x_* + u_{\min})(1 + \gamma_{\text{shunt}} x_* u_{\min})} > 1, \tag{3.12}$$
*where $`u_{\min} = \tanh\!\left(\frac{\pi \tau_t}{\sqrt{\beta_b}}\right)`$ and $`x_* = \max\!\left(\frac{\pi}{\text{Bi}\sqrt{\beta_b}},\, \gamma_{\text{shunt}}^{-1/2}\right)`$.*

*Proof.* Since $`\tilde{k}_{xy,\text{shunt}} \le \gamma_{\text{shunt}}`$ and $`\phi_{\text{shunt}} \le \gamma_{\text{shunt}}`$, Lemma 2.1(2) yields $`\tilde{Z}_{\text{ortho}}(\tilde{\zeta}) \ge \tilde{Z}_1(\tilde{\zeta}; \tau_t, \text{Bi}/\gamma_{\text{shunt}})/\gamma_{\text{shunt}}`$. For any $`\tilde{\zeta} \ge \tilde{\beta}_{\min} = \pi/\sqrt{\beta_b}`$, let $`x = \tilde{\zeta}/\text{Bi} \ge \pi/(\text{Bi}\sqrt{\beta_b})`$ and $`u = \tanh(\tilde{\zeta}\tau_t) \ge u_{\min}`$. The modal impedance ratio is:
$$g(x, u) \equiv \frac{\tilde{Z}(\tilde{\zeta}; \gamma_{\text{shunt}})}{\tilde{Z}(\tilde{\zeta}; 1)} = \frac{1}{\gamma_{\text{shunt}}}\cdot\frac{\gamma_{\text{shunt}} + u^2 + u(\gamma_{\text{shunt}} x + x^{-1})}{1 + \gamma_{\text{shunt}} u^2 + u(\gamma_{\text{shunt}} x + x^{-1})}.$$
First, $`\frac{\partial \ln g}{\partial u} = \frac{(1 - \gamma_{\text{shunt}}) x}{(\gamma_{\text{shunt}} x + u)(x + u)} + \frac{(1 - \gamma_{\text{shunt}}) x}{(1 + xu)(1 + \gamma_{\text{shunt}} x u)} > 0`$, so $g$ is strictly increasing in $`u \ge u_{\min}`$. Second, since $`1 + \gamma_{\text{shunt}} u^2 > \gamma_{\text{shunt}} + u^2`$, $g$ is strictly increasing in $`s(x) = \gamma_{\text{shunt}} x + x^{-1}`$, which is minimized on $`[x_{\min}, \infty)`$ at $`x_* = \max(x_{\min}, \gamma_{\text{shunt}}^{-1/2})`$. Thus $`g(x, u) \ge g(x_*, u_{\min}) = \rho_{\text{shunt}} > 1`$ for every $(m, n) \ne (0, 0)$. For the $(0, 0)$ mode, $`\frac{\tau_t}{\phi_{\text{shunt}}} \ge \frac{\tau_t}{\gamma_{\text{shunt}}} > \rho_{\text{shunt}}\tau_t`$ since $`g(x, u) < g(x, 1) = \gamma_{\text{shunt}}^{-1}`$. Summing over all $(m, n)$ gives (3.12). $\square$

**Corollary 3.1a (Uniform Wall-Dominated Dry-Chamber Shunt Floor).**
*For any wall thickness allocation $`\tilde{t}_{\text{wall, e}} + \tilde{t}_{\text{wall, c}} \le \tau_t`$ — including the wall-dominated dry limit $`\tau_{\text{core}} \to 0^+`$ ($`\tilde{k}_{xy,\text{shunt}} \to 1`$, $`\tilde{k}_{z,\text{shunt}} = \phi_{\text{shunt}} \in (0, 1)`$) — let $`s \equiv \sqrt{\phi_{\text{shunt}}} \in (0, 1)`$, $`c \equiv \text{Bi}\,\tau_t > 0`$, and $a \equiv \operatorname{atanh}(s) > 0$. Then:*
$$\tilde{R}_{\text{shunt}} \;\ge\; \tilde{R}_{\text{dry, LB}} \equiv \rho_{\text{dry}}(\phi_{\text{shunt}}, c)\,\tilde{R}_{\text{solid, int}} \;>\; \tilde{R}_{\text{solid, int}}, \tag{3.12a}$$
*where:*
$$\rho_{\text{dry}}(\phi, c) \equiv \min\!\left\{\frac{1 + \tanh(c/s)}{1 + s\tanh(c/s)},\;\; 1 + \frac{(1-\phi)cs/a}{\phi(1 + cs/a)},\;\; 1 + \frac{c(1-s)}{s(2a+c)},\;\; 1 + \min\!\left(\frac{1-s}{s},\, \frac{1-s^2}{1+s^2}\right)\right\} > 1.$$

*Proof.* By Lemma 2.1(2), $`\tilde{R}_{\text{shunt}}`$ is minimized over wall allocations at $`\tilde{k}_{xy,\text{shunt}} = 1`$. Writing $`v = \tilde{\zeta}\tau_t > 0`$, $`t_1 = \frac{\tanh v}{v}`$, $`y = c t_1 > 0`$, $w = v\tanh v > 0$, and $\theta = \frac{s\tanh(v/s)}{\tanh v} \in \big(s,\, \min(1, s/\tanh v)\big)$, the exact modal impedance ratio is $`g_{\text{dry}}(v) = \frac{(\phi + \theta y)(c + w)}{\phi(1 + y)(c + \theta w)} > 1`$. Because $\frac{\partial}{\partial \theta}\!\left(\frac{\phi + \theta y}{c + \theta w}\right)$ has the sign of $c^2 - \phi v^2$: (i) for $v \le c/s$, $\theta > s$ yields $`g_{\text{dry}}(v) \ge \frac{s + y}{s(1 + y)} \ge \frac{1 + \tanh(c/s)}{1 + s\tanh(c/s)}`$ since $y \ge s\tanh(c/s)$; (ii) for $v \ge c/s$ with $v \le a$ ($\tanh v \le s$), $\theta < 1$ yields $`g_{\text{dry}}(v) \ge \frac{\phi + y}{\phi(1 + y)} \ge 1 + \frac{(1-\phi)cs/a}{\phi(1 + cs/a)}`$; (iii) for $v \ge \max(c/s, a)$, $\theta < s/\tanh v$ cancels $(sv + c)$ identically to give $`g_{\text{dry}}(v) > \frac{c + v\tanh v}{s(v + c\tanh v)}`$, which exceeds $1 + \frac{c(1-s)}{s(2a+c)}$ on $[a, 2a]$ (where $\tanh v \ge s$) and exceeds $1 + \min\!\left(\frac{1-s}{s}, \frac{1-s^2}{1+s^2}\right)$ for $v \ge 2a$ (where $\tanh v \ge \frac{2s}{1+s^2}$). For the $(0,0)$ mode, $`\frac{\tau_t}{\phi} > \frac{\tau_t}{s} > \rho_{\text{dry}}\tau_t`$. Summing over all modes yields (3.12a). $\square$

*Note on Pillar Monotonicity:* Increasing $`f_{\text{pil}}`$ degrades $`\tilde{R}_{\text{loop}}`$ (condenser blockage and pillar drag) but improves $`\tilde{R}_{\text{shunt}}`$ when $`k_{\text{pil}} > 0`$. Consequently, to guarantee $`\tilde{R}_{\text{VC, min}} \le \tilde{R}_{\text{VC, max}}`$ universally across both feasible and choked regimes, the strict lower bound evaluates $`\tilde{R}_{\text{loop}}`$ at $`f_{\text{pil}} = 0`$ and $`\tilde{R}_{\text{shunt}}`$ with best-case solid pillars $`k_{\text{pil}} = k_s`$ at the chamber's pillar fraction $`f_{\text{pil}}`$, while the conservative upper bound evaluates $`\tilde{R}_{\text{loop}}`$ at $`f_{\text{pil}} = 0.05`$ and $`\tilde{R}_{\text{shunt}}`$ with conservative non-shunting/porous pillars ($`k_{\text{pil}} = 0`$ or $`k_{\text{eff, HS-}}`$).

### 3.3 Self-Consistent Saturation Temperature Energy Balance and Temperature-Envelope Theorem

At every operating state $`(T_{\text{amb}}, Q, \text{Bi})`$, the heat carried by the two-phase loop is $`Q_{\text{loop}} = Q\,\frac{R_{\text{shunt}}}{R_{\text{loop}} + R_{\text{shunt}}}`$, and the saturation temperature $`T_{\text{sat}}`$ satisfies the self-consistent condenser-to-ambient energy balance:
$$T_{\text{sat}} = T_{\text{amb}} + Q R_{\text{cold}} + Q_{\text{loop}}\left(R_{\text{int, c}} + R_{\text{film, c}} + R_{\text{wick, c}} + R_{\text{spread, c}}\right). \tag{3.13}$$

**Theorem 3.2 (Unconditional Self-Consistent Saturation Temperature Envelope).**
*For any feasible vapour chamber design satisfying (3.13) with $`R_{\text{cond, tot}} \ge 0`$:*
$$T_{\text{cold}} \equiv T_{\text{amb}} + Q R_{\text{cold}} \;\le\; T_{\text{sat}} \;\le\; T_{\text{amb}} + Q R_{\text{VC}}. \tag{3.14}$$
*In particular, any self-consistent vapour chamber design that outperforms the thickness-matched solid plate ($`R_{\text{VC}} < R_{\text{solid}}`$) MUST operate within the unconditional compact temperature interval:*
$$T_{\text{sat}} \in \mathcal{I}_{\text{cross}} \equiv \left[T_{\text{cold}}, \;\; T_{\text{amb}} + Q R_{\text{solid, UB}}\right], \tag{3.15}$$
*where $`R_{\text{solid, UB}} \ge R_{\text{solid}}`$ is the rigorous Parseval upper bound (2.19). (If additionally $`\tilde{\delta}_{\text{film, c}} = 0`$ and $`f_{\text{pil}} = 0`$, $`T_{\text{sat}} \le T_{\text{cold}} + Q R_{\text{cond, UB}}`$ also holds.) For numerical certification against a tabulated fluid database $`[T_{\min}, T_{\max}]`$, $`\mathcal{I}_{\text{cross}} \subset [T_{\min}, T_{\max}]`$ is required; otherwise the certificate returns undecided.*

*Proof.* Since $`Q_{\text{loop}} \ge 0`$ and $`R_{\text{cond, tot}} \equiv R_{\text{int, c}} + R_{\text{film, c}} + R_{\text{wick, c}} + R_{\text{spread, c}} \ge 0`$, $`T_{\text{sat}} \ge T_{\text{cold}}`$. Because $`R_{\text{cond, tot}} \le R_{\text{loop}}`$ and $`Q_{\text{loop}} R_{\text{loop}} = Q R_{\text{int, VC}}`$, we have $`T_{\text{sat}} \le T_{\text{amb}} + Q(R_{\text{cold}} + R_{\text{int, VC}}) = T_{\text{amb}} + Q R_{\text{VC}}`$. Whenever $`R_{\text{VC}} < R_{\text{solid}} \le R_{\text{solid, UB}}`$, (3.15) follows immediately without any flush-meniscus assumption. $\square$

*Physical significance (Self-Heating Unchoking Feedback):* At cold $`T_{\text{amb}}`$ and high $\text{Bi}$, intentionally adding condenser resistance raises $`T_{\text{sat}}`$, which increases $`\rho_v(T_{\text{sat}})`$ and $`P_v(T_{\text{sat}})`$ exponentially via Clausius–Clapeyron and can unchoke a low-pressure vapour core. Theorem 3.2 guarantees that even accounting for this nonlinear self-heating feedback, no vapour chamber can ever beat the solid spreader if $`\min_{T \in \mathcal{I}_{\text{cross}}} R_{\text{analytical, min}}(T) \ge R_{\text{solid}}`$.

---

## 4. Five Coupled Physical Transport Limits in Dimensionless Form (with Parallel Branch Bypass)

Because the two-phase loop and the structural shunt act in parallel, the actual heat flow carried by the two-phase loop is $`Q_{\text{loop}} = \eta_{\text{loop}} Q`$, where $`\eta_{\text{loop}} = \frac{\tilde{R}_{\text{shunt}}}{\tilde{R}_{\text{loop}} + \tilde{R}_{\text{shunt}}} \in (0, 1]`$. All five two-phase transport limits below act on $`Q_{\text{loop}}`$ (so the $Q$-proportional groups $`N_{\text{cap}}, N_{\text{vap, cap}}, N_{\text{sonic}}, N_{\text{visc}}, N_{\text{ent}}, N_{\text{boil}}`$ and $`\Pi_{\text{inert}}`$ are evaluated at $`Q_{\text{loop}}`$, and $`\text{We}_l, \text{We}_v \propto Q_{\text{loop}}^2`$).

**Lemma 4.1 (Branch-Bypass Minimum Flow Floor).**
*Any design outperforming the thickness-matched solid plate ($`\tilde{R}_{\text{int, VC}} < \tilde{R}_{\text{solid, int}}`$) with $`\tilde{R}_{\text{shunt}} \ge \rho_{\text{shunt}}\,\tilde{R}_{\text{solid, int}}`$ ($`\rho_{\text{shunt}} > 1`$) MUST carry at least the minimum loop heat fraction:*
$$\eta_{\text{loop}} = 1 - \frac{\tilde{R}_{\text{int, VC}}}{\tilde{R}_{\text{shunt}}} \;>\; 1 - \frac{\tilde{R}_{\text{solid, int}}}{\rho_{\text{shunt}}\,\tilde{R}_{\text{solid, int}}} = \frac{\rho_{\text{shunt}} - 1}{\rho_{\text{shunt}}} \;\equiv\; \eta_{\text{loop, min}} > 0. \tag{4.0}$$
*Starting from the unconditional dry floor $`\rho_0 = \rho_{\text{dry}}(\phi_{\text{shunt}}, \text{Bi}\tau_t) > 1`$ (Corollary 3.1a), iterating $`\eta_{\text{loop, min}}`$ and $`\rho_{\text{shunt}}`$ gives a non-circular monotone lower bound on $`Q_{\text{loop}}`$ so shunt bypass can never invalidate a choking or capillary certificate.*

Any admissible design $`(\varepsilon_e, \varepsilon_c, \tilde{r}_{p,e}, \tilde{r}_{p,c}, \tilde{t}_{\text{wall, e}}, \tilde{t}_{\text{wick, e}}, \tilde{t}_{\text{vap}}, \tilde{t}_{\text{wick, c}}, \tilde{t}_{\text{wall, c}})`$ with wick permeability $`K_i = \frac{\varepsilon_i r_{p,i}^2}{8\tau_i}`$ ($`\tau_i \ge 1`$) and geometric pore realizability $`2 \tilde{r}_{p,i} \le \tilde{t}_{\text{wick, i}}`$ ($i \in \{e, c\}$) must simultaneously satisfy:

1. **Capillary Loop Limit (2D Radial Convergence + Bulk Darcy + Forchheimer + Vapour + Gravity):**
   Integrating axisymmetric radial Darcy inflow into hotspot radius $`\tilde{r}_h = \sqrt{\epsilon_h/\pi}`$ over convergence angle $`\Omega_{\text{conv}} = 2\pi / M_{\text{conv}}`$ together with bulk return across $\Lambda/2$ per wick defines the dimensionless liquid flow geometry factors:
   $$G_{\text{liq, e}} = \frac{M_{\text{conv}}}{4\pi}\ln\!\left(\frac{1}{\epsilon_h}\right) + \frac{\Lambda}{2\tilde{W}_{c,\text{eff}}}, \qquad G_{\text{liq, c}} = \frac{\Lambda}{2\tilde{W}_{c,\text{eff}}}. \tag{4.1}$$
   Including quadratic Forchheimer drag $`\Delta P_{\text{Forch}} = \frac{\rho_l c_F}{\sqrt{K}} u^2 L_{\text{eff}}`$ (radial + bulk) and hydrostatic head $`\Delta P_{\text{grav}} = \rho_l g L_{\text{eff}} \sin\phi`$, nondimensionalizing every pressure by $`\sigma / D_b`$ yields:
   $$\frac{8 \tau_e N_{\text{cap}} G_{\text{liq, e}}}{\varepsilon_e \tilde{r}_{p,e}^2 \tilde{t}_{\text{wick, e}}} + \frac{8 \tau_c N_{\text{cap}} G_{\text{liq, c}}}{\varepsilon_c \tilde{r}_{p,c}^2 \tilde{t}_{\text{wick, c}}} + \Delta \tilde{P}_{\text{Forch}} + \Delta \tilde{P}_{\text{vap}} + \text{Bo}_L \sin\phi \;\le\; \frac{2\cos\theta_{\text{rec}}}{\tilde{r}_{p,e}}, \tag{4.2}$$
   where:
   $$\Delta \tilde{P}_{\text{vap}} = \frac{12 N_{\text{vap, cap}}\Lambda}{\tilde{W}_{c,\text{eff}} \tilde{t}_{\text{vap}}^3}\left(\frac{1}{1 + 6\,\text{Kn}} + \xi_{\text{pil}}\right) + \frac{C_{\text{inert}}}{2}\,\text{We}_v\,\frac{1}{\tilde{W}_{c,\text{eff}}^2 \tilde{t}_{\text{vap}}^2}, \qquad \text{We}_v \equiv \frac{Q^2}{\rho_v \sigma h_{fg}^2 D_b^3}, \tag{4.3}$$
   $$\Delta \tilde{P}_{\text{Forch}} = c_F \text{We}_l \left[\frac{\sqrt{8\tau_e}}{\sqrt{\varepsilon_e}\,\tilde{r}_{p,e}\tilde{t}_{\text{wick, e}}^2}\left(\frac{M_{\text{conv}}^2}{4\pi^2 \tilde{r}_h} + \frac{\Lambda}{2\tilde{W}_{c,\text{eff}}^2}\right) + \frac{\sqrt{8\tau_c}}{\sqrt{\varepsilon_c}\,\tilde{r}_{p,c}\tilde{t}_{\text{wick, c}}^2}\frac{\Lambda}{2\tilde{W}_{c,\text{eff}}^2}\right], \qquad \text{We}_l \equiv \frac{Q^2}{\rho_l \sigma h_{fg}^2 D_b^3}. \tag{4.4}$$
2. **Sonic Choking Limit:**
   $$\tilde{t}_{\text{vap}} \;\ge\; \tilde{t}_{\text{vap, sonic}} \equiv \frac{N_{\text{sonic}}}{\tilde{W}_{c,\text{eff}}}. \tag{4.5}$$
3. **Viscous Vapour Limit (Busse):**
   $$\tilde{t}_{\text{vap}} \;\ge\; \tilde{t}_{\text{vap, visc}} \equiv \left(\frac{N_{\text{visc}}\Lambda}{\tilde{W}_{c,\text{eff}}}\right)^{1/3}. \tag{4.6}$$
4. **Entrainment Shear Limit:**
   $$\tilde{t}_{\text{vap}} \;\ge\; \tilde{t}_{\text{vap, ent}}(\tilde{r}_{p,e}) \equiv \frac{N_{\text{ent}}}{\tilde{W}_{c,\text{eff}}}\sqrt{\tilde{r}_{p,e}} \qquad \Longleftrightarrow \qquad \tilde{r}_{p,e} \;\le\; \left(\frac{\tilde{W}_{c,\text{eff}}\tilde{t}_{\text{vap}}}{N_{\text{ent}}}\right)^2. \tag{4.7}$$
5. **Boiling (Film-Crisis) Limit:**
   $$\tilde{t}_{\text{wick, e}} \;\le\; \frac{\epsilon_h \tilde{k}_{\text{eff, e}}}{N_{\text{boil}}}. \tag{4.8}$$

---

## 5. Rigorous Symbolic Derivation of the Strict Analytical Lower Bound ($`R_{\text{analytical, min}} \le R_{\text{VC, min}}`$)

Under the best-case physical parameters of $`R_{\text{VC, min}}`$ ($`\kappa = k_l/k_s \in (0, 1)`$, $`\tilde{k}_{\text{eff, i}} = \tilde{k}_{\text{eff, W+}}(\varepsilon_i) = 1 - \varepsilon_i(1-\kappa)`$, $`\tau_e = \tau_c = 1`$, $`c_F = 0`$, $`\cos\theta_{\text{rec}} = 1`$, $\phi = 0^\circ$, $`\sigma_c = 1`$, $`C_{\text{men}} = 0.10`$, $`\tilde{\delta}_{\text{film, c}} = 0`$, $`f_{\text{pil}} = 0`$ in loop so $`\tilde{W}_{c,\text{eff}} = \tilde{W}_c = \sqrt{\alpha_c/\beta_b}`$, $`C_{\text{inert}} = 0`$, $`r_n = 1.0\ \mu\text{m}`$, and structural wall floor $`\tilde{t}_{\text{wall, min}} \ge 0`$, with $`\tilde{t}_{\text{wall, min}} = 0`$ giving the pure theoretical floor), every feasible design at saturation state $`T_{\text{sat}}`$ must obey the reduced capillary loop inequality obtained by multiplying (4.2) by $`\tilde{r}_{p,e} > 0`$:
$$\frac{A_e}{\tilde{r}_{p,e}} + \left(B_c + B_v\right)\tilde{r}_{p,e} \;\le\; 2, \tag{5.1}$$
where all three coefficients are strictly positive:
$$A_e \equiv \frac{8 N_{\text{cap}} G_{\text{liq, e}}}{\varepsilon_e \tilde{t}_{\text{wick, e}}}, \qquad B_c \equiv \frac{8 N_{\text{cap}} G_{\text{liq, c}}}{\varepsilon_c \tilde{r}_{p,c}^2 \tilde{t}_{\text{wick, c}}}, \qquad B_v \equiv \frac{12 N_{\text{vap, cap}}\Lambda}{\tilde{W}_c \tilde{t}_{\text{vap}}^3(1 + 6\,\text{Kn})}. \tag{5.2}$$

### 5.1 Exact Elimination of Free Pore Radii and Porosities via AM–GM

**Proposition 5.1 (Necessary Design-Space Floors).**
*Every design satisfying (4.5)–(4.8) and (5.1) with $`2\tilde{r}_{p,i} \le \tilde{t}_{\text{wick, i}}`$ and $`\varepsilon_i \in (0, 1]`$ MUST satisfy all of the following strict closed-form inequalities:*

1. **Direct Sonic–Viscous Vapour Floor:**
   $$\tilde{t}_{\text{vap}} \;\ge\; \tilde{t}_{\text{vap, 0}} \equiv \max\!\left(\frac{N_{\text{sonic}}}{\tilde{W}_c}, \;\; \left(\frac{N_{\text{visc}}\Lambda}{\tilde{W}_c}\right)^{1/3}\right). \tag{5.3}$$
2. **Minimum Evaporator Wick Thickness:** Dropping $`B_c, B_v > 0`$ in (5.1) gives $`\varepsilon_e \tilde{r}_{p,e} \tilde{t}_{\text{wick, e}} > 4 N_{\text{cap}} G_{\text{liq, e}}`$. Since $`\varepsilon_e \le 1`$ and $`\tilde{r}_{p,e} \le \frac{1}{2}\tilde{t}_{\text{wick, e}}`$:
   $$\tilde{t}_{\text{wick, e}} \;>\; \sqrt{8 N_{\text{cap}} G_{\text{liq, e}}}. \tag{5.4}$$
3. **Exact AM–GM Pore-Elimination Identity:** Applying AM–GM to (5.1), $`2 \ge \frac{A_e}{\tilde{r}_{p,e}} + (B_c + B_v)\tilde{r}_{p,e} \ge 2\sqrt{A_e(B_c + B_v)}`$, squaring yields:
   $$A_e(B_c + B_v) \;\le\; 1 \quad \Longrightarrow \quad A_e B_c < 1 \;\;\text{and}\;\; A_e B_v < 1. \tag{5.5}$$
4. **Minimum Total Wick Thickness (4-Term AM–GM):** Using $`\tilde{r}_{p,c} \le \frac{1}{2}\tilde{t}_{\text{wick, c}}`$ in $`A_e B_c < 1`$ gives:
   $$\varepsilon_e \varepsilon_c \, \tilde{t}_{\text{wick, e}} \tilde{t}_{\text{wick, c}}^3 \;>\; 256 \, N_{\text{cap}}^2 G_{\text{liq, e}} G_{\text{liq, c}}. \tag{5.6}$$
   Because $`\varepsilon_e, \varepsilon_c \le 1`$, weighted 4-term AM–GM on $`\tilde{t}_{\text{wick, e}} + 3(\frac{1}{3}\tilde{t}_{\text{wick, c}})`$ gives the pore- and porosity-independent total wick floor:
   $$\tilde{t}_{\text{wick, e}} + \tilde{t}_{\text{wick, c}} \;\ge\; 4\left(\frac{\tilde{t}_{\text{wick, e}} \tilde{t}_{\text{wick, c}}^3}{27}\right)^{1/4} \;>\; \tilde{t}_{\text{wick, tot, 0}} \equiv \frac{16}{3^{3/4}}\sqrt{N_{\text{cap}}}\,\left(G_{\text{liq, e}} G_{\text{liq, c}}\right)^{1/4}. \tag{5.7}$$
5. **Minimum Evaporator Pore Radius (Capillary–Boiling–Thickness Coupling):** By (4.8), $`\varepsilon_e \tilde{t}_{\text{wick, e}} \le \frac{\epsilon_h}{N_{\text{boil}}} \varepsilon_e[1 - \varepsilon_e(1-\kappa)] \le \frac{\epsilon_h M_{\text{boil}}(\kappa)}{N_{\text{boil}}}`$, where $`M_{\text{boil}}(\kappa) \equiv \max_{\varepsilon \in [0, 1]} \varepsilon[1 - \varepsilon(1-\kappa)] = \frac{1}{4(1-\kappa)}`$ for $\kappa \le \frac{1}{2}$ (and $\kappa$ for $\kappa > \frac{1}{2}$). Combining with the axial thickness ceiling $`\varepsilon_e \tilde{t}_{\text{wick, e}} \le \tau_{\text{core}} - \tilde{t}_{\text{vap, min}} - \tilde{t}_{\text{wick, c, min}}`$ defines $`\overline{(\varepsilon_e \tilde{t}_{\text{wick, e}})} \equiv \min\!\left(\tau_{\text{core}} - \tilde{t}_{\text{vap, min}} - \tilde{t}_{\text{wick, c, min}},\, \frac{\epsilon_h M_{\text{boil}}(\kappa)}{N_{\text{boil}}}\right)`$, whence:
   $$\tilde{r}_{p,e} \;>\; \tilde{r}_{p,e,\text{min}} \equiv \frac{4 N_{\text{cap}} G_{\text{liq, e}}}{\overline{(\varepsilon_e \tilde{t}_{\text{wick, e}})}}. \tag{5.8}$$
6. **Coupled Entrainment & Capillary–Vapour Knudsen Tightening:** Substituting (5.8) into (4.7) gives $`\tilde{t}_{\text{vap}} \ge \frac{N_{\text{ent}}}{\tilde{W}_c}\sqrt{\tilde{r}_{p,e,\text{min}}}`$. Substituting $`\varepsilon_e \tilde{t}_{\text{wick, e}} \le \overline{(\varepsilon_e \tilde{t}_{\text{wick, e}})}`$ into $`A_e B_v < 1`$ yields:
   $$\tilde{t}_{\text{vap}}^3 + 6\tilde{\lambda}_{\text{mfp}}\tilde{t}_{\text{vap}}^2 \;>\; C_{cv} \equiv \frac{96\,N_{\text{cap}} N_{\text{vap, cap}} G_{\text{liq, e}} \Lambda}{\tilde{W}_c\,\overline{(\varepsilon_e \tilde{t}_{\text{wick, e}})}}.$$
   Because $`(\tilde{t} + 2\tilde{\lambda}_{\text{mfp}})^3 = \tilde{t}^3 + 6\tilde{\lambda}_{\text{mfp}}\tilde{t}^2 + 12\tilde{\lambda}_{\text{mfp}}^2\tilde{t} + 8\tilde{\lambda}_{\text{mfp}}^3 \ge \tilde{t}^3 + 6\tilde{\lambda}_{\text{mfp}}\tilde{t}^2`$ for all $`\tilde{t}, \tilde{\lambda}_{\text{mfp}} \ge 0`$, taking cube roots preserves the strict lower bound in closed form without root-finding:
   $$\tilde{t}_{\text{vap}} \;\ge\; \tilde{t}_{\text{vap, min}} \equiv \max\!\left(\frac{N_{\text{sonic}}}{\tilde{W}_c}, \;\; \left(\frac{N_{\text{visc}}\Lambda}{\tilde{W}_c}\right)^{1/3}, \;\; \frac{N_{\text{ent}}}{\tilde{W}_c}\sqrt{\tilde{r}_{p,e,\text{min}}}, \;\; \max\!\left(0,\, C_{cv}^{1/3} - 2\tilde{\lambda}_{\text{mfp}}\right)\right). \tag{5.9}$$
   Similarly, from (5.6) with $`\varepsilon_c \le 1`$, $`\tilde{t}_{\text{wick, c}} \ge \tilde{t}_{\text{wick, c, min}} \equiv C_c^{1/3}`$ where $`C_c \equiv 256 N_{\text{cap}}^2 G_{\text{liq, e}} G_{\text{liq, c}} / \overline{(\varepsilon_e \tilde{t}_{\text{wick, e}})}`$, and from (5.8), (4.7), and $`2\tilde{r}_{p,e} \le \tilde{t}_{\text{wick, e}}`$, $`\tilde{t}_{\text{wick, e}} \ge \tilde{t}_{\text{wick, e, min}} \equiv \max\!\left(\sqrt{8 N_{\text{cap}} G_{\text{liq, e}}},\, 2\tilde{r}_{p,e,\text{min}},\, 4 N_{\text{cap}} G_{\text{liq, e}} / \tilde{r}_{p,e,\text{ent, max}}\right)`$, where $`\tilde{r}_{p,e,\text{ent, max}} = (\tilde{W}_c \tilde{t}_{\text{vap, max}} / N_{\text{ent}})^2`$.

*Monotone tightening:* Repeating (5.8)–(5.9) for $k = 1, 2, 3$ closed-form passes monotonically tightens $`(\tilde{t}_{\text{vap, min}}, \tilde{t}_{\text{wick, e, min}}, \tilde{t}_{\text{wick, c, min}}, \tilde{r}_{p,e,\text{min}})`$ while strictly preserving validity at every pass. Define $`\tilde{t}_{\text{wick, tot, min}} \equiv \max(\tilde{t}_{\text{wick, e, min}} + \tilde{t}_{\text{wick, c, min}},\, \tilde{t}_{\text{wick, tot, 0}})`$ and $`\tilde{t}_{\text{core, min}} \equiv \tilde{t}_{\text{vap, min}} + \tilde{t}_{\text{wick, tot, min}}`$.

### 5.2 Regime I: Sonic / Viscous / Capillary / Boiling Infeasibility (Choked / Dry Regime)

If any necessary condition fails at $`Q_{\text{eff}} = \eta_{\text{loop, min}} Q`$:
$$\tilde{t}_{\text{core, min}} \ge \tau_{\text{core}} \quad \text{OR} \quad \tilde{t}_{\text{wick, e, min}} > \frac{\epsilon_h}{N_{\text{boil}}} \quad \text{OR} \quad \tilde{r}_{p,e,\text{min}} > \min\!\left(\frac{\tilde{t}_{\text{wick, e, max}}}{2},\, \tilde{r}_{p,e,\text{ent, max}}\right), \tag{5.10}$$
then no two-phase loop can beat $`\tilde{R}_{\text{solid}}`$ (and at $`Q_{\text{eff}} = Q`$, the feasible two-phase set for a non-bypassing loop is empty). Crucially, a dry chamber can allocate up to $100\%$ of $`\tau_t`$ to its solid walls ($`\tau_{\text{core}} \to 0^+`$, $`\tilde{k}_{xy,\text{shunt}} \to 1`$), so the universal dead-chamber structural shunt lower bound is the **wall-dominated dry floor** from Corollary 3.1a:
$$\tilde{R}_{\text{dry}} \;\ge\; \tilde{R}_{\text{analytical, min}}^{\text{(dry)}} \equiv \max\!\Big(\tilde{R}_{\text{shunt, LB}}(0),\; \rho_{\text{dry}}(\phi_{\text{shunt}}, \text{Bi}\tau_t)\,\tilde{R}_{\text{solid, int}}\Big) + \frac{1}{\text{Bi}} \;>\; \tilde{R}_{\text{solid}}. \tag{5.11}$$
Consequently, accounting for arbitrary branch heat bypass $`\eta_{\text{loop}} \in (0, 1]`$, the unconditional standalone lower bound is $`\tilde{R}_{\text{VC, min}} \ge \min\!\big(\tilde{R}_{\text{solid}},\, \tilde{R}_{\text{analytical, min}}(\eta_{\text{loop, min}} Q)\big)`$ whenever (5.10) triggers at $`\eta_{\text{loop, min}} Q`$, and $`\tilde{R}_{\text{dry}} \ge \tilde{R}_{\text{analytical, min}}^{\text{(dry)}} > \tilde{R}_{\text{solid}}`$ whenever the chamber is dry.

### 5.3 Regime II: Feasible Two-Phase Operation (Capillary–Conduction & Vapour-Limited Regimes)

When (5.10) is not triggered, every component of $`\tilde{R}_{\text{loop}}`$ in (3.3) is strictly lower-bounded in closed form:

1. **Evaporator Two-Layer + Micro-Meniscus + Schrage ($`\tilde{R}_{\text{evap, LB}}`$):**
   Because $`\tilde{r}_{p,e} \ge \tilde{r}_{p,e,\text{min}}`$, (3.4) implies $`\text{Bi}_e \le \text{Bi}_{e,\max} \equiv \left(\frac{C_{\text{men}}\tilde{r}_{p,e,\text{min}}}{\kappa} + \text{Bi}_{\text{int}}^{-1}\right)^{-1}`$. Because $`\tilde{k}_{\text{eff, e}} \le 1`$, Lemma 2.1(2) collapses the two-layer composite exactly into a single homogeneous plate ($\tilde{k} = 1$) of combined thickness $`\tilde{t}_e = \tilde{t}_{\text{wall, e}} + \tilde{t}_{\text{wick, e}} \in [\tilde{t}_{e,\min}, \tilde{t}_{e,\max}]`$ (where $`\tilde{t}_{e,\min} = \tilde{t}_{\text{wall, min}} + \tilde{t}_{\text{wick, e, min}}`$ and $`\tilde{t}_{e,\max} = \tau_t - \tilde{t}_{\text{wall, min}} - \tilde{t}_{\text{vap, min}} - \tilde{t}_{\text{wick, c, min}}`$) and Robin Biot number $`\text{Bi}_{e,\max}`$. Applying Theorem 2.4 directly yields:
   $$\tilde{R}_{\text{evap, total}} \;\ge\; \tilde{R}_{\text{evap, LB}} \equiv R_{0e,\min}\, S_{1\text{D}}\!\left(\tilde{L}_b, \tilde{L}_h, \tilde{x}_1, \tilde{x}_2; \tilde{\ell}_{e,*}\right) S_{1\text{D}}\!\left(\tilde{W}_b, \tilde{W}_h, \tilde{y}_1, \tilde{y}_2; \tilde{\ell}_{e,*}\right), \tag{5.12}$$
   where $`R_{0e,\min} = \tilde{t}_{e,\min} + \text{Bi}_{e,\max}^{-1}`$ and $`\tilde{\ell}_{e,*} = \max\!\left(\tilde{\ell}_1(\tilde{t}_{e,\min}, \text{Bi}_{e,\max}),\, \min\!\left(\frac{1}{2} R_{0e,\min},\, \tilde{\ell}_1(\tilde{t}_{e,\max}, \text{Bi}_{e,\max})\right)\right)`$.

2. **Vapour Core Poiseuille + Knudsen Slip ($`\tilde{R}_{\text{vap, LB}}`$):**
   Because $`\tilde{t}_{\text{vap}} \le \tilde{t}_{\text{vap, max}} \equiv \tau_{\text{core}} - \tilde{t}_{\text{wick, tot, min}}`$ and $`\tilde{t}_{\text{vap}}^2(\tilde{t}_{\text{vap}} + 6\tilde{\lambda}_{\text{mfp}})`$ is strictly increasing in $`\tilde{t}_{\text{vap}}`$:
   $$\tilde{R}_{\text{vap}} \;\ge\; \tilde{R}_{\text{vap, LB}} \equiv \frac{12 \Pi_v \Lambda}{\tilde{W}_c\,\tilde{t}_{\text{vap, max}}^2\left(\tilde{t}_{\text{vap, max}} + 6\tilde{\lambda}_{\text{mfp}}\right)}. \tag{5.13}$$

3. **Condenser Schrage Interface ($`\tilde{R}_{\text{int, c}}`$):**
   $$\tilde{R}_{\text{int, c}} = \frac{1}{\text{Bi}_{\text{int}}\,\alpha_c}. \tag{5.14}$$

4. **Condenser Wick Conduction with Exact Optimal-Porosity Calculus Bound ($`\tilde{R}_{\text{wick, c, LB}}`$):**
   From (5.6), $`\varepsilon_c \tilde{t}_{\text{wick, c}}^3 > C_c \implies \tilde{t}_{\text{wick, c}} > (C_c / \varepsilon_c)^{1/3}`$. Substituting into $`\tilde{R}_{\text{wick, c}} = \frac{\tilde{t}_{\text{wick, c}}}{[1 - \varepsilon_c(1-\kappa)]\alpha_c}`$ and maximizing the denominator $`h(\varepsilon_c) = \varepsilon_c^{1/3}[1 - \varepsilon_c(1-\kappa)]`$ over $`\varepsilon_c \in (0, 1]`$ gives the unique optimum $`\varepsilon_c^* = \min\!\left(1,\, \frac{1}{4(1-\kappa)}\right)`$, yielding:
   $$\tilde{R}_{\text{wick, c}} \;>\; \tilde{R}_{\text{wick, c, LB}} \equiv \frac{\chi(\kappa)\,C_c^{1/3}}{\alpha_c}, \qquad \chi(\kappa) \equiv \begin{cases} \dfrac{4^{4/3}}{3}(1 - \kappa)^{1/3} \approx 2.1165\,(1-\kappa)^{1/3}, & \kappa \le \tfrac{3}{4} \\ \kappa^{-1}, & \kappa > \tfrac{3}{4} \end{cases} \tag{5.15}$$
   *(This tightens the naive $`\varepsilon_c \to 1`$ bound by a factor $> 2.1\times$ with zero loss of rigor.)*

5. **Condenser Wall Conduction & 3D Spreading ($`\tilde{R}_{\text{spread, c, LB}}`$):**
   Applying Theorem 2.4 to the concentric condenser rectangle $`\tilde{L}_c = \sqrt{\alpha_c}\tilde{L}_b`$, $`\tilde{W}_c = \sqrt{\alpha_c}\tilde{W}_b`$ ($`\tilde{x}_{1,c} = \tilde{x}_{2,c} = \frac{1}{2}(\tilde{L}_b - \tilde{L}_c)`$, $`\tilde{y}_{1,c} = \tilde{y}_{2,c} = \frac{1}{2}(\tilde{W}_b - \tilde{W}_c)`$) over $`\tilde{t}_{\text{wall, c}} \in [\tilde{t}_{\text{wall, min}}, \tilde{t}_{\text{wall, c, max}}]`$ (where $`\tilde{t}_{\text{wall, c, max}} = \tau_t - \tilde{t}_{\text{wall, min}} - \tilde{t}_{\text{core, min}}`$) and subtracting $\text{Bi}^{-1}$:
   $$\tilde{R}_{\text{spread, c}} \;\ge\; \tilde{R}_{\text{spread, c, LB}} \equiv \left(\tilde{t}_{\text{wall, min}} + \frac{1}{\text{Bi}}\right) S_{1\text{D}}^{(x,c)}(\tilde{\ell}_{c,*})\, S_{1\text{D}}^{(y,c)}(\tilde{\ell}_{c,*}) - \frac{1}{\text{Bi}} \;\ge\; \tilde{t}_{\text{wall, min}}. \tag{5.16}$$

6. **Parallel Structural Shunt Lower Bound ($`\tilde{R}_{\text{shunt, LB}}`$):**
   Because every feasible core consumes at least $`\tilde{t}_{\text{core, min}}`$, (3.10) satisfies $`\tilde{k}_{xy,\text{shunt}} \le \psi_{\max} \equiv 1 - \alpha_c \frac{\tilde{t}_{\text{core, min}}}{\tau_t} < 1`$. Applying Lemma 2.2 and Theorem 2.3 to the orthotropic shunt $`(\tau_t, \psi_{\max}, \phi_{\text{shunt}}, \text{Bi})`$ (with $`k_{\text{pil}} = k_s`$ at the chamber's $`f_{\text{pil}}`$) yields:
   $$\tilde{R}_{\text{shunt}} \;\ge\; \tilde{R}_{\text{shunt, LB}} \equiv \max\!\left(\frac{\tau_t}{\phi_{\text{shunt}}}, \; R_{0s}\,S_{1\text{D}}^{(x)}(\tilde{\ell}_s)\,S_{1\text{D}}^{(y)}(\tilde{\ell}_s) - \frac{1}{\text{Bi}}\right), \tag{5.17}$$
   with $`R_{0s} = \frac{\tau_t}{\phi_{\text{shunt}}} + \frac{1}{\text{Bi}}`$ and $`\tilde{\ell}_s = \tilde{\ell}_{\text{ortho}}(\tau_t, \psi_{\max}, \phi_{\text{shunt}}, \text{Bi})`$ from (2.10).

**Theorem 5.2 (Master Closed-Form Analytical Lower Bound).**
*Combining (5.12)–(5.17) into the monotone parallel network (3.2) yields the universal, strictly valid closed-form lower bound at any saturation state $`T_{\text{sat}}`$:*
$$\tilde{R}_{\text{loop, LB}} \equiv \tilde{R}_{\text{evap, LB}} + \tilde{R}_{\text{vap, LB}} + \tilde{R}_{\text{int, c}} + \tilde{R}_{\text{wick, c, LB}} + \tilde{R}_{\text{spread, c, LB}},$$
$$\boxed{\tilde{R}_{\text{VC, min}} \;\ge\; \tilde{R}_{\text{analytical, min}} \equiv \left(\frac{1}{\tilde{R}_{\text{loop, LB}}} + \frac{1}{\tilde{R}_{\text{shunt, LB}}}\right)^{-1} + \frac{1}{\text{Bi}}.} \tag{5.18}$$
*Coupled $`\tilde{t}_e + \tilde{t}_{\text{vap}}`$ refinement:* When $`\tau_t`$ is ultra-thin so evaporator spreading and vapour viscous drop compete directly for the budget $`\tau_{\text{ev}} = \tau_t - \tilde{t}_{\text{wall, min}} - \tilde{t}_{\text{wick, c, min}}`$, partitioning at any split $`t_{v,\text{mid}} \in [\tilde{t}_{\text{vap, min}}, \tilde{t}_{\text{vap, max}}]`$ (e.g., $`t_{v,\text{mid}} = \frac{1}{2}(\tilde{t}_{\text{vap, min}} + \tilde{t}_{\text{vap, max}})`$ in `verify_bounds.py`, where either $`\tilde{t}_{\text{vap}} \le t_{v,\text{mid}}`$ or $`\tilde{t}_e \le \tau_{\text{ev}} - t_{v,\text{mid}}`$) strengthens $`\tilde{R}_{\text{evap}} + \tilde{R}_{\text{vap}} \ge \min\!\big[\tilde{R}_{\text{evap, LB}}(\tilde{t}_{e,\max}) + \tilde{R}_{\text{vap}}(t_{v,\text{mid}}),\; \tilde{R}_{\text{evap, LB}}(\tau_{\text{ev}} - t_{v,\text{mid}}) + \tilde{R}_{\text{vap}}(\tilde{t}_{\text{vap, max}})\big]`$ strictly in closed form.

---

## 6. Rigorous Symbolic Derivation of the Conservative Analytical Upper Bound ($`R_{\text{VC, max}} \le R_{\text{analytical, max}}`$)

Under the conservative physical parameters ($`\tilde{k}_{\text{eff, i}} = \tilde{k}_{\text{eff, HS-}}(\varepsilon_i)`$, $`\tau_e = \tau_c = 3.0`$, $`c_F = 0.55`$, $`\cos\theta_{\text{rec}} = 0.60`$, $\phi \in \{0^\circ, +90^\circ\}$, $`\sigma_c = 0.05`$, $`C_{\text{men}} = 0.30`$, $`\tilde{\delta}_{\text{film, c}} = 0.25 \tilde{r}_{p,c}`$, $`f_{\text{pil}} = 0.05`$ with $`\gamma_{\text{pil}} = 1.0`$ and conservative non-shunting pillars $`k_{\text{pil}} = 0`$, $`C_{\text{inert}} = 2.4`$, $`r_n = 3.0\ \mu\text{m}`$), define the conservative feasible set $`\mathcal{F}_{\text{cons}}`$ as all designs satisfying (4.2)–(4.8) with these conservative parameters.

### 6.1 Constructive Closed-Form Upper Bound Theorem

By the elementary principle of constrained minimization, if **any** explicit constructive allocation $`x^{\circ} \in \mathcal{F}_{\text{cons}}`$ satisfies all five conservative limits simultaneously, then:
$$\tilde{R}_{\text{VC, max}} \equiv \min_{x \in \mathcal{F}_{\text{cons}}} \tilde{R}_{\text{VC, cons}}(x) \;\le\; \tilde{R}_{\text{VC, cons}}(x^{\circ}) \;\le\; \tilde{R}_{\text{analytical, max}}(x^{\circ}). \tag{6.1}$$

**Constructive Regime-Adaptive Allocation $x^{\circ}$:**
Fix symmetric wall floor $`\tilde{t}_{\text{wall, e}}^{\circ} = \tilde{t}_{\text{wall, c}}^{\circ} = \tilde{t}_{\text{wall, min, cons}}`$ (leaving $`\tau_{\text{core, c}} = \tau_t - 2\tilde{t}_{\text{wall, min, cons}}`$) and reference isotropic sintered porosity $`\varepsilon_e^{\circ} = \varepsilon_c^{\circ} = \frac{1}{2}`$ (so $`\tilde{k}_{\text{eff, c}}^{\circ} = \tilde{k}_{\text{eff, HS-}}(0.5) = \frac{2\kappa(2+\kappa)}{1+5\kappa}`$):
1. **Vapour core allocation ($`\tilde{t}_{\text{vap}}^{\circ}`$):**
   Let $`\tilde{t}_{\text{vap, ch}} = \max\!\left(\frac{N_{\text{sonic}}}{\tilde{W}_{c,\text{eff}}},\, \left(\frac{N_{\text{visc}}\Lambda}{\tilde{W}_{c,\text{eff}}}\right)^{1/3}\right)`$ be the conservative sonic/viscous floor.
   * In the **capillary-conduction regime** ($`\tilde{t}_{\text{vap, ch}} \le \frac{1}{2}\tau_{\text{core, c}}`$), set $`\tilde{t}_{\text{vap}}^{\circ} = \frac{1}{2}\tau_{\text{core, c}}`$.
   * In the **near-choked vapour regime** ($`\frac{1}{2}\tau_{\text{core, c}} < \tilde{t}_{\text{vap, ch}} < \tau_{\text{core, c}}`$), set $`\tilde{t}_{\text{vap}}^{\circ} = \frac{1}{2}(\tilde{t}_{\text{vap, ch}} + \tau_{\text{core, c}})`$, strictly above choking while reserving $`\tau_{\text{core, c}} - \tilde{t}_{\text{vap}}^{\circ}`$ for the wicks.
2. **Wick thickness split ($`\tilde{t}_{\text{wick, e}}^{\circ}, \tilde{t}_{\text{wick, c}}^{\circ}`$):**
   Split remaining core thickness $`\tau_{\text{wick}}^{\circ} = \tau_{\text{core, c}} - \tilde{t}_{\text{vap}}^{\circ}`$ in proportion to the Darcy load weights while respecting the boiling ceiling (4.8):
   $$\tilde{t}_{\text{wick, e}}^{\circ} = \min\!\left(\frac{\epsilon_h \tilde{k}_{\text{eff, HS-}}(0.5)}{N_{\text{boil, cons}}}, \;\; \frac{\sqrt{G_{\text{liq, e}}}}{\sqrt{G_{\text{liq, e}}} + \sqrt{G_{\text{liq, c}}}}\,\tau_{\text{wick}}^{\circ}\right), \qquad \tilde{t}_{\text{wick, c}}^{\circ} = \tau_{\text{wick}}^{\circ} - \tilde{t}_{\text{wick, e}}^{\circ}. \tag{6.2}$$
3. **Closed-form capillary-optimal pore radii ($`\tilde{r}_{p,e}^{\circ}, \tilde{r}_{p,c}^{\circ}`$):**
   Set $`\tilde{r}_{p,c}^{\circ} = \frac{1}{2}\tilde{t}_{\text{wick, c}}^{\circ}`$ (maximizing condenser permeability). Notice that evaporator Forchheimer drag $`\Delta\tilde{P}_{\text{Forch, e}} \propto K_e^{-1/2} \propto \tilde{r}_{p,e}^{-1}`$ scales identically to capillary pumping head $`2\cos\theta_{\text{rec}}/\tilde{r}_{p,e}`$. Multiplying (4.2) by $`\tilde{r}_{p,e}^2`$ therefore yields an **exact quadratic inequality** in $`\tilde{r}_{p,e}`$:
   $$B_{\text{tot}}\,\tilde{r}_{p,e}^2 - 2\hat{c}\,\tilde{r}_{p,e} + A_{e,\text{cons}} \;\le\; 0,$$
   where $`A_{e,\text{cons}} = \frac{8\tau_e N_{\text{cap}} G_{\text{liq, e}}}{\varepsilon_e^{\circ}\tilde{t}_{\text{wick, e}}^{\circ}}`$, $`B_{\text{tot}} = \Delta\tilde{P}_{\text{liq, c}} + \Delta\tilde{P}_{\text{vap}} + \text{Bo}_L\sin\phi`$, and $`\hat{c} = \cos\theta_{\text{rec}} - \frac{c_F\text{We}_l\sqrt{2\tau_e}}{\sqrt{\varepsilon_e^{\circ}}(\tilde{t}_{\text{wick, e}}^{\circ})^2}\!\left(\frac{M_{\text{conv}}^2}{4\pi^2\tilde{r}_h} + \frac{\Lambda}{2\tilde{W}_{c,\text{eff}}^2}\right)`$. Whenever $\hat{c} > 0$ and $`\hat{c}^2 \ge A_{e,\text{cons}} B_{\text{tot}}`$, the exact capillary-feasible pore interval is $`[\tilde{r}_-, \tilde{r}_+]`$ with $`\tilde{r}_\pm = (\hat{c} \pm \sqrt{\hat{c}^2 - A_{e,\text{cons}} B_{\text{tot}}})/B_{\text{tot}}`$, and setting $`\tilde{r}_{p,e}^{\circ} = \tilde{r}_-`$ (the smallest capillary-feasible root, which minimizes evaporator micro-meniscus resistance $`R_{\text{men, e}}''`$; feasible whenever $`\tilde{r}_- \le \min\!\left(\frac{1}{2}\tilde{t}_{\text{wick, e}}^{\circ},\, (\tilde{W}_{c,\text{eff}}\tilde{t}_{\text{vap}}^{\circ}/N_{\text{ent}})^2\right)`$) yields an explicit closed-form feasible design.

### 6.2 Closed-Form Analytical Upper Bound Formula

Whenever $`x^{\circ} \in \mathcal{F}_{\text{cons}}`$, applying Lemma 2.5(1) to the evaporator and condenser spreaders and dropping Knudsen slip $(1 + 6\,\text{Kn})^{-1} \le 1$ yields a strictly valid, series-free analytical upper bound:
$$\tilde{R}_{\text{evap, UB}} = \left(\tilde{t}_{\text{wall, e}}^{\circ} + \frac{\tilde{t}_{\text{wick, e}}^{\circ}}{\tilde{k}_{\text{eff, HS-}}(\varepsilon_e^{\circ})} + \frac{1}{\text{Bi}_{e,\text{cons}}}\right) + \left(\frac{1}{\epsilon_h} - 1\right)\tilde{Z}_{\text{2-layer}}\!\left(\frac{\pi}{\sqrt{\beta_b}}\right), \tag{6.3}$$
$$\tilde{R}_{\text{vap, UB}} = \frac{12 \Pi_v \Lambda (1 + \xi_{\text{pil}})}{\tilde{W}_{c,\text{eff}}(\tilde{t}_{\text{vap}}^{\circ})^3} + \frac{C_{\text{inert}}\Pi_{\text{inert}}}{2\tilde{W}_{c,\text{eff}}^2 (\tilde{t}_{\text{vap}}^{\circ})^2}, \tag{6.4}$$
$$\tilde{R}_{\text{cond, UB}} = \frac{1}{\text{Bi}_{\text{int, cons}}\tilde{A}_{\text{cond, eff}}} + \frac{0.25\,\tilde{r}_{p,c}^{\circ}}{\kappa\,\tilde{A}_{\text{cond, eff}}} + \frac{\tilde{t}_{\text{wick, c}}^{\circ}}{\tilde{k}_{\text{eff, HS-}}(\varepsilon_c^{\circ})\,\tilde{A}_{\text{cond, eff}}} + \tilde{t}_{\text{wall, c}}^{\circ} + \left(\frac{1}{\tilde{A}_{\text{cond, eff}}} - 1\right)\tilde{Z}_1\!\left(\frac{2\pi}{\sqrt{\beta_b}};\, \tilde{t}_{\text{wall, c}}^{\circ}, \text{Bi}\right), \tag{6.5}$$
$$\boxed{\tilde{R}_{\text{VC, max}} \;\le\; \tilde{R}_{\text{analytical, max}} \equiv \left(\frac{1}{\tilde{R}_{\text{evap, UB}} + \tilde{R}_{\text{vap, UB}} + \tilde{R}_{\text{cond, UB}}} + \frac{1}{\tilde{R}_{\text{shunt, cons, UB}}}\right)^{-1} + \frac{1}{\text{Bi}} \;\le\; \tilde{R}_{\text{loop, UB}} + \frac{1}{\text{Bi}}.} \tag{6.6}$$
If $`\mathcal{F}_{\text{cons}} = \emptyset`$ (for example, when gravity opposition $\phi = +90^\circ$ exceeds capillary head, $`\text{Bo}_L \tilde{r}_{p,e} > 2\cos\theta_{\text{rec}}`$, or boiling/choking fails under conservative parameters), the conservative loop dries out ($`\tilde{R}_{\text{loop, cons}} = \infty`$) and $`\tilde{R}_{\text{VC, max}} = \tilde{R}_{\text{shunt, cons}} + \text{Bi}^{-1}`$, which satisfies $`\tilde{R}_{\text{VC, min}} \le \tilde{R}_{\text{VC, max}}`$ unconditionally by Theorem 3.1.

### 6.3 Infinite-Series Modal-Tail Enclosure for Constructive Witness Certification

When evaluating a frozen constructive witness $x^{\circ}$ numerically at finite modal truncation $`M_{\text{eval}}`$ (e.g., $`M_{\text{eval}} = 64`$ per axis in `verify_bounds.py`), we eliminate truncation ambiguity on the $M \to \infty$ limit via a one-sided modal-tail enclosure and a self-mapping Brouwer fixed-point box:

1. **Two-Sided Modal Enclosures ($`\forall M \ge M_{\text{eval}}`$):** Because every cosine modal weight $`w_{mn} \ge 0`$ and impedance $\tilde{Z}(\tilde{\zeta}) > 0$ is strictly decreasing in $\tilde{\zeta} > 0$ (for 1-layer, orthotropic shunt, and 2-layer composite spreaders by Sturm–Liouville variational monotonicity), the direct partial sum without Kummer subtraction provides an exact lower bound $`\tilde{R}_{\text{LB}}(M_{\text{eval}}) \le \tilde{R}(\infty)`$, while adding the Parseval tail majorant (2.19) provides an exact upper bound $`\tilde{R}(\infty) \le \tilde{R}_{\text{UB}}(M_{\text{eval}})`$:
   $$\tilde{R}_{\text{shunt, LB}} \le \tilde{R}_{\text{shunt}}(\infty) \le \tilde{R}_{\text{shunt, UB}}, \qquad \tilde{R}_{\text{loop, LB}}(T) \le \tilde{R}_{\text{loop}}(\infty, T) \le \tilde{R}_{\text{loop, UB}}(T).$$
2. **Exact Branch-Fraction Monotonicity:** In the parallel network $`\eta_{\text{loop}} = \frac{\tilde{R}_{\text{shunt}}}{\tilde{R}_{\text{loop}} + \tilde{R}_{\text{shunt}}}`$,
   $$\frac{\partial \eta_{\text{loop}}}{\partial \tilde{R}_{\text{shunt}}} = \frac{\tilde{R}_{\text{loop}}}{(\tilde{R}_{\text{loop}} + \tilde{R}_{\text{shunt}})^2} > 0, \qquad \frac{\partial \eta_{\text{loop}}}{\partial \tilde{R}_{\text{loop}}} = -\frac{\tilde{R}_{\text{shunt}}}{(\tilde{R}_{\text{loop}} + \tilde{R}_{\text{shunt}})^2} < 0.$$
   Hence $`\eta_{\text{loop}}`$ is strictly increasing in $`\tilde{R}_{\text{shunt}}`$ and strictly decreasing in $`\tilde{R}_{\text{loop}}`$ (and thus in $`\tilde{R}_{\text{evap}}`$ and $`\tilde{R}_{\text{spread, c}}`$), yielding the exact infinite-series branch-fraction enclosure:
   $$\eta_{\text{loop, LB}} \equiv \frac{\tilde{R}_{\text{shunt, LB}}}{\tilde{R}_{\text{loop, UB}} + \tilde{R}_{\text{shunt, LB}}} \;\le\; \eta_{\text{loop}}(M) \;\le\; \frac{\tilde{R}_{\text{shunt, UB}}}{\tilde{R}_{\text{loop, LB}} + \tilde{R}_{\text{shunt, UB}}} \equiv \eta_{\text{loop, UB}} \qquad \forall M \ge M_{\text{eval}}. \tag{6.7}$$
3. **Self-Mapping Fixed-Point Box & Unconditional Upper Bound:** Let $`\mathcal{B} = [T_{\text{sat, LB}}, T_{\text{sat, UB}}] \times [\eta_{\text{loop, LB}}, \eta_{\text{loop, UB}}]`$ be a compact box mapped into itself by the monotone condenser energy-balance operator $`(T, \eta) \mapsto \big(T_{\text{cold}} + Q\eta \tilde{R}_{\text{cond}}(T) R_0,\, \tilde{R}_{\text{shunt}}/(\tilde{R}_{\text{loop}}(T) + \tilde{R}_{\text{shunt}})\big)`$ using worst-case fluid property extrema over $`[T_{\text{sat, LB}}, T_{\text{sat, UB}}]`$. By Brouwer's fixed-point theorem, the exact $M \to \infty$ fixed point $`(T_{\text{sat}}(\infty), \eta_{\text{loop}}(\infty))`$ lies in $\mathcal{B}$. Verifying all five transport limits at $`(\eta_{\text{loop, UB}} Q,\, [T_{\text{sat, LB}}, T_{\text{sat, UB}}])`$ with zero tolerance (`max_viol <= 0`) guarantees strict feasibility for all $`M \ge M_{\text{eval}}`$ including $M \to \infty$, and evaluating (6.3)–(6.6) on the upper enclosure $`(\tilde{R}_{\text{evap, UB}}, \tilde{R}_{\text{shunt, UB}}, T_{\text{sat, UB}}, \eta_{\text{loop, UB}})`$ guarantees $`\tilde{R}_{\text{VC, exact}}(M \to \infty) \le \tilde{R}_{\text{VC, modal, UB}} \le \tilde{R}_{\text{analytical, max}}`$.

---

## 7. Exact Closed-Form Crossover Criteria Against a Thickness-Matched Solid Spreader

Define the thermal performance crossover index:
$$I_c \equiv \frac{R_{\text{solid}} - R_{\text{VC}}}{R_{\text{solid}}} = \frac{\tilde{R}_{\text{solid, int}} - \tilde{R}_{\text{int, VC}}}{\tilde{R}_{\text{solid, int}} + \text{Bi}^{-1}}. \tag{7.1}$$
Because $`\tilde{R}_{\text{solid}} > 0`$ and $`\tilde{R}_{\text{cold}} = \text{Bi}^{-1}`$ cancels identically in the numerator, $`I_c \le 0 \iff \tilde{R}_{\text{int, VC}} \ge \tilde{R}_{\text{solid, int}}`$.

### 7.1 Exact Master Parallel-Network Crossover Equivalence

Substituting (3.2) into $`\tilde{R}_{\text{int, VC}} \ge \tilde{R}_{\text{solid, int}}`$ and inverting (valid since $`\tilde{R}_{\text{shunt}} > \tilde{R}_{\text{solid, int}}`$ strictly by Theorem 3.1):
$$I_c \le 0 \quad \Longleftrightarrow \quad \frac{1}{\tilde{R}_{\text{loop}}} + \frac{1}{\tilde{R}_{\text{shunt}}} \le \frac{1}{\tilde{R}_{\text{solid, int}}} \quad \Longleftrightarrow \quad \boxed{\tilde{R}_{\text{loop}} \;\ge\; \frac{\tilde{R}_{\text{solid, int}}}{1 - \dfrac{\tilde{R}_{\text{solid, int}}}{\tilde{R}_{\text{shunt}}}}.} \tag{7.2}$$

### 7.2 Guaranteed Closed-Form Sufficient Criteria for $`I_c \le 0`$ ($`\tilde{R}_{\text{VC, min}} \ge \tilde{R}_{\text{solid}}`$)

Combining Theorems 3.1, 3.2, and 5.2 establishes **two exact sufficient conditions** guaranteeing that **within the 11-resistance orthotropic-shunt / Robin-plate thermal network, no passive flat vapour chamber of any internal wick architecture** can beat a thickness-matched solid metal plate:

**Theorem 7.1 (Guaranteed Crossover — Unconditional Subinterval-Enclosed Master Criterion).**
*Let $`\mathcal{I}_{\text{cross}} = \left[T_{\text{cold}},\, T_{\text{amb}} + Q R_{\text{solid, UB}}\right]`$ from (3.15), where $`R_{\text{solid, UB}}`$ is the Parseval upper bound (2.19). Partition $`\mathcal{I}_{\text{cross}} = \bigcup_{k=0}^{N-1} [T_k, T_{k+1}]`$ ($N \ge 64$), and on each subinterval $`[T_k, T_{k+1}]`$ evaluate all transport limits using worst-case fluid property extrema over $`[T_k, T_{k+1}]`$ at the minimum branch heat flow $`Q_{\text{eff}} = \eta_{\text{loop, min}} Q`$ (Lemma 4.1, bootstrapped from $`\rho_0 = \rho_{\text{dry}}`$). Then $`R_{\text{VC, min}} \ge R_{\text{solid}}`$ ($`I_c \le 0`$) is mathematically guaranteed whenever $`\mathcal{I}_{\text{cross}} \subset [T_{\min}, T_{\max}]`$ and, on EVERY subinterval $`[T_k, T_{k+1}]`$, EITHER:*
1. *(Feasibility-Horizon Choking / Dry-Out / Boiling at $`\eta_{\text{loop, min}} Q`$)* Equation (5.10) holds over $`[T_k, T_{k+1}]`$ — in particular, any of the explicit algebraic barriers:
   $$\text{(Choking + Wick Floor):} \quad \tau_t - 2\tilde{t}_{\text{wall, min}} \;\le\; \max\!\left(\frac{N_{\text{sonic}}}{\tilde{W}_c},\, \left(\frac{N_{\text{visc}}\Lambda}{\tilde{W}_c}\right)^{1/3}\right) + \frac{16}{3^{3/4}}\sqrt{N_{\text{cap}}}\,(G_{\text{liq, e}} G_{\text{liq, c}})^{1/4}, \tag{7.3a}$$
   $$\text{(Capillary–Boiling Collapse):} \quad (\eta_{\text{loop, min}} Q)^{3/2} \;>\; \frac{\epsilon_h\,\sigma T_{\text{sat}} k_s D_b^2}{h_{fg}\rho_v r_n}\sqrt{\frac{M_l}{2 G_{\text{liq, e}}}}, \tag{7.3b}$$
2. *(Feasible Resistance Crossover)* Equation (5.10) does not hold, and:
   $$\boxed{\tilde{R}_{\text{evap, LB}} + \tilde{R}_{\text{vap, LB}} + \tilde{R}_{\text{int, c}} + \tilde{R}_{\text{wick, c, LB}} + \tilde{R}_{\text{spread, c, LB}} \;\ge\; \Phi_{\text{shunt}}\,\tilde{R}_{\text{solid, int, UB}}, \qquad \Phi_{\text{shunt}} \equiv \frac{\rho_{\text{shunt}}}{\rho_{\text{shunt}} - 1},} \tag{7.4}$$
   *where $`\rho_{\text{shunt}} > 1`$ is evaluated from Theorem 3.1 at $`\gamma_{\text{shunt}} = \max(\psi_{\max}, \phi_{\text{shunt}})`$ and $`\tilde{R}_{\text{solid, int, UB}}`$ is the Parseval upper bound (2.19) (or its series-free bound (7.5)).*

*Purely algebraic (series-free) version:* Replacing $`\tilde{R}_{\text{solid, int}}`$ on the RHS of (7.4) by the closed-form upper bound $`\tilde{R}_{\text{solid, int, UB}}`$ from Lemma 2.5(1)–(2):

*Numerical spline-extrema precision note:* In `verify_bounds.py`, `FluidSplineDB.props_interval` computes exact analytical extrema of the piecewise cubic splines on each subinterval $`[T_k, T_{k+1}]`$ and applies a $10^{-9}$ outward relative safety padding ($\ge 10^6$ ULPs in IEEE-754 `float64`) as a floating-point numerical guard margin against spline evaluation rounding, rather than a formal certified interval-arithmetic proof.
$$\tilde{R}_{\text{solid, int}} \;\le\; \tilde{R}_{\text{solid, int, UB}} \equiv \min\!\left\{\tau_t + \left(\frac{1}{\epsilon_h} - 1\right)\tilde{Z}_1\!\left(\frac{\pi}{\sqrt{\beta_b}};\tau_t,\text{Bi}\right), \;\; \tau_t + \Psi_{\text{alg, UB}}(\tau_t, \epsilon_h, \text{Bi})\right\}, \tag{7.5}$$
where $`\Psi_{\text{alg, UB}}`$ follows explicitly from summing (2.17) over $(m, n) \ne (0, 0)$ via (2.18) (using $(1 + u)^{-1} \le (1 + u^2)^{-1/2}$ for $`u = \tilde{\beta}_{mn}/\text{Bi} \ge 0`$):
$$\Psi_{\text{alg, UB}} \equiv \frac{1}{\text{Bi}}\!\left[\sqrt{\frac{S_{1\text{D}}^{(x)}\!\left(\sqrt{\tfrac{2\tau_t}{\text{Bi}}}\right)S_{1\text{D}}^{(y)}\!\left(\sqrt{\tfrac{2\tau_t}{\text{Bi}}}\right)}{\epsilon_h}} - 1\right] + \frac{1}{\text{Bi}}\!\left[\frac{\left(S_{1\text{D}}^{(x)}\!\left(\tfrac{\sqrt{2}}{\text{Bi}}\right)S_{1\text{D}}^{(y)}\!\left(\tfrac{\sqrt{2}}{\text{Bi}}\right)\right)^{1/4}}{\epsilon_h^{3/4}} - 1\right] + \tau_t\!\left[\frac{\left(S_{1\text{D}}^{(x)}\!\left(\tfrac{2\tau_t}{\sqrt{3}}\right)S_{1\text{D}}^{(y)}\!\left(\tfrac{2\tau_t}{\sqrt{3}}\right)\right)^{1/4}}{\epsilon_h^{3/4}} - 1\right],$$
yields a 100% closed-form algebraic inequality requiring zero series evaluations.

### 7.3 Physical Regime Phase Structure in $`(\tau_t, \epsilon_h, \text{Bi})`$ Space

Criterion (7.3)–(7.4) reveals a **double-sided thickness crossover window** and explains the complete topology of the $`(\tau_t, \epsilon_h, \text{Bi})`$ phase diagram:

1. **Ultra-Thin Vapour-Choked / Poiseuille Crossover ($`\tau_t \le \tau_{t,\text{low}}^*`$):**
   As $`\tau_t \to 0`$, solid lateral spreading resistance grows only as $`\tilde{R}_{\text{solid, int}} \sim \frac{M_{\text{conv}}\ln(1/\epsilon_h)}{4\pi\tau_t}`$, whereas vapour Poiseuille resistance diverges as $`\tilde{R}_{\text{vap, LB}} \sim \frac{12\Pi_v\Lambda}{\tilde{W}_c\tau_t^3}`$ (prior to hitting hard sonic/viscous choking (7.3a)). Balancing these scaling laws gives the explicit thin-plate crossover asymptote:
   $$\tau_{t,\text{low}}^* \;\sim\; \max\!\left\{\tilde{t}_{\text{core, min}} + 2\tilde{t}_{\text{wall, min}}, \;\; \sqrt{\frac{48\pi\,\Pi_v\Lambda}{\Phi_{\text{shunt}}\tilde{W}_c M_{\text{conv}}\ln(1/\epsilon_h)}}\right\}. \tag{7.6}$$
   Because $`\Pi_v(T_{\text{sat}})`$, $`N_{\text{sonic}}(T_{\text{sat}})`$, and $`N_{\text{visc}}(T_{\text{sat}})`$ increase exponentially as $`T_{\text{sat}}`$ drops, **high $\text{Bi}$** (keeping $`T_{\text{sat}} \approx T_{\text{amb}}`$ cold!) dramatically expands the $`\tau_t \le \tau_{t,\text{low}}^*`$ failure zone.

2. **Thick-Plate / Large-Heater / High-$\text{Bi}$ Overhead Crossover ($`\tau_t \ge \tau_{t,\text{high}}^*`$ or $`\epsilon_h \ge \epsilon_h^*`$):**
   When $`\epsilon_h`$ is large or $\text{Bi}$ is high ($`\tilde{\ell}_{\text{solid}} = \sqrt{\tau_t/\text{Bi}} \lesssim \sqrt{\epsilon_h}`$), heat in the solid metal plate passes largely straight through the plate beneath the heater with minimal lateral spreading penalty, so $`\tilde{R}_{\text{solid, int}}`$ becomes small (bounded by $`\tau_t + \frac{1}{\text{Bi}}(\frac{1}{\epsilon_h}-1)`$ at small $`\tau_t`$ and $`\sim \tau_t + \frac{1}{2\sqrt{\epsilon_h}}`$ at large $`\tau_t`$). Whenever this solid resistance falls below the irreducible two-phase series floor $`\Phi_{\text{shunt}}^{-1}(\tilde{R}_{\text{evap, LB}} + \tilde{R}_{\text{int, c}} + \tilde{R}_{\text{wick, c, LB}} + \tilde{R}_{\text{spread, c, LB}})`$ — especially when finite structural walls $`\tilde{t}_{\text{wall, min}} > 0`$ or low cavity fraction $`\alpha_c < 1`$ impose wall/frame spreading overhead — the solid plate wins unconditionally.

3. **Shell Conductivity Contrast ($`k_s`$ Dependence):**
   Because $`\Pi_v \propto k_s`$, $`\text{Bi}_{\text{int}} \propto k_s^{-1}`$, and $`\text{Bi} \propto k_s^{-1}`$, high-conductivity shells (large $`k_s`$, small $`\kappa = k_l/k_s`$) present a far stricter solid-conduction benchmark (wider $`I_c \le 0`$ region) than low-conductivity shells (small $`k_s`$), where solid spreading resistance scales inversely with $`k_s`$ and the two-phase vapour chamber outperforms the solid plate across almost all non-choked $`(\tau_t, \epsilon_h)`$ states.

---

## 8. Summary Table of Analytical Bounding Hierarchy

| Bound | Formula Reference | Guaranteed Ordering | Exact Regime Coverage |
| :--- | :--- | :--- | :--- |
| **Strict Analytical Lower Bound** | Eq. (5.11) / Theorem 5.2, Eq. (5.18) | $`\tilde{R}_{\text{analytical, min}} \le \tilde{R}_{\text{VC, min}}`$ | 0% violations across all fluids, metals, aspect ratios, hotspot offsets, $`\tau_t`$, $\text{Bi}$, $Q$, $`T_{\text{amb}}`$ |
| **Exact Best-Case Optimum** | Global min over 9 design vars under best-case limits | $`\tilde{R}_{\text{analytical, min}} \le \tilde{R}_{\text{VC, min}} \le \tilde{R}_{\text{VC, max}}`$ | Evaluated via Kummer-accelerated exact 3D Muzychka + self-consistent $`T_{\text{sat}}`$ + `DE` + `SLSQP` |
| **Conservative Upper Bound** | Min over $`(t_{\text{wick, e}}, t_{\text{wick, c}}, t_{\text{vap}})`$ under conservative limits | $`\tilde{R}_{\text{VC, min}} \le \tilde{R}_{\text{VC, max}} \le \tilde{R}_{\text{analytical, max}}`$ | Both horizontal ($\phi = 0^\circ$) and gravity-opposed ($\phi = +90^\circ$) |
| **Analytical Upper Bound** | Constructive allocation (6.2), Eq. (6.3)–(6.6) | $`\tilde{R}_{\text{VC, max}} \le \tilde{R}_{\text{analytical, max}}`$ | Series-free closed form whenever $`\mathcal{F}_{\text{cons}} \ne \emptyset`$ |
| **Guaranteed Crossover ($`I_c \le 0`$)** | Theorem 7.1, Eqs. (7.3)–(7.5) | Criterion satisfied $`\implies \tilde{R}_{\text{VC, min}} \ge \tilde{R}_{\text{solid}}`$ | Valid even under nonlinear Clausius–Clapeyron $`T_{\text{sat}}`$ self-heating feedback |
