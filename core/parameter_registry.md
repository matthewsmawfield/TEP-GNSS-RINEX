## TEP Parameter Registry

Generated from parameter_registry.yaml. Classification records provenance; a benchmark is not an empirical calibration. Numerical values and descriptive claims retain the YAML's declared scope; this table is not independent validation.

| Symbol | Meaning | Value | Units | Class | First introduced | Used in |
|---|---|---|---|---|---|---|
| $\beta_A$ | Conformal coupling strength in A(phi) = exp(beta_A * phi / M_Pl) | -1.0 | dimensionless | fundamental | Paper 0 | 0, 1, 2, 3, 4, 6, 10, 11, 12, 14, 15, 17, 18, 19, 22, 23, 24, 25, 26, 28, 29, 31, 32 |
| $\rho_T$ | Temporal Topology saturation scale (observationally proxied by density) | 20.0 | g cm^{-3} | calibrated | Paper 6 | 6, 14, 17, 18, 23, 24 |
| $\lambda_T$ | Clock-correlation length (Temporal Topology coherence length) | 4200.0 | km | calibrated | Paper 1 | 1, 2, 3, 6, 14, 17 |
| $\alpha_{\log}$ | Lab-scale density-sector coupling | -0.00766 | dimensionless | exploratory | retired (withdrawn programme) | none |
| $\beta_{\text{geom}}$ | Mass-sector geometric coupling | 0.00015 | dimensionless | exploratory | retired (withdrawn programme) | none |
| $M_{\text{ref}}$ | Reference mass scale for geometric coupling | 1.0e18 | kg | exploratory | retired (withdrawn programme) | none |
| $\kappa_{\text{canonical}}$ | Canonical galaxy-scale observable response coefficient | 9.6e5 | mag | benchmark | Paper 11 | 11, 12 |
| $\kappa_{\text{nested}}$ | Nested clock-ratio bound on the raw conformal channel | -0.00075 | mag | derived | Paper 11 | 0, 11 |
| $\kappa_{\text{Cep}}$ | Cepheid observable response coefficient | Not specified | dimensionless | observable_response | Paper 11 | 11, 12 |
| $\kappa_{\text{MSP}}$ | Pulsar in-equation acceleration coupling (screened) | 0.05 | dimensionless | observable_response | Paper 10 | 10, 17 |
| $\tilde\kappa_{\text{MSP}}$ | Full empirical pulsar response coefficient (pipeline inversion) | 29000.0 ± 45000.0 | dimensionless | observable_response | Paper 10 | 10, 11, 6 |
| $\kappa_{\text{WB}}$ | Wide-binary observable response coefficient | 0.371 | dimensionless | derived | Paper 0 | 0, 13, 16 |
| $\kappa_{\text{LLR}}$ | LLR/flyby observable response coefficient | 1.59e-14 | dimensionless | derived | Paper 0 | 0, 8, 15, 17 |
| $\Gamma_X$ | Channel-specific geometric projector | Not specified | dimensionless | derived | Paper 0 | 0, 1, 2, 4, 6, 10, 11, 12, 14, 15, 16, 17, 18, 19 |
| $\text{strong-field}$ | Strong-field hyperbolicity status | Not specified | dimensionless | derived | Paper 0 | 0 |
| $\text{quantum}$ | Quantum formalization status | Not specified | dimensionless | derived | Paper 0 | 0, 24, 25 |
| $\epsilon_T$ | Late-time cosmic-web drift-transport departure amplitude | 0.0194 | dimensionless | calibrated | Paper 26 | 26 |
| $\phi_0$ | Present-day scalar field amplitude (phenomenological) | Not specified | dimensionless | exploratory | Paper 22 | 18, 22, 26 |
| $n$ | Redshift exponent in phenomenological conformal factor | Not specified | dimensionless | exploratory | Paper 22 | 18, 22 |
| $\beta_{\text{spin}}$ | Phenomenological screening coefficient in tanh ansatz | 0.01 | dimensionless | calibrated | Paper 24 | 24 |
| $\beta_{\text{Cassini}}$ | Upper bound on the unscreened DEF-normalized coupling \|α_DEF\| from the Cassini PPN test; on the canonical σ = 1 Causal Area Reciprocity metric at B = 0, linear γ_PPN − 1 ≡ 0 and β_PPN − 1 ≡ 0 identically (while the σ = 0 lapse-only diagnostic bounds S_Σ(⊙) ≲ 1.15×10⁻⁵ and two-branch y_tb(1.6 R_⊙) = 2.16×10⁻⁸ gives 4.32×10⁻⁸) | 0.0034 | dimensionless | observable_response | Paper 0 | 0, 6, 18, 22, 24 |
| $B_{\text{eff}}(\phi,X)$ | Kinetically dressed disformal coupling function | Not specified | mass^{-4} for a dimension-one canonical scalar; dimensionless only in explicitly nondimensionalized benchmark coordinates | fundamental | Paper 0 | 0, 4, 9, 22, 28, 29 |
| $H_0$ | Hubble constant (TEP-corrected local value) | 67.83 ± 1.56 | km s^{-1} Mpc^{-1} | calibrated | Paper 11 | 11, 26 |
| $S_8$ | Structure growth amplitude | Not specified | dimensionless | exploratory | Paper 26 | 26 |
| $V(\phi)$ | Canonical scalar potential branch | V(u) = V_matter(u) e^{-(u/u_s)^4} + V_0 e^{-(u_s/u)^4} | M_Pl^4 (dimensionless-u form) | fundamental | Paper 0 | 0 |
| $\Lambda_T$ | Cosmic-drift chronometric gradient scale (g_t = c H_0 / 2 anchor; code alias $\Lambda_X$) | 1.9068 | meV (derived from sqrt(M_Pl H_drift / c)) | derived | Paper 0 | 0, 4, 6, 7, 12, 13, 17, 26, 28 |
| $\lambda_{\rm quartic}$ | Quartic self-coupling of the local relative-excursion potential benchmark | 7.526e-66 | dimensionless | calibrated | Paper 0 | 0, 6, 7, 10, 22, 28 |
| $\Lambda_V$ | Equivalent potential-normalization scale of the quartic branch | 127.5 | GeV | derived | Paper 6 | 0, 6 |
| $\rho_{\rm sat}$ | Self-quenching density (u_min ~ 1 crossing; temporal-well regime) | 6.1e25 | g cm^{-3} | derived | Paper 6 | 6, 28 |
| $u_{\rm min}$ | Density-set scalar-field equilibrium amplitude | Not specified | dimensionless | derived | Paper 0 | 0, 6, 7, 28 |
| $u_s$ | Master-potential plateau knee (self-quenching scale of the field amplitude) | 10.0 | dimensionless | benchmark | Paper 0 | 0, 6, 28 |

### Class definitions

- *fundamental* — Axiomatic or theoretically fixed parameter; changes would alter the framework itself.
- *calibrated* — Determined from experimental data with well-defined uncertainty; shared across analyses.
- *benchmark* — Declared numerical reference or prior; not an empirical calibration or independently derived value.
- *observable_response* — Domain-level empirical transfer coefficient; specific to a measurement domain.
- *nuisance* — Required for analysis but not a TEP parameter of direct physical interest.
- *exploratory* — Under investigation; value or existence not yet firmly established.
- *derived* — Structure or value computed from the action/pipeline; where the value additionally requires an environmental input or is a calibration identity, the description must say so.

### Parameter provenance and scope

#### beta_A

Locked lab-scale convention. Universal conformal coupling governing clock-rate rescaling.

#### rho_T

Phenomenological proximity scale at which collective many-body screening suppresses observable temporal shear, observationally proxied by the density rho_T ~ 20 g/cm^3. Corpus convention (decided 2026-09-28): rho_T = 20 g/cm^3 is the formal normalization adopted on the IGS precise-product branch (lambda_T ~ 4,200 km), not an independently measured constant. The fitted correlation-length family is estimator-dependent — precise-product bracket ~1.9-4.5x10^3 km (rho_T ~ 8-70 g/cm^3 effective band, epoch/window scatter dominant), raw channels bound below at ~0.7-1.1x10^3 km, MGEX held-out corroboration 1,862 +/- 112 km — so the numerical rho_T inherits the band of the adopted branch. The geometric identification lambda_T = R_T inverts the adopted 4,200 km to rho_T = 19.24 g/cm^3 — a 3.8% self-consistency residual that is a calibration identity, not an independent derivation (step_03). The atomic-scale (R_T(m_p) ~ a_0) and magnetar (P_crit ~ 6.8 s) anchors are estimator-independent cross-checks on the adopted normalization. Density is an observable proxy, not the causal parameter; the fundamental scale is geometric overlap governed by the packing fraction eta = (r_c/lambda_F)^3. Note: rho_c is reserved for per-cluster central density (Paper 10).

#### lambda_T

Canonical terrestrial correlation length for all forward analysis (terrestrial clock FEM, rho_T chain, etc.), adopted at 4,200 km on the IGS precise-product branch of the estimator family (25-year multi-center GNSS, Papers 1-2/6; long-span code 4,201 +/- 1,967 km). The fitted scale is product-dependent: precise-product bracket ~1.9-4.5x10^3 km with epoch/window scatter dominant; raw SPP channels ~0.7-1.1x10^3 km; raw ionofree 4,767 +/- 835 km. Paper 14 MGEX held-out verification (~1 yr combined-clock product, lambda = 1,862 +/- 112 km; annual-direction scan projection-degenerate and does not localize a CMB frame) corroborates a distance-structured signal on a different product but is not adopted for dimensional normalization. Cross-scale closure (steps 03-04): lambda_T is identified with the geometric saturation radius R_T = (3M/(4pi*rho_T))^{1/3}, not the Compton wavelength; the conditional Green-function covariance has its 1/e crossing near R_T (~4,003-4,012 km) without inserting the measured scale. Lab-scale crustal value is LAB_COHERENCE_LENGTH_M = 50 km.

#### alpha_log

Retired exploratory value from the withdrawn Naivasha lab-sector programme (no live paper). Negative by field-equation sign. Magnitude determined from requirement that TEP reproduce correct order of magnitude for laboratory metrology shifts. Former production use in Papers 25 (KIN 2DEG predictors) and 34 (PSR compact-object field) is resolved: both pipelines use the canonical local-equilibrium density response (core/scalar_field.py: equilibrium_u; Paper 34 uses the screened exterior charge u_scr(R)/u_unscr(R)). Legacy keyword arguments remain accepted for API compatibility but are ignored.

#### beta_geom

Retired exploratory parameter from the withdrawn Naivasha lab-sector programme (no live paper). Geometric coupling for mass-dependent scalar field contributions. Former production use in Paper 34 (PSR) is resolved: the exterior channel uses the canonical screened profile phi_profile_spherical with charge u_scr(R)/u_unscr(R). Legacy keyword arguments remain accepted for API compatibility but are ignored.

#### M_ref

Retired exploratory parameter from the withdrawn Naivasha lab-sector programme (no live paper). Threshold mass where phi_mass ~ beta_geom.

#### kappa_canonical

Expected bare-scale coupling for Cepheid P-L shifts before environmental screening. Declared theory benchmark used as prior in multi-anchor regression; the magnitude unit records the observational channel, not a physical dimension of the coupling. Step_05 derives the transfer structure (Gamma_gal inherited from the Cepheid projector with redshift transfer factor), but the numerical benchmark retains its declared provenance. Paper 12 uses the alias kappa_gal = kappa_canonical.

#### kappa_nested

Raw clock-ratio coefficient from the nested spectroscopic-to-Cepheid rate ratio on the uniform-profile benchmark (Paper 11, step_61): kappa_nested = (b/ln10) * Delta ln q / X = -7.5e-4 mag, delta_mu ~ 3e-10 mag at X = V_rot^2/c^2 for 200 km/s. The common galactic rate cancels in the ratio; alternative reference-clock conventions (volume-mean light depth, direct Cepheid-to-Cepheid baseline comparison) leave |kappa| of order unity at most. Establishes that the measured kappa_Cep is a response-sector coefficient, not a conformal clock-ratio artifact.

#### kappa_Cep

Domain-level transfer coefficient mapping TEP structure to Cepheid period-luminosity shifts. Step_05 derives the transfer structure: kappa_Cep = |beta_A| S_Cep Gamma_Cep with distance-modulus projector Gamma_Cep = 5/ln10 ~ 2.17, complemented by the stellar-envelope inverse-density P^2 transfer closure (Paper 11 step_62 / Paper 0 step_05): kappa_{P^2} = (1.191 +/- 0.480)x10^4 mag at the 10 d Leavitt pivot, robustly constraining the amplitude-sector product lambda_0 rho_T = 0.199 +/- 0.080 g cm^-3 (lambda_0 = 0.010 +/- 0.004 at rho_T = 20 g cm^-3).

#### kappa_MSP

In-equation coupling in the pulsar spin-down equation; unsuppressed geometric amplitude ~10^6, screened to kappa_MSP^emp ~ 0.05. In Paper 10 (TEP-COS; 550 real MSPs across 29 globular clusters + 351 field controls and a 148-model / 20-cluster CMC Newtonian baseline), the observed cluster density-scaling slope is Gamma_obs = 0.393 +/- 0.079 dex/dex vs Newtonian CMC Gamma_N = 0.748 +/- 0.039 dex/dex (4.1-sigma rejection; 0.860 +/- 0.058 rescaled). On the selected two-branch kinetic sector P_{,X}(xi) = k sqrt(xi) + 2 xi, the low-acceleration scaling g_eff proportional to g_N^{1/2} predicts the parameter-free suppressed slope Gamma_TEP = Gamma_N / 2 = 0.374 +/- 0.020 dex/dex (0.430 +/- 0.029 rescaled), matching Gamma_obs at 0.23 sigma (0.44 sigma rescaled; Paper 0 step_05 msp_kinetic_slope_closure). Distinct from the direct proper-time projector Gamma_MSP = 1 in kappa_MSP = |beta_A| S_A Gamma_MSP.

#### tilde_kappa_MSP

Full response coefficient from step_44_kappa_msp_prior.json, obtained by inverting the 0.63 dex raw excess with real cluster parameters: κ̃_MSP = (2.9 ± 4.5) × 10⁴. This is the observable response; the pre-screening geometric amplitude is ~10⁶ (see kappa_MSP). Suitable for cross-probe comparison with kappa_Cep. Effective screening factor S_MSP ~ 0.027 relative to unsuppressed ~10⁶.

#### kappa_WB

Wide-binary observable response on the selected two-branch kinetic sector P_{,X} = k sqrt(xi) + 2 xi (k = 4*sqrt(2)*g_t/a_0 ~ 16.03). The screening transition scale R_s = r_*(M) = sqrt(GM/g_t) proportional to M^{1/2} and the saturation amplitude follow from the derived flux identity Gamma_WB = 4*sqrt(2)/k ~ 0.353. Solving the embedded nonlinear elliptic PDE at the self-consistent solar-circle scalar shear u_0 = 0.163 g_t (the shear-supported share of the rotation, g_shear = 1.11e-10 vs g_N = 1.04e-10 m/s^2 at v_c = 233 km/s, R_0 = 8.2 kpc — xi_env = u_0^2/2 ~ 0.013, NOT the naive total-acceleration ratio a_sun/g_t ~ 0.63) and convolving with 3D deprojection (Paper 0 step_56 / Paper 13 step_020) predicts alpha_sat = 0.371 (0.44 sigma vs observed 0.366 +/- 0.012) and R_s = 3,676 AU (1.69 sigma vs observed 2,646 +/- 609 AU; improving to alpha_sat = 0.347 and R_s = 2,940 AU at 0.48 sigma under the two-centre mutual-force integration of step_59/75), while excluding the unit-term baseline (alpha_sat ~ 0.72) at ~30 sigma. The quoted alpha_sat is the honest pure-propagator reading (q^2 = 1): for resolved field wide binaries the ambient suppression is already encoded in the PDE boundary conditions, so the nested vertex-squared S_Sigma^2 form — the unresolved hierarchical point-mass approximation — must not be applied on top; applying it would double-count the ambient (step_020 single-vertex S_Sigma = 0.534 and vertex-squared S_Sigma^2 = 0.285 readings are shown only as diagnostics and are excluded by the data at >12 sigma).

*Derivation status:* derived on selected two-branch kinetic sector (Gamma_WB = 4*sqrt(2)/k ~ 0.353; predicted alpha_sat = 0.371 at 0.44 sigma)

#### kappa_LLR

LLR/flyby channel response coefficient. Derived (step_05): kappa_LLR = |beta_A| S_LLR Gamma_LLR, with Gamma_LLR = 1 (orbital range projector; the fitted Keplerian monopole is absorbed) and S_LLR = S_Sigma(g_lunar) = 1.59e-14 from the corpus screening operator S_Sigma(g) = [1+(g/g_t)^2]^-1, g_t = cH_0/(2|beta_A|) (master-action closure, R11/step_27; equivalently the pairwise form [1+(R_s/s)^4]^-1). Small but nonzero at lunar distance; far below the current LLR residual floor. Earlier versions used a Yukawa propagator exp(-r/R_T)(1+r/R_T) treating the density-transition radius R_T ~ 4146 km as a Compton range — an inconsistent massive-scalar ansatz superseded by the derived P(X) screening operator. Flyby: conformal channel screened to delta_v/v ~ 1.7e-30 at the surface field; any real flyby residual requires the disformal sector (step_08). Corrected 2026-09-25.

#### Gamma_X

Geometric/kinematic projector for channel X (steps 04-05, 56, 80, 86): the dimensionless channel-geometry factor in kappa_X = |beta_A| S_X Gamma_X across all seven canonical observational channels. Derived values: Gamma_GNSS = |beta_A| (two-point clock covariance is quadratic in the coupling; the fluctuation Green's-function spectrum and correlation length lambda_T ~ R_T enter the channel functional F_X, not the projector), Gamma_Cep = 5/ln10 ~ 2.17, Gamma_MSP = 1 (direct proper-time projection, paired with the kinetic density-scaling exponent 1/2 in Gamma_TEP = Gamma_N/2), Gamma_gal = Gamma_Cep (1+z)^(-beta_A Delta u) ~ 2.17, Gamma_LLR = 1 with the S_Sigma(g) suppression carried by S_X, Gamma_WB = 4*sqrt(2)/k ~ 0.353 on the selected two-branch kinetic sector (predicting alpha_sat = 0.371 vs observed 0.366 +/- 0.012 at 0.44 sigma; Paper 0 step_56 / Paper 13 step_020), and Gamma_lens = 1 under the canonical sigma = 1 reciprocal causal matter metric (Causal Area Reciprocity: Phi_lens = Phi_dyn = Phi_N + c^2 beta_A u_grav, M_lens / M_dyn = 1 identically; Paper 0 step_86, superseding the excluded sigma = 0 Gamma_lens = 1/2 lapse-only diagnostic).

#### strong_field_status

Strong-field analysis (step_06): perturbative Einstein-conformal-scalar sector is strongly hyperbolic; GW170817 bounds the observed propagation-sector tensor-cone split (~few x 10^-15) but does not directly bound the matter-dependent scalar principal coefficients (KMZ 2012). TEP EOM remain second-order (Horndeski-class, no Ostrogradsky); scalar-Gauss-Bonnet is likewise second-order, though its characteristics can fail or degenerate on nontrivial backgrounds (Papallo-Reall 2017). Necessary conditions: Z_t > 0, Z_s > 0, metric nondegeneracy — not sufficient: A=1, B=1, q=0, rho=3, p=2 is regular but elliptic (Z_t=4, Z_s=-1, c_s^2=-1/4). Full coupled strong-field proof open.

#### quantum_status

Quantum formalization (step_07): 6 kinematics items established from proper-time postulate (Schrodinger equation, unitarity, species sensitivity, phase accumulation, decoherence requires trace, Dirac conformal rescaling). 6 dynamics items remain candidate (path integral, spin-1/2, antiparticles, Born rule, renormalizability, Standard Model) requiring additional structure in Papers 24-25.

#### epsilon_T

Single late-time cosmic-web drift-turnover / void-to-halo transport departure amplitude from the joint Pantheon+ + DESI DR2 BAO + Planck acoustic-angle inference (Paper 26 step_03_14 Native background: epsilon_T = 0.0194, z_T = 0.50, achieving Delta chi^2 = -8.06 and Delta AIC = -4.06 relative to LCDM and generating the emergent DESI thawing signature (w_0, w_a) ~ (-0.83, -0.44)). Vanishes at z >> z_T, leaving the early-universe omega_cdm = 0 baryon-sourced acoustic closure (Paper 18 step_21) completely free of epsilon parameters. Historical line-of-sight normalization checks (epsilon_los = 0.8826 +/- 0.0502 vs analytic pure-conformal identity epsilon = 1) and background spline null diagnostics (epsilon_diag < 0.0087) are archived diagnostic controls rather than additional free theory parameters.

#### phi0

Phenomenological amplitude parameter in redshift-dependent ansatz. Not the fundamental scalar field value.

#### n_phi

Exponent in A(z) phenomenological template. Under investigation.

#### beta_spin

Coefficient in the phenomenological screening ansatz A(ρ) = exp(-β tanh(ρ/ρ_c)). NOT the fundamental conformal coupling β_A = -1.0. Determined by requiring the screening transition span the observed density range.

#### beta_cassini_max

Cassini PPN bound (Bertotti et al. 2003), |γ_PPN − 1| < 2.3×10⁻⁵, expressed as the bound on an effective unscreened DEF-normalized coupling |α_DEF| < 3.4×10⁻³ (α_DEF² = 2β_A²). Under the canonical σ = 1 Causal Area Reciprocity matter metric (Paper 0 Step 86), Ψ_sp ≡ Φ_dyn so linear γ_PPN − 1 ≡ 0 and second-order β_PPN − 1 ≡ 0 hold identically at B = 0. On the historical σ = 0 lapse-only diagnostic γ_PPN−1 = −2β_A²S_Σ/(1+2β_A²S_Σ), the bound on the screened Solar source charge is S_Σ(⊙) ≲ 1.15×10⁻⁵ (5.8×10⁻⁶ on the legacy σ = −1 isotropic benchmark), and on the selected two-branch solar profile at 1.6 R_⊙, y_tb = 2.16×10⁻⁸ gives |γ_PPN−1| = 4.32×10⁻⁸ ≪ 2.3×10⁻⁵ (Paper 0 Step 80). The earlier phenomenological screening function f(ρ) = [1+(ρ/ρ_half)^n]⁻¹ is retired.

#### B

Kinetically dressed disformal coupling B_eff(u_grav, xi_grav) = (B_0 / Lambda_T^4) * [u_grav^2 / (1 + u_grav^2) * exp(-u_grav^4 / 2)] / (1 + k sqrt(xi_grav) + 2 xi_grav), anchored to the cosmic-drift chronometric scale Lambda_T = sqrt(M_Pl H_drift / c) with zero extra mass scales or gating parameters (Paper 0 Step 88). Normalizing to canonical fluctuation modes divides the bare operator by fluctuation stiffness Z(xi_grav) = 1 + P_,X(xi_grav) = 1 + k sqrt(xi_grav) + 2 xi_grav, so the natural order-unity Wilson benchmark B_0 = +1 clears fixed-endpoint ray-integrated Cassini Doppler at 1.6 R_⊙ by 498× (delta_gamma_disf = +4.62×10⁻⁸, B_0 <= 498; Shapiro B_0 <= 18.1), Solar-circle pointwise GW170817 (|dc/c| = 3.62×10⁻¹⁶, B_0 <= 2.76), and 40 Mpc two-halo path-integrated GW170817 (B_0 <= 86.6), while u_grav^IGM = 0 guarantees all-z IGM lapse safety (Upsilon_lapse^IGM ≡ 0). Without kinetic-stiffness dressing (Z ≡ 1), Cassini conjunction caps undressed B_0 <= 1.85×10⁻⁵. Admissibility selects B_0 >= 0 (the negative branch B < 0 fails hyperbolicity/null-cone checks in volume-balance reconstructions; Paper 0 App. E R5), and the same D_2(phi, X) kinetic dressing supplies the lapse-mandated ambient gate required in Paper 29 (Gate 10-b).

#### H0

The calibrated value 67.83 ± 1.56 km s^{-1} Mpc^{-1} is the conditional host-level reconstruction in Paper 11, which re-optimizes the environmental response. Its comparison with the TEP CMB value 66.70 ± 0.58 (Paper 26) is 0.68σ and is an internal comparison, not independent confirmation. The prespecified full-ladder endpoint projection instead gives 70.463 ± 0.972, retaining a 2.80σ offset from Planck. These estimator roles must be retained when importing H0; the Cepheid correction is an endpoint/environmental response rather than an additional cosmic-web path-integrated shear.

#### S8

S_8 = σ_8 √(Ω_m/0.3) from TEP cosmological fit. Under investigation in Paper 26.

#### V_scalar

Rule 12/18 anchor: one universal scalar sector, fixed once. On the global cosmological manifold, V_matter(u) = V_0 - (rho_bar/2) e^{-u} with V_0 ~ rho_Lambda ~ rho_crit (Paper 0 sec. 2.2 and sec. 8 reconstruction; step_16 interior roll), which remains of order rho_crit across cosmic epochs u = O(1) while smoothly interpolating onto the deep-well plateau V_0 above u_s. For localized dense-body boundary-value problems around an ambient baseline u_amb (steps 01-03, 76), the local relative excursion delta_u = u - u_amb is modeled by the effective anharmonic stiffness truncation (lambda/4) M_Pl^4 (delta_u)^4.

#### Lambda_T

Derived cosmic-drift chronometric gradient scale Lambda_T^4 = M_Pl^2 (H_drift / c)^2 (code alias Lambda_X / LAMBDA_KINETIC_MEV = 1.9068 meV at H_drift = 70 km/s/Mpc; zero independent mass cutoff) anchoring the local gravitational well functional P(xi_grav) = (2k/3) xi_grav^(3/2) + xi_grav^2 with P_{,X}(xi_grav) = k sqrt(xi_grav) + 2 xi_grav and xi_grav = X_grav / Lambda_T^4 on u_grav = varphi - u_drift. The selected sector has no canonical unit term on u_grav; 1 + 2 xi is retained only as a falsified historical control. The coefficient k = 4 sqrt(2) g_t / a_0 = 16.03 is fixed globally by a_0, not per-system refitted. Lambda_T governs exterior gradient screening via g_t = c H_0 / 2, lambda_quartic governs interior potential pinning, and rho_T calibrates geometric amplitude saturation R_T(M).

#### lambda_quartic

Dimensionless coupling in the local relative-excursion potential benchmark V_loc(delta_u) = (lambda/4) M_Pl^4 (delta_u)^4 around an ambient baseline u_amb (delta_u = u - u_amb) used for localized dense-body interior pinning (steps 01-03, 76), distinct from the global cosmological potential V_matter(u) = V_0 - (rho_bar/2) e^{-u}. The operative branch lambda_Cassini = 7.526e-66 = 10^5 lambda_ref is selected by the local screening bound (the lambda_ref = 7.526e-71 point fails the linear-in-S_Sigma Cassini evaluation; Paper 6 App. C, Paper 7). The quartic exponent is itself selected, not free: the corpus amplitude law S_A ∝ rho^{1/3} = rho^{1/(m-1)} forces m = 4 (TEP-UCD step_14 amplitude_law_check). Compact-object bound: pulsar interiors remaining below u_s require lambda >~ 1.11e-84 (LAMBDA_QUARTIC_NS_BOUND); the Cassini branch passes by ~6.8e18, while the retired rho_T-normalized reading lambda = rho_T/M_Pl^4 = 2.45e-90 is excluded by compact objects, Compton resolution and Solar-System screening. Symbol collision note: several papers write it bare 'lambda'; where the same file also uses the GNSS covariance length the coupling is disambiguated (Paper 6 writes lambda_T for the length).

#### Lambda_V

Lambda_V = lambda_quartic^{1/4} M_Pl — the energy scale of the potential normalization expressed in units of mass: 127.5 GeV on the Cassini branch, 7.2 GeV on the reference branch (constants.py: LAMBDA_V_GEV / LAMBDA_V_REF_GEV). NOT an independent scale — derived from lambda_quartic. Its role is to prevent the two-scale conflation: the identification rho_T = Lambda_V^4 (equivalently Lambda ~ 96 keV) presupposes u_min(rho_T) ~ 1 and is excluded (step_14 excluded_normalization: 3e24 below the Cassini coupling, u_min(NS) ~ 21 > u_s, lambda_c(rho_T) ~ 3.4e7 km ≫ any terrestrial body).

#### rho_sat

Order-of-magnitude density at which the quartic equilibrium reaches u_min ~ 1: rho_sat ~ lambda_quartic M_Pl^4 (step_14: 6.14e25 g/cm^3; with the e^{-u} source factor the strict u_min = 1 crossing sits at e lambda M_Pl^4 ~ 1.7e26). This is the temporal-well interior scale (Paper 28), where exponential source suppression and the master-potential knee take over — NOT terrestrial saturation. Terrestrial screening saturation is the geometric/Compton-resolution crossover lambda_c(rho) ~ R_T(M), with lambda_c(rho_T) ~ 2.5e3 km ~ 0.6 R_T(Earth). The two scales form one density ladder on a single branch: Compton crossover at ~4 g/cm^3, perturbative quartic equilibria through pulsar densities (u_min ~ 1.5e-4), self-quenching only at rho ~ 1e26.

#### u_min

Interior minimum of the coupled field equation for the quartic branch: lambda M_Pl^4 u_min^3 = rho e^{-u_min}, i.e. u_min = (rho/(lambda M_Pl^4))^{1/3} for u_min << 1 (core/scalar_field.py: equilibrium_u). Values on the Cassini branch (step_14): 4.48e-9 at Earth's mean density, 6.88e-9 at rho_T, 1.48e-4 at neutron-star-core density. The amplitude response is exact quartic bookkeeping: S_A(rho) = min[1, u_min(rho)/u_min(rho_T)] = min[1, (rho/rho_T)^{1/3}]. Complementary to the kinetic sector: P_{,X} suppresses the gradient excursion while the potential fixes the interior amplitude (Earth interior u(0) ~ 2e-15 on the suppressed profile vs u_min ~ 4.5e-9).

#### u_s

Nominal knee of the master family V(u) = V_matter(u) e^{-(u/u_s)^4} + V_0 e^{-(u_s/u)^4}: the dimensionless field amplitude at which the matter-branch damping engages. Declared nominal value u_s = 10 (master-potential ansatz; closure probes scanned 10--50). Bounds: pulsar interiors must satisfy u_min(rho_NS) < u_s, which yields the quartic-normalization lower bound LAMBDA_QUARTIC_NS_BOUND = 1.11e-84.
