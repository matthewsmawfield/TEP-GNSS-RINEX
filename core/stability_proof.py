#!/usr/bin/env python3
"""
TEP Canonical Action & Stability Symbolic Contract
==================================================
Non-tautological SymPy verification of the core TEP mathematical identities
in the canonical (-,+,+,+) signature with reduced Planck mass
M_Pl = (8 pi G)^{-1/2} and universal coupling beta_A = -1:

  1. Stealth cosmological background stability (backward-compatible check).
  2. Selected two-branch kinetic sector P(X, phi) = -V + (2k/3) X|X|^{1/2}/Lambda^2
     + X|X|/Lambda^4: ghost freedom (P_X > 0), causal sound speed (0 < c_s^2 < 1),
     static-branch stress tensor domain-wall transparency (T_00 + T_perp = 0),
     angle-averaged optical source (2/3)|X|P_X, and two-branch flux Hessian
     Frobenius RMS deep-IR identity sqrt(2)/y_s.
  3. Weak-field scalar normalization & Rule-4 sign contract: exact factor of 2
     from M_Pl_red^2 = 1/(8 pi G) vs Poisson 4 pi G, giving u = 2 beta_A Phi / c^2 > 0
     and A = exp(beta_A u) < 1 in wells (Phi < 0), plus exact 1/3 edge-minus-core
     uniform-sphere conformal ratio.
  4. Canonical sigma = +1 Causal Area Reciprocity matter metric (Paper 0 Step 86):
     exact refractive index n(x) = 1 - 2 Phi_N/c^2 + 2 u + O(2) = 1 - 2 Phi_dyn/c^2
     and exact linear/second-order PPN closure (gamma_PPN - 1 = 0, beta_PPN - 1 = 0
     at B = 0), contrasted against legacy sigma = 0 and sigma = -1 branches.
  5. Kinetically dressed disformal coupling B_eff(u, xi) (Paper 0 Step 88):
     positivity, UV/IR vanishing, exact Sherman-Morrison inverse of
     g_tilde = A^2 eta + B grad(phi) grad(phi)^T in (-,+,+,+), and exact
     East/West signature-reversal invariance.
"""

from __future__ import annotations

import sympy as sp


def run_stealth_stability_proof() -> dict:
    """Verify legacy stealth kinetic-braiding background stability."""
    X, X_b, Z, U, h, delta_V = sp.symbols("X X_b Z U h Delta_V", real=True, positive=True)
    x = X / X_b
    L_phi = Z * X - U - delta_V * (1 - x) ** 2 + h * x * (1 - x) ** 2

    L_bg = sp.simplify(L_phi.subs(X, X_b))
    L_X = sp.diff(L_phi, X)
    L_X_bg = sp.simplify(L_X.subs(X, X_b))
    L_XX = sp.diff(L_X, X)
    L_XX_bg = sp.simplify(L_XX.subs(X, X_b))
    cs_num = sp.simplify(L_X_bg + 2 * X_b * L_XX_bg)

    assert sp.simplify(L_bg - (Z * X_b - U)) == 0
    assert sp.simplify(L_X_bg - Z) == 0
    assert sp.simplify(L_XX_bg - 2 * (h - delta_V) / X_b**2) == 0
    assert sp.simplify(cs_num.subs(h, delta_V) - Z) == 0

    return {
        "L_bg": str(L_bg),
        "L_X_bg": str(L_X_bg),
        "L_XX_bg": str(L_XX_bg),
        "cs2_at_h_eq_DeltaV": 1,
        "verified": True,
    }


def run_two_branch_contract() -> dict:
    """Verify two-branch kinetic sector stability, stress tensor, and flux Hessian."""
    xi, k, Lam4 = sp.symbols("xi k Lambda_X4", positive=True)
    # Timelike branch: X = +Lam4 * xi > 0
    P_timelike = Lam4 * (sp.Rational(2, 3) * k * xi ** sp.Rational(3, 2) + xi**2)
    P_xi = sp.simplify(sp.diff(P_timelike, xi) / Lam4)  # P_,X
    K_t = sp.simplify(P_xi + 2 * xi * sp.diff(P_xi, xi))
    cs2 = sp.simplify(P_xi / K_t)

    assert sp.simplify(P_xi - (k * sp.sqrt(xi) + 2 * xi)) == 0
    assert sp.simplify(K_t - (2 * k * sp.sqrt(xi) + 6 * xi)) == 0
    assert sp.limit(cs2, xi, 0, dir="+") == sp.Rational(1, 2)
    assert sp.limit(cs2, xi, sp.oo) == sp.Rational(1, 3)
    # Verify 1/3 < cs2 < 1/2 strictly for all k > 0, xi > 0
    assert sp.simplify((cs2 - sp.Rational(1, 3)) - k / (3 * (2 * k + 6 * sp.sqrt(xi)))) == 0
    assert sp.simplify((sp.Rational(1, 2) - cs2) - sp.sqrt(xi) / (2 * (k + 3 * sp.sqrt(xi)))) == 0

    # Static branch in (-,+,+,+): X = -|X| = -Lam4 * xi < 0
    # P = -Lam4 * ((2k/3) xi^{3/2} + xi^2), T_mn = P_,X d_m phi d_n phi + g_mn P
    P_static = -Lam4 * (sp.Rational(2, 3) * k * xi ** sp.Rational(3, 2) + xi**2)
    T_00 = sp.simplify(-P_static)
    T_rr = sp.simplify(2 * Lam4 * xi * P_xi + P_static)
    T_perp = sp.simplify(P_static)
    domain_wall_sum = sp.simplify(T_00 + T_perp)
    s_los_avg = sp.simplify(T_00 + (T_rr + 2 * T_perp) / 3)

    assert domain_wall_sum == 0
    assert sp.simplify(s_los_avg - sp.Rational(2, 3) * Lam4 * xi * P_xi) == 0

    # Two-branch flux law: J(p) = (k*p/sqrt(2) + p^2)*p, p = q*y, J(p)/q = 1 => P_X * y = 1
    q, y, p = sp.symbols("q y p", positive=True)
    J = (k * p / sp.sqrt(2) + p**2) * p
    K_perp = sp.simplify((J / p).subs(p, q * y))  # equals 1/y on shell via flux law
    K_par = sp.simplify(sp.diff(J, p).subs(p, q * y))
    # Eliminate k using flux law (k/sqrt(2))*q*y^2 + q^2*y^3 = 1
    k_sol = sp.solve((k / sp.sqrt(2)) * q * y**2 + q**2 * y**3 - 1, k)[0]
    K_perp_on = sp.simplify(K_perp.subs(k, k_sol))
    K_par_on = sp.simplify(K_par.subs(k, k_sol))
    K_rms = sp.simplify(sp.sqrt((2 * K_perp_on**2 + K_par_on**2) / 3))
    K_rms_ir = sp.simplify(K_rms.subs(q, 0))

    assert sp.simplify(K_perp_on - 1 / y) == 0
    assert sp.simplify(K_par_on - (2 / y + (q * y) ** 2)) == 0
    assert sp.simplify(K_rms_ir - sp.sqrt(2) / y) == 0

    return {
        "P_X": str(P_xi),
        "K_t": str(K_t),
        "cs2": str(cs2),
        "cs2_bounds": "(1/3, 1/2)",
        "static_domain_wall_T00_plus_Tperp": 0,
        "static_angle_avg_s_los": str(s_los_avg),
        "flux_K_perp_on_shell": str(K_perp_on),
        "flux_K_par_on_shell": str(K_par_on),
        "flux_rms_ir_limit": str(K_rms_ir),
        "verified": True,
    }


def run_weak_field_rule4_contract() -> dict:
    """Verify reduced-M_Pl factor of 2, Rule-4 signs, and uniform-sphere 1/3 ratio."""
    G, rho, R, r, c = sp.symbols("G rho R r c", positive=True)
    beta_A = sp.Integer(-1)  # Rule 3
    M_Pl_red_sq = 1 / (8 * sp.pi * G)

    # Poisson: nabla^2 Phi = 4 pi G rho => Phi = -2 pi G rho (R^2 - r^2/3) inside sphere
    # Scalar:  nabla^2 u   = (beta_A / M_Pl_red^2) (rho / c^2) = 8 pi G beta_A rho / c^2
    # Ratio of source terms = (8 pi G beta_A / c^2) / (4 pi G) = 2 beta_A / c^2
    source_ratio = sp.simplify(((beta_A / M_Pl_red_sq) / c**2) / (4 * sp.pi * G))
    assert sp.simplify(source_ratio - 2 * beta_A / c**2) == 0

    Phi_in = -2 * sp.pi * G * rho * (R**2 - r**2 / 3)
    u_in = sp.simplify(source_ratio * Phi_in)  # = +4 pi G rho (R^2 - r^2/3) / c^2 > 0
    u_core = sp.simplify(u_in.subs(r, 0))
    u_edge = sp.simplify(u_in.subs(r, R))
    assert sp.simplify(u_core) > 0
    assert sp.simplify(u_edge) > 0
    assert sp.simplify(u_core - u_edge) > 0  # deeper well at core

    # Conformal factor A = exp(beta_A u): ln A < 0 in wells (Rule 4)
    lnA_core = sp.simplify(beta_A * u_core)
    lnA_edge = sp.simplify(beta_A * u_edge)
    assert sp.simplify(lnA_core) < 0
    assert sp.simplify(lnA_edge - lnA_core) > 0  # blueward edge-minus-core

    # Uniform sphere ratio: |Delta ln A_ec| / (dv_conf / c), where dv_conf/c = 4 pi beta_A^2 G rho R^2 / c^2
    delta_lnA_ec = sp.simplify(lnA_edge - lnA_core)
    dv_conf_over_c = 4 * sp.pi * beta_A**2 * G * rho * R**2 / c**2
    sphere_ratio = sp.simplify(delta_lnA_ec / dv_conf_over_c)
    assert sphere_ratio == sp.Rational(1, 3)

    return {
        "u_over_Phi_c2_factor": str(source_ratio * c**2),
        "u_core_positive": True,
        "lnA_core_negative": True,
        "uniform_sphere_edge_core_ratio": str(sphere_ratio),
        "verified": True,
    }


def run_reciprocal_metric_ppn_contract() -> dict:
    """Verify canonical sigma=+1 Causal Area Reciprocity refractive index & PPN closure."""
    eps, phiN, u, sigma = sp.symbols("eps Phi_N u sigma", real=True)
    beta_A = sp.Integer(-1)
    # Perturbative scaling Phi_N -> eps * Phi_N, u -> eps * u
    # Standard isotropic Einstein-frame weak-field metric through second order in Phi_N:
    # g_E_00 = -exp(2 Phi_N) = -(1 + 2 Phi_N + 2 Phi_N^2 + ...), g_E_ij = (1 - 2 Phi_N) delta_ij
    # Matter-frame metric: g_tilde_00 = A^2 g_E_00, g_tilde_ij = A^{-2 sigma} g_E_ij
    A = sp.exp(beta_A * eps * u)
    g00 = -A**2 * (1 + 2 * eps * phiN + 2 * eps**2 * phiN**2)
    gxx = A ** (-2 * sigma) * (1 - 2 * eps * phiN)

    # Null refractive index n = sqrt(-gxx / g00)
    n_expr = sp.sqrt(-gxx / g00)
    n_series = sp.series(n_expr, eps, 0, 2).removeO()
    n_lin_coeff = sp.simplify(sp.diff(n_series, eps))
    # Expected: -2*Phi_N - (1 + sigma)*beta_A*u = -2*Phi_N + (1 + sigma)*u
    assert sp.simplify(n_lin_coeff - (-2 * phiN + (1 + sigma) * u)) == 0

    # At canonical sigma = +1: n = 1 - 2*(Phi_N - u) = 1 - 2*Phi_dyn => gamma_PPN - 1 === 0
    # Check Newtonian and spatial potentials from g00 = -(1 + 2 Phi_dyn + 2 beta_PPN Phi_dyn^2) and gxx = (1 - 2 Psi_sp)
    g00_s1 = sp.series(-g00.subs(sigma, 1), eps, 0, 3).removeO()
    gxx_s1 = sp.series(gxx.subs(sigma, 1), eps, 0, 3).removeO()
    # Linear coefficients: Phi_dyn = Phi_N - u, Psi_sp = Phi_N - u
    Phi_dyn = sp.simplify(sp.diff(g00_s1, eps).subs(eps, 0) / 2)
    Psi_sp = sp.simplify(-sp.diff(gxx_s1, eps).subs(eps, 0) / 2)
    assert sp.simplify(Phi_dyn - (phiN - u)) == 0
    assert sp.simplify(Psi_sp - Phi_dyn) == 0  # gamma_PPN === 1 identically at B = 0

    # Full second-order PPN beta check on combined metric (arbitrary Phi_N and u):
    # -g00 = e^{-2u}(1 + 2 Phi_N + 2 Phi_N^2) = 1 + 2(Phi_N - u) + 2(Phi_N - u)^2 + O(eps^3)
    #      = 1 + 2 Phi_dyn + 2 Phi_dyn^2 + O(eps^3)
    # In isotropic PPN: -g00 = 1 + 2 Phi_dyn + 2 beta_PPN Phi_dyn^2 => beta_PPN === 1 identically!
    c2_combined = sp.simplify(sp.diff(g00_s1, eps, 2).subs(eps, 0) / 2)
    beta_ppn_combined = sp.simplify(c2_combined / (2 * Phi_dyn**2))
    assert beta_ppn_combined == 1
    c2_pure_u = sp.simplify(c2_combined.subs(phiN, 0))
    beta_ppn_pure_u = sp.simplify(c2_pure_u / (2 * (Phi_dyn.subs(phiN, 0)) ** 2))
    assert beta_ppn_pure_u == 1

    # Contrast sigma = 0 (lapse-only): Psi_sp = Phi_N != Phi_dyn (gamma_PPN != 1)
    n_s0 = sp.simplify(n_lin_coeff.subs(sigma, 0))
    # Contrast sigma = -1 (isotropic conformal): u cancels from n(x) completely
    n_sm1 = sp.simplify(n_lin_coeff.subs(sigma, -1))
    assert sp.simplify(n_s0 - (-2 * phiN + u)) == 0
    assert sp.simplify(n_sm1 - (-2 * phiN)) == 0

    return {
        "n_linear_general_sigma": str(n_lin_coeff),
        "sigma_plus1_Psi_minus_Phi_dyn": 0,
        "sigma_plus1_gamma_PPN": 1,
        "sigma_plus1_beta_PPN_combined": int(beta_ppn_combined),
        "sigma_plus1_beta_PPN_pure_scalar": int(beta_ppn_pure_u),
        "sigma_zero_n_linear": str(n_s0),
        "sigma_minus1_n_linear": str(n_sm1),
        "verified": True,
    }


def run_disformal_and_signature_contract() -> dict:
    """Verify dressed B_eff(u,xi), Sherman-Morrison inverse, and signature invariance."""
    u, xi, k, B0, Lam4 = sp.symbols("u xi k B_0 Lambda_T4", positive=True)
    B_eff = (B0 / Lam4) * (u**2 / (1 + u**2) * sp.exp(-u**4 / 2)) / (1 + k * sp.sqrt(xi) + 2 * xi)

    assert sp.limit(B_eff, u, 0, dir="+") == 0
    assert sp.limit(B_eff, u, sp.oo) == 0
    assert sp.limit(B_eff * xi, xi, sp.oo) == sp.simplify(
        (B0 / (2 * Lam4)) * (u**2 / (1 + u**2) * sp.exp(-u**4 / 2))
    )

    # Exact Sherman-Morrison inverse in canonical (-,+,+,+) signature
    A_s, B_s = sp.symbols("A B", positive=True, real=True)
    g0, g1, g2, g3 = sp.symbols("d0 d1 d2 d3", real=True)
    grad = sp.Matrix([g0, g1, g2, g3])
    eta_E = sp.diag(-1, 1, 1, 1)
    g_E = A_s**2 * eta_E + B_s * (grad * grad.T)
    X_E = (grad.T * eta_E * grad)[0, 0]
    v_E = eta_E * grad
    g_E_inv = A_s ** (-2) * eta_E - (B_s / (A_s**4 + A_s**2 * B_s * X_E)) * (v_E * v_E.T)
    assert sp.simplify(g_E * g_E_inv - sp.eye(4)).is_zero_matrix

    # East/West signature-reversal bridge: eta_W = -eta_E, B_W = -B_E => g_W = -g_E
    eta_W = -eta_E
    B_W = -B_s
    g_W = A_s**2 * eta_W + B_W * (grad * grad.T)
    X_W = (grad.T * eta_W * grad)[0, 0]
    v_W = eta_W * grad
    g_W_inv = A_s ** (-2) * eta_W - (B_W / (A_s**4 + A_s**2 * B_W * X_W)) * (v_W * v_W.T)
    assert sp.simplify(g_W + g_E).is_zero_matrix
    assert sp.simplify(g_W_inv + g_E_inv).is_zero_matrix
    assert sp.simplify(B_W * X_W - B_s * X_E) == 0

    return {
        "B_eff_u0_limit": 0,
        "B_eff_u_inf_limit": 0,
        "B_eff_high_xi_scaling": "1/(2*xi)",
        "sherman_morrison_east_coast_verified": True,
        "east_west_signature_invariance_verified": True,
        "verified": True,
    }


def run_canonical_contract_proof(verbose: bool = True) -> dict:
    """Run all five canonical symbolic contracts and assert exact closure."""
    results = {
        "stealth_background": run_stealth_stability_proof(),
        "two_branch_kinetic": run_two_branch_contract(),
        "weak_field_rule4": run_weak_field_rule4_contract(),
        "reciprocal_metric_ppn": run_reciprocal_metric_ppn_contract(),
        "disformal_and_signature": run_disformal_and_signature_contract(),
    }
    assert all(v["verified"] for v in results.values())
    if verbose:
        print("=" * 72)
        print("TEP CANONICAL SYMBOLIC CONTRACT (5/5 VERIFIED)")
        print("=" * 72)
        for name, res in results.items():
            print(f"  [PASS] {name}: {res}")
    return results


def run_stability_proof() -> dict:
    """Backward-compatible entry point running the full canonical contract."""
    return run_canonical_contract_proof(verbose=True)


if __name__ == "__main__":
    run_canonical_contract_proof(verbose=True)
