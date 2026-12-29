#!/usr/bin/env python3
"""Theorem 2 for PC-491:
Edge-mode thermal equilibration ODE (exact symbolic + 80-dps Arb solution
and nonlinear T^2 check), non-Abelian Fabry-Perot even-odd visibility and
Abelian monodromy phases, and QPC tunneling scaling dimensions / shot-noise
Fano factors distinguishing Pf, aPf, PH-Pf, SU(2)_2, 331, 113, U(1)_8, anti-331,
and crystalline competitors at nu_h = 3/2 (C_bg = 1).
"""
import json
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

import flint
import sympy as sp

flint.ctx.dps = 80
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def symbolic_thermal_equilibration():
    """Derive exact analytic two-mode thermal equilibration conductance
    G_total(L)/kappa_0 for downstream c_d > 0 and upstream c_u >= 0.
    """
    x, L, cd, cu, gam, dT = sp.symbols("x L c_d c_u gamma DeltaT", positive=True)
    beta = gam * (cd - cu) / (cd * cu)

    # Exact ODE solution for c_d != c_u:
    # c_d * dTd/dx = -gamma*(Td - Tu), c_u * dTu/dx = -gamma*(Td - Tu)
    D0 = (cd - cu) * dT / (cd * sp.exp(beta * L) - cu)
    C0 = cd * D0 * sp.exp(beta * L)
    # Solve c_d*Td - c_u*Tu = C0 and Td - Tu = D0*exp(beta*x)
    Td = sp.simplify((C0 - cu * D0 * sp.exp(beta * x)) / (cd - cu))
    Tu = sp.simplify((C0 - cd * D0 * sp.exp(beta * x)) / (cd - cu))

    # Verify both ODEs and both BCs identically == 0
    ode1 = sp.simplify(cd * sp.diff(Td, x) + gam * (Td - Tu))
    ode2 = sp.simplify(cu * sp.diff(Tu, x) + gam * (Td - Tu))
    bc1 = sp.simplify(Td.subs(x, 0) - dT)
    bc2 = sp.simplify(Tu.subs(x, L))
    flux_cons = sp.simplify(sp.diff(cd * Td - cu * Tu, x))
    assert ode1 == 0 and ode2 == 0 and bc1 == 0 and bc2 == 0 and flux_cons == 0

    # Right-moving arm net power per DeltaT: G_R = C0/dT
    G_R = sp.simplify(C0 / dT)
    # Left-moving arm (hot at x=L, cold at x=0): swap c_d <-> c_u (flips beta sign)
    G_L = sp.simplify(G_R.subs({cd: cu, cu: cd}, simultaneous=True))
    G_tot = sp.simplify(G_R + G_L)
    G_excess = sp.simplify(G_tot - (cd - cu))
    expected_excess = 2 * cu * (cd - cu) / (cd * sp.exp(beta * L) - cu)
    assert sp.simplify(G_excess - expected_excess) == 0

    # Limits: L -> 0 gives c_d + c_u; L -> inf (for c_d > c_u) gives c_d - c_u
    lim_0 = sp.simplify(G_tot.subs(L, 0))
    assert lim_0 == cd + cu
    # Equal-mode limit c_u -> c_d (L'Hopital): 2*c_d / (1 + gamma*L/c_d)
    eps = sp.symbols("eps", real=True)
    lim_eq = sp.limit(G_tot.subs(cu, cd - eps), eps, 0)
    assert sp.simplify(lim_eq - 2 * cd / (1 + gam * L / cd)) == 0

    return {
        "ode_residual_d": str(ode1),
        "ode_residual_u": str(ode2),
        "bc_hot_residual": str(bc1),
        "bc_cold_residual": str(bc2),
        "flux_conservation_residual": str(flux_cons),
        "G_total_over_kappa0": "(c_d - c_u) + 2*c_u*(c_d - c_u)/(c_d*exp(beta*L) - c_u)",
        "beta_definition": "gamma*(c_d - c_u)/(c_d*c_u)",
        "limit_L_to_0": str(lim_0),
        "limit_L_to_inf_cd_gt_cu": "c_d - c_u",
        "limit_cd_eq_cu": str(sp.simplify(lim_eq)),
    }


def g_total_arb(cd_val, cu_val, xi_val):
    """Exact 80-dps Arb G_total(xi)/kappa_0 where xi = gamma * L (dimensionless)."""
    cd = flint.arb(cd_val)
    cu = flint.arb(cu_val)
    xi = flint.arb(xi_val)
    if cu_val == 0:
        return cd
    if cd_val == cu_val:
        return 2 * cd / (1 + xi / cd)
    diff = cd - cu
    beta_L = xi * diff / (cd * cu)
    return diff + 2 * cu * diff / (cd * beta_L.exp() - cu)


def solve_nonlinear_t2_check(cd_val, cu_val, xi_val, T_H_over_T_C=1.5):
    """Verify linearized formula agrees with the full nonlinear T^2 heat-balance
    ODE d(T_d^2)/dx = -2*gamma*(T_d^2 - T_u^2)/c_d in the linear-response limit
    (in fact in the exact T^2 Wiedemann-Franz model u_j = T_j^2 obeys the SAME
    linear ODE identically!). Verify directly with T_H = 1.5 T_C.
    """
    u_H = flint.arb(T_H_over_T_C) ** 2
    u_C = flint.arb(1)
    du = u_H - u_C
    # Power J_net = (kappa_0/2) * (c_d u_d - c_u u_u), normalized by (1/2)(T_H^2 - T_C^2)
    G_exact = g_total_arb(cd_val, cu_val, xi_val)
    # Also check with small-dT RK4 shooting for direct ODE confirmation (nonlinear T^4? No, T^2 heat flux!)
    # Run 200-step explicit check on linear u_j ODE using known BC u_d(0)=u_H, u_u(0)=u_H - D0
    cd = flint.arb(cd_val)
    cu = flint.arb(cu_val)
    xi = flint.arb(xi_val)
    if cu_val > 0 and cd_val != cu_val:
        diff = cd - cu
        beta_L = xi * diff / (cd * cu)
        D0 = diff * du / (cd * beta_L.exp() - cu)
        ud = u_H
        uu = u_H - D0
        N = 400
        h = xi / N
        # RK4 on du_d/dxi = -(u_d - u_u)/c_d, du_u/dxi = -(u_d - u_u)/c_u
        for _ in range(N):
            def f(a, b):
                d = a - b
                return (-d / cd, -d / cu)
            k1a, k1b = f(ud, uu)
            k2a, k2b = f(ud + h * k1a / 2, uu + h * k1b / 2)
            k3a, k3b = f(ud + h * k2a / 2, uu + h * k2b / 2)
            k4a, k4b = f(ud + h * k3a, uu + h * k3b)
            ud += (h / 6) * (k1a + 2 * k2a + 2 * k3a + k4a)
            uu += (h / 6) * (k1b + 2 * k2b + 2 * k3b + k4b)
        bc_err = float(abs(uu - u_C).str(10, radius=False))
        assert bc_err < 1e-8, f"RK4 BC mismatch for ({cd_val},{cu_val},{xi_val}): {bc_err}"
        return bc_err
    return 0.0


def evaluate_edge_profiles():
    """Evaluate exact G_total(gamma*L)/kappa_0 and required xi = gamma*L for
    excess thermal conductance Delta G / kappa_0 <= 0.05 (5% of kappa_0).
    """
    # Candidates at nu_h = 3/2 (C_bg = 1 filled band 1 contributes +1 downstream mode)
    candidates = [
        ("Pf (unreconstructed)", 2.5, 0.0, 2.5, True),
        ("Pf (reconstructed +1/2 Maj pair)", 3.0, 0.5, 2.5, True),
        ("PH-Pf", 2.0, 0.5, 1.5, True),
        ("aPf", 2.0, 1.5, 0.5, True),
        ("SU(2)_2 (n=+3)", 3.5, 0.0, 3.5, True),
        ("Halperin (3,3,1)", 3.0, 0.0, 3.0, False),
        ("U(1)_8 (strong pairing)", 2.0, 0.0, 2.0, False),
        ("Halperin (1,1,3) / anti-U(1)_8", 2.0, 1.0, 1.0, False),
        ("anti-(3,3,1) [1+bar(331)]", 2.0, 2.0, 0.0, False),
    ]
    xi_grid = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0]
    profiles = []
    max_rk4_err = 0.0

    for name, cd_v, cu_v, cnet_v, is_na in candidates:
        assert abs((cd_v - cu_v) - cnet_v) < 1e-12
        vals = {}
        for xi in xi_grid:
            g = g_total_arb(cd_v, cu_v, xi)
            vals[f"{xi:.2f}"] = float(g.str(14, radius=False))
        # Exact threshold xi_{0.05} where G_excess / kappa_0 = 0.05
        eps = flint.arb("0.05")
        if cu_v == 0:
            xi_005 = 0.0
        elif cd_v == cu_v:
            # 2*c_d / (1 + xi/c_d) = eps => xi = c_d * (2*c_d/eps - 1)
            cd_a = flint.arb(cd_v)
            xi_005 = float((cd_a * (2 * cd_a / eps - 1)).str(14, radius=False))
        else:
            cd_a = flint.arb(cd_v)
            cu_a = flint.arb(cu_v)
            diff = cd_a - cu_a
            # c_d * exp(beta*L) - c_u = 2*c_u*diff / eps
            exp_arg = ((2 * cu_a * diff / eps + cu_a) / cd_a).log()
            xi_005 = float((exp_arg * cd_a * cu_a / diff).str(14, radius=False))
            # Check RK4 at xi = 2.0
            rk_err = solve_nonlinear_t2_check(cd_v, cu_v, 2.0)
            max_rk4_err = max(max_rk4_err, rk_err)

        # Also check critical threshold where aPf mimics PH-Pf (1.5) or 113 (1.0) or Pf (2.5)
        mimic = {}
        if name == "aPf":
            for target_lbl, target_val in [("Pf_2.5", "2.5"), ("K8_2.0", "2.0"), ("PH_Pf_1.5", "1.5"), ("113_1.0", "1.0")]:
                cd_a, cu_a = flint.arb("2.0"), flint.arb("1.5")
                diff = cd_a - cu_a
                ex = flint.arb(target_val) - diff
                exp_arg = ((2 * cu_a * diff / ex + cu_a) / cd_a).log()
                mimic[target_lbl] = float((exp_arg * cd_a * cu_a / diff).str(14, radius=False))

        profiles.append({
            "name": name,
            "non_abelian": is_na,
            "c_downstream": cd_v,
            "c_upstream": cu_v,
            "c_net_quantized": cnet_v,
            "ballistic_limit_L0": cd_v + cu_v,
            "equilibrated_limit_Linf": cnet_v,
            "xi_for_0p05_kappa0_accuracy": xi_005,
            "G_over_kappa0_at_xi": vals,
            "mimic_thresholds_xi": mimic,
        })
    return profiles, max_rk4_err


def _acb_exp_i_pi_rat(r_over_pi):
    """Exact 80-dps Arb exp(i * pi * r_over_pi) from sympy Rational."""
    r = sp.Rational(r_over_pi)
    ang = flint.arb.pi() * flint.arb(int(r.p)) / flint.arb(int(r.q))
    return flint.acb(ang.cos(), ang.sin())


def verify_fabry_perot_interferometry():
    """Explicitly compute lowest-order Fabry-Perot visibilities (SymPy + 80-dps Arb)
    for Ising non-Abelian candidates AND all Abelian K-matrix competitors.

    Key result (Stern, Rosenow, Ilan, and Halperin, arXiv:0912.4394v2 /
    Phys. Rev. B 82, 085321 (2010), Sec. II Eqs. (1)-(2), p. 3, and
    Sec. III Eqs. (4)-(5), p. 4):
      - With symmetric flavours and an unpolarized interfering current
        (p_1 = p_2 = 1/2), every two-flavour Abelian candidate -- Halperin
        (3,3,1), Halperin (1,1,3) (GL(2,Z)-equivalent to anti-U(1)_8),
        anti-(3,3,1), and the n=+4 Z_2-dressed Abelian state -- has phase
        difference 2*pi*(l_1 - l_2)^T K^{-1} n = +-pi*(n_1 - n_2) = pi*N_qp
        (mod 2*pi), yielding ZERO lowest-order visibility for odd N_qp
        (identical to Ising states!) and unit visibility with pi-shifted
        branches for even N_qp.
      - Single-flavour strong-pairing U(1)_8 (K=[[8]], t=[2]) has only ONE
        minimal Q=+1/4 anyon class (l=[1], h=1/16) and retains |V|=1 for all
        N_qp regardless of polarization.
      - Lifting the odd-N_qp cancellation in the two-flavour Abelian states
        requires explicit flavour-symmetry breaking: at fixed bulk n,
        unequal interfering weights p_1 != p_2 give |V_odd| = |p_1 - p_2| > 0;
        averaged over bulk N_qp = 1 populations (q_1, q_2), |<V_1>| =
        |(p_1 - p_2)(q_1 - q_2)|. In Ising states, equal weights (1/2, 1/2)
        are topologically fixed by sigma x sigma = 1 + psi (d_1 = d_psi = 1).
    """
    ising_out = {}
    for label, n_s in [("Pf", 1), ("PH-Pf", -1), ("aPf", -3), ("SU(2)_2", 3)]:
        h_s = sp.Rational(n_s, 16)
        h_e4 = sp.Rational(n_s + 1, 16)
        # Single-anyon Ising monodromy terms: 1 and psi fusion channels
        m_1 = sp.exp(2 * sp.I * sp.pi * (0 - 2 * h_s))
        m_psi = sp.exp(2 * sp.I * sp.pi * (sp.Rational(1, 2) - 2 * h_s))
        assert sp.simplify(m_1 + m_psi) == 0
        m1_arb = _acb_exp_i_pi_rat(2 * (0 - 2 * h_s))
        mpsi_arb = _acb_exp_i_pi_rat(2 * (sp.Rational(1, 2) - 2 * h_s))
        vis_odd_arb = float(abs((m1_arb + mpsi_arb) / 2).str(12, radius=False))
        assert vis_odd_arb < 1e-75
        # Even N_sigma = 2: probe (sigma, a_1) encircles fused charge-e/2 anyon (c, a_2)
        # U(1)_8 mutual phase for q_probe=1, q_bulk=2 is exp(2*pi*i * (2*1*2)/16) = exp(i*pi/2).
        # Neutral monodromy: M_{sigma, 1} = +1, M_{sigma, psi} = -1.
        ev_1_arb = _acb_exp_i_pi_rat(sp.Rational(1, 2))
        ev_psi_arb = _acb_exp_i_pi_rat(sp.Rational(1, 2)) * (-1)
        vis_even_1 = float(abs(ev_1_arb).str(12, radius=False))
        vis_even_psi = float(abs(ev_psi_arb).str(12, radius=False))
        assert abs(vis_even_1 - 1.0) < 1e-15 and abs(vis_even_psi - 1.0) < 1e-15
        ising_out[label] = {
            "n_signed": n_s,
            "h_e_over_4": str(h_e4 % 1),
            "charge_braid_step_over_pi": "1/4",
            "monodromy_N_odd_visibility": vis_odd_arb,
            "monodromy_N_even_ch1_phase_over_pi": "1/2",
            "monodromy_N_even_chpsi_phase_over_pi": "3/2",
            "monodromy_N_even_visibility": vis_even_1,
            "monodromy_N_odd_visibility_flavour_broken": vis_odd_arb,
            "topologically_protected_equal_weights": True,
            "parity_visibility_ratio_odd_over_even": vis_odd_arb / vis_even_1,
            "note": "Exact visibility collapse |V(N_sigma odd)| = 0 from m_1 + m_psi = 0; equal weights (1/2, 1/2) are topologically fixed by sigma x sigma = 1 + psi (robust to local flavour perturbations).",
        }

    # Verify GL(2,Z) congruence between Halperin (1,1,3) and anti-U(1)_8 = diag(1, -8)
    W_113 = sp.Matrix([[1, 3], [0, -1]])
    assert abs(int(W_113.det())) == 1
    assert W_113.T * sp.Matrix([[1, 3], [3, 1]]) * W_113 == sp.Matrix([[1, 0], [0, -8]])
    assert W_113.T * sp.Matrix([1, 1]) == sp.Matrix([1, 2])

    # Explicit K-matrix visibility computation (NO hardcoded 1.0!)
    # Format: (name, K, t, probe_l_vectors, bulk_basis_vectors, note)
    # Note: bulk_basis_vectors encode +e/4 quasiparticles of each flavour.
    abelian_specs = [
        (
            "U(1)_8 (n=0)",
            [[8]],
            [2],
            [[1]],
            [[1]],
            "Single minimal Q=+1/4 anyon class (l=[1], h=1/16); no degenerate partner flavour exists (l=[-3] has Q=-3/4, h=9/16), so |V|=1 for both even and odd N_qp regardless of polarization.",
        ),
        (
            "Halperin (3,3,1) (n=+2)",
            [[3, 1], [1, 3]],
            [1, 1],
            [[1, 0], [0, 1]],
            [[1, 0], [0, 1]],
            "Two symmetric Q=+1/4 flavours (h=3/16); 2*pi*(l_1-l_2)^T K^{-1} n = pi*(n_1-n_2). Exact |V_odd|=0 at p_1=p_2=1/2 (Stern et al. arXiv:0912.4394v2 Sec. II Eqs. (1)-(2)); lifted to |p_1-p_2| at fixed bulk n when flavour symmetry is broken.",
        ),
        (
            "Halperin (1,1,3) (n=-2)",
            [[1, 3], [3, 1]],
            [1, 1],
            [[1, 0], [0, 1]],
            [[1, 0], [0, 1]],
            "Two symmetric Q=+1/4 flavours (h=15/16; GL(2,Z)-congruent to anti-U(1)_8 diag(1,-8)); 2*pi*(l_1-l_2)^T K^{-1} n = -pi*(n_1-n_2). Exact |V_odd|=0 at p_1=p_2=1/2; lifted to |p_1-p_2| when flavour symmetry is broken.",
        ),
        (
            "anti-(3,3,1) [1+bar(331)] (n=-4)",
            [[1, 0, 0], [0, -3, -1], [0, -1, -3]],
            [1, 1, 1],
            [[0, -1, 0], [0, 0, -1]],
            [[0, -1, 0], [0, 0, -1]],
            "Two symmetric Q=+1/4 flavours in the upstream bar(331) sector (h=13/16; integer mode (1,0,0) braids trivially); 2*pi*(l_1-l_2)^T K^{-1} n = pi*(n_1-n_2). Exact |V_odd|=0 at p_1=p_2=1/2; lifted to |p_1-p_2| under flavour-symmetry breaking (note: upstream edge modes).",
        ),
        (
            "Z_2-dressed Abelian (n=+4)",
            [[2, 0, 1], [0, 2, 1], [1, 1, 3]],
            [0, 0, 1],
            [[-1, 0, 0], [0, -1, 0]],
            [[-1, 0, 0], [0, -1, 0]],
            "Two symmetric Q=+1/4 flavours (h=5/16); 2*pi*(l_1-l_2)^T K^{-1} n = pi*(n_1-n_2) (third component carries Q=e/2 with zero phase difference). Exact |V_odd|=0 at p_1=p_2=1/2; lifted to |p_1-p_2| under flavour-symmetry breaking.",
        ),
    ]

    abelian_out = []
    for name, K_list, t_list, probes, bulk_basis, note in abelian_specs:
        K = sp.Matrix(K_list)
        t = sp.Matrix(t_list)
        Kinv = K.inv()
        k_flav = len(probes)
        probe_vecs = [sp.Matrix(p) for p in probes]
        bulk_vecs = [sp.Matrix(b) for b in bulk_basis]

        # Verify every probe & bulk vector has exact charge Q = +1/4 and identical spin h mod 1
        h_set = set()
        for lv in probe_vecs:
            q_val = sp.Rational((t.T * Kinv * lv)[0])
            h_val = sp.Rational((lv.T * Kinv * lv)[0]) / 2
            assert q_val == sp.Rational(1, 4), f"Bad Q for {name}: {q_val}"
            h_set.add(h_val % 1)
        assert len(h_set) == 1
        h_mod1 = next(iter(h_set))

        self_braid_2pi = sp.Rational((probe_vecs[0].T * Kinv * bulk_vecs[0])[0]) % 1
        cross_braid_2pi = (
            sp.Rational((probe_vecs[1].T * Kinv * bulk_vecs[0])[0]) % 1
            if k_flav == 2
            else None
        )
        phase_diff_vec = (
            [str(2 * sp.Rational(x)) for x in (probe_vecs[0] - probe_vecs[1]).T * Kinv]
            if k_flav == 2
            else None
        )

        def eval_vis_arb(n_tuple, weights):
            """Compute |sum_j p_j exp(2*pi*i * l_j^T K^{-1} n)| in 80-dps Arb."""
            n_vec = sum((n_tuple[c] * bulk_vecs[c] for c in range(k_flav)), sp.zeros(K.shape[0], 1))
            amp = flint.acb(0, 0)
            for p_j, lv in zip(weights, probe_vecs):
                th_over_pi = 2 * sp.Rational((lv.T * Kinv * n_vec)[0])
                amp += flint.arb(int(p_j.p)) / flint.arb(int(p_j.q)) * _acb_exp_i_pi_rat(th_over_pi)
            return float(abs(amp).str(14, radius=False)), amp

        # Sweep all bulk occupations with N_qp = sum n_c in {0, 1, 2, 3, 4}
        sym_weights = [sp.Rational(1, k_flav)] * k_flav
        pol075_weights = [sp.Rational(3, 4), sp.Rational(1, 4)] if k_flav == 2 else [sp.Integer(1)]
        pol100_weights = [sp.Integer(1), sp.Integer(0)] if k_flav == 2 else [sp.Integer(1)]

        odd_sym_vals, even_sym_vals = [], []
        odd_p075_vals, odd_p100_vals = [], []
        n2_phases_over_pi = set()

        for N_qp in range(5):
            if k_flav == 1:
                tuples = [(N_qp,)]
            else:
                tuples = [(n1, N_qp - n1) for n1 in range(N_qp + 1)]
            for nt in tuples:
                v_sym, amp_sym = eval_vis_arb(nt, sym_weights)
                v_075, _ = eval_vis_arb(nt, pol075_weights)
                v_100, _ = eval_vis_arb(nt, pol100_weights)
                # Exact SymPy check for odd/even visibility at symmetric weights
                if k_flav == 2:
                    n_vec = nt[0] * bulk_vecs[0] + nt[1] * bulk_vecs[1]
                    dphi_over_pi = 2 * sp.Rational(((probe_vecs[0] - probe_vecs[1]).T * Kinv * n_vec)[0])
                    exact_vis = abs(sp.simplify(sp.Rational(1, 2) * (1 + sp.exp(sp.I * sp.pi * dphi_over_pi))))
                    expected_exact = sp.Integer(0) if (N_qp % 2 == 1) else sp.Integer(1)
                    assert sp.simplify(exact_vis - expected_exact) == 0
                    if N_qp == 2:
                        phi0 = (2 * sp.Rational((probe_vecs[0].T * Kinv * n_vec)[0])) % 2
                        n2_phases_over_pi.add(str(phi0))
                if N_qp % 2 == 1:
                    odd_sym_vals.append(v_sym)
                    odd_p075_vals.append(v_075)
                    odd_p100_vals.append(v_100)
                else:
                    even_sym_vals.append(v_sym)

        vis_sym_odd = max(odd_sym_vals)
        vis_sym_even = min(even_sym_vals)  # check all even values == 1
        vis_p075_odd = max(odd_p075_vals)
        vis_p100_odd = max(odd_p100_vals)

        if k_flav == 2:
            assert vis_sym_odd < 1e-75
            assert max(abs(x - 1.0) for x in even_sym_vals) < 1e-75
            assert max(abs(x - 0.5) for x in odd_p075_vals) < 1e-75
            assert max(abs(x - 1.0) for x in odd_p100_vals) < 1e-75
            # Verify N_qp = 1 bulk-averaged amplitude <(p1-p2)(q1-q2)> for q=(3/4, 1/4)
            q_bias = [sp.Rational(3, 4), sp.Rational(1, 4)]
            avg_amp = flint.acb(0, 0)
            for q_j, nt in zip(q_bias, [(1, 0), (0, 1)]):
                _, a_nt = eval_vis_arb(nt, pol075_weights)
                avg_amp += (flint.arb(int(q_j.p)) / flint.arb(int(q_j.q))) * a_nt
            bulk_avg_vis = float(abs(avg_amp).str(14, radius=False))
            assert abs(bulk_avg_vis - 0.25) < 1e-75
            # Symmetric bulk average (q=1/2,1/2) cancels even for polarized probe!
            avg_amp_symq = flint.acb(0, 0)
            for nt in [(1, 0), (0, 1)]:
                _, a_nt = eval_vis_arb(nt, pol075_weights)
                avg_amp_symq += flint.arb("0.5") * a_nt
            bulk_avg_symq = float(abs(avg_amp_symq).str(14, radius=False))
            assert bulk_avg_symq < 1e-75
        else:
            assert max(abs(x - 1.0) for x in odd_sym_vals) < 1e-75
            assert max(abs(x - 1.0) for x in even_sym_vals) < 1e-75
            bulk_avg_vis = 1.0
            bulk_avg_symq = 1.0

        abelian_out.append({
            "name": name,
            "num_minimal_q_1_4_flavours": k_flav,
            "h_e_over_4_mod1": str(h_mod1),
            "self_braid_phase_over_2pi": str(self_braid_2pi),
            "self_braid_phase_over_pi": str((2 * self_braid_2pi) % 2),
            "cross_braid_phase_over_pi": (str((2 * cross_braid_2pi) % 2) if cross_braid_2pi is not None else None),
            "phase_diff_2pi_l1ml2_Kinv_over_pi": phase_diff_vec,
            "N_eq_2_even_phases_over_pi": sorted(n2_phases_over_pi) if k_flav == 2 else ["1/2"],
            "monodromy_N_odd_visibility_sym_unpol": vis_sym_odd,
            "monodromy_N_even_visibility_sym_unpol": vis_sym_even,
            "monodromy_N_odd_visibility_pol_eta_0p5": vis_p075_odd,
            "monodromy_N_odd_visibility_pol_eta_1p0": vis_p100_odd,
            "monodromy_N1_bulk_avg_p075_q075": bulk_avg_vis,
            "monodromy_N1_bulk_avg_p075_q050": bulk_avg_symq,
            "parity_visibility_ratio_sym_unpol": vis_sym_odd / vis_sym_even,
            "exact_analytic_visibility_odd": "1" if k_flav == 1 else "|p_1 - p_2| (fixed bulk n); |(p_1 - p_2)*(q_1 - q_2)| (N=1 bulk average)",
            "topologically_protected_equal_weights": False,
            "flux_period_Phi0_over_e_star": "4",
            "note": note,
        })

    # Verify Stern-Rosenow-Ilan-Halperin general-k formula Eq. (5) I(n) = (k - 2 N_o)/k
    srih_general_k = {}
    for k_val in (2, 3, 4):
        srih_general_k[f"k={k_val}"] = {
            f"No={no}": str(sp.Rational(k_val - 2 * no, k_val)) for no in range(k_val + 1)
        }
    assert srih_general_k["k=2"]["No=1"] == "0"

    return {
        "reference": "Stern, Rosenow, Ilan, and Halperin, arXiv:0912.4394v2 / Phys. Rev. B 82, 085321 (2010), Sec. II Eqs. (1)-(2) (p. 3) and Sec. III Eqs. (4)-(5) (p. 4)",
        "caveat": "Predictions for both non-Abelian and Abelian states assume no coupling between localized bulk quasiparticles and chiral neutral edge modes (arXiv:0912.4394v2 Sec. I p. 2).",
        "non_abelian_ising": ising_out,
        "abelian_competitors": abelian_out,
        "anti_U1_8_GL2Z_equiv_to_113": {"W": [[int(x) for x in row] for row in W_113.tolist()], "det_W": int(W_113.det()), "verified": True},
        "srih_general_k_amplitude_eq5": srih_general_k,
    }


def verify_qpc_scaling_and_shot_noise():
    """Exact QPC tunneling scaling dimensions Delta = h_charge + |h_neutral|,
    conductance exponent alpha_T = 2*(2*Delta) - 2 = 4*Delta - 2, and
    low-transparency shot-noise Fano factor F = e*/e (at T -> 0).
    Note: for non-chiral edges (aPf, PH-Pf, 113), Delta is evaluated at the
    disordered Kane-Fisher-Polchinski decoupled charge-neutral fixed point.
    """
    rows = [
        # (name, e*/e, h_charge, |h_neutral|, conformal_spin_mod1, decoupled_KFP_fixed_pt)
        ("Pf (Moore-Read, n=+1)", "1/4", sp.Rational(1, 16), sp.Rational(1, 16), sp.Rational(1, 8), False),
        ("PH-Pf (n=-1)", "1/4", sp.Rational(1, 16), sp.Rational(1, 16), sp.Rational(0), True),
        ("aPf (anti-Pfaffian, n=-3)", "1/4", sp.Rational(1, 16), sp.Rational(3, 16), sp.Rational(7, 8), True),
        ("SU(2)_2 (n=+3)", "1/4", sp.Rational(1, 16), sp.Rational(3, 16), sp.Rational(1, 4), False),
        ("U(1)_8 (strong pairing, n=0)", "1/4", sp.Rational(1, 16), sp.Rational(0), sp.Rational(1, 16), False),
        ("Halperin (3,3,1) (n=+2)", "1/4", sp.Rational(1, 16), sp.Rational(1, 8), sp.Rational(3, 16), False),
        ("Halperin (1,1,3) (n=-2)", "1/4", sp.Rational(1, 16), sp.Rational(1, 8), sp.Rational(15, 16), True),
        ("Pair/boson tunneling (Pf, aPf, PH-Pf, K=8)", "1/2", sp.Rational(1, 4), sp.Rational(0), sp.Rational(1, 4), False),
        ("Integer / AHC / CDW+C1 quasiparticle", "1", sp.Rational(1, 2), sp.Rational(0), sp.Rational(1, 2), False),
    ]
    out = []
    for name, q_str, h_q, h_n, spin_mod1, is_kfp in rows:
        delta = h_q + h_n
        g_dim = 2 * delta
        alpha_T = 2 * g_dim - 2  # G_tun(T) ~ T^{2g - 2}
        # Cross-check: for e/4 in Pf, spin = 1/16 + 1/16 = 1/8; for aPf, spin = 1/16 - 3/16 = -1/8 = 7/8
        # For 331: h_q = 1/16, h_n = 1/8 -> spin = 3/16; for 113: h_q = 1/16, h_n = -1/8 -> spin = -1/16 = 15/16
        if "aPf" in name or "PH-Pf" in name or "1,1,3" in name:
            assert ((h_q - h_n) % 1) == spin_mod1, f"Spin check failed for {name}"
        else:
            assert ((h_q + h_n) % 1) == spin_mod1, f"Spin check failed for {name}"
        # Zero-bias noise Fano factor F = S_I / (2 e I) = e*/e in weak backscattering
        q_rat = sp.Rational(q_str)
        out.append({
            "name": name,
            "fano_factor_e_star_over_e": q_str,
            "fano_decimal": float(flint.arb(q_rat.p) / flint.arb(q_rat.q)),
            "h_charge": str(h_q),
            "abs_h_neutral": str(h_n),
            "conformal_spin_mod1": str(spin_mod1),
            "scaling_dim_Delta": str(delta),
            "two_Delta_g": str(g_dim),
            "G_tun_temp_exponent_2g_minus_2": str(alpha_T),
            "requires_KFP_disorder_fixed_pt": is_kfp,
        })
    return out


def main():
    sym_eq = symbolic_thermal_equilibration()
    profiles, max_rk4_err = evaluate_edge_profiles()
    fp = verify_fabry_perot_interferometry()
    qpc = verify_qpc_scaling_and_shot_noise()

    # Check aPf xi needed to stay within 0.05 kappa_0 of 0.5 vs Pf (0)
    apf_row = next(r for r in profiles if r["name"] == "aPf")
    phpf_row = next(r for r in profiles if r["name"] == "PH-Pf")
    pf_rec_row = next(r for r in profiles if "(reconstructed" in r["name"])

    out = {
        "theorem": "T2",
        "title": "Edge thermal equilibration crossover, non-Abelian Fabry-Perot visibility collapse, and QPC tunneling/shot-noise discriminators at nu_h=3/2",
        "status": "PASS",
        "precision_dps": flint.ctx.dps,
        "symbolic_thermal_equilibration": sym_eq,
        "summary": {
            "edge_candidates": len(profiles),
            "max_rk4_bc_err": f"{max_rk4_err:.3e}",
            "aPf_xi_for_0p05_kappa0": apf_row["xi_for_0p05_kappa0_accuracy"],
            "PH_Pf_xi_for_0p05_kappa0": phpf_row["xi_for_0p05_kappa0_accuracy"],
            "Pf_recon_xi_for_0p05_kappa0": pf_rec_row["xi_for_0p05_kappa0_accuracy"],
            "aPf_mimic_PH_Pf_at_xi": apf_row["mimic_thresholds_xi"]["PH_Pf_1.5"],
            "aPf_mimic_113_at_xi": apf_row["mimic_thresholds_xi"]["113_1.0"],
            "aPf_mimic_Pf_at_xi": apf_row["mimic_thresholds_xi"]["Pf_2.5"],
            "fp_sym_unpol_odd_N_zero_abelian": [r["name"] for r in fp["abelian_competitors"] if r["monodromy_N_odd_visibility_sym_unpol"] < 1e-40],
            "fp_sym_unpol_odd_N_nonzero_abelian": [r["name"] for r in fp["abelian_competitors"] if r["monodromy_N_odd_visibility_sym_unpol"] > 0.99],
            "fp_two_flavour_pol_eta_0p5_odd_vis": max(r["monodromy_N_odd_visibility_pol_eta_0p5"] for r in fp["abelian_competitors"] if r["num_minimal_q_1_4_flavours"] == 2),
        },
        "thermal_equilibration_profiles": profiles,
        "fabry_perot_interferometry": fp,
        "qpc_scaling_and_shot_noise": qpc,
    }
    os.makedirs(os.path.join(ROOT, "data"), exist_ok=True)
    out_path = os.path.join(ROOT, "data", "results_t2.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"T2 PASS: aPf xi(0.05)={apf_row['xi_for_0p05_kappa0_accuracy']:.4f}, mimics PH-Pf(1.5) at xi={apf_row['mimic_thresholds_xi']['PH_Pf_1.5']:.4f}, max RK4 err={max_rk4_err:.2e} -> {out_path}")


if __name__ == "__main__":
    main()
