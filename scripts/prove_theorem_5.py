#!/usr/bin/env python3
"""Theorem 5 for PC-491:
Experimental identifiability bounds at nu_h = 3/2 in twisted bilayer MoTe2:
  1. Exact SI thermal conductance quantum kappa_0 * T = (pi^2 k_B^2 / 3 h) * T
     (CODATA 2018 exact definitions of k_B and h) and thermal activation window
     T << Delta_gap / k_B for published numerical gaps (including eps_r scaling).
  2. Exact 80-dps Arb Gaussian/Neyman-Pearson hypothesis-testing precision
     requirements (3-sigma, 5-sigma, Bayes error) to separate adjacent
     Kitaev 16-fold-way candidates (Delta c_- = 1/2).
  3. Exact probe-matrix identifiability rank analysis showing formally which
     experimental combinations leave Abelian vs non-Abelian states degenerate
     and which combinations achieve unique identification.
"""
import json
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

import flint
import mpmath as mp

flint.ctx.dps = 80
mp.mp.dps = 80
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Exact SI CODATA 2018 constants
K_B = flint.arb("1.380649e-23")     # J / K (exact)
H_PLANCK = flint.arb("6.62607015e-34")  # J * s (exact)
E_CHARGE = flint.arb("1.602176634e-19") # C (exact)
PI = flint.arb.pi()


def exact_kappa0_and_budget():
    kappa0 = (PI**2 * K_B**2) / (3 * H_PLANCK)  # W / K^2
    e2_over_h = (E_CHARGE**2) / H_PLANCK        # S (Ohm^-1)
    h_over_e2 = H_PLANCK / (E_CHARGE**2)        # Ohm
    # Lorenz ratio L_0 = kappa_0 / (e^2/h) = pi^2 k_B^2 / (3 e^2)
    L0 = kappa0 / e2_over_h
    L0_check = (PI**2 * K_B**2) / (3 * E_CHARGE**2)
    assert float(abs(L0 - L0_check).str(10, radius=False)) < 1e-75

    # Check thermal budget at T = 10, 12, 15, 18, 20, 50, 100, 200, 500 mK
    temp_rows = []
    for T_mK in (10, 12, 15, 18, 20, 50, 100, 200, 500):
        T = flint.arb(T_mK) * flint.arb("1e-3")
        k0T_pW_K = kappa0 * T * flint.arb("1e12")
        kBT_meV = (K_B * T / E_CHARGE) * flint.arb("1e3")
        temp_rows.append({
            "T_mK": T_mK,
            "kappa0_T_pW_per_K": float(k0T_pW_K.str(12, radius=False)),
            "kB_T_meV": float(kBT_meV.str(12, radius=False)),
            "kB_T_K": T_mK / 1000.0,
        })

    # Published numerical many-body gaps converted to Kelvin (Delta / k_B)
    # Note: Chen et al. 2405.08386v5 give E6-E5 = 0.25 meV (eps=2), 0.87 meV (eps=1) at 1.8 deg;
    # Wang et al. 2404.05697v2 Table I give 0.41 meV (2.00 deg, eps=5), 0.11 meV (2.14 deg, eps=5).
    gaps = [
        ("Chen 2405.08386v5 (1.8 deg, Ns=32, eps=1)", "0.87"),
        ("Chen 2405.08386v5 (1.8 deg, Ns=32, eps=2)", "0.25"),
        ("Chen 2405.08386v5 naive 1/eps scaled to hBN (eps=5)", str(0.87 / 5.0)),
        ("Wang 2404.05697v2 (2.00 deg, 4x6, eps=5, d=300 A)", "0.41"),
        ("Wang 2404.05697v2 (2.14 deg, 4x6, eps=5, d=300 A)", "0.11"),
    ]
    gap_rows = []
    for label, g_meV_str in gaps:
        g_meV = flint.arb(g_meV_str)
        g_K = (g_meV * flint.arb("1e-3") * E_CHARGE) / K_B
        # Arrhenius factor exp(-Delta / (2 k_B T)) at T = 20 mK and 100 mK
        arr_20 = (-(g_K / flint.arb("0.04"))).exp()   # / (2 * 0.02 K)
        arr_100 = (-(g_K / flint.arb("0.20"))).exp()  # / (2 * 0.10 K)
        gap_rows.append({
            "source": label,
            "Delta_meV": float(g_meV.str(10, radius=False)),
            "Delta_over_kB_K": float(g_K.str(10, radius=False)),
            "exp_minus_Delta_over_2kBT_20mK": f"{float(arr_20.str(10, radius=False)):.3e}",
            "exp_minus_Delta_over_2kBT_100mK": f"{float(arr_100.str(10, radius=False)):.3e}",
        })

    return {
        "kappa0_W_per_K2": kappa0.str(25, radius=False),
        "e2_over_h_S": e2_over_h.str(25, radius=False),
        "h_over_e2_Ohm": h_over_e2.str(25, radius=False),
        "Lorenz_L0_V2_per_K2": L0.str(25, radius=False),
        "temperature_table": temp_rows,
        "gap_activation_table": gap_rows,
    }


def normal_tail_two_sided(z):
    """Exact 80-dps complementary error function P(|Z| >= z) = erfc(z/sqrt(2))."""
    return mp.erfc(mp.mpf(str(z)) / mp.sqrt(2))


def hypothesis_power_bounds():
    """Exact Gaussian discrimination thresholds between adjacent Kitaev 16-fold
    states separated by Delta c_- = 1/2 (e.g. aPf=1/2 vs 113=1 vs PH-Pf=3/2 vs
    K=8=2 vs Pf=5/2 vs 331=3) and between same-parity neighbors (Delta c_- = 1).
    """
    sig_grid = [0.25, 0.20, 0.15, 0.10, 0.08, 0.05, 0.03, 0.02]
    rows = []
    for sig_v in sig_grid:
        sig = mp.mpf(str(sig_v))
        # Midpoint error probability P(misclassify to adjacent state at distance 0.5):
        # Z_mid = 0.25 / sig; P_err_one_side = 0.5 * erfc(Z_mid / sqrt(2))
        z_mid = mp.mpf("0.25") / sig
        p_mis_one = mp.mpf("0.5") * mp.erfc(z_mid / mp.sqrt(2))
        # Interior state (e.g. PH-Pf = 3/2 flanked by 113=1 and K=8=2) has 2 neighbors!
        p_mis_two = 2 * p_mis_one
        # Pairwise separation significance (Delta c = 0.5) / sig:
        z_pair_05 = float(mp.mpf("0.5") / sig)
        # Same-parity separation (Delta c = 1.0, e.g. Pf vs PH-Pf) / sig:
        z_pair_10 = float(mp.mpf("1.0") / sig)
        rows.append({
            "sigma_kappa_over_kappa0": sig_v,
            "z_sep_adjacent_0p5": round(z_pair_05, 3),
            "z_sep_same_parity_1p0": round(z_pair_10, 3),
            "z_to_midpoint_0p25": round(float(z_mid), 3),
            "P_misclassify_one_neighbor": f"{float(p_mis_one):.4e}",
            "P_misclassify_interior_two_neighbors": f"{float(p_mis_two):.4e}",
            "Gaussian_5sigma_pairwise_0p5": (z_pair_05 >= 5.0),
            "Gaussian_5sigma_midpoint_0p25": (float(z_mid) >= 5.0),
        })

    # Exact sigma thresholds for 3-sigma and 5-sigma separation
    # Also evaluate Banerjee et al. (2018) reported GaAs drift from 18 mK (2.54) to 12 mK (2.76)
    banerjee_drift = float(mp.mpf("2.76") - mp.mpf("2.54"))  # 0.22 kappa_0!
    banerjee_frac_of_half = banerjee_drift / 0.5
    return {
        "delta_c_adjacent": 0.5,
        "sigma_max_pairwise_3sigma": round(0.5 / 3.0, 6),
        "sigma_max_pairwise_5sigma": 0.5 / 5.0,
        "sigma_max_midpoint_3sigma": round(0.25 / 3.0, 6),
        "sigma_max_midpoint_5sigma": 0.25 / 5.0,
        "banerjee_2018_T_drift_18mK_to_12mK_kappa0": round(banerjee_drift, 4),
        "banerjee_drift_fraction_of_0p5_gap": round(banerjee_frac_of_half, 4),
        "note": "In Banerjee et al. (1710.00492), thermal drift 2.54 -> 2.76 kappa_0 spans 44% of the 0.5 kappa_0 spacing between adjacent Kitaev states, proving thermal-equilibration control is as critical as statistical precision.",
        "precision_table": rows,
    }


def probe_identifiability_matrix():
    """Exact equivalence-class partition of 11 candidate states at nu_h = 3/2
    under progressive experimental probe sets, explicitly contrasting three
    Fabry-Perot regimes (all with electron-inclusive U(1)_8 hosting TWO
    Q=+e/4, h=1/16 classes, (e,a_1) and (m,a_1), matching Theorem 1):
      (A) Equal-weight tunneling (p_1 = p_2 = 1/2) for ALL Abelian competitors
          including U(1)_8: every Abelian nu_h=3/2 state (U(1)_8, (3,3,1),
          (1,1,3), anti-(3,3,1), plus n=+4 outside this 11-state subset) gives
          |V_odd| = 0, leaving ALL 8 nu_h=3/2 topological orders degenerate
          (4 classes total; FP adds zero separation over sigma_xy + e*/e).
      (B) Single-species (e,a_1) tunneling in U(1)_8 (p_1 = 1, p_2 = 0,
          motivated by clean-edge Delta=1/16 vs 17/16) at FIXED bulk n (or
          fixed bulk parity q_1 = 1), with symmetric unpolarized p_1=p_2=1/2
          for the three flavour-symmetric states: separates only U(1)_8 and
          leaves 7 states degenerate (5 classes). Under random bulk parity
          q_1 = q_2 = 1/2, U(1)_8 collapses back to |<V_N>| = |q_1-q_2|^N = 0
          for all N >= 1 (returning to Regime A: 4 classes, 8 degenerate).
      (C) Asymmetric tunneling (p_1 != p_2) at fixed bulk n (explicit flavour-
          symmetry breaking for (3,3,1)/(1,1,3)/anti-(3,3,1)/n=+4, and RG-
          selected or asymmetric weights for U(1)_8), assuming no bulk-neutral-
          mode coupling (arXiv:0912.4394v2 Sec. I p. 2): lifts |V_odd| =
          |p_1 - p_2| > 0 for all Abelian competitors while Ising states stay
          locked at 0 (5 classes, separating 4 Ising vs 4 Abelian).
    """
    # Tuple: (sigma_xy, e*/e, FP_equal_wt, FP_u18_single_fixed, FP_asymmetric_fixed, kappa_xy_eq, G_tun_alpha)
    states = [
        ("Pf (unrecon)",       "3/2", "1/4", True,  True,  True,  "5/2", "-3/2"),
        ("PH-Pf",              "3/2", "1/4", True,  True,  True,  "3/2", "-3/2"),
        ("aPf",                "3/2", "1/4", True,  True,  True,  "1/2", "-1"),
        ("SU(2)_2 (n=+3)",     "3/2", "1/4", True,  True,  True,  "7/2", "-1"),
        ("U(1)_8 (n=0)",       "3/2", "1/4", True,  False, False, "2",   "-7/4"),
        ("Halperin (3,3,1)",   "3/2", "1/4", True,  True,  False, "3",   "-5/4"),
        ("Halperin (1,1,3)",   "3/2", "1/4", True,  True,  False, "1",   "-1"),
        ("anti-(3,3,1)",       "3/2", "1/4", True,  True,  False, "0",   "-1"),
        ("CDW + C=1 band 1",   "1",   "1",   False, False, False, "1",   "0"),
        ("AHC (C=1) + C=1",    "2",   "1",   False, False, False, "2",   "0"),
        ("TR-pair nu=3 (hel)", "0",   "1/4", True,  True,  True,  "0",   "-3/2"),
    ]
    ising_set = {"Pf (unrecon)", "PH-Pf", "aPf", "SU(2)_2 (n=+3)"}
    abelian_32_set = {"U(1)_8 (n=0)", "Halperin (3,3,1)", "Halperin (1,1,3)", "anti-(3,3,1)"}

    def partition_for(probe_sets):
        out = []
        for pname, idxs in probe_sets:
            buckets = {}
            for st in states:
                name = st[0]
                sig = tuple(st[1 + i] for i in idxs)
                buckets.setdefault(sig, []).append(name)
            unresolved = [v for v in buckets.values() if len(v) > 1]
            is_unique = (len(unresolved) == 0)
            separates_ising = all(
                not (any(s in ising_set for s in grp) and any(s in abelian_32_set for s in grp))
                for grp in buckets.values()
            )
            out.append({
                "probe_set": pname,
                "equivalence_classes": len(buckets),
                "total_states": len(states),
                "uniquely_identifies_all": is_unique,
                "separates_ising_from_all_abelian": separates_ising,
                "unresolved_groups": unresolved,
            })
        return out

    # Indices into st[1:]: 0=sigma_xy, 1=e*/e, 2=FP_equal_wt, 3=FP_u18_single_fixed, 4=FP_asym_fixed, 5=kappa_xy_eq, 6=G_tun
    prog_equal = partition_for([
        ("sigma_xy only", [0]),
        ("sigma_xy + e*/e", [0, 1]),
        ("sigma_xy + e*/e + kappa_xy (eq, 0.05 acc)", [0, 1, 5]),
        ("sigma_xy + e*/e + Fabry-Perot (equal-weight, both U(1)_8 species + sym 2-flav, unpol)", [0, 1, 2]),
        ("sigma_xy + e*/e + kappa_xy + FP (equal-weight)", [0, 1, 2, 5]),
        ("sigma_xy + e*/e + kappa_xy + FP (equal-weight) + QPC G(T)", [0, 1, 2, 5, 6]),
    ])
    prog_u18_single = partition_for([
        ("sigma_xy + e*/e + Fabry-Perot (U(1)_8 single-species (e,a_1) fixed bulk; 2-flav sym/unpol)", [0, 1, 3]),
        ("sigma_xy + e*/e + kappa_xy + FP (U(1)_8 single-species fixed bulk)", [0, 1, 3, 5]),
    ])
    prog_broken = partition_for([
        ("sigma_xy + e*/e + Fabry-Perot (asymmetric tunneling p_1!=p_2, fixed bulk)", [0, 1, 4]),
        ("sigma_xy + e*/e + kappa_xy + FP (asymmetric tunneling, fixed bulk)", [0, 1, 4, 5]),
        ("sigma_xy + e*/e + kappa_xy + FP (asymmetric tunneling, fixed bulk) + QPC G(T)", [0, 1, 4, 5, 6]),
    ])

    # Verify exact progressions
    assert prog_equal[0]["equivalence_classes"] == 4
    assert prog_equal[1]["equivalence_classes"] == 4
    assert prog_equal[2]["uniquely_identifies_all"] is True
    assert prog_equal[3]["equivalence_classes"] == 4
    assert prog_equal[3]["uniquely_identifies_all"] is False
    assert prog_equal[3]["separates_ising_from_all_abelian"] is False
    assert len(prog_equal[3]["unresolved_groups"]) == 1 and len(prog_equal[3]["unresolved_groups"][0]) == 8
    assert prog_equal[4]["uniquely_identifies_all"] is True

    assert prog_u18_single[0]["equivalence_classes"] == 5
    assert prog_u18_single[0]["uniquely_identifies_all"] is False
    assert prog_u18_single[0]["separates_ising_from_all_abelian"] is False
    assert len(prog_u18_single[0]["unresolved_groups"]) == 1 and len(prog_u18_single[0]["unresolved_groups"][0]) == 7
    assert prog_u18_single[1]["uniquely_identifies_all"] is True

    assert prog_broken[0]["equivalence_classes"] == 5
    assert prog_broken[0]["uniquely_identifies_all"] is False
    assert prog_broken[0]["separates_ising_from_all_abelian"] is True
    assert prog_broken[1]["uniquely_identifies_all"] is True

    return {
        "states_count": len(states),
        "fp_assumption_equal_weight": "Equal-weight tunneling (p_1 = p_2 = 1/2) for ALL Abelian states including electron-inclusive U(1)_8 (both (e,a_1) and (m,a_1) Q=+e/4, h=1/16 classes): all 5 Abelian competitors (U(1)_8, (3,3,1), (1,1,3), anti-(3,3,1), plus n=+4 outside this 11-state subset) collapse to |V_odd|=0, leaving ALL 8 nu_h=3/2 topological orders degenerate (4 classes total; zero gain over sigma_xy + e*/e).",
        "fp_assumption_u18_single_species_fixed_bulk": "RG-motivated single-species (e,a_1) tunneling in U(1)_8 (p_1=1, p_2=0, justified by clean-edge Delta=1/16 vs 17/16) at fixed bulk n (or fixed bulk parity q_1=1), with symmetric unpolarized p_1=p_2=1/2 for (3,3,1), (1,1,3), and anti-(3,3,1): separates only U(1)_8 (5 classes, 7 degenerate). Under random bulk fermion parity (q_1=q_2=1/2), U(1)_8 yields |<V_N>| = |q_1-q_2|^N = 0 for all N >= 1, returning to 4 classes and 8 degenerate states.",
        "fp_assumption_flavour_symmetry_broken": "Asymmetric tunneling (p_1 != p_2 at fixed bulk n, yielding |V_odd| = |p_1 - p_2| > 0; or both p_1 != p_2 and q_1 != q_2 for bulk-averaged N=1, yielding |(p_1 - p_2)(q_1 - q_2)| > 0): explicit flavour-symmetry breaking for (3,3,1)/(1,1,3)/anti-(3,3,1)/n=+4, and RG dominance Delta=1/16 vs 17/16 (or asymmetric weights) for U(1)_8, assuming no coupling between localized bulk quasiparticles and chiral neutral modes (arXiv:0912.4394v2 Sec. I p. 2).",
        "probe_progression": prog_equal,
        "probe_progression_u18_single_species_fixed_bulk": prog_u18_single,
        "probe_progression_flavour_symmetry_broken": prog_broken,
    }


def main():
    budget = exact_kappa0_and_budget()
    power = hypothesis_power_bounds()
    ident = probe_identifiability_matrix()

    out = {
        "theorem": "T5",
        "title": "Experimental identifiability bounds: exact SI thermal quantum, gap activation windows, hypothesis-testing precision, and probe-set degeneracy resolution",
        "status": "PASS",
        "precision_dps": flint.ctx.dps,
        "summary": {
            "kappa0_20mK_pW_per_K": next(r["kappa0_T_pW_per_K"] for r in budget["temperature_table"] if r["T_mK"] == 20),
            "kappa0_100mK_pW_per_K": next(r["kappa0_T_pW_per_K"] for r in budget["temperature_table"] if r["T_mK"] == 100),
            "sigma_max_pairwise_5sigma": power["sigma_max_pairwise_5sigma"],
            "sigma_max_midpoint_5sigma": power["sigma_max_midpoint_5sigma"],
            "banerjee_2018_drift_frac_of_0p5": power["banerjee_drift_fraction_of_0p5_gap"],
            "sigma_xy_plus_e_star_classes": ident["probe_progression"][1]["equivalence_classes"],
            "sigma_xy_plus_e_star_plus_kappa_unique": ident["probe_progression"][2]["uniquely_identifies_all"],
            "sigma_xy_plus_e_star_plus_FP_unique": ident["probe_progression"][3]["uniquely_identifies_all"],
            "sigma_xy_plus_e_star_plus_FP_sym_unpol_separates_ising": ident["probe_progression"][3]["separates_ising_from_all_abelian"],
            "sigma_xy_plus_e_star_plus_FP_sym_unpol_classes": ident["probe_progression"][3]["equivalence_classes"],
            "sigma_xy_plus_e_star_plus_FP_sym_unpol_degenerate_group_size": len(ident["probe_progression"][3]["unresolved_groups"][0]),
            "sigma_xy_plus_e_star_plus_FP_u18_single_species_fixed_bulk_classes": ident["probe_progression_u18_single_species_fixed_bulk"][0]["equivalence_classes"],
            "sigma_xy_plus_e_star_plus_FP_u18_single_species_fixed_bulk_degenerate_group_size": len(ident["probe_progression_u18_single_species_fixed_bulk"][0]["unresolved_groups"][0]),
            "sigma_xy_plus_e_star_plus_FP_sym_broken_separates_ising": ident["probe_progression_flavour_symmetry_broken"][0]["separates_ising_from_all_abelian"],
        },
        "thermal_budget": budget,
        "hypothesis_testing": power,
        "probe_identifiability": ident,
    }
    os.makedirs(os.path.join(ROOT, "data"), exist_ok=True)
    out_path = os.path.join(ROOT, "data", "results_t5.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"T5 PASS: kappa0*20mK={out['summary']['kappa0_20mK_pW_per_K']:.5f} pW/K, 5sig pairwise<={power['sigma_max_pairwise_5sigma']}, Banerjee drift={power['banerjee_drift_fraction_of_0p5_gap']*100:.1f}% of 0.5 -> {out_path}")


if __name__ == "__main__":
    main()
