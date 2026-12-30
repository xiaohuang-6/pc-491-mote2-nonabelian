#!/usr/bin/env python3
"""Master verification gate for PC-491.

Checks:
  1. Refuses python3 -O / PYTHONOPTIMIZE != 0.
  2. Verifies PYC_COUNT == 0 and LEAK_HITS == 0 across repo files.
  3. Verifies manifest.json (schema pc-manifest/1) exact file set & SHA-256.
  4. Verifies all data/*.json schemas and quantitative invariants (T1-T5 + audit).
  5. Verifies zero hardcoded 'verified'/'confirmed' booleans in audit_literature.py.
  6. Compiles & runs zero-dependency ISO C++17 crosscheck.cpp (-Wall -Wextra -Werror)
     and verifies tight agreement against T1-T5.
  7. Runs 34 adversarial tamper tests in isolated temporary copies (never modifying
     the live repo) covering T1-T5, crosscheck_out, audit_report, manifest.json,
     extra/missing files, hardcoded boolean injection, leak injection, and
     -O / PYTHONOPTIMIZE=1 refusal.
"""
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEAK_PATTERNS = [
    r"/pscratch/",
    r"/global/homes/",
    r"ghp_[A-Za-z0-9]{20,}",
    r"github_pat_[A-Za-z0-9_]{20,}",
    r"sk-[A-Za-z0-9]{20,}",
    r"-----BEGIN [A-Z ]*PRIVATE KEY-----",
    r"\bxhuang6\b",
    r"\blogin\d+\b",
    r"\bnid\d+\b",
    r"OPENPHYSICS-BENCH CANARY",
]


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_hygiene(root: str) -> None:
    pyc_count = 0
    leak_hits = 0
    for dp, dns, fns in os.walk(root):
        dns[:] = sorted(d for d in dns if d not in {".git", "work"})
        for fn in sorted(fns):
            full = os.path.join(dp, fn)
            rel = os.path.relpath(full, root).replace(os.sep, "/")
            if fn.endswith((".pyc", ".pyo")) or "__pycache__" in dp.split(os.sep):
                pyc_count += 1
            if fn in {"crosscheck"} or fn.endswith((".o", ".pdf", ".tex")):
                if fn.endswith((".pdf", ".tex")):
                    raise ValueError(f"forbidden redistributed file: {rel}")
                continue
            try:
                txt = open(full, "r", encoding="utf-8").read()
            except UnicodeDecodeError:
                continue
            if rel == "scripts/check_all.py":
                continue
            for pat in LEAK_PATTERNS:
                if re.search(pat, txt):
                    leak_hits += 1
                    raise ValueError(f"LEAK_HIT ({pat}) in {rel}")
    if pyc_count != 0:
        raise ValueError(f"PYC_COUNT={pyc_count} (expected 0)")
    if leak_hits != 0:
        raise ValueError(f"LEAK_HITS={leak_hits} (expected 0)")


def verify_audit_no_hardcoded_booleans(root: str) -> None:
    path = os.path.join(root, "scripts", "audit_literature.py")
    src = open(path, "r", encoding="utf-8").read()
    # Reject hardcoded "verified": True/False or "confirmed": True/False
    bad = re.search(r'["\'](verified|confirmed)["\']\s*:\s*(True|False)', src)
    if bad:
        raise ValueError(f"hardcoded boolean in audit_literature.py: {bad.group(0)}")
    # Reject hardcoded "flagged": True/False
    bad2 = re.search(r'["\']flagged["\']\s*:\s*(True|False)', src)
    if bad2:
        raise ValueError(f"hardcoded flagged boolean in audit_literature.py: {bad2.group(0)}")


def verify_manifest(root: str) -> int:
    mpath = os.path.join(root, "manifest.json")
    if not os.path.exists(mpath):
        raise ValueError("manifest.json missing")
    manifest = json.load(open(mpath, "r", encoding="utf-8"))
    if manifest.get("schema") != "pc-manifest/1":
        raise ValueError(f"bad manifest schema: {manifest.get('schema')}")
    if manifest.get("problem") != "PC-491":
        raise ValueError(f"bad manifest problem: {manifest.get('problem')}")
    files = manifest.get("files", {})
    if len(files) != manifest.get("file_count"):
        raise ValueError("manifest file_count mismatch")
    actual = set()
    for dp, dns, fns in os.walk(root):
        dns[:] = sorted(d for d in dns if d not in {".git", "__pycache__", "work"})
        for fn in sorted(fns):
            if fn in {"manifest.json", "crosscheck"} or fn.endswith((".pyc", ".pyo", ".o")):
                continue
            rel = os.path.relpath(os.path.join(dp, fn), root).replace(os.sep, "/")
            actual.add(rel)
    missing = set(files.keys()) - actual
    extra = actual - set(files.keys())
    if missing:
        raise ValueError(f"manifest missing files on disk: {sorted(missing)}")
    if extra:
        raise ValueError(f"untracked extra files on disk: {sorted(extra)}")
    for rel, expected in files.items():
        got = sha256_file(os.path.join(root, rel))
        if got != expected:
            raise ValueError(f"SHA-256 mismatch for {rel}: {got} != {expected}")
    return len(files)


def parse_kv(path: str) -> dict:
    out = {}
    for line in open(path, "r", encoding="utf-8"):
        line = line.strip()
        if "=" in line:
            k, v = line.split("=", 1)
            out[k] = v
    return out


def verify_outputs(root: str) -> dict:
    t1 = json.load(open(os.path.join(root, "data", "results_t1.json"), "r", encoding="utf-8"))
    t2 = json.load(open(os.path.join(root, "data", "results_t2.json"), "r", encoding="utf-8"))
    t3 = json.load(open(os.path.join(root, "data", "results_t3.json"), "r", encoding="utf-8"))
    t4 = json.load(open(os.path.join(root, "data", "results_t4.json"), "r", encoding="utf-8"))
    t5 = json.load(open(os.path.join(root, "data", "results_t5.json"), "r", encoding="utf-8"))
    au = json.load(open(os.path.join(root, "data", "audit_report.json"), "r", encoding="utf-8"))
    cc = parse_kv(os.path.join(root, "data", "crosscheck_out.txt"))

    # T1 checks
    assert t1["theorem"] == "T1" and t1["status"] == "PASS"
    assert len(t1["kitaev_16fold_table"]) == 16
    assert t1["summary"]["non_abelian_odd_n_count"] == 8
    assert t1["summary"]["abelian_even_n_count"] == 8
    assert t1["summary"]["half_integer_parity_theorem_all_16"] is True
    assert float(t1["summary"]["max_gauss_milgram_err_bare"]) < 1e-74
    assert float(t1["summary"]["max_gauss_milgram_err_extended"]) < 1e-74
    for lbl in ("Pf", "PH-Pf", "aPf", "SU(2)_2"):
        b = t1["ising_braiding_verification"][lbl]
        assert b["monodromy_ratio_psi_over_1"] == "-1"
        assert float(b["yang_baxter_err"]) < 1e-44
        assert float(b["hexagon_err"]) < 1e-44
    assert t1["summary"]["abelian_k_matrices_verified"] >= 8
    pf_row = next(r for r in t1["kitaev_16fold_table"] if r["n_signed"] == 1)
    assert pf_row["kappa_over_kappa0_mote2_3_2"] == "5/2"
    assert pf_row["kappa_over_kappa0_mote2_5_2"] == "3/2"
    apf_row = next(r for r in t1["kitaev_16fold_table"] if r["n_signed"] == -3)
    assert apf_row["kappa_over_kappa0_mote2_3_2"] == "1/2"
    phpf_row = next(r for r in t1["kitaev_16fold_table"] if r["n_signed"] == -1)
    assert phpf_row["kappa_over_kappa0_mote2_3_2"] == "3/2"
    hel_map = {r["state"]: r for r in t1["helical_nu3_tr_pair"]}
    assert len(hel_map) == 5
    for st_name, exp_noeq, exp_intra in [
        ("Pf x bar(Pf)", "5", "5"),
        ("Pf (reconstructed +1/2 Maj pair) x bar(Pf (reconstructed))", "7", "5"),
        ("PH-Pf x bar(PH-Pf)", "5", "3"),
        ("aPf x bar(aPf)", "7", "1"),
        ("331 x bar(331)", "6", "6"),
    ]:
        hr = hel_map[st_name]
        assert hr["edge_thermal_no_eq_all_modes_over_kappa0"] == exp_noeq
        assert hr["edge_thermal_intravalley_eq_intervalley_uncoupled_over_kappa0"] == exp_intra
        assert hr["edge_thermal_full_intervalley_eq_limit_over_kappa0"] == "0"

    # T2 checks
    assert t2["theorem"] == "T2" and t2["status"] == "PASS"
    assert t2["symbolic_thermal_equilibration"]["ode_residual_d"] == "0"
    assert t2["symbolic_thermal_equilibration"]["ode_residual_u"] == "0"
    assert t2["symbolic_thermal_equilibration"]["flux_conservation_residual"] == "0"
    assert float(t2["summary"]["max_rk4_bc_err"]) < 1e-8
    for lbl in ("Pf", "PH-Pf", "aPf", "SU(2)_2"):
        assert t2["fabry_perot_interferometry"]["non_abelian_ising"][lbl]["monodromy_N_odd_visibility"] < 1e-40
    assert t2["fabry_perot_interferometry"]["anti_U1_8_GL2Z_equiv_to_113"]["verified"] is True
    abel_rows = t2["fabry_perot_interferometry"]["abelian_competitors"]
    assert len(abel_rows) == 5
    for row in abel_rows:
        assert row["num_minimal_q_1_4_flavours"] == 2
        assert row["monodromy_N_odd_visibility_sym_unpol"] < 1e-40
        assert abs(row["monodromy_N_even_visibility_sym_unpol"] - 1.0) < 1e-12
        assert abs(row["monodromy_N_odd_visibility_pol_eta_0p5"] - 0.5) < 1e-12
        assert abs(row["monodromy_N_odd_visibility_pol_eta_1p0"] - 1.0) < 1e-12
        assert abs(row["monodromy_N1_bulk_avg_p075_q075"] - 0.25) < 1e-12
        assert row["monodromy_N1_bulk_avg_p075_q050"] < 1e-40
    u18a = t2["fabry_perot_interferometry"]["u1_8_electron_inclusion_analysis"]
    assert u18a["anyon_classes_mod_f_el"] == 8
    assert u18a["braid_sign_ratio_em_over_ee"] == "-1"
    assert u18a["clean_edge_K_diag81_scaling_dims"] == ["1/16", "17/16"]
    for n_str in ("1", "2", "3", "4"):
        assert u18a["single_species_iid_random_bulk_vis"]["q1_0p50"][n_str] < 1e-40
        assert abs(u18a["single_species_iid_random_bulk_vis"]["q1_0p75"][n_str] - 0.5 ** int(n_str)) < 1e-12
    assert len(t2["qpc_scaling_and_shot_noise"]) == 9

    # T3 checks
    assert t3["theorem"] == "T3" and t3["status"] == "PASS"
    assert t3["haldane_pseudopotentials"]["n=0"]["V_m"]["0"]["exact_over_sqrt_pi"] == "1/2"
    assert t3["haldane_pseudopotentials"]["n=0"]["V_m"]["1"]["exact_over_sqrt_pi"] == "1/4"
    assert t3["haldane_pseudopotentials"]["n=1"]["V1_over_V3"] < t3["haldane_pseudopotentials"]["n=0"]["V1_over_V3"]
    assert t3["haldane_pseudopotentials"]["n=2"]["V1_over_V3"] < t3["haldane_pseudopotentials"]["n=1"]["V1_over_V3"]
    assert t3["summary"]["shell3_vs_shell4_T2_diff"] < 0.02
    for mname, mdata in t3["continuum_models"].items():
        for b in mdata["bands"]:
            assert b["min_pointwise_tr_g_minus_abs_Omega"] >= -1e-10, f"Ozawa-Roy violated in {mname}"
            assert b["trace_g_integral_over_2pi_Tn"] >= abs(b["chern_FHS"]) - 1e-6

    # T4 checks
    assert t4["theorem"] == "T4" and t4["status"] == "PASS"
    assert t4["summary"]["even_N_gsd_all_6"] is True
    assert t4["summary"]["odd_N_gsd_all_2"] is True
    assert t4["summary"]["PES_Ns24_NA3_exact"] == 1952
    assert len(t4["torus_gsd_table"]) == 9
    assert len(t4["pes_counting_table"]) == 20

    # T5 checks
    assert t5["theorem"] == "T5" and t5["status"] == "PASS"
    assert abs(t5["summary"]["sigma_max_pairwise_5sigma"] - 0.10) < 1e-12
    assert abs(t5["summary"]["sigma_max_midpoint_5sigma"] - 0.05) < 1e-12
    assert t5["probe_identifiability"]["probe_progression"][1]["equivalence_classes"] == 4
    assert t5["probe_identifiability"]["probe_progression"][2]["uniquely_identifies_all"] is True
    assert t5["probe_identifiability"]["probe_progression"][3]["equivalence_classes"] == 4
    assert t5["probe_identifiability"]["probe_progression"][3]["uniquely_identifies_all"] is False
    assert t5["probe_identifiability"]["probe_progression"][3]["separates_ising_from_all_abelian"] is False
    assert len(t5["probe_identifiability"]["probe_progression"][3]["unresolved_groups"][0]) == 8
    assert t5["probe_identifiability"]["probe_progression"][4]["uniquely_identifies_all"] is True
    assert t5["probe_identifiability"]["probe_progression_u18_single_species_fixed_bulk"][0]["equivalence_classes"] == 5
    assert t5["probe_identifiability"]["probe_progression_u18_single_species_fixed_bulk"][0]["separates_ising_from_all_abelian"] is False
    assert len(t5["probe_identifiability"]["probe_progression_u18_single_species_fixed_bulk"][0]["unresolved_groups"][0]) == 7
    assert t5["probe_identifiability"]["probe_progression_flavour_symmetry_broken"][0]["separates_ising_from_all_abelian"] is True
    assert t5["probe_identifiability"]["probe_progression_flavour_symmetry_broken"][0]["uniquely_identifies_all"] is False
    assert t5["probe_identifiability"]["probe_progression_flavour_symmetry_broken"][1]["uniquely_identifies_all"] is True

    # Audit checks
    assert au["schema"] == "pc-audit/1" and au["problem"] == "PC-491" and au["status"] == "PASS"
    assert au["counts"]["checked_by_calculation"] == len(au["checked_by_calculation"])
    assert au["counts"]["manual_reading_only"] == len(au["manual_reading_only"])
    assert au["counts"]["checked_by_calculation"] >= 10
    assert au["counts"]["manual_reading_only"] >= 10
    assert au["counts"]["flagged_count"] == sum(1 for c in au["checked_by_calculation"] if c["flagged"])
    assert sorted(au["flagged_ids"]) == sorted(c["id"] for c in au["checked_by_calculation"] if c["flagged"])

    # C++17 cross-check agreement checks
    assert cc.get("CROSSCHECK_STATUS") == "PASS"
    t1_cc = float(cc["T1_MAX_ERR"])
    assert t1_cc < 1e-14
    assert abs(float(cc["T1_HEL_NOEQ_PF"]) - 5.0) < 1e-12
    assert abs(float(cc["T1_HEL_NOEQ_PFREC"]) - 7.0) < 1e-12
    assert abs(float(cc["T1_HEL_NOEQ_PHPF"]) - 5.0) < 1e-12
    assert abs(float(cc["T1_HEL_NOEQ_APF"]) - 7.0) < 1e-12
    assert abs(float(cc["T1_HEL_NOEQ_331"]) - 6.0) < 1e-12
    assert abs(float(cc["T1_HEL_INTRA_PF"]) - 5.0) < 1e-12
    assert abs(float(cc["T1_HEL_INTRA_PHPF"]) - 3.0) < 1e-12
    assert abs(float(cc["T1_HEL_INTRA_APF"]) - 1.0) < 1e-12
    assert abs(float(cc["T1_HEL_INTRA_331"]) - 6.0) < 1e-12
    t2_apf_err = abs(float(cc["T2_APF_XI_005"]) - t2["summary"]["aPf_xi_for_0p05_kappa0"])
    t2_mimic_err = abs(float(cc["T2_APF_MIMIC_PHPF"]) - t2["summary"]["aPf_mimic_PH_Pf_at_xi"])
    t2_rk4_err = float(cc["T2_RK4_ERR"])
    t2_yb_err = float(cc["T2_YB_ERR"])
    t2_eq_err = abs(float(cc["T2_G_EQ_AT_4"]) - 4.0 / 3.0)
    t2_fp_sym_err = float(cc["T2_FP_ABEL_2FLAV_ODD_MAX_ERR"])
    t2_fp_even_err = float(cc["T2_FP_ABEL_2FLAV_EVEN_MAX_ERR"])
    t2_fp_pol_err = float(cc["T2_FP_ABEL_2FLAV_POL075_ODD_MAX_ERR"])
    t2_fp_u18_sym_err = float(cc["T2_FP_U18_ELECTRON_ODD_SYM"])
    t2_fp_u18_d81m1_err = float(cc["T2_FP_U18_DIAG81M1_BRAID_ERR"])
    t2_fp_u18_ratio_err = float(cc["T2_FP_U18_BRAID_SIGN_RATIO_ERR"])
    t2_fp_u18_iid50_err = float(cc["T2_FP_U18_ELECTRON_SINGLE_IID_Q050_MAX"])
    t2_fp_u18_iid75_err = float(cc["T2_FP_U18_ELECTRON_SINGLE_IID_Q075_MAX_ERR"])
    t2_max = max(t2_apf_err, t2_mimic_err, t2_rk4_err, t2_yb_err, t2_eq_err, t2_fp_sym_err, t2_fp_even_err, t2_fp_pol_err, t2_fp_u18_sym_err, t2_fp_u18_d81m1_err, t2_fp_u18_ratio_err, t2_fp_u18_iid50_err, t2_fp_u18_iid75_err)
    assert t2_max < 1e-11
    t3_v0_err = abs(float(cc["T3_V0_LLL"]) - t3["haldane_pseudopotentials"]["n=0"]["V_m"]["0"]["value"])
    t3_r0_err = abs(float(cc["T3_V1_OVER_V3_LLL"]) - t3["haldane_pseudopotentials"]["n=0"]["V1_over_V3"])
    t3_r1_err = abs(float(cc["T3_V1_OVER_V3_1LL"]) - t3["haldane_pseudopotentials"]["n=1"]["V1_over_V3"])
    t3_r2_err = abs(float(cc["T3_V1_OVER_V3_2LL"]) - t3["haldane_pseudopotentials"]["n=2"]["V1_over_V3"])
    t3_nm_err = abs(float(cc["T3_NM_2P1"]) - t3["summary"]["moire_density_2p1deg_1e12_cm2"])
    t3_max = max(t3_v0_err, t3_r0_err, t3_r1_err, t3_r2_err)
    assert t3_max < 1e-12 and t3_nm_err < 1e-4
    assert int(cc["T4_GSD_24"]) == 6
    assert int(cc["T4_GSD_28"]) == 6
    assert int(cc["T4_GSD_30"]) == 2
    assert int(cc["T4_GSD_32"]) == 6
    assert int(cc["T4_PES_24_3"]) == t4["summary"]["PES_Ns24_NA3_exact"]
    assert int(cc["T4_PES_24_4"]) == t4["summary"]["PES_Ns24_NA4_exact"]
    assert int(cc["T4_PES_28_3"]) == t4["summary"]["PES_Ns28_NA3_exact"]
    assert int(cc["T4_PES_32_3"]) == t4["summary"]["PES_Ns32_NA3_exact"]
    t5_k_err = abs(float(cc["T5_KAPPA0_20MK_PWK"]) - t5["summary"]["kappa0_20mK_pW_per_K"])
    t5_g_err = abs(float(cc["T5_GAP_087_K"]) - t5["thermal_budget"]["gap_activation_table"][0]["Delta_over_kB_K"])
    p010_ref = float(next(r for r in t5["hypothesis_testing"]["precision_table"] if r["sigma_kappa_over_kappa0"] == 0.10)["P_misclassify_one_neighbor"])
    t5_p_err = abs(float(cc["T5_PMIS_010"]) - p010_ref) / p010_ref
    assert t5_k_err < 1e-10 and t5_g_err < 1e-8 and t5_p_err < 1e-3

    return {
        "T1": f"{t1_cc:.2e}",
        "T2": f"{t2_max:.2e}",
        "T3": f"{t3_max:.2e}",
        "T4": "exact",
        "T5": f"{max(t5_k_err, t5_g_err):.2e}",
    }


def compile_and_compare_cpp(root: str) -> None:
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "crosscheck")
        subprocess.run(
            ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             os.path.join(root, "scripts", "crosscheck.cpp"), "-o", exe],
            check=True,
        )
        res = subprocess.run([exe], check=True, capture_output=True, text=True)
        stored = open(os.path.join(root, "data", "crosscheck_out.txt"), "r", encoding="utf-8").read()
        if res.stdout != stored:
            raise ValueError("Live C++17 crosscheck output differs from data/crosscheck_out.txt")


def mutate_json(path: str, fn) -> None:
    d = json.load(open(path, "r", encoding="utf-8"))
    fn(d)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(d, f, indent=2)


def run_tamper_suite(root: str) -> tuple[int, int]:
    """Run 34 adversarial tamper tests in isolated temp copies."""
    tests = []

    def copy_repo(td):
        dst = os.path.join(td, "repo")
        shutil.copytree(root, dst, ignore=shutil.ignore_patterns(".git", "work", "__pycache__", "crosscheck"))
        return dst

    def expect_fail(name, mutate_fn, check_fn):
        with tempfile.TemporaryDirectory() as td:
            r = copy_repo(td)
            mutate_fn(r)
            try:
                check_fn(r)
            except Exception:
                tests.append((name, True))
                return
            tests.append((name, False))

    # 1-2: -O and PYTHONOPTIMIZE=1 refusal on verify.sh and check_all.py
    for name, cmd, env_extra in [
        ("refuse_python_dash_O", [sys.executable, "-O", os.path.join(root, "scripts", "check_all.py")], {}),
        ("refuse_PYTHONOPTIMIZE_1", ["bash", os.path.join(root, "verify.sh")], {"PYTHONOPTIMIZE": "1"}),
    ]:
        env = dict(os.environ)
        env.update(env_extra)
        p = subprocess.run(cmd, env=env, capture_output=True, text=True)
        tests.append((name, p.returncode != 0))

    # 3-6: Manifest & hygiene tamper tests
    expect_fail("manifest_missing", lambda r: os.remove(os.path.join(r, "manifest.json")), verify_manifest)
    expect_fail("manifest_bad_schema", lambda r: mutate_json(os.path.join(r, "manifest.json"), lambda d: d.__setitem__("schema", "bad/0")), verify_manifest)
    expect_fail("manifest_bad_sha", lambda r: open(os.path.join(r, "README.md"), "a").write("\n"), verify_manifest)
    expect_fail("manifest_untracked_file", lambda r: open(os.path.join(r, "extra.txt"), "w").write("x"), verify_manifest)
    expect_fail("hygiene_pyc_injected", lambda r: open(os.path.join(r, "scripts", "evil.pyc"), "wb").write(b"\x00"), check_hygiene)
    expect_fail("hygiene_leak_injected", lambda r: open(os.path.join(r, "data", "leak.txt"), "w").write("/pscratch/foo"), check_hygiene)
    expect_fail("hygiene_pdf_injected", lambda r: open(os.path.join(r, "data", "paper.pdf"), "wb").write(b"%PDF"), check_hygiene)
    expect_fail("audit_hardcoded_verified", lambda r: open(os.path.join(r, "scripts", "audit_literature.py"), "a").write('\n# "verified": True\n'), verify_audit_no_hardcoded_booleans)

    # 11-14: T1 tamper tests
    expect_fail("t1_parity_theorem_false", lambda r: mutate_json(os.path.join(r, "data", "results_t1.json"), lambda d: d["summary"].__setitem__("half_integer_parity_theorem_all_16", False)), verify_outputs)
    expect_fail("t1_gm_err_large", lambda r: mutate_json(os.path.join(r, "data", "results_t1.json"), lambda d: d["summary"].__setitem__("max_gauss_milgram_err_extended", "1e-10")), verify_outputs)
    expect_fail("t1_pf_kappa_corrupted", lambda r: mutate_json(os.path.join(r, "data", "results_t1.json"), lambda d: d["kitaev_16fold_table"][1].__setitem__("kappa_over_kappa0_mote2_3_2", "3/2")), verify_outputs)
    expect_fail("t1_yang_baxter_broken", lambda r: mutate_json(os.path.join(r, "data", "results_t1.json"), lambda d: d["ising_braiding_verification"]["Pf"].__setitem__("yang_baxter_err", "1e-5")), verify_outputs)

    # 15-17: T2 tamper tests
    expect_fail("t2_ode_residual_nonzero", lambda r: mutate_json(os.path.join(r, "data", "results_t2.json"), lambda d: d["symbolic_thermal_equilibration"].__setitem__("ode_residual_d", "1")), verify_outputs)
    expect_fail("t2_fp_odd_nonzero", lambda r: mutate_json(os.path.join(r, "data", "results_t2.json"), lambda d: d["fabry_perot_interferometry"]["non_abelian_ising"]["Pf"].__setitem__("monodromy_N_odd_visibility", 0.5)), verify_outputs)
    expect_fail("t2_rk4_err_large", lambda r: mutate_json(os.path.join(r, "data", "results_t2.json"), lambda d: d["summary"].__setitem__("max_rk4_bc_err", "1e-2")), verify_outputs)

    # 18-20: T3 tamper tests
    expect_fail("t3_v0_lll_wrong", lambda r: mutate_json(os.path.join(r, "data", "results_t3.json"), lambda d: d["haldane_pseudopotentials"]["n=0"]["V_m"]["0"].__setitem__("exact_over_sqrt_pi", "1/3")), verify_outputs)
    expect_fail("t3_ozawa_roy_violated", lambda r: mutate_json(os.path.join(r, "data", "results_t3.json"), lambda d: d["continuum_models"]["chen_2405_08386_theta_1p8"]["bands"][0].__setitem__("min_pointwise_tr_g_minus_abs_Omega", -0.1)), verify_outputs)
    expect_fail("t3_shell_diff_large", lambda r: mutate_json(os.path.join(r, "data", "results_t3.json"), lambda d: d["summary"].__setitem__("shell3_vs_shell4_T2_diff", 0.5)), verify_outputs)

    # 21-23: T4 tamper tests
    expect_fail("t4_even_gsd_wrong", lambda r: mutate_json(os.path.join(r, "data", "results_t4.json"), lambda d: d["summary"].__setitem__("even_N_gsd_all_6", False)), verify_outputs)
    expect_fail("t4_pes_24_3_wrong", lambda r: mutate_json(os.path.join(r, "data", "results_t4.json"), lambda d: d["summary"].__setitem__("PES_Ns24_NA3_exact", 1951)), verify_outputs)
    expect_fail("t4_gsd_table_truncated", lambda r: mutate_json(os.path.join(r, "data", "results_t4.json"), lambda d: d["torus_gsd_table"].pop()), verify_outputs)

    # 24-26: T5 tamper tests
    expect_fail("t5_sigma_5s_wrong", lambda r: mutate_json(os.path.join(r, "data", "results_t5.json"), lambda d: d["summary"].__setitem__("sigma_max_pairwise_5sigma", 0.25)), verify_outputs)
    expect_fail("t5_fp_unique_claimed", lambda r: mutate_json(os.path.join(r, "data", "results_t5.json"), lambda d: d["probe_identifiability"]["probe_progression"][3].__setitem__("uniquely_identifies_all", True)), verify_outputs)
    expect_fail("t5_classes_wrong", lambda r: mutate_json(os.path.join(r, "data", "results_t5.json"), lambda d: d["probe_identifiability"]["probe_progression"][1].__setitem__("equivalence_classes", 6)), verify_outputs)

    # 27-34: Audit, C++17 crosscheck, Revision 1, and Revision 2 regression tamper tests
    expect_fail("audit_flag_mismatch", lambda r: mutate_json(os.path.join(r, "data", "audit_report.json"), lambda d: d["flagged_ids"].append("AUD-FAKE")), verify_outputs)
    expect_fail("cpp_crosscheck_corrupted", lambda r: open(os.path.join(r, "data", "crosscheck_out.txt"), "w").write(open(os.path.join(r, "data", "crosscheck_out.txt")).read().replace("T4_PES_24_3=1952", "T4_PES_24_3=1950")), verify_outputs)
    expect_fail("t1_helical_apf_noeq_wrong", lambda r: mutate_json(os.path.join(r, "data", "results_t1.json"), lambda d: next(x for x in d["helical_nu3_tr_pair"] if "aPf" in x["state"]).__setitem__("edge_thermal_no_eq_all_modes_over_kappa0", "1")), verify_outputs)
    expect_fail("t2_fp_331_sym_odd_set_to_1", lambda r: mutate_json(os.path.join(r, "data", "results_t2.json"), lambda d: next(x for x in d["fabry_perot_interferometry"]["abelian_competitors"] if "3,3,1" in x["name"] and "anti" not in x["name"]).__setitem__("monodromy_N_odd_visibility_sym_unpol", 1.0)), verify_outputs)
    expect_fail("t5_fp_sym_claims_separation", lambda r: mutate_json(os.path.join(r, "data", "results_t5.json"), lambda d: d["probe_identifiability"]["probe_progression"][3].__setitem__("separates_ising_from_all_abelian", True)), verify_outputs)
    expect_fail("t2_fp_u18_sym_odd_set_to_1", lambda r: mutate_json(os.path.join(r, "data", "results_t2.json"), lambda d: next(x for x in d["fabry_perot_interferometry"]["abelian_competitors"] if "U(1)_8" in x["name"]).__setitem__("monodromy_N_odd_visibility_sym_unpol", 1.0)), verify_outputs)
    expect_fail("t2_fp_u18_random_bulk_n1_nonzero", lambda r: mutate_json(os.path.join(r, "data", "results_t2.json"), lambda d: d["fabry_perot_interferometry"]["u1_8_electron_inclusion_analysis"]["single_species_iid_random_bulk_vis"]["q1_0p50"].__setitem__("1", 1.0)), verify_outputs)
    expect_fail("t5_fp_equal_weight_degen_not_8", lambda r: mutate_json(os.path.join(r, "data", "results_t5.json"), lambda d: d["probe_identifiability"]["probe_progression"][3].__setitem__("equivalence_classes", 5)), verify_outputs)

    passed = sum(1 for _, ok in tests if ok)
    failed_names = [n for n, ok in tests if not ok]
    if failed_names:
        raise ValueError(f"Tamper tests failed to reject: {failed_names}")
    return passed, len(tests)


def main() -> None:
    check_hygiene(ROOT)
    verify_audit_no_hardcoded_booleans(ROOT)
    n_files = verify_manifest(ROOT)
    errs = verify_outputs(ROOT)
    compile_and_compare_cpp(ROOT)
    t_pass, t_tot = run_tamper_suite(ROOT)
    print(f"CHECK_ALL=PASS")
    print(f"MANIFEST_FILES={n_files}")
    print(f"PYC_COUNT=0 LEAK_HITS=0")
    print(f"TAMPER_REJECTED={t_pass}/{t_tot}")
    print(f"CPP17_CROSSCHECK={errs}")


if __name__ == "__main__":
    main()
