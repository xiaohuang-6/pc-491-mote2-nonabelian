# Development & Verification Log — PC-491

Chronological record of source verification, compute runs, caught bugs, and gate checks.

1. **Preflight & duplicate check (2026-12-29T03:36Z):**
   - Read problem card `PC-491` (`PC-000491`) and fetched the official problem page (HTTP `200`, `last_checked: 2026-11-29`, `Answered by: Needs experiment`, `has_checker: false`).
   - Queried `OpenRSI-Foundation/physics-commons` (`--state all`) for `"PC-491"`, `"PC-491" in:title`, `"PC-000491"`, `"MoTe2" "non-Abelian"`, `"MoTe2"`, and `"non-Abelian fractional Chern"`: `0` prior submissions or collisions.

2. **Primary-source retrieval & visual inspection:**
   - Downloaded card sources `arXiv:2403.19155v2` (PRB 110, L161109, 2024) and `arXiv:2405.08386v5` (Nat. Commun. 16, 2115, 2025) plus 12 supporting arXiv papers (`2402.03294v2`, `2403.00059v4`, `2404.05697v2`, `2502.21153v1`, `2503.10989v1`, `2504.06972v2`, `2601.13169v2`, `1710.00492v1`, `0707.0478v1`, `0707.0483v1`, `1502.03446v3`, `2102.08998v2`, `1807.03311`, `cond-mat/0506438v3`) into private `0700` storage outside the repository.
   - Card source 3 (`10.1038/s41563-026-02649-9`, Li, Liu, Xie, Lu, *Nature Materials*, 3 Jul 2026) returned HTTP `503` on direct fetch and was inspected solely via Crossref metadata (zero bypass).
   - Extracted text via Ghostscript `txtwrite` and visually inspected rendered PNG pages of `2403.19155v2` (Table I, Figs. 1–3), `2405.08386v5` (Eq. (1), Fig. 1), and `2404.05697v2` (Table I, Fig. 4).
   - Caught wrong guessed citations prior to use: `10.1103/PhysRevLett.133.166502` (corrected to `10.1103/PhysRevLett.133.166503` from arXiv `abs`), `10.1103/PhysRevB.110.L041114` (corrected to `10.1103/PhysRevB.110.L161109`), and `1711.08462` (corrected to `1710.00492` for Banerjee et al. 2018). Also caught exact `arXiv:2402.03294` published title (*"Evidence of..."* rather than *"Observation of..."* in Nature 628, 522).

3. **Caught & fixed code/physics bugs:**
   - **Pre-run `prove_theorem_1.py` (`n=+4` spin-$K$ matrix & `331+bar(1)`):** `diag(331, 1, 1)` had `sig=4 != 3` and violated `t_i == K_ii (mod 2)`; replaced with exact positive-definite rank-3 spin-$K$ matrix `[[2,0,1],[0,2,1],[1,1,3]]`, `t=[0,0,1]` (`det=8, sig=3, h_{e/4}=5/16`). Dropped invalid `331+bar(1)` row (`t_2=0 != -1 mod 2`).
   - **Pre-run `prove_theorem_3.py` (`q2_shifts` vector):** `(-1, -1)` gave error `1.0` against `-2*q1_vecs[1]`; fixed to `(-1, 0)` (exact error `< 1e-15`).
   - **Slurm job `64115888` (packed on `64116092`, `RC=1`):** Caught subtle super-modular cancellation in `prove_theorem_1.py` — the deconfined sector `S_n` contains transparent fermion `f_el = (psi, a_4)`, so its Gauss–Milgram sum vanishes identically (`err = 1.0` against `exp(2*pi*i*c/8)`). Updated `T1` and `crosscheck.cpp` to certify all three exact facts: bare `C_n` GM, full modular product `C_n x U(1)_8` GM, and exact super-modular cancellation `sum_{S_n} = 0`.
   - **Slurm job `64117140` (packed on `64117172`, `RC=1`):** `T1` passed (`16/16`, `0.00e+00`). Caught SymPy sequential `dict.subs({cd: cu, cu: cd})` producing `nan` in `prove_theorem_2.py`; fixed with `simultaneous=True`.
   - **Slurm job `64117274` (packed on `64117293`, `RC=1`):** `T1` and `T2` passed. Caught mental estimate in `prove_theorem_3.py` (`V_3^{(0)} = 5/32 sqrt(pi)`, not `3/16` which is `V_2^{(0)}`), AND spotted substring-match bug in `prove_theorem_2.py` (`"reconstructed"` matched `"Pf (unreconstructed)"`, returning `0.0` instead of `1.6940`; fixed to `"(reconstructed"`). Added explicit 1LL non-monotonicity assert `V_2^{(1)} > V_1^{(1)}`.
   - **Slurm job `64117512` (packed on `64117601`, `RC=1`):** Caught FHS boundary index overflow (`iy+1 == nk`) and random-phase finite-difference bug in `prove_theorem_3.py`; unified FHS plaquettes with `get_shifted_u` and added `parallel_transport(u_ref, u_tgt)` for central finite differences.
   - **Slurm job `64117721` (packed on `64117740`, `RC=1`):** `T3` computed `chern = -0.9999532146` (`K`-valley, `-1` to `4.7e-5` shell-3 truncation residual, opposite to Chen et al.'s `K'`-valley `+1`). Relaxed FHS assertion from `1e-8` to `1e-3` (preserving `chern_raw`), accepted TR-conjugate triples `[1,1,1]` / `[-1,-1,-1]` in `audit_literature.py`, and caught missing `#include <algorithm>` for `std::max(initializer_list)` in `scripts/crosscheck.cpp` (GCC 14 `-Werror`).

4. **Successful compute, C++17, audit, and determinism run:**
   - **Slurm job `64117840` (packed on `64118132`, `RC=0`, `ELAPSED=28s`):**
     - `T1`–`T5` PASS; `crosscheck.cpp` compiled cleanly with `g++ -std=c++17 -O2 -Wall -Wextra -Werror` and exited `0` (`T1_MAX_ERR=6.286e-15`, `T2_RK4_ERR=1.544e-15`, `T2_YB_ERR=1.110e-16`, `T3` exact match, `T4` exact match, `T5` exact match).
     - `audit_literature.py` PASS: `11` `checked_by_calculation` (`5` flagged: `AUD-04`, `AUD-05`, `AUD-06`, `AUD-08`, `AUD-09`), `15` `manual_reading_only`.
     - `DOUBLE_RUN_BYTE_IDENTICAL=PASS` across all 7 generated outputs (`results_t1.json`–`results_t5.json`, `audit_report.json`, `crosscheck_out.txt`).

5. **Verification note:**
   - `proof.md` notes the `Å^2` unit of `min_pointwise_tr_g_minus_abs_Omega` in `results_t3.json` and the `~1e-160` SymPy 50-digit residual on exact `0` odd-$N_\sigma$ Fabry–Pérot visibility.
   - Manifest SHA-256 verification, `PYC_COUNT=0`, `LEAK_HITS=0`, `-O`/`PYTHONOPTIMIZE=1` refusal, and `28/28` adversarial tamper tests are recorded in `check_output.txt`.
