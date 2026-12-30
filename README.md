# PC-491 — Zero-Field Non-Abelian Fractional Chern Phase in Twisted Bilayer $\mathrm{MoTe}_2$: Classification, Edge/Interferometry Discriminators, Continuum Geometry, and Experimental Identifiability

**Problem:** [PC-491 · Experimental identification of a zero-field non-Abelian fractional Chern phase in MoTe₂](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000491/) (`has_checker: false`, `Needs experiment`).
**Submission scope:** Strictly a **partial result**. Whether twisted bilayer $\mathrm{MoTe}_2$ realizes a zero-field non-Abelian fractional quantum anomalous Hall phase at hole filling $\nu_h = 3/2$ remains **open** and requires new experiments (quantized $\sigma_{xy} = \frac{3}{2} e^2/h$ together with equilibrated half-integer thermal Hall conductance or non-Abelian fusion/braiding interferometry).

## Contents

- `proof.md` — Complete mathematical statements, derivations, and numerical tables for Theorems `T1`–`T5`.
- `log.md` — Chronological development log, Slurm runs, and all caught/fixed bugs.
- `scripts/prove_theorem_1.py` — Kitaev 16-fold way $\mathcal{C}_n \boxtimes U(1)_8$ Gauss–Milgram sums (80-dps Arb), exact super-modular transparent-fermion cancellation, Ising $F/R$ Yang–Baxter and hexagon proofs, spin-$K$ matrices (`U(1)_8`, `(3,3,1)`, `(1,1,3)`, `anti-(3,3,1)`, `anti-U(1)_8`, $n=+4$), and background-Chern shifts ($\nu_h = 3/2, 5/2$, GaAs $\nu=5/2$, TR-pair $\nu=3$ with both no-eq `5, 5, 7` and intra-valley-eq `5, 3, 1` $\kappa_0$ regimes).
- `scripts/prove_theorem_2.py` — Exact symbolic & 80-dps Arb two-mode thermal-equilibration ODE conductance $G_{\mathrm{tot}}(\xi)/\kappa_0$, RK4 cross-check, explicit Ising & K-matrix Fabry–Pérot visibilities (symmetric/unpolarized vs flavour-symmetry-broken per `arXiv:0912.4394v2`), and QPC tunneling scaling exponents / Fano factors.
- `scripts/prove_theorem_3.py` — Exact rational Coulomb Haldane pseudopotentials $V_m^{(n)}$ ($n=0,1,2$; SymPy + 80-dps Arb) and shell-converged plane-wave continuum-model diagonalization (`arXiv:2405.08386v5` and `arXiv:2403.19155v2` Table I) with FHS Chern numbers and parallel-transported Fubini–Study metric trace bounds.
- `scripts/prove_theorem_4.py` — Exact cyclic $(2,4)$-admissible Moore–Read torus root configurations (backtracking + DP for $N_s = 16\text{–}32$), Bernevig–Regnault momentum folding, and exact PES quasihole counts (`PES(24,3)=1952`, `PES(24,4)=9282`, `PES(28,3)=3192`, `PES(32,3)=4864`).
- `scripts/prove_theorem_5.py` — Exact CODATA 2018 SI thermal quantum $\kappa_0 T$, gap activation windows, 80-dps Gaussian hypothesis-testing thresholds ($\sigma_\kappa/\kappa_0 \le 0.10$ pairwise $5\sigma$, $\le 0.05$ midpoint $5\sigma$), and 11-state probe-set degeneracy resolution.
- `scripts/crosscheck.cpp` — Zero-dependency ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) independent cross-check across `T1`–`T5`.
- `scripts/audit_literature.py` — Dynamic primary-source audit (`12` `checked_by_calculation`, `5` programmatically flagged, `15` `manual_reading_only`; zero hardcoded `verified`/`confirmed`/`flagged` booleans).
- `scripts/check_all.py` & `verify.sh` — Refuses `-O`/`PYTHONOPTIMIZE!=0`, checks `PYC_COUNT=0`, `LEAK_HITS=0`, `manifest.json` SHA-256 integrity, live C++17 recompile/match, and `34` adversarial tamper tests.
- `scripts/build_manifest.py` & `manifest.json` — SHA-256 manifest (`pc-manifest/1`).
- `data/` — Machine-readable JSON artifacts (`results_t1.json`–`results_t5.json`, `audit_report.json`) and `crosscheck_out.txt`.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `check_output.txt` — Recorded output of `./verify.sh` (`24` manifest files, `34/34` tamper tests rejected).

## Key Results Summary

| Theorem / Gate | Verified Headline Result |
| :--- | :--- |
| `T1` (Classification) | `16/16` Kitaev theories, bare & product Gauss–Milgram err `< 1e-75`, super-modular cancellation `< 1e-75`, `8` spin-$K$ matrices (incl. $n=+4$), parity theorem $\kappa_{xy}/\kappa_0 \in \mathbb{Z}+\frac{1}{2} \iff$ odd $n$; helical $\nu=3$: `5, 5, 7` $\kappa_0$ (no eq; `7` for recon `Pf`) vs `5, 3, 1` $\kappa_0$ (intra-valley eq, inter-valley uncoupled) |
| `T2` (Edge & braiding) | Exact $G_{\mathrm{tot}}(\xi)/\kappa_0$; `aPf` requires $\xi \ge 16.5410$ ($\Delta G/\kappa_0 \le 0.05$) and mimics `PH-Pf` (`1.5`) at $\xi = 2.4328$; under equal weights ($p_1=p_2=\tfrac{1}{2}$), **all 5** Abelian competitors — incl. electron-inclusive `U(1)_8` ($n=0$, $(e,a_1)$ & $(m,a_1)$ in $K=\mathrm{diag}(8,1)$) — yield $\|\mathcal{V}_{\mathrm{odd}}\|=0$ like Ising; for `U(1)_8`, clean-edge $\Delta_1=1/16$ vs $\Delta_2=17/16$ selects $(e,a_1)$ ($\|\mathcal{V}\|=1$ fixed bulk, $\|q_1-q_2\|^N$ random bulk parity); asymmetric $p_1\neq p_2$ lifts fixed-bulk $\|\mathcal{V}_{\mathrm{odd}}\|=\|p_1-p_2\|>0$ |
| `T3` (Geometry & $V_m^{(n)}$) | Exact $V_1/V_3$: `8/5` (LLL), `120/91` (1LL, $V_2 > V_1$), `6664/5829` (2LL); Chen `1.8°` shell=4: $C=(-1,-1,-1)$, $T=(1.01382, 3.01818, 5.02745)$ (diff `0.00085` vs shell=3); Ahn `2.1°`: $C=(-1,-1,-1)$, $T=(1.02734, 3.09845, 5.62486)$, BW `2.3712 meV` (vs `~2.4 meV`) |
| `T4` (Pauli & PES) | Exact $(2,4)$-admissible torus GSD `= 6` (even $N_h$), `2` (odd $N_h$); `PES(24,3) = 1952` (exact match to `2405.08386v5`), `PES(24,4) = 9282`, `PES(28,3) = 3192`, `PES(32,3) = 4864` |
| `T5` (Identifiability) | $\kappa_0 \cdot 20\,\mathrm{mK} = 0.018929\,\mathrm{pW/K}$; $5\sigma$ pairwise $\sigma_\kappa/\kappa_0 \le 0.10$, midpoint $\le 0.05$; Banerjee 2018 drift `0.22` $\kappa_0$ = `44.0%` of `0.5` spacing; $\sigma_{xy}+e^*+$equal-wt FP leaves **8** states degenerate (`4` classes); RG-selected `U(1)_8` $(e,a_1)$ fixed-bulk separates only `U(1)_8` (`7` degenerate; random bulk parity collapses to `8`); asymmetric fixed-bulk FP separates 4 Ising vs 4 Abelian; eq. $\kappa_{xy}$ resolves `11/11` |
| ISO C++17 cross-check | `-std=c++17 -O2 -Wall -Wextra -Werror`: `T1=6.29e-15`, `T2=1.03e-13` (RK4 `1.54e-15`, YB `1.11e-16`), `T3=4.66e-15`, `T4=exact`, `T5=4.25e-09` (10-sig-fig JSON rounding) |
| Dynamic audit | `12` `checked_by_calculation` (`5` flagged: `AUD-04`, `AUD-05`, `AUD-06`, `AUD-08`, `AUD-09`; `AUD-12` matches `arXiv:0912.4394v2`), `15` `manual_reading_only` |
| Determinism | Double-run byte-identical across `results_t1..t5.json`, `audit_report.json`, and `crosscheck_out.txt` |

## Reproducing

Requires Python 3 (`sympy`, `python-flint`, `mpmath`, `numpy`), `g++` with C++17 support, and `bash`.

```bash
export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
export LC_ALL=C
./verify.sh
```

To regenerate all data files from scratch:

```bash
python3 scripts/prove_theorem_1.py
python3 scripts/prove_theorem_2.py
python3 scripts/prove_theorem_3.py
python3 scripts/prove_theorem_4.py
python3 scripts/prove_theorem_5.py
g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/crosscheck.cpp -o scripts/crosscheck
./scripts/crosscheck > data/crosscheck_out.txt
rm -f scripts/crosscheck
python3 scripts/audit_literature.py
python3 scripts/build_manifest.py
./verify.sh
```

## Licensing & Hygiene

- Code (`scripts/`, `verify.sh`): Apache-2.0.
- Text, proofs, data, and trace (`README.md`, `proof.md`, `log.md`, `data/`, `trace/`, `manifest.json`): CC BY 4.0.
- Zero third-party PDFs, LaTeX sources, or restricted datasets are redistributed. All primary sources were audited locally in private storage outside this repository; paywalled DOI `10.1038/s41563-026-02649-9` was inspected via Crossref metadata only (zero bypass).
