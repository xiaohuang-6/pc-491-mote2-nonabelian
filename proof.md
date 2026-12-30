# PC-491 — Theoretical & Experimental-Identification Analysis of a Zero-Field Non-Abelian Fractional Chern Phase in Twisted Bilayer $\mathrm{MoTe}_2$

**Status:** Partial result (`PC-491` / `PC-000491` remains **open**; `Needs experiment`).
**Scope:** Exact algebraic classification, thermal-equilibration / interferometry / shot-noise edge discriminators, microscopic continuum-model quantum geometry and exact Haldane pseudopotentials, exact $(2,4)$-admissible Moore–Read torus counting, experimental identifiability bounds, and dynamic primary-source literature audit.

---

## Theorem 1 — Kitaev 16-Fold Way Classification, Super-Modular Cancellation, Spin-$K$ Matrices, and Background-Chern Shifts

**Script:** `scripts/prove_theorem_1.py` · **Output:** `data/results_t1.json`

### 1.1 Modular product and super-modular fermionic sector

At half-filling of the second moiré Chern band ($C_2 = +1$, valence Hall conductance $\sigma_{xy}^{\mathrm{val}} = \frac{1}{2}\frac{e^2}{h}$), the 16 candidate pairing orders are constructed by coupling Kitaev's 16-fold way neutral sector $\mathcal{C}_n$ ($n \in \mathbb{Z}_{16}$, chiral central charge $c_{\mathcal{C}_n} = n/2 \pmod{8}$, total quantum dimension $\mathcal{D}_{\mathcal{C}_n} = 2$) to the Abelian charge sector $U(1)_8$ ($q \in \mathbb{Z}_8$, electric charge $Q = q/4$, conformal spin $h(a_q) = q^2/16$, $c_{U(1)_8} = +1$, $\mathcal{D}_{U(1)_8} = \sqrt{8}$).

- **Odd $n$ (8 non-Abelian theories):** $\mathcal{C}_n = \{\mathbb{1}, \psi, \sigma\}$ with $d = (1, 1, \sqrt{2})$ and $h = (0, \tfrac{1}{2}, \tfrac{n}{16})$.
- **Even $n$ (8 Abelian theories):** $\mathcal{C}_n = \{\mathbb{1}, \psi, e, m\}$ with $d = (1, 1, 1, 1)$, $h = (0, \tfrac{1}{2}, \tfrac{n}{16}, \tfrac{n}{16})$, and fusion $\mathbb{Z}_2 \times \mathbb{Z}_2$ ($n \equiv 0 \pmod{4}$) or $\mathbb{Z}_4$ ($n \equiv 2 \pmod{4}$).

At 80-dps `python-flint` Arb precision, we certify three exact identities for **all 16** values of $n \in \{0,\dots,15\}$:

1. **Bare Kitaev Gauss–Milgram sum:**
   $$\frac{1}{2} \sum_{a \in \mathcal{C}_n} d_a^2 e^{2\pi i h_a} = e^{2\pi i (n/2)/8} \qquad (\text{error} < 10^{-75}).$$
2. **Full modular product $\mathcal{C}_n \boxtimes U(1)_8$ ($\mathcal{D} = \sqrt{32} = 4\sqrt{2}$):**
   $$\frac{1}{\sqrt{32}} \sum_{a \in \mathcal{C}_n \boxtimes U(1)_8} d_a^2 e^{2\pi i h_a} = e^{2\pi i (1 + n/2)/8} \qquad (\text{error} < 10^{-75}),$$
   with $U(1)_8$ alone giving $\frac{1}{\sqrt{8}}\sum_{q=0}^7 e^{2\pi i q^2/16} = e^{2\pi i/8}$ to $< 10^{-75}$.
3. **Exact super-modular cancellation in the deconfined sector $\mathcal{S}_n$:** Identifying the physical electron as $f_{\mathrm{el}} = (\psi, a_4)$ ($h = \tfrac{1}{2} + 1 \equiv \tfrac{1}{2} \pmod{1}$, $Q = 1$), the sub-collection $\mathcal{S}_n = \{a : M_{a, f_{\mathrm{el}}} = +1\}$ has $\mathcal{D}^2 = 16$ (`12` objects for odd $n$, `16` objects for even $n$). Because $f_{\mathrm{el}}$ is a transparent fermion, pairing $a \leftrightarrow a \times f_{\mathrm{el}}$ forces
   $$\sum_{a \in \mathcal{S}_n} d_a^2 e^{2\pi i h_a} \equiv 0 \qquad (\text{error} < 10^{-75})$$
   identically for all $n$. Quotienting by $\{1, f_{\mathrm{el}}\}$ leaves `6` distinct quasiparticle classes (torus $\mathrm{GSD} = 6$ for even $N_h$, `2` for odd $N_h$) for odd $n$ and `8` classes (torus $\mathrm{GSD} = 8$) for even $n$.

### 1.2 Non-Abelian parity theorem and background-Chern shifts

For any half-filled Chern band with filled integer background Chern number $C_{\mathrm{bg}}$,
$$\frac{\kappa_{xy}}{\kappa_0} = c_- = C_{\mathrm{bg}} + 1 + \frac{n_{\mathrm{signed}}}{2} \quad (\text{mod } 8), \qquad \kappa_0 = \frac{\pi^2 k_B^2}{3 h}.$$
Hence $c_- \in \mathbb{Z} + \tfrac{1}{2}$ **if and only if** $n$ is odd (hosting non-Abelian Ising $\sigma$ anyons with $d_\sigma = \sqrt{2}$ and minimal charge $e^* = e/4$). Background conventions shift both $\sigma_{xy}$ and $\kappa_{xy}/\kappa_0$ by $+1$ per filled $C=1$ band:

| $n_{\mathrm{signed}}$ | Candidate order | Non-Abelian? | $h_{e/4} \pmod 1$ | GSD (even/odd $N_h$) | $c_{\mathrm{val}}$ | $\kappa_{xy}/\kappa_0$ ($\nu_h = 3/2$, $C_{\mathrm{bg}}=1$) | $\kappa_{xy}/\kappa_0$ ($\nu_h = 5/2$, $C_{\mathrm{bg}}=0$) | $\kappa_{xy}/\kappa_0$ (GaAs $\nu=5/2$, $C_{\mathrm{bg}}=2$) |
| ---: | :--- | :---: | :---: | :---: | ---: | ---: | ---: | ---: |
| $+1$ | Moore–Read Pfaffian (`Pf`) | Yes | $1/8$ | $6 / 2$ | $3/2$ | $5/2$ | $3/2$ | $7/2$ |
| $-1$ | PH-Pfaffian (`PH-Pf`) | Yes | $0$ | $6 / 2$ | $1/2$ | $3/2$ | $1/2$ | $5/2$ |
| $-3$ | anti-Pfaffian (`aPf`) | Yes | $7/8$ | $6 / 2$ | $-1/2$ | $1/2$ | $-1/2$ | $3/2$ |
| $+3$ | $\mathrm{SU}(2)_2$ / $f$-wave Pf | Yes | $1/4$ | $6 / 2$ | $5/2$ | $7/2$ | $5/2$ | $9/2$ |
| $0$ | $U(1)_8$ (strong pairing) | No | $1/16$ | $8 / 8$ | $1$ | $2$ | $1$ | $3$ |
| $+2$ | Halperin $(3,3,1)$ | No | $3/16$ | $8 / 8$ | $2$ | $3$ | $2$ | $4$ |
| $-2$ | Halperin $(1,1,3)$ / $\overline{U(1)_8}$ | No | $15/16$ | $8 / 8$ | $0$ | $1$ | $0$ | $2$ |
| $-4$ | anti-$(3,3,1)$ [$1+\overline{331}$] | No | $13/16$ | $8 / 8$ | $-1$ | $0$ | $-1$ | $1$ |
| $+4$ | $\mathbb{Z}_2$-dressed Abelian | No | $5/16$ | $8 / 8$ | $3$ | $4$ | $3$ | $5$ |

*Time-reversal helical caveat ($\nu = 3$, Kang et al. 2024):* A valley-symmetric pair $(\mathcal{C}_n \times U(1)_8)/\mathbb{Z}_2 \oplus \overline{(\mathcal{C}_n \times U(1)_8)/\mathbb{Z}_2}$ obeys $\sigma_{xy}^{\mathrm{net}} = 0$ and $\kappa_{xy}^{\mathrm{net}} = 0$ identically even when each valley is non-Abelian, while carrying helical electrical conductance $G = \tfrac{3}{2} e^2/h$ per edge. Because its two-terminal edge heat conductance depends sharply on the equilibration regime, we report **all three regimes** explicitly from the single-valley mode contents $(c_d, c_u)$ of Theorem 2 ($C_{\mathrm{bg}} = +1$ per valley):

| Helical $\nu = 3$ TR-paired state | Single-valley $(c_d, c_u)$ | **No equilibration** (all modes ballistic), $2(c_d + c_u)\kappa_0$ | **Intra-valley eq., inter-valley uncoupled**, $2\|c_d - c_u\|\kappa_0$ | Full inter-valley eq. ($L \to \infty$) |
| :--- | :---: | ---: | ---: | ---: |
| `Pf` $\oplus$ $\overline{\mathrm{Pf}}$ (unreconstructed) | $(5/2, 0)$ | **$5\,\kappa_0$** | **$5\,\kappa_0$** | $0$ |
| `Pf` $\oplus$ $\overline{\mathrm{Pf}}$ (reconstructed $+1/2$ pair) | $(3, 1/2)$ | **$7\,\kappa_0$** | **$5\,\kappa_0$** | $0$ |
| `PH-Pf` $\oplus$ $\overline{\mathrm{PH\text{-}Pf}}$ | $(2, 1/2)$ | **$5\,\kappa_0$** | **$3\,\kappa_0$** | $0$ |
| `aPf` $\oplus$ $\overline{\mathrm{aPf}}$ | $(2, 3/2)$ | **$7\,\kappa_0$** | **$1\,\kappa_0$** | $0$ |
| `(3,3,1)` $\oplus$ $\overline{(3,3,1)}$ | $(3, 0)$ | **$6\,\kappa_0$** | **$6\,\kappa_0$** | $0$ |

With **no equilibration at all**, every mode contributes, giving **`5, 5, and 7`** $\kappa_0$ for unreconstructed `Pf`, `PH-Pf`, and `aPf` (and `7` $\kappa_0$ for reconstructed `Pf`). The values **`5, 3, and 1`** $\kappa_0$ apply **only** when each valley is fully equilibrated internally while remaining decoupled from the opposite valley. When the two valleys equilibrate with each other too, $c_-^{\mathrm{net}} = 0$ drives the conductance algebraically to $0$ as $L \to \infty$ (per Theorem 2's equal-mode limit).

### 1.3 Exact Ising $F/R$ matrices and spin-$K$ matrices

For `Pf` ($n=1, \kappa_{\mathrm{FS}}=+1$), `PH-Pf` ($n=-1, \kappa_{\mathrm{FS}}=+1$), `aPf` ($n=-3, \kappa_{\mathrm{FS}}=-1$), and `SU(2)_2` ($n=3, \kappa_{\mathrm{FS}}=-1$), SymPy confirms exact unitarity of $F_{\sigma\sigma\sigma}^\sigma = \frac{\kappa_{\mathrm{FS}}}{\sqrt{2}}\begin{pmatrix}1&1\\1&-1\end{pmatrix}$, spin consistency $R^2 = e^{2\pi i(h_c - 2h_\sigma)}$, Yang–Baxter relation $R_{12} B_{23} R_{12} = B_{23} R_{12} B_{23}$, both hexagon identities (error $< 10^{-45}$), and the exact monodromy sign flip $(R_{\sigma\sigma}^\psi / R_{\sigma\sigma}^{\mathbb{1}})^2 = -1$.

All Abelian competitors with $|\det K| = 8$, $\sigma_{xy}^{\mathrm{val}} = t^\top K^{-1} t = 1/2$, $\mathrm{sig}(K) = 1 + n/2$, and spin-charge condition $t_i \equiv K_{ii} \pmod{2}$ are verified symbolically, including the rank-3 positive-definite representative for $n = +4$:
$$K_{n=+4} = \begin{pmatrix}2&0&1\\0&2&1\\1&1&3\end{pmatrix}, \quad t = (0,0,1)^\top, \quad \det K = 8, \quad \mathrm{sig}(K) = 3, \quad h_{e/4} = \frac{5}{16}.$$
*(Note on $n = 0$ electron inclusion: in the valence-band table, $K = [[8]], t = [2]$ represents only the bosonic charge-$2e$ sector and omits the physical electron $f_{\mathrm{el}}$, since $q = 4$ gives $Q = 1, h = 0$ rather than $h = 1/2$. Adding the filled $C_{\mathrm{bg}} = +1$ band at $\nu_h = 3/2$ gives $K = \mathrm{diag}(8, 1), t = (2, 1)^\top$ — or adding a trivial fermion pair at $C_{\mathrm{bg}} = 0$ gives $K = \mathrm{diag}(8, 1, -1), t = (2, 1, 1)^\top$ — restoring $f_{\mathrm{el}}$ and all `8` classes of $\mathcal{S}_0 / \{1, f_{\mathrm{el}}\}$, including both $Q = +e/4, h = 1/16$ anyons $(e, a_1)$ and $(m, a_1)$ analyzed in Section 2.2.)*

---

## Theorem 2 — Edge Thermal Equilibration Crossover, Fabry–Pérot Visibility Collapse, and QPC Shot-Noise Discriminators

**Script:** `scripts/prove_theorem_2.py` · **Output:** `data/results_t2.json`

### 2.1 Exact two-mode thermal equilibration conductance

For downstream central charge $c_d > 0$ and upstream central charge $c_u \ge 0$ exchanging heat at rate $\gamma$ along an edge of length $L$ (dimensionless coupling $\xi = \gamma L = L / \ell_0$), the heat-balance equations
$$c_d \frac{d u_d}{dx} = -\gamma (u_d - u_u), \qquad c_u \frac{d u_u}{dx} = -\gamma (u_d - u_u) \qquad (u_j = T_j^2)$$
conserve $c_d u_d - c_u u_u$ identically (SymPy residual `0`). With $u_d(0) = u_H$, $u_u(L) = u_C$ on the downstream arm and the swapped boundary problem on the upstream arm (computed with `simultaneous=True` in SymPy; verified against 400-step RK4 to $\le 1.673 \times 10^{-10}$), the exact total two-terminal conductance per floating-contact arm is
$$\frac{G_{\mathrm{tot}}(\xi)}{\kappa_0} = (c_d - c_u) + \frac{2 c_u (c_d - c_u)}{c_d e^{\beta L} - c_u}, \qquad \beta L = \xi \frac{c_d - c_u}{c_d c_u}.$$

It interpolates monotonically from the ballistic limit $c_d + c_u$ ($\xi \to 0$) to the quantized chiral limit $c_d - c_u$ ($\xi \to \infty$, for $c_d > c_u$), and reduces smoothly at $c_d = c_u$ to $\frac{2 c_d^2}{\xi + c_d}$ (algebraic $1/L$ decay).

| Candidate at $\nu_h = 3/2$ | $(c_d, c_u)$ | Ballistic ($\xi=0$) | Quantized ($\xi \to \infty$) | $\xi_{0.05}$ ($\Delta G/\kappa_0 = 0.05$) | $G/\kappa_0$ at $\xi = 2$ |
| :--- | :---: | :---: | :---: | ---: | ---: |
| `Pf` (unreconstructed) | $(5/2, 0)$ | $2.5$ | $2.5$ | $0.000$ | $2.5000$ |
| `Pf` (reconstructed $+1/2$ pair) | $(3, 1/2)$ | $3.5$ | $2.5$ | $1.694$ | $2.5299$ |
| `PH-Pf` | $(2, 1/2)$ | $2.5$ | $1.5$ | $1.816$ | $1.5378$ |
| `aPf` | $(2, 3/2)$ | $3.5$ | $0.5$ | **$16.541$** | $1.6617$ |
| Halperin $(1,1,3)$ / $\overline{U(1)_8}$ | $(2, 1)$ | $3.0$ | $1.0$ | $6.041$ | $1.4508$ |
| anti-$(3,3,1)$ | $(2, 2)$ | $4.0$ | $0.0$ | **$158.000$** | $2.0000$ |

**Critical diagnostic for short moiré edges:** Incomplete thermal equilibration drives `aPf` ($c_- = 1/2$) **upward** to mimic higher-central-charge candidates:
- `aPf` equals `Pf` ($2.5$) at $\xi = 0.7067$,
- `aPf` equals $U(1)_8$ ($2.0$) at $\xi = 1.3389$,
- `aPf` equals `PH-Pf` ($1.5$) at $\xi = 2.4328$,
- `aPf` equals $(1,1,3)$ ($1.0$) at $\xi = 4.8656$.

Reaching $\Delta G/\kappa_0 \le 0.05$ requires $\xi \ge 16.541$ for `aPf` ($9.1\times$ longer than `PH-Pf`'s $1.816$ and $9.8\times$ longer than reconstructed `Pf`'s $1.694$).

### 2.2 Fabry–Pérot even–odd visibility collapse (Ising vs all Abelian competitors, incl. electron-inclusive $U(1)_8$) and QPC exponents

We evaluate the lowest-order Fabry–Pérot interference visibility $|\mathcal{V}|$ explicitly in both SymPy and 80-dps `python-flint` Arb (never hardcoding `1`), following Stern, Rosenow, Ilan, and Halperin (`arXiv:0912.4394v2` / *Phys. Rev. B* 82, 085321 (2010), Sec. II Eqs. (1)–(2), p. 3, and Sec. III Eqs. (4)–(5), p. 4; note the arXiv preprint places $(3,3,1)$ in Sec. II Eqs. (1)–(2) and the general-$k$ formula in Sec. III Eqs. (4)–(5)). Throughout, predictions assume no coupling between localized bulk quasiparticles and chiral neutral edge modes (`arXiv:0912.4394v2`, Sec. I, p. 2).

- **Ising odd-$n$ candidates (`Pf`, `PH-Pf`, `aPf`, `SU(2)_2`):** When a probe $(\sigma, a_1)$ encircles $N_\sigma$ bulk $(\sigma, a_1)$ quasiparticles, exact monodromy gives unit visibility $|\mathcal{V}| = 1$ for even $N_\sigma$ (fusion-channel phases $\pi/2$ and $3\pi/2$ at $N_\sigma = 2$) and **exact collapse** $|\mathcal{V}| = 0$ for odd $N_\sigma$ from $e^{2\pi i(-2h_\sigma)} + e^{2\pi i(1/2 - 2h_\sigma)} = 0$ (Arb residual $< 10^{-75}$). Crucially, the equal weights $(1/2, 1/2)$ of the $\mathbb{1}$ and $\psi$ fusion channels are **topologically enforced** by $\sigma \times \sigma = \mathbb{1} + \psi$ ($d_{\mathbb{1}} = d_\psi = 1$) and are insensitive to local flavour-symmetry-breaking perturbations.
- **Four flavour-symmetric two-flavour Abelian $K$-matrix competitors — `(3,3,1)`, `(1,1,3)` ($\cong \mathrm{anti}\text{-}U(1)_8$), `anti-(3,3,1)`, and $n=+4$:** Each hosts **two** flavour-symmetric minimal $Q = +e/4$ quasiparticle classes $l_1, l_2$ with identical self-statistics $h_{e/4} = (n+1)/16 \pmod 1$ and identical clean-edge scaling dimensions (`3/16` for `(3,3,1)`, `(1,1,3)`, `anti-(3,3,1)`; `5/16` for $n=+4$). (Explicitly, $W = \begin{pmatrix}1&3\\0&-1\end{pmatrix} \in GL(2,\mathbb{Z})$ maps Halperin $(1,1,3)$ with $t=(1,1)^\top$ to $\mathrm{diag}(1,-8)$ with $t=(1,2)^\top$, establishing `Halperin (1,1,3)` $\cong$ `anti-U(1)_8`.) For bulk occupation vector $n = n_1 b_1 + n_2 b_2$ ($N_{\mathrm{qp}} = n_1 + n_2$), the phase difference satisfies
  $$\phi_1(n) - \phi_2(n) = 2\pi(l_1 - l_2)^\top K^{-1} n = \pm \pi(n_1 - n_2) \equiv \pi N_{\mathrm{qp}} \pmod{2\pi}.$$
- **Electron-inclusive strong-pairing `U(1)_8` ($n = 0$):** Crucially, $K = [[8]], t = [2]$ alone is only the bosonic charge-$2e$ factor ($q = 4$ has $Q = 1, h = 0$, a boson) and **omits the physical electron** $f_{\mathrm{el}} = (\psi, a_4)$. Directly inside Theorem 1's super-modular quotient $\mathcal{S}_0 / \{1, f_{\mathrm{el}}\} = (\mathcal{C}_0 \boxtimes U(1)_8)/\{1, (\psi, a_4)\}$ (`16` objects $\to$ **`8` classes**), there are **two distinct** $Q = +e/4$, $h = 1/16$ anyon classes:
  - $(e, a_1) \sim (m, a_5)$, and
  - $(m, a_1) \sim (e, a_5) = (e, a_1) \times (\psi, a_0)$,
  differing by the neutral Bogoliubov fermion $(\psi, a_0) \sim (1, a_4)$ ($Q = 0, h = 1/2$). Their mutual braiding differs by an exact minus sign:
  $$M_{(e,a_1),(e,a_1)} = M_{(m,a_1),(m,a_1)} = e^{i\pi/4}, \qquad M_{(e,a_1),(m,a_1)} = -e^{i\pi/4} = e^{5i\pi/4},$$
  so $\phi_1(n) - \phi_2(n) = -\pi(n_1 - n_2) \equiv \pi N_{\mathrm{qp}} \pmod{2\pi}$ and $N_{\mathrm{qp}} = 2$ yields the same $\{\pi/2, 3\pi/2\}$ phase pair. At $\nu_h = 3/2$ ($C_{\mathrm{bg}} = +1$), the filled integer band supplies $f_{\mathrm{el}}$ via $K = \mathrm{diag}(8, 1), t = (2, 1)^\top$ with $l_1 = (1, 0)^\top$ and $l_2 = (-3, 1)^\top$ (identically reproduced at $C_{\mathrm{bg}} = 0$ by $K = \mathrm{diag}(8, 1, -1), t = (2, 1, 1)^\top$ with $l_1 = (1, 0, 0)^\top, l_2 = (-3, 1, 0)^\top$).
- **Unified visibility formula across ALL 5 Abelian competitors (incl. electron-inclusive `U(1)_8`):** With interfering probe weights $(p_1, p_2)$ ($p_1 + p_2 = 1$, $\eta = p_1 - p_2$), fixed bulk $n$ gives
  $$|\mathcal{V}(n; p_1, p_2)| = \bigl|p_1 e^{i\phi_1(n)} + p_2 e^{i\phi_2(n)}\bigr| = \begin{cases} 1, & N_{\mathrm{qp}} \text{ even}, \\ |p_1 - p_2| = |\eta|, & N_{\mathrm{qp}} \text{ odd}. \end{cases}$$
  Under i.i.d. random bulk species probabilities $(q_1, q_2)$ ($q_1 + q_2 = 1$), the exact bulk-averaged visibility across $N_{\mathrm{qp}} = 0\text{–}4$ is
  $$|\langle \mathcal{V}_N \rangle| = \begin{cases} |q_1 - q_2|^N, & N \text{ even}, \\ |(p_1 - p_2)(q_1 - q_2)^N|, & N \text{ odd}. \end{cases}$$
  Thus:
  - **Equal-weight tunneling ($p_1 = p_2 = 1/2$):** **All five** Abelian states — `U(1)_8 (n=0)`, `(3,3,1)`, `(1,1,3)`, `anti-(3,3,1)`, and `n=+4` — collapse to **$|\mathcal{V}_{\mathrm{odd}}| = 0$** (matching Ising states!) with $|\mathcal{V}_{\mathrm{even}}| = 1$ and $\{\pi/2, 3\pi/2\}$ phases at $N_{\mathrm{qp}} = 2$.
  - **Single-species tunneling in `U(1)_8` ($p_1 = 1, p_2 = 0$, justification & random-bulk caveat):** Unlike the four flavour-symmetric states (equal clean-edge scaling dimensions `3/16` or `5/16`), on the minimal clean chiral edge $K = \mathrm{diag}(8, 1)$ of `U(1)_8` the two $Q = +e/4$ operators have **unequal** scaling dimensions $\Delta_{(e,a_1)} = 1/16$ ($G_{\mathrm{tun}} \propto T^{-7/4}$, unique minimal operator) versus $\Delta_{(m,a_1)} = 17/16$ ($G_{\mathrm{tun}} \propto T^{+9/4}$, strongly RG-irrelevant at low $T$). Thus low-$T$ tunneling naturally selects $(e, a_1)$ alone ($p_1 \to 1, p_2 \to 0$), giving $|\mathcal{V}| = 1$ for **fixed** bulk $n$ (and for fixed bulk fermion parity $q_1 = 1, q_2 = 0$, where strong pairing suppresses gapped $(\psi, a_0)$ fermions). **However**, if stray unpaired Bogoliubov fermions randomize the bulk type ($q_1 = q_2 = 1/2$), averaging over bulk types yields $|\langle \mathcal{V}_N \rangle| = |q_1 - q_2|^N = 0$ for **all** $N \ge 1$ (and $|q_1 - q_2|^N = 0.5^N$ at $q_1 = 3/4$: `0.5, 0.25, 0.125, 0.0625` for $N=1\text{–}4$).
  - **Asymmetric tunneling / flavour-symmetry breaking ($p_1 \neq p_2$):** For `(3,3,1)`, `(1,1,3)`, `anti-(3,3,1)` (upstream modes; $p_1 = p_2 = 1/2$ is the ideal-tunneling benchmark), and $n=+4$, lifting odd-$N_{\mathrm{qp}}$ cancellation requires **explicit flavour-symmetry breaking** ($p_1 \neq p_2$ at fixed bulk $n$, giving $|p_1 - p_2| > 0$, e.g. `0.5` at $p_1 = 3/4$ and `1.0` at $p_1 = 1$; plus $q_1 \neq q_2$ when bulk-averaged). Ising states remain locked at $0$.

| State | $Q=+e/4$ classes (origin) | Clean $\Delta_1, \Delta_2$ | Self / cross braid ($\times \pi$) | $\|\mathcal{V}_{\mathrm{odd}}\|$ (equal wt, $p_1=p_2=\tfrac{1}{2}$) | $\|\mathcal{V}_{\mathrm{odd}}\|$ (fixed bulk, $p_1=\tfrac{3}{4}$) | $\|\mathcal{V}_{\mathrm{odd}}\|$ (fixed bulk, $p_1=1$) | $\|\langle\mathcal{V}_1\rangle\|$ ($p_1=1, q_1=\tfrac{1}{2}$) | Equal weights topol. protected? |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Pf`, `PH-Pf`, `aPf`, `SU(2)_2` | Ising $\sigma$ ($\mathbb{1}, \psi$) | — | charge $1/4$ | **$0$** | **$0$** | **$0$** | **$0$** | **Yes** ($\sigma\times\sigma = \mathbb{1}+\psi$) |
| `U(1)_8` ($n=0$, incl. $f_{\mathrm{el}}$) | $2$: $(e,a_1), (m,a_1)$ | **$1/16, 17/16$** | $1/4$ / $5/4$ | **$0$** | **$1/2$** | **$1$** (RG dom.) | **$0$** | No (RG splits $\Delta$) |
| Halperin `(3,3,1)` ($n=+2$) | $2$ (flavour sym.) | $3/16, 3/16$ | $3/4$ / $7/4$ | **$0$** | **$1/2$** | **$1$** | **$0$** | No |
| Halperin `(1,1,3)` ($n=-2$) | $2$ (flavour sym.) | $3/16, 3/16$ | $7/4$ / $3/4$ | **$0$** | **$1/2$** | **$1$** | **$0$** | No |
| `anti-(3,3,1)` ($n=-4$, upstr.) | $2$ (flavour sym.) | $3/16, 3/16$ | $5/4$ / $1/4$ | **$0$** | **$1/2$** | **$1$** | **$0$** | No |
| $\mathbb{Z}_2$-dressed ($n=+4$) | $2$ (flavour sym.) | $5/16, 5/16$ | $5/4$ / $1/4$ | **$0$** | **$1/2$** | **$1$** | **$0$** | No |

*Explicit computation:* `scripts/prove_theorem_2.py` verifies $\mathcal{S}_0/\{1, f_{\mathrm{el}}\}$ directly and sweeps every bulk vector $(n_1, n_2)$ with $N_{\mathrm{qp}} = 0,1,2,3,4$ for **all 5** Abelian competitors in SymPy and 80-dps Arb (all residuals $< 10^{-75}$), cross-checked by direct matrix inversion in ISO C++17 (`scripts/crosscheck.cpp`).

- **QPC tunneling scaling dimensions & shot-noise Fano factor:** Evaluated via $\Delta = h_q + |h_n|$, $g = 2\Delta$, and $G_{\mathrm{tun}}(T) \propto T^{2g - 2}$ (using the disordered Kane–Fisher–Polchinski decoupled fixed point for non-chiral edges `PH-Pf`, `aPf`, `(1,1,3)`):
  - `Pf` / `PH-Pf`: $e^*/e = 1/4$, $\Delta = 1/8$, $G_{\mathrm{tun}} \propto T^{-3/2}$ (conformal spins $1/8$ vs $0$);
  - `aPf` / `SU(2)_2`: $e^*/e = 1/4$, $\Delta = 1/4$, $G_{\mathrm{tun}} \propto T^{-1}$ (spins $7/8$ vs $1/4$);
  - `U(1)_8`: $e^*/e = 1/4$, dominant $(e,a_1)$ has $\Delta = 1/16$, $G_{\mathrm{tun}} \propto T^{-7/4}$ (partner $(m,a_1)$ has $\Delta = 17/16$, $G_{\mathrm{tun}} \propto T^{+9/4}$, RG-irrelevant);
  - `(3,3,1)` / `(1,1,3)`: $e^*/e = 1/4$, $\Delta = 3/16$, $G_{\mathrm{tun}} \propto T^{-5/4}$;
  - Pair/boson tunneling: $e^*/e = 1/2$, $\Delta = 1/4$, $G_{\mathrm{tun}} \propto T^{-1}$;
  - Integer / AHC / CDW+$C{=}1$: $e^*/e = 1$, $\Delta = 1/2$, $G_{\mathrm{tun}} \propto T^{0}$.

---

## Theorem 3 — Exact Haldane Pseudopotentials and Microscopic Twisted Bilayer $\mathrm{MoTe}_2$ Quantum Geometry

**Script:** `scripts/prove_theorem_3.py` · **Output:** `data/results_t3.json`

### 3.1 Exact rational Coulomb Haldane pseudopotentials

SymPy integrates $V_m^{(n)} = \int_0^\infty dq\, [L_n(q^2/2)]^2 L_m(q^2) e^{-q^2}$ (in units of $e^2 / (4\pi\epsilon_0\epsilon\ell_B)$) exactly as rational multiples of $\sqrt{\pi}$, evaluated to 80 dps in Arb:

| LL index $n$ | $V_0/\sqrt{\pi}$ | $V_1/\sqrt{\pi}$ | $V_2/\sqrt{\pi}$ | $V_3/\sqrt{\pi}$ | $V_5/\sqrt{\pi}$ | $V_1/V_3$ (exact) | $V_1/V_3$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| $0$ (LLL) | $1/2$ | $1/4$ | $3/16$ | $5/32$ | $63/512$ | $8/5$ | $1.60000$ |
| $1$ (1LL) | $11/32$ | $15/64$ | $65/256$ | $91/512$ | $1073/8192$ | $120/91$ | $1.31868$ |
| $2$ (2LL) | $585/2048$ | $833/4096$ | $3451/16384$ | $5829/32768$ | $76735/524288$ | $6664/5829$ | $1.14325$ |

This confirms the iconic **1LL non-monotonicity** $V_2^{(1)} = 65/256 > V_1^{(1)} = 15/64$ and the monotonic softening $V_1/V_3: 1.600 \to 1.319 \to 1.143$ that favors Moore–Read pairing in the 1LL over the LLL composite Fermi liquid while weakening toward stripes/CDWs in the 2LL.

### 3.2 Bare continuum-model Chern triples and Fubini–Study trace

Using exact periodic-gauge plane-wave diagonalization ($12\times 12$ mBZ mesh, $a_0 = 3.52\,\text{\AA}$, $m^* = 0.62 m_e$, $K$-valley convention) with Fukui–Hatsugai–Suzuki (FHS) plaquettes and parallel-transported central finite differences for the Fubini–Study quantum geometric tensor, every band satisfies the pointwise Ozawa–Roy inequality $\mathrm{tr}\,g(\mathbf{k}) \ge |\Omega(\mathbf{k})|$ (minimum margin $> 0$ everywhere; reported in $\text{\AA}^2$ in JSON) and integrated bound $T_n = \frac{1}{2\pi}\int_{\mathrm{BZ}} \mathrm{tr}\,g_n(\mathbf{k})\,d^2k \ge |C_n|$:

| Model / $\theta$ | Shell ($2n_b$) | $(C_1, C_2, C_3)$ ($K$ valley) | $(T_1, T_2, T_3)$ vs LL $(1,3,5)$ | Band-2 BW (meV) | Gap $1\to 2$ / $2\to 3$ (meV) |
| :--- | :---: | :---: | :---: | ---: | :---: |
| Chen `2405.08386v5`, $1.8^\circ$ | $3$ ($74$) | $(-1, -1, -1)$ | $(1.01388,\; 3.01903,\; 5.03592)$ | $1.8816$ | $4.6678 / 1.7463$ |
| Chen `2405.08386v5`, $1.8^\circ$ | $4$ ($122$) | $(-1, -1, -1)$ | $(1.01382,\; 3.01818,\; 5.02745)$ | $1.8352$ | $4.6756 / 1.7709$ |
| Chen `2405.08386v5`, $2.1^\circ$ | $3$ ($74$) | $(-1, -1, -1)$ | $(1.03934,\; 3.13276,\; 5.59672)$ | $2.2633$ | $5.6541 / 3.1670$ |
| Chen `2405.08386v5`, $2.4^\circ$ | $3$ ($74$) | $(-1, -1, \mathbf{+3})$ | $(1.08388,\; 3.41461,\; 5.49163)$ | $3.0323$ | $5.9995 / 4.0903$ |
| Ahn `2403.19155v2` Table I, $2.1^\circ$ | $3$ ($74$) | $(-1, -1, -1)$ | $(1.02734,\; 3.09845,\; 5.62486)$ | **$2.3712$** | $5.9655 / 4.5027$ |

Shell convergence for Chen $1.8^\circ$ is $|\Delta T_2| = 0.00085$ (`0.028%`), and raw FHS Chern residuals shrink from $4.7\times 10^{-5}$ (`shell=3`) to $4.4\times 10^{-6}$ (`shell=4`). Notice: (i) $K$-valley Chern triple $(-1,-1,-1)$ is the exact time-reversal conjugate of Chen et al.'s $K'$-valley $(+1,+1,+1)$; (ii) at $\theta = 2.4^\circ$, band 3 undergoes a topological transition $C_3: -1 \to +3$; (iii) Ahn et al.'s bare band-2 bandwidth `2.3712 meV` matches their printed `~2.4 meV` within `1.2%`; and (iv) analytic moiré density $n_M = 2/(\sqrt{3} a_M^2)$ yields `1.2518e12 cm^-2` at $2.1^\circ$ (vs `1.26e12`) and `3.4765e12 cm^-2` at $3.5^\circ$ (vs `3.5e12`).

---

## Theorem 4 — Exact $(2,4)$-Admissible Moore–Read Torus Counting and PES Verification

**Script:** `scripts/prove_theorem_4.py` · **Output:** `data/results_t4.json`

By exact backtracking enumeration cross-checked against an $O(N_s N_p \cdot 8)$ cyclic transfer-matrix DP for all 9 torus clusters $N_s \in \{16, 18, 20, 22, 24, 26, 28, 30, 32\}$ at half-filling $N_h = N_s / 2$, the cyclic $(2,4)$-admissible generalized Pauli rule ($\le 2$ particles in any 4 consecutive orbitals modulo $N_s$) yields:

- **Even $N_h$ ($N_s = 16, 20, 24, 28, 32$):** Exact $\mathrm{GSD} = 6$ (root patterns `{0011..., 0110..., 1100..., 1001..., 0101..., 1010...}`), with Bernevig–Regnault folded sectors at $4\times 6$ ($N_s=24$) giving `2` states at $(0,0)$ and `4` states at $(2,0)$ — matching `arXiv:2405.08386v5` p. 4 verbatim.
- **Odd $N_h$ ($N_s = 18, 22, 26, 30$):** Exact $\mathrm{GSD} = 2$ (root patterns `{0101..., 1010...}`), matching `arXiv:2403.19155v2` Fig. 2(b) (`N = 30`, `2 states`).
- **Exact PES / quasihole state counting:**
  - $N_s = 24, N_A = 3$: $\binom{24}{3} - 3\cdot 24 = 2024 - 72 = \mathbf{1952}$, matching `arXiv:2405.08386v5` p. 4 (`1952`) to the exact integer;
  - $N_s = 24, N_A = 4$: **`9282`** (of `10626`);
  - $N_s = 28, N_A = 3$: **`3192`** (of `3276`);
  - $N_s = 32, N_A = 3$: **`4864`** (of `4960`).

Contrast against competitors: Abelian `(3,3,1)`, `(1,1,3)`, and $U(1)_8$ have $\mathrm{GSD} = 8$ for both parities; striped/checkerboard CDW has $\mathrm{GSD} = 2$ with flux period $1\Phi_0$ and $C_{\mathrm{band}\,2} = 0$; $C=1$ anomalous Hall crystal has $\sigma_{xy} = 2 e^2/h$.

---

## Theorem 5 — Experimental Identifiability Bounds and Statistical Separation Power

**Script:** `scripts/prove_theorem_5.py` · **Output:** `data/results_t5.json`

Using exact CODATA 2018 SI definitions ($k_B = 1.380649\times 10^{-23}\,\mathrm{J/K}$, $h = 6.62607015\times 10^{-34}\,\mathrm{J\,s}$, $e = 1.602176634\times 10^{-19}\,\mathrm{C}$) at 80-dps Arb precision:
- $\kappa_0 = \frac{\pi^2 k_B^2}{3h} = 9.464311516387\times 10^{-13}\,\mathrm{W/K^2}$ ($\kappa_0 T = 0.018929\,\mathrm{pW/K}$ at $20\,\mathrm{mK}$, $0.094643\,\mathrm{pW/K}$ at $100\,\mathrm{mK}$);
- $e^2/h = 3.874045864932\times 10^{-5}\,\mathrm{S}$, $h/e^2 = 25812.807459\,\Omega$, Lorenz number $L_0 = 2.443004509074\times 10^{-8}\,\mathrm{V^2/K^2}$.

Published numerical many-body gaps give $\Delta/k_B = 10.10\,\mathrm{K}$ (`0.87 meV`, $\epsilon=1$, Chen et al.), $2.90\,\mathrm{K}$ (`0.25 meV`, $\epsilon=2$), $2.02\,\mathrm{K}$ (naive $1/\epsilon$ scaled to hBN $\epsilon=5$), $4.76\,\mathrm{K}$ (`0.41 meV`, $2.00^\circ$, $\epsilon=5$, Wang et al.), and $1.28\,\mathrm{K}$ (`0.11 meV`, $2.14^\circ$, $\epsilon=5$).

Because adjacent Kitaev 16-fold-way candidates are separated by $\Delta c_- = 1/2$, Gaussian hypothesis testing (`mpmath` 80-dps `erfc`) gives:
- **$3\sigma$ pairwise** ($\Delta c/\sigma \ge 3$): $\sigma_\kappa / \kappa_0 \le 0.1667$;
- **$5\sigma$ pairwise** ($\Delta c/\sigma \ge 5$): $\sigma_\kappa / \kappa_0 \le \mathbf{0.1000}$ (interior 2-neighbor misclassification probability $1.242\times 10^{-2}$);
- **$5\sigma$ to midpoint** ($0.25/\sigma \ge 5$): $\sigma_\kappa / \kappa_0 \le \mathbf{0.0500}$ (interior misclassification $5.733\times 10^{-7}$).

For perspective, in Banerjee et al. (`arXiv:1710.00492v1`, GaAs $\nu=5/2$), cooling from $18\,\mathrm{mK}$ ($2.54\kappa_0$) to $12\,\mathrm{mK}$ ($2.76\kappa_0$) produced a $+0.22\kappa_0$ upward drift — **`44.0%`** of the $0.5\kappa_0$ spacing between adjacent candidates — confirming that thermal-equilibration control ($\xi \gg 16$ for `aPf`) is as critical as statistical noise.

**Probe-set degeneracy resolution across 11 states ($\nu_h=3/2$ + CDW + AHC + TR-pair $\nu=3$):**

- `sigma_xy` alone: **4** equivalence classes (all 8 half-filled topological orders degenerate).
- `sigma_xy + e*/e`: still **4** classes (all 8 have $e^* = e/4$).
- `sigma_xy + e*/e + Fabry-Perot` (**equal-weight tunneling** $p_1 = p_2 = 1/2$ across **all** Abelian states incl. electron-inclusive `U(1)_8 (n=0)` with both $(e, a_1)$ and $(m, a_1)$): **4** classes — **zero** gain over `sigma_xy + e*/e`! **All 8** $\nu_h = 3/2$ topological orders (`{Pf, PH-Pf, aPf, SU(2)_2, U(1)_8, (3,3,1), (1,1,3), anti-(3,3,1)}`, plus $n=+4$ outside this 11-state subset) remain degenerate. Hence equal-weight Fabry–Pérot odd-$N_{\mathrm{qp}}$ vanishing **does not** exclude any Abelian competitor or certify non-Abelian $\sigma$ fusion.
- `sigma_xy + e*/e + Fabry-Perot` (**RG-dominant `U(1)_8` single-species $(e,a_1)$ tunneling** $p_1 = 1, p_2 = 0$ [from $\Delta_1 = 1/16$ vs $\Delta_2 = 17/16$ on $K=\mathrm{diag}(8,1)$] at **fixed** bulk $n$, with symmetric unpolarized $p_1 = p_2 = 1/2$ for `(3,3,1)`, `(1,1,3)`, `anti-(3,3,1)`): **5** classes, separating only `U(1)_8 (n=0)` and leaving **7 states degenerate**. *(If stray unpaired fermions randomize `U(1)_8` bulk parity with $q_1 = q_2 = 1/2$, $|\langle\mathcal{V}_N\rangle| = |q_1 - q_2|^N = 0$ for all $N \ge 1$, collapsing back to **4** classes and **8** degenerate states.)*
- `sigma_xy + e*/e + Fabry-Perot` (**asymmetric tunneling** $p_1 \neq p_2$ at fixed bulk $n$, assuming no bulk-neutral-mode coupling per `arXiv:0912.4394v2` Sec. I p. 2 — explicit flavour-symmetry breaking for `(3,3,1)`, `(1,1,3)`, `anti-(3,3,1)`, $n=+4$, and RG dominance or unequal weights for `U(1)_8`): **5** classes, separating the 4 Ising states ($|\mathcal{V}_{\mathrm{odd}}| = 0$ topologically protected) from all 4 Abelian states ($|\mathcal{V}_{\mathrm{odd}}| = |p_1 - p_2| > 0$ at fixed bulk; $|(p_1 - p_2)(q_1 - q_2)^N|$ under random i.i.d. bulk types), though still **not** unique within either parity.
- `sigma_xy + e*/e + equilibrated kappa_xy` ($\sigma_\kappa \le 0.05\kappa_0$, $\xi \ge 16.541$ for `aPf`): **11/11 uniquely resolved** in every regime; adding asymmetric fixed-bulk Fabry–Pérot provides an independent braiding certification of non-Abelian $\sigma$ fusion.

---

## Dynamic Primary-Source Audit & Cross-Check

- **Dynamic primary-source audit (`scripts/audit_literature.py`, `data/audit_report.json`):** Zero hardcoded `verified`, `confirmed`, or `flagged` booleans. Strictly split into **`12` `checked_by_calculation`** entries (**`5` programmatically flagged**) and **`15` `manual_reading_only`** entries:
  - **`AUD-04` (flagged — filling/background convention):** Half-filled second band carries $\sigma_{xy} = \tfrac{3}{2} e^2/h$ and $\kappa_{xy}^{\mathrm{Pf}}/\kappa_0 = 5/2$ at $\nu_h = 3/2$ (`arXiv:2405.08386v5`, `C_bg = +1`) vs $\sigma_{xy} = \tfrac{1}{2} e^2/h$ and $\kappa_{xy}^{\mathrm{Pf}}/\kappa_0 = 3/2$ at $\nu_h = 5/2$ (`arXiv:2404.05697v2`, `arXiv:2601.13169v2`, `C_bg = 0`).
  - **`AUD-05` (flagged — Table I vs prose):** In `arXiv:2404.05697v2` Table I ($\theta = 2.00^\circ$), HF reduces $\Delta\Omega$ by `37.3%` (`0.51 -> 0.32`) and $\Delta\mathrm{tr}(g)$ by `59.7%` (`0.67 -> 0.27`), vs prose `"approximately 50%"` (mean `48.5%`).
  - **`AUD-06` (flagged — band-4 trace excess):** `arXiv:2404.05697v2` Wannier $\chi_n = [1.04, 3.09, 5.11, 7.53]$ deviates from exact $2n+1$ by `[+0.04, +0.09, +0.11, +0.53]` (band 4 exceeds `7` by `7.57%`).
  - **`AUD-08` (flagged — twist-angle & probe mismatch):** `arXiv:2502.21153v1` (*Nature* 641, 1149) probes hidden optical melting dynamics at $\nu = -3/2, -5/2$ in $\theta = 3.7^\circ$ and $3.1^\circ$ devices (`+1.1` to `+1.7 deg` above the `~2 deg` non-Abelian theory window), not quantized Hall or thermal Hall transport.
  - **`AUD-09` (flagged — thermal equilibration drift):** `arXiv:1710.00492v1` (Banerjee et al., *Nature* 559, 205) rises from `2.54-2.56` (`18 mK`) to `2.64` (`15 mK`) to `2.76` (`12 mK`) $\kappa_0$ — a `+0.22` $\kappa_0$ drift equal to **`44.0%`** of the `0.5` $\kappa_0$ spacing between adjacent Kitaev states.
  - Unflagged checks match `0.87/0.25 = 3.48x > 3x` (`AUD-01`, noting $\epsilon=1,2$ vs hBN $\epsilon\sim 4\text{–}5$), exact `PES(24,3)=1952` (`AUD-02`), Chen $1.8^\circ$ bare $T_2 = 3.01818$ vs `~3.2` and $K$-valley $(-1,-1,-1)$ (`AUD-03`, noting prose typo `"Fig. 1(a1,b1)"`), moiré density `1.2518`/`3.4765e12 cm^-2` (`AUD-07`), `GSD(24)=6, GSD(30)=2` (`AUD-10`), Ahn $2.1^\circ$ bare $T_2 = 3.09845$ vs SCHF `3.04` (`AUD-11`), and Stern–Rosenow–Ilan–Halperin (`arXiv:0912.4394v2` / *Phys. Rev. B* 82, 085321 (2010), Sec. II Eqs. (1)–(2) p. 3 & Sec. III Eqs. (4)–(5) p. 4) symmetric two-flavour Abelian odd-$N_{\mathrm{qp}}$ visibility collapse `0` vs symmetry-broken `|p_1 - p_2|`, plus electron-inclusive `U(1)_8 (n=0)` (`AUD-12`, `5/5` Abelian competitors verified).
- **Independent zero-dependency ISO C++17 cross-check (`scripts/crosscheck.cpp`, `data/crosscheck_out.txt`):** Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror` (`0` warnings): `T1_MAX_ERR = 6.286e-15`, helical $\nu=3$ no-eq `5, 7, 5, 7, 6` vs intra-valley-eq `5, 5, 3, 1, 6`, `T2_APF_XI_005 = 16.5410421916299`, `T2_APF_MIMIC_PHPF = 2.43279064864899`, `T2_RK4_ERR = 1.544e-15`, `T2_YB_ERR = 1.110e-16`, direct K-matrix-inverted FP across all `5` Abelian competitors (incl. electron-inclusive `U(1)_8` `diag(8,1)` and `diag(8,1,-1)`): `T2_FP_ABEL_2FLAV_ODD_MAX_ERR = 1.335e-15`, `EVEN_MAX_ERR = 0`, `POL075_ODD_MAX_ERR = 5.551e-17`, `U18_ELECTRON_ODD_SYM = 7.850e-17`, `DIAG81M1_BRAID_ERR = 0`, `BRAID_SIGN_RATIO_ERR = 1.570e-16`, `U18_SINGLE_IID_Q050_MAX = 7.850e-17`, `Q075_MAX_ERR = 0`, `T3_V0_LLL = 0.886226925452758`, `T3_V1_OVER_V3 = 1.6 / 1.31868131868132 / 1.14324927088694`, `T3_NM_2P1 = 1.25178213030165`, `T4` exact (`6, 6, 2, 6, 1952, 9282, 3192, 4864`), `T5_KAPPA0_20MK_PWK = 0.0189286230327733`, `T5_GAP_087_K = 10.0959307657486`, `T5_PMIS_010 = 6.20967e-3`, `T5_PMIS_005 = 2.86652e-7`.
- **Determinism & integrity:** Original run Slurm job `64117840` (packed on `64118132`, `RC=0`, `ELAPSED=28s`); Revision 1 recompute Slurm job `64168579` (packed on `64168591`, `RC=0`) passed `DOUBLE_RUN_BYTE_IDENTICAL=PASS`; Revision 2 recompute Slurm job `64184453` (packed on `dbgPackG` `64186634`) passed T1–T5, zero-warning C++17, `audit_literature.py` (`12` calc, `5` flagged, `15` manual), and `DOUBLE_RUN_BYTE_IDENTICAL=PASS` across all 7 outputs (redirect-to-temp fix applied for `check_output.txt` manifest verification and `34/34` tamper tests recorded in `check_output.txt`).
