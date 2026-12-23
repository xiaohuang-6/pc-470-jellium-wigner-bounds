# PC-000470: Certified Energy Bounds, Harmonic Phonon Spectrum, Jastrow/Finite-Size Analysis, and Forensic Audit of Dilute 3D Jellium VMC/FN-DMC

> **Status: partial result.** `PC-470` (`PC-000470`, *Crystallization density and magnetic phases of dilute three-dimensional jellium*) remains **open**. Neither the four self-contained theorems below nor the 8 archived `solve.cpp` VMC/FN-DMC shards resolve the quantitative discrepancy between Holzmann & Moroni (2020) ($r_s = 113(2)$) and Azadi & Drummond (2022) ($r_s = 86.6(7)$) — now directly addressed by the concurrent neural-quantum-state preprint of Pescia, Azadi, Geier, Zaklama, Li & Fu (`arXiv:2612.26837`, posted 2026-12-16, reporting $r_s^* = 100 \pm 2$ VMC / $101 \pm 2$ fixed-phase DMC; see §6) — nor do they resolve the thermodynamic-limit crystal spin ordering.

### Scope: Newly Derived Elements vs. Classical Reproductions / Certifications

To separate original contributions from self-contained certifications of established results:

| Component | Classification | Scope & Limitations |
| --- | --- | --- |
| **Theorem 1C(2)** — disjoint muffin-tin BCC orbital crossover & all-$r_s \ge 21.801250$ proof | **Newly derived** | Specific compactly supported trial orbital $\phi(r) = \mathcal{N}(R_0^2 - r^2)e^{-\gamma r^2}\mathbf{1}_{r<R_0}$ ($R_0 = R_{\mathrm{NN}}/2$, $\gamma = \max(0, \frac{1}{2r_s^{3/2}} - \frac{1}{R_0^2})$) beats $e_{\mathrm{HF}}(r_s,1)$ for all $r_s \ge 21.801250$ (crossover `[21.801249, 21.801250]`). Note: at $r_s = 100$, the resulting zero-MC bracket `[-9000.001, -7436.264]` $\mu\mathrm{Ha/e}$ has width **`1563.7` $\mu\mathrm{Ha/e}$**, and the MT upper bound lies **`+244.6` $\mu\mathrm{Ha/e}$ above** Pescia et al.'s DMC crystal energy (`+240.6` $\mu\mathrm{Ha/e}$ above AZ22 SJ AFM, `+257.2` $\mu\mathrm{Ha/e}$ above HM20 BF4 fluid). |
| **Section 5** — forensic audit of `solve.cpp` + 8 shards (96 rows) | **Newly derived** | Complete quantitative audit documenting optimization-edge hits, $r_s=90\to 95$ discontinuity, $\tau$-slope inversion/under-blocking, confounded `AFM - FM` range, Ewald truncation error, Gaussian boundary leakage, and HM20/AZ22 gaps. |
| **Theorem 1A** — Onsager / Lieb–Narnhofer lower bound $-9/(10 r_s)$ | Classical reproduction / certification | Self-contained `sympy` proof of Lieb & Narnhofer (1975) with explicit ball–ball deficit factorization. |
| **Theorem 1B** — 18-digit SC/BCC/FCC Madelung constants | Classical certification | Fuchs (1935) / Drummond et al. (2004) constants re-certified in 80-dps `arb` with rigorous shell+outer Ewald tail bounds. |
| **Theorem 1C(1)** — 3D HF 1st-order & Bloch transitions | Classical reproduction | Standard Dirac exchange transitions ($r_s^{\mathrm{HF,1st}} = 5.45021869 < r_s^{\mathrm{Bloch}} = 6.02921359$) verified in `sympy`. |
| **Theorem 2** — BCC harmonic phonons, Kohn sum rule & Lindemann ratios | Classical reproduction | Coldwell-Horsfall & Maradudin (1960) / Carr (1961) spectrum and Jensen Einstein bound, plus single-site Gaussian exponent comparison against `solve.cpp` and AZ22. |
| **Theorem 3** — Kato cusps, quintic Yukawa regularity & RPA tail | Classical results applied to `solve.cpp` | Kato (1957) cusps and Gaskell/Chiesa et al. (2006) RPA plasmon tail combined with `sympy` verification of `solve.cpp`'s specific $C^2 \setminus C^3$ quintic Yukawa cutoff. |
| **Theorem 4** — $\Delta T_0$, Chiesa $\omega_p/(2N)$, crystal $\Delta T_{\mathrm{CM}}$ | Classical formulas applied to shard cells | Standard finite-size corrections (Chiesa et al. 2006; Drummond et al. 2008; Azadi & Drummond 2022) certified on the 4 shard geometries and applied to `FU54`/`FU114` at $r_s = 70$. |

## Notation and Physical Hamiltonian

We work in Hartree atomic units ($\hbar = m_e = e = 4\pi\varepsilon_0 = 1$, $1\ \mathrm{Ha} = 2\ \mathrm{Ry}$). Three-dimensional spin-$1/2$ jellium at mean density $\rho = 3/(4\pi r_s^3)$ and spin polarization $\zeta = (N_\uparrow - N_\downarrow)/N \in [0,1]$ is governed by
$$H_N = -\frac{1}{2}\sum_{i=1}^N \nabla_i^2 + V_{\mathrm{Coul}}(x_1,\dots,x_N;\rho),$$
where, in a finite periodic box $\Lambda$ of volume $|\Lambda| = N/\rho$ (or the thermodynamic limit $N \to \infty$ at fixed $\rho$),
$$V_{\mathrm{Coul}}(x_1,\dots,x_N;\rho) = \frac{1}{2}\sum_{i\neq j} v_\Lambda(x_i - x_j) + \frac{N}{2}\xi_\Lambda,$$
with $-\nabla^2 v_\Lambda(y) = 4\pi(\delta_\Lambda(y) - |\Lambda|^{-1})$, $\int_\Lambda v_\Lambda = 0$, and Madelung self-interaction $\xi_\Lambda = \lim_{y\to 0}(v_\Lambda(y) - |y|^{-1})$. In the open-space formulation (finite neutral box of volume $|\Lambda|$ containing a uniform background of density $\rho$),
$$V_{\mathrm{Coul}}(x_1,\dots,x_N;\rho) = \sum_{1\le i < j \le N} \frac{1}{|x_i - x_j|} - \sum_{i=1}^N \int_\Lambda \frac{\rho}{|x_i - y|}\,dy + \frac{1}{2}\iint_{\Lambda\times\Lambda} \frac{\rho^2}{|x - y|}\,dx\,dy.$$
Let $e_0(r_s, \zeta)$ denote the thermodynamic-limit ground-state energy per electron (Ha/e) at polarization $\zeta$ (proved to exist by Lieb & Narnhofer 1975; equivalence to the uniform electron gas established by Lewin, Lieb & Seiringer 2018).

All interval brackets `[lo, hi]` below are certified outward-rounded bounds (`lo <= x <= hi`) computed at 80 decimal digits of precision using `python-flint` `arb`, alongside exact symbolic checks in `sympy` and numerical verification in `numpy`. All proofs and diagnostics are reproduced deterministically by `PYTHONDONTWRITEBYTECODE=1 sh verify.sh` (zero network calls, zero C++ compilation required).

---

## 1. Theorem 1 — Universal Lower Bound, Certified Lattice Madelung Constants, and Zero-MC Ground-State Energy Bracket

### Theorem 1A (Self-Contained Onsager / Lieb–Narnhofer Universal Lower Bound)

For every $N \ge 1$, every configuration $\{x_i\}_{i=1}^N \subset \mathbb{R}^3$, every measurable bounded background $\Lambda$ ($|\Lambda| < \infty$) of constant density $\rho = 3/(4\pi r_s^3)$, and every spin polarization $\zeta \in [0, 1]$,
$$V_{\mathrm{Coul}}(x_1,\dots,x_N;\rho) \ge -\frac{9}{10 r_s}\, N, \qquad \text{hence} \qquad e_0(r_s, \zeta) \ge -\frac{9}{10 r_s}\ \mathrm{Ha/e}.$$
*(Remark on boundary conditions: the open-space bound below holds uniformly for every finite $|\Lambda| < \infty$ and carries over to the thermodynamic limit $N \to \infty$ at fixed $\rho = N/|\Lambda|$; Lieb & Narnhofer 1975 prove that the thermodynamic-limit energy per electron $e_0(r_s, \zeta)$ exists and agrees across standard boundary conditions, and Lewin, Lieb & Seiringer 2018 extend equivalence to the periodic/uniform-electron-gas formulation.)*

**Proof.** Fix a smearing radius $a > 0$ and replace each point charge $\delta_{x_i}$ by the uniform unit-charge ball $\sigma_i(y) = \frac{3}{4\pi a^3}\mathbf{1}_{B(x_i, a)}(y)$. Denote the Coulomb bilinear form by $D(f, g) = \frac{1}{2}\iint \frac{f(x)g(y)}{|x-y|}\,dx\,dy$ and the Newtonian potential of $\sigma_i$ by $W_i(y) = \int \frac{\sigma_i(z)}{|y-z|}\,dz$. By Newton's shell theorem, $U_i(y) := |y-x_i|^{-1} - W_i(y)$ satisfies
$$U_i(y) = \begin{cases} \dfrac{1}{|y-x_i|} - \dfrac{3}{2a} + \dfrac{|y-x_i|^2}{2a^3}, & |y-x_i| < a, \\[6pt] 0, & |y-x_i| \ge a. \end{cases}$$
Since the Coulomb kernel has positive Fourier transform $4\pi/k^2 > 0$, $D(\mu, \mu) \ge 0$ for $\mu = \sum_{i=1}^N \sigma_i - \rho\mathbf{1}_\Lambda$. Expanding $D(\mu, \mu)$ and subtracting from $V_{\mathrm{Coul}}$ gives the exact identity
$$V_{\mathrm{Coul}} - D(\mu, \mu) = \sum_{1 \le i < j \le N} \!\left(\frac{1}{|x_i - x_j|} - 2 D(\sigma_i, \sigma_j)\right) - \sum_{i=1}^N \int_\Lambda \rho\, U_i(y)\,dy - \sum_{i=1}^N D(\sigma_i, \sigma_i).$$
We evaluate each term explicitly (verified symbolically by `verify.py:verify_theorem_1a_onsager`):

1. **Pairwise ball–ball remainder.** Let $R = |x_i - x_j|$ and $s = R/a$. For $R \ge 2a$, the balls are disjoint and Newton's shell theorem gives $2D(\sigma_i, \sigma_j) = 1/R$ identically. For $0 < s < 2$, radial shell integration of $W_i$ over $B(x_j, a)$ yields the exact polynomial
   $$W_{aa}(R) := 2D(\sigma_i, \sigma_j) = \frac{1}{a}\!\left(\frac{6}{5} - \frac{s^2}{2} + \frac{3s^3}{16} - \frac{s^5}{160}\right),$$
   which joins $1/R$ with $C^1$ continuity at $s = 2$ ($W_{aa}(2a) = 1/(2a)$, $W'_{aa}(2a) = -1/(4a^2)$) and satisfies $W_{aa}(0) = 6/(5a) = 2D(\sigma_i, \sigma_i)$. Its deficit below $1/R$ factors exactly as
   $$\frac{1}{R} - W_{aa}(R) = \frac{(s - 2)^4 (s^2 + 8s + 10)}{160\, a\, s} > 0 \qquad \forall\, s \in (0, 2).$$
   Thus every pairwise term is strictly nonnegative (and vanishes for $R \ge 2a$). (SymPy also confirms $W_{aa}(R)$ directly against the piecewise radial convolution integral at $s = 1/2, 1, 3/2$.)
2. **Background–defect term.** Since $U_i \ge 0$ everywhere and $\mathbf{1}_\Lambda \le 1$,
   $$\int_\Lambda \rho\, U_i(y)\,dy \le \int_{\mathbb{R}^3} \rho\, U_i(y)\,dy = \frac{3}{r_s^3}\int_0^a u^2\!\left(\frac{1}{u} - \frac{3}{2a} + \frac{u^2}{2a^3}\right)du = \frac{3 a^2}{10 r_s^3}.$$
3. **Ball self-energy.** $D(\sigma_i, \sigma_i) = \frac{1}{2} W_{aa}(0) = \frac{3}{5a}$.

Dropping $D(\mu, \mu) \ge 0$ and the nonnegative pairwise remainders gives $V_{\mathrm{Coul}}/N \ge -\left(\frac{3}{5a} + \frac{3a^2}{10 r_s^3}\right)$ for all $a > 0$. Setting the first derivative with respect to $a$ to zero yields the unique global minimum $a = r_s$ (second derivative $\frac{9}{5 r_s^3} > 0$), giving $V_{\mathrm{Coul}}/N \ge -\frac{9}{10 r_s}$. Since the kinetic energy operator $-\frac{1}{2}\sum_i \nabla_i^2 \ge 0$, the ground-state energy per electron satisfies $e_0(r_s, \zeta) \ge -\frac{9}{10 r_s}$ for all $r_s > 0$ and $\zeta \in [0,1]$. $\square$

*Note on tightness.* At $r_s = 100$, the Lieb–Narnhofer floor is $-9.0000\ \mathrm{mHa/e}$, only $40.7\ \mu\mathrm{Ha/e}$ below the BCC static Madelung energy ($-8.9593\ \mathrm{mHa/e}$).

### Theorem 1B (Certified Lattice Madelung Constants with Rigorous Tail Bounds)

For any simple Bravais cubic lattice ($\mathrm{SC}$, $\mathrm{BCC}$, $\mathrm{FCC}$) with primitive cell volume $\Omega = \frac{4\pi}{3} r_s^3$, reciprocal lattice volume $\Omega^* = (2\pi)^3/\Omega$, and Ewald splitting parameter $\eta > 0$, the classical static Coulomb energy per electron is $e_M = \alpha_M / r_s$ (Ha/e), where (setting $r_s = 1$)
$$\alpha_M = \frac{1}{2}\left[\sum_{\mathbf{R}\neq 0} \frac{\mathrm{erfc}(\eta R)}{R} + \frac{4\pi}{\Omega}\sum_{\mathbf{G}\neq 0} \frac{e^{-G^2/(4\eta^2)}}{G^2} - \frac{2\eta}{\sqrt{\pi}} - \frac{\pi}{\eta^2 \Omega}\right].$$
Truncating to spheres $|\mathbf{R}| \le R_c$ and $|\mathbf{G}| \le G_c$ omits strictly positive tails. Let $\delta_r$ (resp. $\delta_g$) upper-bound the covering radius of a fundamental cell $C(\mathbf{v})$ centered at $\mathbf{v}$ of the real (resp. reciprocal) lattice: for SC, the exact centered-cube Wigner–Seitz cell $[-a/2,a/2]^3$ gives $\delta_r = \frac{\sqrt{3}}{2} a$ (and dual $\delta_g = \frac{\sqrt{3}}{2} b$); for BCC and FCC, the centered primitive parallelepiped gives half the sum of its primitive basis vector lengths, $\delta_r = \frac{3\sqrt{3}}{4} a$ (BCC), $\delta_r = \frac{3\sqrt{2}}{4} a$ (FCC), and dual values $\delta_g = \frac{3\sqrt{2}}{2} b$ (BCC reciprocal) and $\delta_g = \frac{3\sqrt{3}}{2} b$ (FCC reciprocal), where $b = 2\pi/a$. Assume $R_c > \delta_r$ and $G_c > \delta_g$.

**Tail bounds (shell + outer decomposition).** For every omitted lattice point $|\mathbf{v}| > R_c$ and every $\mathbf{y} \in C(\mathbf{v})$ (volume $\Omega$), the triangle inequality gives $|\mathbf{v}| \ge |\mathbf{y}| - \delta_r$ and $|\mathbf{y}| > R_c - \delta_r$. *(Note: substituting $u = |\mathbf{y}| - \delta_r$ directly over the whole region $|\mathbf{y}| > R_c - \delta_r$ would yield lower limit $R_c - 2\delta_r$, not $R_c - \delta_r$; splitting at $|\mathbf{y}| = R_c + \delta_r$ eliminates that loss cleanly.)* Partitioning $\{|\mathbf{y}| > R_c - \delta_r\}$ into:
1. the inner shell $S_r := \{R_c - \delta_r < |\mathbf{y}| \le R_c + \delta_r\}$, of volume $V_{\mathrm{shell}}(R_c, \delta_r) = \frac{4\pi}{3}[(R_c + \delta_r)^3 - (R_c - \delta_r)^3] = \frac{8\pi}{3}\delta_r(3R_c^2 + \delta_r^2)$, where $|\mathbf{v}| > R_c$ and monotonicity of $f(r) = \mathrm{erfc}(\eta r)/r$ give $f(|\mathbf{v}|) \le f(R_c) \le e^{-\eta^2 R_c^2}/R_c$; and
2. the outer region $O_r := \{|\mathbf{y}| > R_c + \delta_r\}$, where $u := |\mathbf{y}| - \delta_r > R_c > 0$ and $|\mathbf{v}| \ge u$ give $f(|\mathbf{v}|) \le f(u) \le e^{-\eta^2 u^2}/u$.

Since the cells $C(\mathbf{v})$ have pairwise disjoint interiors, volume $\Omega$, and $\bigcup_{|\mathbf{v}| > R_c} C(\mathbf{v}) \subseteq S_r \cup O_r$, while $\mathrm{erfc}(t) \le e^{-t^2}$ for all $t \ge 0$ and $(u + \delta_r)^2/u \le u(1 + \delta_r/R_c)^2$ for $u \ge R_c$,
$$0 < \sum_{|\mathbf{R}| > R_c} \frac{\mathrm{erfc}(\eta R)}{R} \le \frac{8\pi \delta_r(3R_c^2 + \delta_r^2)}{3\Omega}\frac{e^{-\eta^2 R_c^2}}{R_c} + \frac{4\pi}{\Omega}\int_{R_c}^\infty (u + \delta_r)^2 \frac{e^{-\eta^2 u^2}}{u}\,du \le \left[\frac{8\pi \delta_r(3R_c^2 + \delta_r^2)}{3\Omega R_c} + \frac{2\pi}{\Omega \eta^2}\!\left(1 + \frac{\delta_r}{R_c}\right)^2\right] e^{-\eta^2 R_c^2}.$$
Analogously, in reciprocal space, $g(G) = e^{-G^2/(4\eta^2)}/G^2$ is strictly decreasing on $(0, \infty)$; splitting $\{|\mathbf{y}| > G_c - \delta_g\}$ at $|\mathbf{y}| = G_c + \delta_g$ (inner shell bounded by $g(G_c)$, outer region substituted with $u = |\mathbf{y}| - \delta_g > G_c$ and $\int_{G_c}^\infty e^{-u^2/(4\eta^2)}\,du \le \frac{2\eta^2}{G_c} e^{-G_c^2/(4\eta^2)}$) yields
$$0 < \frac{4\pi}{\Omega}\sum_{|\mathbf{G}| > G_c} \frac{e^{-G^2/(4\eta^2)}}{G^2} \le \frac{4\pi}{\Omega}\left[\frac{8\pi \delta_g(3G_c^2 + \delta_g^2)}{3\Omega^* G_c^2} + \frac{4\pi}{\Omega^*}\!\left(1 + \frac{\delta_g}{G_c}\right)^2 \frac{2\eta^2}{G_c}\right] e^{-G_c^2/(4\eta^2)}.$$

Evaluating these exact sums and enclosing each tail in $[0, \text{tail}_{\mathrm{ub}}]$ using 80-dps `python-flint` `arb` (cross-checked at two distinct Ewald splittings $\eta a$) certifies:

| Lattice | Certified 18-digit bracket on $\alpha_M$ (Ha·$r_s$) | Ewald splittings checked |
| --- | --- | --- |
| BCC | `[-0.895929255681765290, -0.895929255681765289]` | $\eta a = 2.6,\ 3.1$ (overlap verified) |
| FCC | `[-0.895873615195108460, -0.895873615195108459]` | $\eta a = 2.6,\ 3.1$ (overlap verified) |
| SC  | `[-0.880059442111716320, -0.880059442111716319]` | $\eta a = 3.2,\ 3.6$ (overlap verified) |

*(Tail upper bounds at the primary splittings: BCC `6.7e-72` real / `3.4e-63` recip; FCC `8.6e-72` real / `3.3e-63` recip; SC `6.5e-159` real / `1.4e-20` recip, tightening the SC bracket to full 18-digit precision.)*

Hence $\alpha_M^{\mathrm{BCC}} < \alpha_M^{\mathrm{FCC}} < \alpha_M^{\mathrm{SC}}$ strictly, with the BCC–FCC splitting $\alpha_M^{\mathrm{FCC}} - \alpha_M^{\mathrm{BCC}} \approx +5.5640\times 10^{-5}\ \mathrm{Ha}\cdot r_s$ ($+0.5564\ \mu\mathrm{Ha/e}$ at $r_s = 100$). In atomic units this matches Fuchs (1935) and Drummond et al. (2004).

*Audit of `solve.cpp` Ewald check.* Mirroring `solve.cpp`'s `EwaldData` ($N = 16$, $n_c = 2$, $\kappa L = 8.0$, $n_{\max} = 9$) reproduces the shard field `ewald_madelung_check_ha = -0.895929593468` to all 12 printed digits — an error of $-3.378 \times 10^{-7}\ \mathrm{Ha}\cdot r_s$ relative to the certified $\alpha_M^{\mathrm{BCC}}$ ($-3.38\ \mathrm{nHa/e}$ at $r_s = 100$). Increasing $n_{\max}: 9 \to 16$ at $\kappa L = 8.0$ moves the result to `-0.895929267068` (removing the reciprocal-space truncation), and increasing $\kappa L: 8.0 \to 10.0$ removes the remaining `erfc(4)` real-space cube-boundary residual to yield `-0.895929255684`.

### Theorem 1C (Exact Hartree–Fock Fluid Transitions & Disjoint Muffin-Tin BCC Upper Bound)

1. **Exact 3D Hartree–Fock fluid energy.** Taking the thermodynamic limit of a single plane-wave Slater determinant at polarization $\zeta$ (with the exact Dirac exchange integral $\int_0^1 x \ln\frac{1+x}{1-x}\,dx = 1$ verified in `sympy`) yields
   $$e_{\mathrm{HF}}(r_s, \zeta) = \frac{t_0 \phi_5(\zeta)}{r_s^2} - \frac{x_0 \phi_4(\zeta)}{r_s}, \qquad \phi_p(\zeta) = \frac{(1+\zeta)^{p/3} + (1-\zeta)^{p/3}}{2},$$
   with $t_0 = \frac{3}{10}(9\pi/4)^{2/3} \approx 1.1049505657$ and $x_0 = \frac{3}{4\pi}(9\pi/4)^{1/3} \approx 0.4581652933$. Comparing $e_{\mathrm{HF}}(r_s, 1) = e_{\mathrm{HF}}(r_s, 0)$ gives a **first-order** unpolarized-to-fully-polarized transition at
   $$r_s^{\mathrm{HF,1st}} = \frac{t_0(2^{2/3}-1)}{x_0(2^{1/3}-1)} \approx 5.45021869,$$
   which strictly preempts the Bloch continuous instability $\partial_\zeta^2 e_{\mathrm{HF}}(r_s, 0) = 0$ at
   $$r_s^{\mathrm{Bloch}} = \frac{t_0 \phi_5''(0)}{x_0 \phi_4''(0)} \approx 6.02921359.$$
   (Many-body correlation suppresses itinerant ferromagnetism far past $r_s = 5.45$; Holzmann & Moroni 2020 and Azadi & Drummond 2022 find no stable ferromagnetic fluid before crystallization.)

2. **Disjoint muffin-tin BCC crystal upper bound.** Place one electron on each site $\mathbf{R}$ of a periodic BCC supercell ($N = 2 n_c^3$, nearest-neighbor distance $R_{\mathrm{NN}} = \frac{\sqrt{3}}{2}(8\pi/3)^{1/3} r_s = (\sqrt{3}\pi)^{1/3} r_s \approx 1.75888252\, r_s$) with *any* spin assignment ($\zeta \in [0, 1]$, including AFM and FM), using the normalized radial orbital $\phi \in H_0^1(B(0, R_0))$ supported strictly inside the disjoint ball of radius $R_0 = R_{\mathrm{NN}}/2 = \frac{1}{2}(\sqrt{3}\pi)^{1/3} r_s \approx 0.87944126\, r_s$:
   $$\phi(r) = \mathcal{N}\,(R_0^2 - r^2)\, e^{-\gamma r^2}\mathbf{1}_{r < R_0}, \qquad \gamma = \max\!\left(0,\, \frac{1}{2 r_s^{3/2}} - \frac{1}{R_0^2}\right).$$
   Because the supports $B(\mathbf{R}, R_0)$ are pairwise disjoint:
   - the orbitals are strictly orthonormal with zero exchange energy;
   - for fixed $y \in B(\mathbf{R}', R_0)$ ($\mathbf{R}' \neq \mathbf{R}$), the periodic Coulomb kernel satisfies $\nabla_x^2 v_\Lambda(x - y) = 4\pi |\Lambda|^{-1}$, so $g(x) = v_\Lambda(x - y) - \frac{2\pi |\Lambda|^{-1}}{3}|x - \mathbf{R}|^2$ is harmonic on $B(\mathbf{R}, R_0)$. By the spherical mean-value property applied first in $x$ and then in $y$,
     $$\iint \sigma_{\mathbf{R}}(x) v_\Lambda(x - y)\sigma_{\mathbf{R}'}(y)\,dx\,dy = v_\Lambda(\mathbf{R} - \mathbf{R}') + \frac{4\pi |\Lambda|^{-1}}{3}\langle r^2 \rangle_\phi.$$
   - Summing $\frac{1}{2}\sum_{\mathbf{R} \neq \mathbf{R}'}$, adding $\frac{N}{2}\xi_\Lambda$, and noting $N |\Lambda|^{-1} = \rho = 3/(4\pi r_s^3)$ gives
     $$\frac{\langle H_N \rangle}{N} = \frac{\alpha_M^{\mathrm{BCC}}}{r_s} + \frac{1}{2}\langle |\nabla \phi|^2 \rangle + \frac{N-1}{N}\frac{\langle r^2 \rangle_\phi}{2 r_s^3} \le \frac{\alpha_M^{\mathrm{BCC}}}{r_s} + E_{\mathrm{mt}}(r_s) \qquad \forall\, N = 2n_c^3,\ \forall\, \zeta \in [0,1].$$
   The radial integrals reduce analytically to the exact Gaussian moments $I_k = \int_0^{R_0} r^{2k} e^{-2\gamma r^2}\,dr$ (recurrence $I_0 = \sqrt{\pi/(8\gamma)}\,\mathrm{erf}(\sqrt{2\gamma}\,R_0)$, $I_k = [(2k-1)I_{k-1} - R_0^{2k-1} e^{-2\gamma R_0^2}]/(4\gamma)$), evaluated rigorously in 80-dps `arb`.

   By the variational principle, for all $r_s > 0$ and all $\zeta \in [0, 1]$,
   $$-\frac{9}{10 r_s} \;\le\; e_0(r_s, \zeta) \;\le\; \min\!\left\{e_{\mathrm{HF}}(r_s, 0),\; e_{\mathrm{HF}}(r_s, 1),\; \frac{\alpha_M^{\mathrm{BCC}}}{r_s} + E_{\mathrm{mt}}(r_s)\right\}.$$
   Certified 80-dps bisection locates the crossover between $e_{\mathrm{MT}}(r_s) := \alpha_M^{\mathrm{BCC}}/r_s + E_{\mathrm{mt}}(r_s)$ and $e_{\mathrm{HF}}(r_s, 1)$ at `[21.801249, 21.801250]`, with rigorous endpoints $l_{\times} < u_{\times} < 21.801250$ satisfying $e_{\mathrm{MT}}(l_{\times}) \ge e_{\mathrm{HF}}(l_{\times}, 1)$ and $e_{\mathrm{MT}}(u_{\times}) < e_{\mathrm{HF}}(u_{\times}, 1)$.

   **Analytic proof that $e_{\mathrm{MT}}(r_s) < e_{\mathrm{HF}}(r_s, 1)$ for all $r_s \in [u_{\times}, \infty)$ (hence all $r_s \ge 21.801250$).** Define the scaled difference
   $$F(r_s) := r_s\bigl(e_{\mathrm{MT}}(r_s) - e_{\mathrm{HF}}(r_s, 1)\bigr) = \bigl(\alpha_M^{\mathrm{BCC}} + x_0 2^{1/3}\bigr) + r_s E_{\mathrm{mt}}(r_s) - \frac{t_0 2^{2/3}}{r_s},$$
   so $e_{\mathrm{MT}}(r_s) < e_{\mathrm{HF}}(r_s, 1) \iff F(r_s) < 0$. Let $\kappa_0 := \frac{1}{2}(\sqrt{3}\pi)^{1/3}$, so $R_0 = \kappa_0 r_s$. For all $r_s > 4/\kappa_0^4 \approx 6.6870$, we have $\gamma = \frac{1}{2 r_s^{3/2}} - \frac{1}{\kappa_0^2 r_s^2} > 0$, and $t(r_s) := \sqrt{2\gamma}\, R_0 = \sqrt{\kappa_0^2 \sqrt{r_s} - 2} > 0$ is strictly increasing with $2\gamma r_s^{3/2} = \frac{t^2}{t^2 + 2}$. We certify $F(r_s) < 0$ across three exhaustive regions (`verify.py:certify_mt_beats_hf1_all_rs`):

   - **Region I ($r_s \in [u_{\times}, 22]$):** Forward-mode dual-number `arb` interval arithmetic encloses $[l_{\times}, u_{\times}] \subset [21.8, 22.0]$ and certifies $F'(r_s) < 0$ for every $r_s \in [21.8, 22.0]$ (`511` outward-rounded balls). Thus the crossover is unique on $[21.8, 22.0]$, and $F(u_{\times}) < 0$ implies $F(r_s) < 0$ for all $r_s \in [u_{\times}, 22]$.
   - **Region II ($r_s \in [22, 200]$):** Outward-rounded `arb` interval subdivision using the mean-value centered form $F(r) \le F(m) + \sup_{\xi \in B}|F'(\xi)|\,|r - m|$ certifies $F(r_s) < 0$ for all $r_s \in [22, 200]$ (`939` balls).
   - **Region III ($r_s \in [200, \infty)$):** Substituting $y = \sqrt{2\gamma}\, r \in [0, t]$ and defining $J_m(t) := \int_0^t y^{2m} e^{-y^2}\,dy$ (with $J_1(\infty) = \frac{\sqrt{\pi}}{4}$ and $J_m(\infty)/J_1(\infty) = 1, \frac{3}{2}, \frac{15}{4}, \frac{105}{8}$ for $m = 1,2,3,4$; all identities verified in `sympy`) yields the exact representation
     $$2 r_s^{3/2} E_{\mathrm{mt}}(r_s) = \frac{\bigl(1 + \frac{2}{t^2}\bigr)\!\left(J_2(t) - \frac{2}{t^2}J_3(t) + \frac{1}{t^4}J_4(t)\right) + \frac{t^2}{t^2+2}\!\left[\bigl(1 + \frac{2}{t^2}\bigr)^2 J_2(t) - \frac{2}{t^2}\bigl(1 + \frac{2}{t^2}\bigr)J_3(t) + \frac{1}{t^4}J_4(t)\right]}{J_1(t) - \frac{2}{t^2}J_2(t) + \frac{1}{t^4}J_3(t)}.$$
     Dropping the negative $-\frac{2}{t^2}J_3(t)$ terms and bounding $J_m(t) \le J_m(\infty)$ in the numerator (with $\frac{t^2}{t^2+2} < 1$), while dropping $+\frac{1}{t^4}J_3(t)$ and using $J_2(t) \le J_2(\infty) = \frac{3}{2}J_1(\infty)$ and the integration-by-parts bound
     $$J_1(\infty) - J_1(t) = \int_t^\infty y^2 e^{-y^2}\,dy = \frac{t}{2}e^{-t^2} + \frac{\sqrt{\pi}}{4}\mathrm{erfc}(t) \le \left(\frac{t}{2} + \frac{\sqrt{\pi}}{4}\right)e^{-t^2}$$
     in the denominator, yields (whenever $d_{\mathrm{lb}}(t) > 0$)
     $$r_s E_{\mathrm{mt}}(r_s) \le \frac{1}{2\sqrt{r_s}}\,\frac{3 + \frac{6}{t^2} + \frac{105}{4 t^4} + \frac{105}{4 t^6}}{1 - \left(\frac{2t}{\sqrt{\pi}} + 1\right)e^{-t^2} - \frac{3}{t^2}} =: \frac{N(t)}{2\sqrt{r_s}\,d_{\mathrm{lb}}(t)}.$$
     For $t \ge 1$, $h(t) := \left(\frac{2t}{\sqrt{\pi}}+1\right)e^{-t^2}$ satisfies $h'(t) = \frac{2}{\sqrt{\pi}}\bigl(1 - t(2t+\sqrt{\pi})\bigr)e^{-t^2} < 0$, so $d_{\mathrm{lb}}(t)$ is strictly increasing while $N(t)$ and $r_s^{-1/2}$ are strictly decreasing. At $r_s = 200$, $t(200) \approx 2.9896 > 1$, $d_{\mathrm{lb}}(t(200)) \approx 0.6638 > 0$, and dropping $-t_0 2^{2/3}/r_s < 0$ gives, for every real $r_s \ge 200$,
     $$F(r_s) < \alpha_M^{\mathrm{BCC}} + x_0 2^{1/3} + \frac{N(t(200))}{2\sqrt{200}\,d_{\mathrm{lb}}(t(200))} < -0.318677 + 0.215011 = -0.103666 < 0.$$

   At $r_s = 100$ (mHa/e):
   - Lieb–Narnhofer floor: `[-9.000001, -8.999999]`
   - Published QMC / NQS benchmarks: HM20 BF4 fluid `-7.6934` ($\zeta=0$), `-7.6908` ($\zeta=1$); Pescia et al. (`arXiv:2612.26837`) DMC `-7.6812` (fluid), `-7.6809` (crystal) and VMC `-7.6800` (fluid), `-7.6801` (crystal); AZ22 SJ crystal `-7.6769` (AFM), `-7.6774` (FM)
   - Shifted muffin-tin BCC upper bound: `[-7.436265, -7.436264]` (`[23.028, 23.029]` $\mu\mathrm{Ha/e}$ above the ideal Einstein energy $\alpha_M^{\mathrm{BCC}}/100 + 3/(2\cdot 100^{3/2})$; zero-MC bracket width **`1563.7` $\mu\mathrm{Ha/e}$**; **`+244.6` $\mu\mathrm{Ha/e}$ above** Pescia et al. DMC crystal and **`+240.6` $\mu\mathrm{Ha/e}$ above** AZ22 SJ AFM crystal)
   - Homogeneous HF ($\zeta = 1$) upper bound: `[-5.597122, -5.597121]`.

   All published HM20 BF (`r_s = 70, 100, 120`), AZ22 crystal (`r_s = 80, 90, 100, 125`), and Pescia et al. (`arXiv:2612.26837`, `r_s = 100` VMC & DMC fluid/crystal) energies pass this zero-Monte-Carlo bracket strictly (`verify.py:check_energy_bracket`).

### Remark 1D (Exact Virial Theorem for 3D Jellium)

Under uniform coordinate scaling $x_i \mapsto \lambda x_i$ (mapping $r_s \mapsto \lambda r_s$), $\langle T \rangle \mapsto \lambda^{-2}\langle T \rangle$ and $\langle V_{\mathrm{Coul}} \rangle \mapsto \lambda^{-1}\langle V_{\mathrm{Coul}} \rangle$. By the Hellmann–Feynman theorem applied to the ground state at $\lambda = 1$,
$$2\langle T \rangle + \langle V_{\mathrm{Coul}} \rangle = -r_s \frac{d e_0}{d r_s} \implies \langle T \rangle = -\frac{d(r_s e_0)}{d r_s}, \qquad \langle V_{\mathrm{Coul}} \rangle = 2 e_0 + r_s \frac{d e_0}{d r_s}.$$
In the low-density crystal expansion $e_0(r_s) = \alpha_M r_s^{-1} + f_1 r_s^{-3/2} + f_2 r_s^{-2} + \cdots$, this yields $\langle T \rangle = \frac{1}{2} f_1 r_s^{-3/2} + f_2 r_s^{-2} + \cdots$ and $\langle V \rangle = \alpha_M r_s^{-1} + \frac{1}{2} f_1 r_s^{-3/2} + \cdots$ (equipartition of the harmonic $r_s^{-3/2}$ term).

---

## 2. Theorem 2 — BCC Harmonic Phonon Spectrum, Kohn Sum Rule, Lindemann Criterion, and Optimal Gaussian Exponent

For a 3D Bravais Wigner lattice in a uniform background of density $\rho = 3/(4\pi r_s^3)$, the plasma frequency is $\omega_p = \sqrt{4\pi \rho} = \sqrt{3/r_s^3}$. Using the Ewald split of $v(\mathbf{r})$, the $3\times 3$ dynamical matrix at wavevector $\mathbf{q} \in \mathrm{BZ}\setminus\{0\}$ is
$$D_{\alpha\beta}(\mathbf{q}) = \sum_{\mathbf{R}\neq 0}\bigl(1 - \cos(\mathbf{q}\cdot\mathbf{R})\bigr)\bigl(B(R) R_\alpha R_\beta - A(R)\delta_{\alpha\beta}\bigr) + \frac{4\pi}{\Omega}\sum_{\mathbf{G}}\frac{(q+G)_\alpha (q+G)_\beta}{|\mathbf{q}+\mathbf{G}|^2}e^{-|\mathbf{q}+\mathbf{G}|^2/(4\eta^2)} - \frac{4\pi}{\Omega}\sum_{\mathbf{G}\neq 0}\frac{G_\alpha G_\beta}{G^2}e^{-G^2/(4\eta^2)},$$
where $A(r) = \mathrm{erfc}(\eta r)/r^3 + (2\eta/\sqrt{\pi}) e^{-\eta^2 r^2}/r^2$ and $B(r) = 3\mathrm{erfc}(\eta r)/r^5 + (6\eta/r^4 + 4\eta^3/r^2)e^{-\eta^2 r^2}/\sqrt{\pi}$.

1. **Exact Kohn trace sum rule.** Since $\nabla^2(\mathrm{erfc}(\eta r)/r) = (4\eta^3/\sqrt{\pi})e^{-\eta^2 r^2}$ for $r > 0$, taking the trace yields
   $$\mathrm{tr}\,D(\mathbf{q}) = \sum_{\mathbf{R}\neq 0}(1-\cos\mathbf{q}\cdot\mathbf{R})\frac{4\eta^3}{\sqrt{\pi}}e^{-\eta^2 R^2} + \frac{4\pi}{\Omega}\sum_{\mathbf{G}}e^{-|\mathbf{q}+\mathbf{G}|^2/(4\eta^2)} - \frac{4\pi}{\Omega}\sum_{\mathbf{G}\neq 0}e^{-G^2/(4\eta^2)} = \frac{4\pi}{\Omega} = \omega_p^2 = \frac{3}{r_s^3},$$
   by Poisson summation of the Gaussian $\sum_{\mathbf{R}} e^{-i\mathbf{q}\cdot\mathbf{R}} (4\eta^3/\sqrt{\pi}) e^{-\eta^2 R^2} = (4\pi/\Omega)\sum_{\mathbf{G}} e^{-|\mathbf{q}+\mathbf{G}|^2/(4\eta^2)}$ (noting the $\mathbf{R}=0$ term vanishes in $(1 - \cos\mathbf{q}\cdot\mathbf{R})$ and the $\mathbf{G}=0$ term equals $4\pi/\Omega$).
2. **Jensen Einstein upper bound.** For each $\mathbf{q} \in \mathrm{BZ}\setminus\{0\}$, concavity of $\sqrt{\cdot}$ gives
   $$\frac{1}{2}\sum_{\lambda=1}^3 \omega_\lambda(\mathbf{q}) \le \frac{\sqrt{3}}{2}\sqrt{\sum_{\lambda=1}^3 \omega_\lambda(\mathbf{q})^2} = \frac{\sqrt{3}}{2}\omega_p = \frac{3}{2 r_s^{3/2}},$$
   so the harmonic zero-point coefficient in $e_{\mathrm{ZPE}}^{\mathrm{harm}} = f_1^{\mathrm{harm}} r_s^{-3/2}$ obeys $f_1^{\mathrm{harm}} \le 3/2$ (saturated by the Einstein model $\omega_\lambda = \omega_p/\sqrt{3} = r_s^{-3/2}$, whose ground-state Gaussian orbital has exponent $\gamma_{\mathrm{Ein}} = \frac{1}{2 r_s^{3/2}}$).

Evaluating $D(\mathbf{q})$ on nested shifted Monkhorst–Pack meshes ($N_k = 6^3, 8^3, 10^3$; `verify.py:verify_theorem_2_bcc_phonons`) satisfies the Kohn sum rule to machine precision ($\max_{\mathbf{q}} |\mathrm{tr}\,D(\mathbf{q}) - 3| = 8.88 \times 10^{-15}$ at $r_s = 1$) and gives:

| Mesh $N_k$ | $\langle \omega / \omega_p \rangle$ | $f_1^{\mathrm{harm}} = \frac{3}{2}\sqrt{3}\langle \omega/\omega_p \rangle$ | $\gamma_{\mathrm{harm}} r_s^{3/2} = \frac{3}{4\langle |\mathbf{u}|^2 \rangle_{\mathrm{harm}} r_s^{-3/2}}$ |
| --- | --- | --- | --- |
| $6^3$ | `0.512159` | `1.330628` | `0.3231` |
| $8^3$ | `0.511603` | `1.329185` | `0.3163` |
| $10^3$ | `0.511464` | `1.328822` | `0.3134` |

This agrees closely with Coldwell-Horsfall & Maradudin (1960) and Carr (1961) ($f_1 = 1.325$ quoted in Drummond et al. 2004, where the anharmonic DMC fit over $100 \le r_s \le 150$ yields $f_1 = 1.3379$, $f_2 = -0.55270$). Note that the acoustic-mode $1/q$ integrand makes $\langle |\mathbf{u}|^2 \rangle_{\mathrm{harm}} = \frac{1}{2}\langle \sum_\lambda \omega_\lambda^{-1} \rangle_{\mathbf{q}}$ converge more slowly than $f_1^{\mathrm{harm}}$ as $N_k$ increases.

At $N_k = 10^3$, the harmonic Lindemann ratio $\gamma_L(r_s) = \sqrt{\langle |\mathbf{u}|^2 \rangle_{\mathrm{harm}}} / R_{\mathrm{NN}}$ evaluates to:
- $r_s = 86.6$ (Azadi & Drummond 2022): $\gamma_L = 0.2883$;
- $r_s = 100.0$ (Ceperley & Alder 1980): $\gamma_L = 0.2781$;
- $r_s = 113.0$ (Holzmann & Moroni 2020): $\gamma_L = 0.2697$.

**Direct relevance to `solve.cpp`.** For a Slater–Jastrow trial wavefunction, the Jastrow factor absorbs part of the zero-point correlation cage, lowering the optimal single-particle Gaussian exponent below both $\gamma_{\mathrm{Ein}} = 0.500\, r_s^{-3/2}$ and $\gamma_{\mathrm{harm}} \approx 0.313\, r_s^{-3/2}$. Azadi & Drummond (2022, `arXiv:2201.08743`) Eq. (7) report the near-optimal SJ crystal exponent $C = 0.11\, r_s^{-3/2}$ (Drummond et al. 2004 likewise finds $C = 0.00011, 0.0001, 0.00009, 0.000063\ \mathrm{a.u.}$ at $r_s = 100, 110, 125, 150$, i.e., $C r_s^{3/2} = 0.110, 0.115, 0.126, 0.116$). By contrast, `solve.cpp`'s hard-coded optimization grid floor is `0.55 * 0.45 / rs^1.5 = 0.2475 / rs^1.5` — **more than $2.2\times$ too large**, causing `23/24` `bcc_afm` rows and `9/24` `bcc_fm` rows to pile up against the lower boundary.

---

## 3. Theorem 3 — Exact Analytic Properties of the Quintic Yukawa Jastrow Factor and RPA Plasmon Mismatch

`solve.cpp` uses the two-body pair factor $J = \sum_{i<j} u_{s_i s_j}(r_{ij})$ with
$$u(r) = -\frac{a}{b} e^{-br} f(r/r_c), \qquad f(x) = (1 - x)^3(1 + 3x + 6x^2) = 1 - 10x^3 + 15x^4 - 6x^5,$$
for $0 \le r < r_c = L/2$ and $u(r) = 0$ for $r \ge r_c$, with parameters $a, b, r_c > 0$. Symbolic verification (`verify.py:verify_theorem_3_jastrow`) establishes four exact properties:

1. **Generalized Kato cusp cancellation.** $u(0) = -a/b$ and $u'(0^+) = a$. For two electrons of relative angular momentum $l$ ($\psi \sim r^l e^{u(r)}$ as $r \to 0^+$), the leading singular kinetic term in $-\frac{1}{2}(\nabla_1^2 + \nabla_2^2)\psi/\psi = -\nabla_r^2 \psi/\psi$ is $-2(l+1)a/r$. Cancelling the Coulomb repulsion $+1/r$ requires $a_l = \frac{1}{2(l+1)}$ (Kato 1957): $a_{\uparrow\downarrow} = 1/2$ ($l=0$) and $a_{\uparrow\uparrow} = 1/4$ ($l=1$), both implemented accurately in `solve.cpp`.
2. **Exact $C^2 \setminus C^3$ cutoff regularity.** $u(r_c^-) = u'(r_c^-) = u''(r_c^-) = 0$, while the third derivative jumps by
   $$u'''(r_c^-) = \frac{60\, a\, e^{-b r_c}}{b r_c^3} > 0.$$
   Thus the local energy (which depends only on $u'$ and $u''$) is continuous across the cutoff sphere $r = r_c$.
3. **Strict monotonicity on $[0, r_c)$.** Differentiating $u$ yields the exact identity (residual `0` in `sympy`)
   $$u'(r) = a\, e^{-br}\!\left[f(x) + \frac{30 x^2 (1 - x)^2}{b r_c}\right] > 0 \qquad \forall\, r \in [0, r_c),\; a, b, r_c > 0.$$
4. **Short-range expansion & long-range RPA plasmon mismatch.** Around $r = 0$,
   $$u(r) = -\frac{a}{b} + a r - \frac{a b}{2} r^2 + \left(\frac{a b^2}{6} + \frac{10 a}{b r_c^3}\right) r^3 + O(r^4).$$
   In the uniform electron gas, however, zero-point plasmon fluctuations require the small-$k$ static structure factor $S(k) \sim \frac{k^2}{2\omega_p}$ as $k \to 0$ (Chiesa et al. 2006). Within the random-phase approximation $1/S(k) \simeq 1/S_0(k) - 2\rho\hat{u}(k)$, this demands $\hat{u}(k) \sim -\frac{\omega_p}{\rho k^2} = -\frac{r_s^{3/2}}{\sqrt{3}}\frac{4\pi}{k^2}$, i.e., a long-range real-space tail
   $$u_{\mathrm{RPA}}(r) \underset{r\to\infty}{\sim} -\frac{A_{\mathrm{RPA}}}{r}, \qquad A_{\mathrm{RPA}} = \frac{r_s^{3/2}}{\sqrt{3}}.$$
   Because `solve.cpp` omits any reciprocal-space / $1/r$ long-range Jastrow term and restricts its Yukawa inverse range to $b \ge 0.6 \times 0.25/\sqrt{r_s} = 0.15/\sqrt{r_s}$, the fluid optimization pushes $b_{\uparrow\downarrow}$ directly against the lower boundary `0.15 / sqrt(rs)` on **all 24/24** `fluid_pol` rows and **16/24** `fluid_unpol` rows (`r_s >= 95`), while `b_para` hits its lower boundary `0.7 * b_anti` on `16/24` `fluid_unpol` and `15/24` `bcc_afm` rows.

---

## 4. Theorem 4 — Exact Closed-Shell $\Gamma$-Point Kinetic Errors, Chiesa Plasmon Correction, and Crystal CM Correction

All four fluid shards in `PC-470` use $\Gamma$-point ($\mathbf{k}_s = \mathbf{0}$) simple-cubic plane-wave determinants. `verify.py:exact_closed_shell_n2_sum` confirms that all four are closed shells (`n^2_last < n^2_next`), and evaluates $\Delta T_0(N, \zeta) = T_0(\infty, \zeta) - T_0(N, \Gamma, \zeta)$ in 80-dps `arb`:

| Phase | $N$ | $N_\uparrow$ | Closed shell $\sum |\mathbf{n}|^2$ | $\Delta T_0 \cdot r_s^2$ (Ha) | $\Delta T_0$ at $r_s=70$ ($\mu$Ha/e) | $\Delta T_0$ at $r_s=100$ ($\mu$Ha/e) |
| --- | --- | --- | --- | --- | --- | --- |
| `fluid_unpol` | 54 | 27 | 54 | `+0.041531` | `+8.48` | `+4.15` |
| `fluid_unpol` | 114 | 57 | 198 | `-0.017389` | `-3.55` | `-1.74` |
| `fluid_pol` | 57 | 57 | 198 | `-0.027604` | `-5.63` | `-2.76` |
| `fluid_pol` | 81 | 81 | 342 | `+0.040746` | `+8.32` | `+4.07` |

**Leading $1/N$ Coulomb (plasmon) finite-size error (Chiesa et al. 2006).** In a periodic box of volume $V = N/\rho$, the potential energy per electron is $\frac{1}{2V}\sum_{\mathbf{k}\neq 0}\frac{4\pi}{k^2}[S(\mathbf{k}) - 1]$. Approximating the difference between the thermodynamic-limit integral and the discrete $\mathbf{k}\neq \mathbf{0}$ sum by the omitted $\mathbf{k} = \mathbf{0}$ term with $S(\mathbf{k}) \simeq k^2/(2\omega_p)$ gives the potential correction
$$\Delta V_{\mathrm{FS}}(N, r_s) = \frac{1}{2V}\lim_{k\to 0}\frac{4\pi S(k)}{k^2} = \frac{\pi}{V\omega_p} = \frac{\omega_p^2}{4\rho V\omega_p} = \frac{\omega_p}{4N}\ \mathrm{Ha/e}.$$
Adding the equal harmonic-plasmon kinetic contribution $\Delta T_{\mathrm{FS}} = \omega_p/(4N)$ (equipartition of the missing $\mathbf{k}=\mathbf{0}$ plasmon mode of zero-point energy $\frac{1}{2}\omega_p$; Chiesa et al. 2006) yields the total leading $1/N$ correction
$$\Delta E_{\mathrm{FS}}^{\mathrm{Chiesa}}(N, r_s) = \Delta V_{\mathrm{FS}} + \Delta T_{\mathrm{FS}} = \frac{\omega_p}{2N} = \frac{\sqrt{3}}{2 N r_s^{3/2}}\ \mathrm{Ha/e}.$$
Certified 80-dps `arb` brackets give:
- $N = 54,\ r_s = 70$: `[27.383, 27.384]` $\mu$Ha/e;
- $N = 54,\ r_s = 100$: `[16.037, 16.038]` $\mu$Ha/e;
- $N = 114,\ r_s = 100$: `[7.596, 7.597]` $\mu$Ha/e.

(Because `solve.cpp` omits both $\Delta T_0$ and $\Delta E_{\mathrm{FS}}^{\mathrm{Chiesa}}$ — and uses no twist averaging — applying $\Delta T_0 + \Delta E_{\mathrm{FS}}^{\mathrm{Chiesa}}$ to the $r_s = 70$ `fluid_unpol` DMC($\tau_2$) energies shrinks the `FU114 - FU54` gap from **`+40.1` $\mu$Ha/e down to `+13.6` $\mu$Ha/e**, and brings `FU54` from `-10.6628` to `-10.6269 mHa/e`, within **`+0.9` $\mu$Ha/e** of Azadi & Drummond's (2022) thermodynamic-limit TA SJ-DMC value `-10.6278(5) mHa/e`.)

**Crystal center-of-mass finite-size error.** For a pinned BCC crystal of localized isotropic Gaussians $\exp(-\gamma|\mathbf{r}_i - \mathbf{R}_i|^2)$, a rigid center-of-mass displacement $\mathbf{s}$ carries the collective wavefunction $\Phi(\mathbf{s}) = \exp(-N\gamma |\mathbf{s}|^2)$, whose kinetic energy per electron (verified symbolically in `verify.py`) is
$$\frac{T_{\mathrm{CM}}}{N} = -\frac{1}{2N^2}\frac{\int \Phi \nabla_{\mathbf{s}}^2 \Phi\,d^3\mathbf{s}}{\int |\Phi|^2\,d^3\mathbf{s}} = \frac{3\gamma}{2N} \implies \Delta T_{\mathrm{CM}} = -\frac{3\gamma}{2N}.$$
Notice this equals $-\frac{\langle r^2\rangle}{2 N r_s^3}$ at the Einstein exponent $\gamma = 1/(2 r_s^{3/2})$, matching the exact $(N-1)/N$ coefficient derived in Theorem 1C (cf. Azadi & Drummond 2022; Drummond et al. 2008). At $r_s = 100$, `N = 54` with `solve.cpp`'s `gamma = 0.2475/rs^1.5` carries $\Delta T_{\mathrm{CM}} = -6.88\ \mu\mathrm{Ha/e}$ (vs $-2.90\ \mu\mathrm{Ha/e}$ for `N = 128`).

---

## 5. Complete Forensic Audit of All 8 `PC-470` Shards (96 Rows)

All 8 raw shard files (`results_0.json`–`results_7.json`, `85,132` B raw $\to$ `24,387` B deterministic `gzip -9 -n`, `mtime=0`) and verbatim `solve.cpp` (`48,000` B, SHA-256 `2a2305728f4b9fe9...`) are bundled in `data/` with SHA-256 digests in `data/manifest.json`.

### 5.1 Internal Arithmetic Integrity (PASS)

Across all `96` `(phase, N, r_s)` rows:
- `L_bohr = (4*pi*N/3)^(1/3) * r_s`: `max_err = 4.21e-09` Bohr (12-digit JSON print precision);
- `e_ry = 2 * e_ha`, `err_ry = 2 * err_ha`: `max_err = 1.00e-13`;
- `dmc_tau0_extrap.e_ha = 2*e(tau2) - e(tau1)`: `max_err = 1.00e-13`;
- `dmc_tau0_extrap.err_ha = sqrt(4*err(tau2)^2 + err(tau1)^2)`: `max_err = 4.00e-17`;
- `ewald_madelung_check_ha = -0.895929593468` is identical across all 8 shards and reproduced to 12 digits (`err = -3.378e-07` Ha·$r_s$, §1B).

### 5.2 Concrete Bugs, Artifacts, and Limitations Disqualifying Phase-Transition Claims

1. **Optimization grid saturation (`80 / 96` rows hit a hard grid boundary).** `optimize_params` uses a single-pass, non-iterative 3–4 point grid (`b_grid = {0.6, 1.0, 1.6, 2.5} * (0.25/sqrt(r_s))`, `bp_grid = {0.7, 1.0, 1.4} * b_anti`, `g_grid = {0.55, 0.85, 1.2, 1.7} * (0.45/r_s^1.5)`) evaluated with short runs (`256` walkers, `60` equil + `120` prod steps, identical seed offsets across grid candidates):
   - `fluid_pol`: `24/24` rows hit `b_anti = 0.6 b0` (lower edge);
   - `fluid_unpol`: `16/24` rows hit `b_anti = 0.6 b0` (all `r_s >= 95`), `16/24` rows hit `b_para = 0.7 b_anti`;
   - `bcc_afm`: `23/24` rows hit `gamma = 0.55 g0 = 0.2475/r_s^1.5` (2.25$\times$ above AZ22's `0.11/r_s^1.5`), `15/24` rows hit `b_para = 0.7 b_anti`;
   - `bcc_fm`: `9/24` rows hit `gamma = 0.55 g0`, and `2/24` rows (`N=128`, `r_s = 90, 95`) also hit `b_anti = b_para = 0.6 b0` (included in `80/96`).
2. **Catastrophic `fluid_unpol` discontinuity at $r_s = 90 \to 95$.** When `b_anti` jumps from `1.0 b0` ($r_s = 90$) to `0.6 b0` ($r_s = 95$) in both `FU54` and `FU114`, the production $r_s E_{\mathrm{VMC}}$ jumps **upward** (worse!) by `+0.0105` Ha·$r_s$ (`FU54`, $\approx +111\ \mu\mathrm{Ha/e}$) and `+0.0134` Ha·$r_s$ (`FU114`, $\approx +141\ \mu\mathrm{Ha/e}$). Even though a positive Jastrow factor leaves the fixed-node surface invariant, `FU54 - FP57` DMC($\tau_2$) jumps from `+9.7` to `+85.0` $\mu\mathrm{Ha/e}$ and `FU114 - FP81` jumps from `+49.3` to `+102.7` $\mu\mathrm{Ha/e}$. At $r_s = 100$, `FU54` (`-7.6211 mHa/e`) and `FU114` (`-7.5993 mHa/e`) lie **`+55.1` and `+77.0` $\mu\mathrm{Ha/e}$ above** Holzmann & Moroni's (2020) `N=66` TA SJ-DMC energy (`-7.6762 mHa/e`).
3. **Time-step inversion & Flyvbjerg–Petersen under-blocking (`69 / 96` negative slopes, `37 / 96` rows with $|z| > 3$).** Across all 96 rows, `69/96` have $E(\tau_1) < E(\tau_2)$ (opposite sign of the naive positive timestep bias), `62/96` have $|z| > 2$ (`14` positive, `48` negative), and `37/96` have $|z| > 3$ (max $|z| = 9.00$ at `FU114`, $r_s = 80$) — a **$142\times$ excess** over the $0.26$ rows expected under unbiased Gaussian errors. Contributing causes in `solve.cpp` include: (i) `n_steps = 2000` with `while (b.size() >= 32)` capping blocking at 6 halvings (block size `64` steps covering `31 × 64 = 1984` steps; Flyvbjerg & Petersen 1989); (ii) only two time steps ($\tau_1 = 0.04 r_s, \tau_2 = 0.02 r_s$), amplifying statistical noise by $\sqrt{5}$ in linear extrapolation; (iii) bare $\tau$ rather than $\tau_{\mathrm{eff}}$ in the UNR branching weight `clamp(exp(-0.5*tau*(d_old+d_new)), 0, 3)` (Umrigar, Nightingale & Runge 1993); (iv) non-reweighted random walker deletion when population exceeds `2 * target_walkers` (lines 943–949); and (v) short `n_equil = 600` DMC equilibration ($\sqrt{3\cdot 600\cdot 2.0} = 60.0\ \mathrm{Bohr} = 0.60\, r_s \approx 0.34\, R_{\mathrm{NN}}$ at $\tau_2 = 2.0$, $r_s = 100$; $\sqrt{3\cdot 600\cdot 4.0} = 84.9\ \mathrm{Bohr} = 0.85\, r_s$ at $\tau_1 = 4.0$).
4. **Spurious `AFM - FM` crystal spin splitting (confounded across `gamma`, Jastrow, blocking, and equilibration).** Across all 24 `(N, r_s)` pairs, `AFM - FM` DMC($\tau_2$) spans `-25.10` $\mu\mathrm{Ha/e}$ (`N=54, r_s=115`, $z = -16.63$) to `+2.67` $\mu\mathrm{Ha/e}$ (`N=54, r_s=140`, $z = +2.06$; e.g., `N=128, r_s=120` gives `-19.43 +/- 1.04 uHa/e`, $z = -18.65$, with `gamma_afm = 0.2475/rs^1.5` vs `gamma_fm = 0.3825/rs^1.5`). Only `N=54, r_s=140` shares `gamma = 0.3825/rs^1.5`, whereas 9 other pairs share `gamma = 0.2475/rs^1.5` and still exhibit splittings up to `-23.67 +/- 2.22 uHa/e` (`N=128, r_s=90`, $z = -10.66$). Thus the artifact is confounded across multiple factors — `gamma` mismatch, `b_anti`/`b_para` differences, under-blocking, and non-ergodicity — not `gamma` mismatch alone. By contrast, Cândido, Bernu & Ceperley (2004) show the physical BCC ring-exchange splitting near $r_s = 100$ is of order $10^{-8}\ \mathrm{Ry}$ ($\sim 5\ \mathrm{nHa/e}$) — **three orders of magnitude smaller** than `solve.cpp`'s artifact — and Azadi & Drummond (2022) show changing $C$ from `0.00011` to `0.0001553` changes $N=64$ SJ-DMC by only `0.46 uHa/e`.
5. **Missing backflow, 3-body Jastrow, and long-range Jastrow.** Holzmann & Moroni (2020, `arXiv:1910.06554` SM Tables 2–4, `N=66` TA, converted `mRy -> mHa` via `/2`) demonstrate directly that **Slater–Jastrow alone reverses the fluid spin ordering**:
   - $r_s = 70$: SJ gives $\zeta=1$ (`-10.6609`) $<$ $\zeta=0$ (`-10.6568`), whereas BF3 reverses to $\zeta=0$ (`-10.6842`) $<$ $\zeta=1$ (`-10.6739`);
   - $r_s = 100$: SJ gives $\zeta=1$ (`-7.6824`) $<$ $\zeta=0$ (`-7.6762`), whereas BF4 reverses to $\zeta=0$ (`-7.6934`) $<$ $\zeta=1$ (`-7.6908`);
   - $r_s = 120$: SJ gives $\zeta=1$ (`-6.4850`) $<$ $\zeta=0$ (`-6.4793`), whereas BF4 reverses to $\zeta=0$ (`-6.4929`) $<$ $\zeta=1$ (`-6.4917`).
   Without backflow, **any** Slater–Jastrow study (including `solve.cpp`) systematically biases the fluid toward $\zeta = 1$.
6. **Minor quantified effects (reported honestly without overstatement).** Crystal Gaussian orbitals use minimum-image evaluation without periodic lattice summation; at the optimized exponents, boundary leakage $\exp(-\gamma (L/2)^2)$ is at most `4.50e-09` ($N=54,\ r_s=70$) and drops below `1e-18` for large $r_s, N$. Also note that `vmc.var_ha2` records the variance of the **walker-averaged** step energy (`step_energies[step]`), not the single-walker local-energy variance $\sigma^2$.

---

## 6. Literature Comparison & Open Status

| Study | Method & Wavefunction | Finite-Size Treatment | Crystallization $r_s$ | FM Fluid? | Crystal Spin Order |
| --- | --- | --- | --- | --- | --- |
| Ceperley & Alder (1980) | FN-DMC / released-node, SJ | Finite cells | $100 \pm 20$ | Reported ($75 \le r_s \le 100$) | Unresolved |
| Ortiz, Harris & Ballone (1999) | DMC, SJ | Finite cells | $65 \pm 10$ | Partially polarized ($25$–$35$) | FM |
| Zong, Lin & Ceperley (2002) | DMC, SJ + backflow | Finite cells (noted small) | — (fluid pol. focus) | Partially polarized | — |
| Drummond et al. (2004) | FN-DMC, SJ (BCC crystal) | $N=64, 216, 512$ | $106 \pm 1$ (with Zong fluid) | (used Zong) | Inconclusive |
| Cândido, Bernu & Ceperley (2004) | PIMC ring exchange | BCC crystal | — | — | AFM (pair exchange; $T_c \sim 10^{-8}$ Ry) |
| Holzmann & Moroni (2020) | VMC/DMC, recursive BF0–BF4 + ZV ext. | $N=66$ TA + analytic $\Delta T_0 + \Delta\mathrm{FSE}$ | $113(2)$ | **No** | Not directly resolved |
| Azadi & Drummond (2022) | VMC/DMC, SJB (fluid) / SJ (crystal) | $130 < N < 274$ TA + $1/N$ ext. | $86.6(7)$ | **No** | Inconclusive ($r_s=93(3)$ crossing statistically insignificant) |
| Pescia, Azadi, Geier, Zaklama, Li & Fu (2026, `arXiv:2612.26837`, preprint) | MP-NQS VMC ($\approx 5\times 10^4$ params) + fixed-phase DMC | Cubic fluid $N=38$–$186$ TA / crystal $N=16,54,128$ + $\omega_p/(2N)$ (also fcc $N=130,226$, prim. bcc $N=64$) | $100 \pm 2$ (VMC) / $101 \pm 2$ (DMC) | **No** | AFM bcc (FM $+0.55\ \mu\mathrm{Ha/e}$ at $r_s=100$, $+1.0\ \mu\mathrm{Ha/e}$ at $r_s=105$, $N=54$) |
| **`PC-470` bundled shards (this audit)** | **SJ VMC/FN-DMC (no BF, no TA)** | **Mismatched $N$, no $\Delta T_0$/Chiesa** | **Unusable (see §5.2)** | **Biased to $\zeta=1$ (SJ)** | **Artifactual (confounded)** |

**Comparison with concurrent preprint `arXiv:2612.26837` (posted 2026-12-16).** Six days before the initial submission of this issue, Pescia, Azadi, Geier, Zaklama, Li & Fu posted a preprint applying a single message-passing neural quantum state (with backflow orbitals) and fixed-phase DMC verification to both phases up to $N = 226$ electrons. Their Table 1 thermodynamic-limit energies at $r_s = 100$ are `-7680.1` (crystal) / `-7680.0` (fluid) $\mu\mathrm{Ha/e}$ in VMC ($\Delta E = -0.1\ \mu\mathrm{Ha/e}$) and **`-7680.9` (crystal) / `-7681.2` (fluid) $\mu\mathrm{Ha/e}$ with fixed-phase DMC** ($\Delta E = +0.3\ \mu\mathrm{Ha/e}$). Both DMC energies lie strictly inside our zero-MC certified bracket `[-9000.001, -7436.264]` $\mu\mathrm{Ha/e}$ (`width = 1563.7 uHa/e`, with our disjoint muffin-tin upper bound `+244.6 uHa/e` above the crystal and `+244.9 uHa/e` above the fluid). They trace the opposite deviations of AD22 ($86.6(7)$) and HM20 ($113(2)$) to mismatched phase accuracies and finite-size treatments: AD22's fluid lies `+9.8 uHa/e` above NQS VMC (finite time step; `-7670.2` vs `-7680.0 uHa/e`, favoring the crystal), whereas HM20 combine Drummond et al.'s (2004) primitive-cell crystal (`-7676.5`, `+3.6 uHa/e` above NQS VMC) with an $N = 66$ fluid cell (`-7682.5`, `-2.5 uHa/e` below NQS VMC, favoring the fluid). Note that `arXiv:2612.26837` is a concurrent preprint (not yet peer-reviewed), and its reported `0.55`–`1.0` $\mu\mathrm{Ha/e}$ AFM–FM splitting is evaluated at $N = 54$ (compared against the thermodynamic-limit ring-exchange scale $T_c \sim 10^{-8}$ Ry of Cândido, Bernu & Ceperley 2004).

**What remains open.** `PC-470` itself remains **open** as far as this partial result is concerned: independent peer review and replication of `arXiv:2612.26837`'s fixed-phase/nodal error budget, thermodynamic-limit cell-shape extrapolation, and crystal spin ordering remain essential. In particular, resolving `PC-470` rigorously requires quantum Monte Carlo or variational calculations that **simultaneously** control (a) nodal/phase error in *both* fluid and crystal phases, (b) finite-size errors via twist averaging and extrapolation across large matched cell sizes in both phases, (c) time-step and population-control biases via $\ge 3$ time steps and converged Flyvbjerg–Petersen blocking, and (d) crystal spin ordering via exchange-frequency calculations or larger-cell energy differences (since direct thermodynamic-limit AFM–FM splittings near $r_s \sim 100$ are predicted by ring-exchange PIMC to be $\sim 5\ \mathrm{nHa/e}$).

---

## 7. Verified References

1. D. M. Ceperley and B. J. Alder, *Ground State of the Electron Gas by a Stochastic Method*, *Phys. Rev. Lett.* **45**, 566–569 (1980), [`doi:10.1103/PhysRevLett.45.566`](https://doi.org/10.1103/PhysRevLett.45.566).
2. M. Holzmann and S. Moroni, *Itinerant-Electron Magnetism: The Importance of Many-Body Correlations*, *Phys. Rev. Lett.* **124**, 206404 (2020), [`doi:10.1103/PhysRevLett.124.206404`](https://doi.org/10.1103/PhysRevLett.124.206404), [`arXiv:1910.06554`](https://arxiv.org/abs/1910.06554).
3. S. Azadi and N. D. Drummond, *Low-density phase diagram of the three-dimensional electron gas*, *Phys. Rev. B* **105**, 245135 (2022), [`doi:10.1103/PhysRevB.105.245135`](https://doi.org/10.1103/PhysRevB.105.245135), [`arXiv:2201.08743`](https://arxiv.org/abs/2201.08743).
4. P.-F. Loos and P. M. W. Gill, *The uniform electron gas*, *WIREs Comput. Mol. Sci.* **6**, 410–429 (2016), [`doi:10.1002/wcms.1257`](https://doi.org/10.1002/wcms.1257), [`arXiv:1601.03544`](https://arxiv.org/abs/1601.03544).
5. N. D. Drummond, Z. Radnai, J. R. Trail, M. D. Towler, and R. J. Needs, *Diffusion quantum Monte Carlo study of three-dimensional Wigner crystals*, *Phys. Rev. B* **69**, 085116 (2004), [`doi:10.1103/PhysRevB.69.085116`](https://doi.org/10.1103/PhysRevB.69.085116), [`arXiv:0801.0377`](https://arxiv.org/abs/0801.0377).
6. L. Cândido, B. Bernu, and D. M. Ceperley, *Magnetic ordering of the three-dimensional Wigner crystal*, *Phys. Rev. B* **70**, 094413 (2004), [`doi:10.1103/PhysRevB.70.094413`](https://doi.org/10.1103/PhysRevB.70.094413), [`arXiv:cond-mat/0403443`](https://arxiv.org/abs/cond-mat/0403443).
7. G. Ortiz, M. Harris, and P. Ballone, *Zero Temperature Phases of the Electron Gas*, *Phys. Rev. Lett.* **82**, 5317–5320 (1999), [`doi:10.1103/PhysRevLett.82.5317`](https://doi.org/10.1103/PhysRevLett.82.5317), [`arXiv:cond-mat/9810126`](https://arxiv.org/abs/cond-mat/9810126).
8. F. H. Zong, C. Lin, and D. M. Ceperley, *Spin polarization of the low-density three-dimensional electron gas*, *Phys. Rev. E* **66**, 036703 (2002), [`doi:10.1103/PhysRevE.66.036703`](https://doi.org/10.1103/PhysRevE.66.036703).
9. G. G. Spink, R. J. Needs, and N. D. Drummond, *Quantum Monte Carlo study of the three-dimensional spin-polarized homogeneous electron gas*, *Phys. Rev. B* **88**, 085121 (2013), [`doi:10.1103/PhysRevB.88.085121`](https://doi.org/10.1103/PhysRevB.88.085121), [`arXiv:1307.5794`](https://arxiv.org/abs/1307.5794).
10. E. H. Lieb and H. Narnhofer, *The thermodynamic limit for jellium*, *J. Stat. Phys.* **12**, 291–310 (1975), [`doi:10.1007/BF01012066`](https://doi.org/10.1007/BF01012066).
11. M. Lewin, E. H. Lieb, and R. Seiringer, *Statistical mechanics of the uniform electron gas*, *J. Éc. polytech. Math.* **5**, 79–116 (2018; online Nov. 2017), [`doi:10.5802/jep.64`](https://doi.org/10.5802/jep.64).
12. K. Fuchs, *A quantum mechanical investigation of the cohesive forces of metallic copper*, *Proc. R. Soc. Lond. A* **151**, 585–602 (1935), [`doi:10.1098/rspa.1935.0167`](https://doi.org/10.1098/rspa.1935.0167).
13. R. A. Coldwell-Horsfall and A. A. Maradudin, *Zero-Point Energy of an Electron Lattice*, *J. Math. Phys.* **1**, 395–404 (1960), [`doi:10.1063/1.1703670`](https://doi.org/10.1063/1.1703670) (Erratum: *J. Math. Phys.* **4**, 582 (1963), [`doi:10.1063/1.1703994`](https://doi.org/10.1063/1.1703994)).
14. W. J. Carr, Jr., *Energy, Specific Heat, and Magnetic Properties of the Low-Density Electron Gas*, *Phys. Rev.* **122**, 1437–1446 (1961), [`doi:10.1103/PhysRev.122.1437`](https://doi.org/10.1103/PhysRev.122.1437).
15. W. J. Carr, Jr., R. A. Coldwell-Horsfall, and A. E. Fein, *Anharmonic Contribution to the Energy of a Dilute Electron Gas—Interpolation for the Correlation Energy*, *Phys. Rev.* **124**, 747–752 (1961), [`doi:10.1103/PhysRev.124.747`](https://doi.org/10.1103/PhysRev.124.747).
16. T. Kato, *On the eigenfunctions of many-particle systems in quantum mechanics*, *Commun. Pure Appl. Math.* **10**, 151–177 (1957), [`doi:10.1002/cpa.3160100201`](https://doi.org/10.1002/cpa.3160100201).
17. S. Chiesa, D. M. Ceperley, R. M. Martin, and M. Holzmann, *Finite-Size Error in Many-Body Simulations with Long-Range Interactions*, *Phys. Rev. Lett.* **97**, 076404 (2006), [`doi:10.1103/PhysRevLett.97.076404`](https://doi.org/10.1103/PhysRevLett.97.076404).
18. N. D. Drummond, R. J. Needs, A. Sorouri, and W. M. C. Foulkes, *Finite-size errors in continuum quantum Monte Carlo calculations*, *Phys. Rev. B* **78**, 125106 (2008), [`doi:10.1103/PhysRevB.78.125106`](https://doi.org/10.1103/PhysRevB.78.125106) (Erratum: *Phys. Rev. B* **90**, 159901 (2014), [`doi:10.1103/PhysRevB.90.159901`](https://doi.org/10.1103/PhysRevB.90.159901)).
19. C. J. Umrigar, M. P. Nightingale, and K. J. Runge, *A diffusion Monte Carlo algorithm with very small time-step errors*, *J. Chem. Phys.* **99**, 2865–2890 (1993), [`doi:10.1063/1.465195`](https://doi.org/10.1063/1.465195).
20. H. Flyvbjerg and H. G. Petersen, *Error estimates on averages of correlated data*, *J. Chem. Phys.* **91**, 461–466 (1989), [`doi:10.1063/1.457480`](https://doi.org/10.1063/1.457480).
21. G. Pescia, S. Azadi, M. Geier, T. Zaklama, Y.-S. Li, and L. Fu, *Wigner crystallization of the three-dimensional electron gas from neural quantum states*, preprint (posted 2026-12-16), [`arXiv:2612.26837`](https://arxiv.org/abs/2612.26837).
