# PC-000470: Certified Energy Bounds, Harmonic Phonon Spectrum, Jastrow/Finite-Size Analysis, and Forensic Audit of Dilute 3D Jellium VMC/FN-DMC

This repository presents a **partial result** toward [`PC-000470`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000470) (*Crystallization density and magnetic phases of dilute three-dimensional jellium*). The open problem itself remains **open**.

## Contents

- [`proof.md`](proof.md) — Self-contained proofs of **Theorems 1–4** on the physical 3D spin-$1/2$ Coulomb jellium Hamiltonian (with explicit separation of newly derived elements vs. classical reproductions/certifications), complete forensic audit of all 8 bundled `solve.cpp` VMC/FN-DMC shards (§5), comparison against primary literature benchmarks including the concurrent NQS preprint `arXiv:2612.26837` (§6), and 21 Crossref/arXiv-verified references (§7).
- [`solve.cpp`](solve.cpp) — Verbatim C++17+OpenMP source from the original 8-shard VMC/FN-DMC sweep (bundled for full audit transparency; see `proof.md` §5.2 for the optimization, time-step, blocking, missing-backflow, and finite-size limitations that prevent using its outputs to claim a transition density or crystal spin order).
- [`data/`](data/) — Lossless deterministic `gzip -9 -n` (`mtime=0`) archive of all 8 raw simulation shards (`results_0.json.gz`–`results_7.json.gz`, `85,132` B raw $\to$ `24,387` B compressed, `96` rows across 4 phases and $r_s \in [70, 140]$) plus [`data/manifest.json`](data/manifest.json) with SHA-256 digests.
- [`candidate.json`](candidate.json) — Structured machine-readable summary of certified brackets, theorem outputs, shard audit counts, and verified DOIs/arXiv IDs.
- [`verify.py`](verify.py) / [`verify.sh`](verify.sh) — Standalone deterministic verifier (`numpy`, `sympy`, 80-dps `python-flint` `arb`, zero network calls, zero C++ compilation required): checks archive SHA-256s and gzip headers, audits all 96 rows, certifies Theorems 1–4 (incl. shell+outer Ewald tail bounds and the all-$r_s \ge 21.801250$ muffin-tin proof), runs 14 non-tautological fail-closed tamper tests, and runs privacy/hygiene scanning (skipping `.git/` and `trace/`).
- [`check_output.txt`](check_output.txt) — Exact byte-identical stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`.
- [`log.md`](log.md) — Concise chronological work log.

## Headline Results

1. **Theorem 1 (Classical LN/Madelung/HF Certifications + Newly Derived Muffin-Tin Crossover):** Self-contained Onsager / Lieb–Narnhofer proof of $e_0(r_s, \zeta) \ge -9/(10 r_s)$ Ha/e via the exact ball–ball deficit $(s-2)^4(s^2+8s+10)/(160as)$; 80-dps `arb` certified 18-digit Madelung constants with rigorous shell+outer Ewald tail bounds (`BCC < FCC < SC`, `SC=[-0.880059442111716320, -0.880059442111716319]`, reproducing `solve.cpp`'s Ewald error `-3.378e-07` Ha·$r_s$); exact 3D Hartree–Fock transitions ($r_s^{\mathrm{HF,1st}} = 5.45021869 < r_s^{\mathrm{Bloch}} = 6.02921359$); and the newly derived disjoint muffin-tin BCC upper bound, rigorously proved strictly below HF($\zeta=1$) for **all** $r_s \ge 21.801250$ (crossover `[21.801249, 21.801250]`, dual-`arb` monotonicity on `[21.8, 22]`, MVT subdivision on `[22, 200]`, closed-form bound on `[200, \infty)`). At $r_s = 100$, the zero-MC bracket `[-9000.001, -7436.264]` $\mu$Ha/e (`width = 1563.7 uHa/e`, MT `+244.6 uHa/e` above Pescia et al.'s DMC crystal and `+240.6 uHa/e` above AZ22 SJ AFM) strictly contains published HM20 BF, AZ22 crystal, and Pescia et al. (`arXiv:2612.26837`, posted 2026-12-16) VMC/DMC energies.
2. **Theorem 2 (BCC Harmonic Phonons, Kohn Sum Rule & Gaussian Exponent — Classical Reproduction):** Ewald dynamical matrix ($N_k = 6^3, 8^3, 10^3$; Kohn trace rule satisfied to `8.88e-15`), Jensen Einstein bound $f_1^{\mathrm{harm}} \le 3/2$, harmonic ZPE $f_1^{\mathrm{harm}} = 1.328822$ ($\langle \omega/\omega_p \rangle = 0.511464$), Lindemann ratios $\gamma_L = 0.2883, 0.2781, 0.2697$ at $r_s = 86.6, 100, 113$, and harmonic exponent $\gamma_{\mathrm{harm}} r_s^{3/2} = 0.3134$ — contrasting with `solve.cpp`'s optimization floor `0.2475` ($>2.2\times$ above Azadi & Drummond's `arXiv:2201.08743` Eq. (7) `0.11`).
3. **Theorem 3 (Quintic Yukawa Jastrow & RPA Tail Mismatch — Classical Rules Applied to `solve.cpp`):** Exact `sympy` proof of Kato cusp cancellation ($a_{\uparrow\downarrow}=1/2, a_{\uparrow\uparrow}=1/4$), $C^2 \setminus C^3$ cutoff regularity ($u'''(r_c^-) = 60 a e^{-b r_c}/(b r_c^3)$), strict monotonicity on $[0, r_c)$, and missing $1/r$ RPA plasmon tail $-r_s^{3/2}/(\sqrt{3}\,r)$.
4. **Theorem 4 (Finite-Size Corrections — Classical Formulas Applied to Shard Cells):** Exact closed-shell $\Gamma$-point $\Delta T_0$, Chiesa plasmon correction $\omega_p/(2N)$, and crystal CM correction $-3\gamma/(2N)$; applying $\Delta T_0 + \omega_p/(2N)$ at $r_s = 70$ reduces the `FU114 - FU54` gap from `+40.1` to `+13.6` $\mu$Ha/e (`FU54` within `+0.9` $\mu$Ha/e of AZ22's TA SJ-DMC value).
5. **Honest Audit of All 8 Shards (`96` rows — Newly Derived):** Documents `80/96` rows hitting optimization grid edges (including `2/24` `bcc_fm` `N=128` rows at `b_anti = b_para = 0.6 b0`), the `r_s = 90 -> 95` `fluid_unpol` discontinuity (`+55.1`/`+77.0` $\mu$Ha/e above HM20 SJ at $r_s = 100$), `69/96` negative `E(tau1)-E(tau2)` slopes (`37/96` with $|z| > 3$, max $|z| = 9.00$), spurious `AFM - FM` splittings spanning `-25.10` to `+2.67` $\mu$Ha/e (confounded across `gamma` mismatch, Jastrow parameters, under-blocking, and non-ergodicity — 9 matched `gamma = 0.2475/r_s^{1.5}` rows still reach `-23.67 +/- 2.22` $\mu$Ha/e), and missing backflow (citing HM20 `arXiv:1910.06554` SM Tables 2–4 where SJ reverses $\zeta=0$ vs $\zeta=1$).

## Reproduction

Requires Python 3 with `numpy`, `sympy`, and `python-flint`. Run:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh | diff -u check_output.txt -
```

Expected: exit code `0`, empty diff, runtime ~`4.7 s`.

## License

Text and data: CC BY 4.0. Code (`verify.py`, `verify.sh`, `solve.cpp`): Apache-2.0.
