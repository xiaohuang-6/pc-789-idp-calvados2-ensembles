# PC-789: Forensic Audit, Bug Fixes, and Corrected CALVADOS2 Ensembles for Intrinsically Disordered Proteins

## 1. Posed Problem

From Physics Commons **`PC-789`** (`PC-000789`, biophysics / `proteins-and-molecular-machines`, status `partially_resolved`):

> *Predicting conformational ensembles of intrinsically disordered proteins from sequence.*  
> What physical description predicts the structures a disordered protein samples for a given sequence and solution conditions, matching spectroscopy and scattering measurements?

This repository contributes a **partial computational result**: a line-by-line audit of an initial 16-task single-chain **CALVADOS2** Langevin dynamics campaign (`data/solve.cpp.gz`, `data/results_0.json.gz`–`data/results_15.json.gz`), discovery and root-cause reproduction of **three concrete defects**, a patched solver (`data/solve_fixed.cpp.gz`), a clean 16-task / 64-condition corrected rerun (`data/results_fixed_0.json.gz`–`data/results_fixed_15.json.gz`), a 2×2 differential ablation, and quantitative comparisons against verified upstream parameter tables, experimental SAXS data, and published IDP benchmarks.

## 2. Physical Model

One bead per residue, BAOAB Langevin dynamics (Leimkuhler & Matthews 2013) with $\Delta t = 0.01\text{ ps}$ ($10\text{ fs}$), friction $\gamma = 0.01\text{ ps}^{-1}$:

- **Harmonic bonds** ($j = i+1$): $U_b(r) = \tfrac{1}{2} k_b (r - r_0)^2$, $k_b = 8033.0\text{ kJ mol}^{-1}\text{ nm}^{-2}$, $r_0 = 0.38\text{ nm}$.
- **Ashbaugh–Hatch short-range** ($|i-j| \ge 2$, shifted potential cutoff $r_c^{\mathrm{AH}} = 2.0\text{ nm}$): $\varepsilon = 0.8368\text{ kJ mol}^{-1}$ ($0.2\text{ kcal mol}^{-1}$), arithmetic combining rules $\sigma_{ij} = \tfrac{1}{2}(\sigma_i + \sigma_j)$, $\lambda_{ij} = \tfrac{1}{2}(\lambda_i + \lambda_j)$.
- **Shifted Debye–Hückel electrostatics** ($|i-j| \ge 2$, cutoff $r_c^{\mathrm{DH}} = 4.0\text{ nm}$):
  $$U_{\mathrm{DH}}(r) = q_i q_j l_B k_B T \left(\frac{e^{-\kappa r}}{r} - \frac{e^{-\kappa r_c^{\mathrm{DH}}}}{r_c^{\mathrm{DH}}}\right), \qquad \kappa = \sqrt{8\pi l_B N_A I},$$
  with temperature-dependent water permittivity $\varepsilon_r(T) = 5321/T + 233.76 - 0.9297 T + 1.417\times 10^{-3} T^2 - 8.292\times 10^{-7} T^3$ and Bjerrum length $l_B = 16710/(\varepsilon_r T)\text{ nm}$, matching `KULL-Centre/CALVADOS` (`calvados/interactions.py`).
- **Titration (Henderson–Hasselbalch):** $\mathrm{p}K_a = \{D: 3.9, E: 4.1, H: 6.0, K: 10.5, N\text{-term}: 8.0, C\text{-term}: 3.6\}$, with $R$ fixed at $+1$. (Note: official `CALVADOS2` `flexhis=True` keeps $D, E, K, R$, and termini fixed at $\pm 1$ and titrates only `H`; Section 5 quantifies the difference on `Hst5` at pH 7.0.)
- **Hydrodynamic radius & scaling:** Off-diagonal Kirkwood $R_h^{\mathrm{K}} = \langle r_{ij}^{-1}\rangle_{i\neq j}^{-1}$ (omitting the self-term; see Section 8), Nygaard et al. (2017) mapping from $R_{g,\mathrm{rms}} = \sqrt{\langle R_g^2\rangle}$, and OLS log–log fit $\sqrt{\langle R_{ij}^2\rangle} = b |i-j|^{\nu}$ over $5 \le |i-j| \le N-5$.

## 3. Forensic Audit of the Original 16-Task Run

### 3.1 Validated Components (Not Bugs)
- **Force sign & analytical derivatives:** Central finite-difference check ($h = 10^{-6}\text{ nm}$) passes with $\max|F_{\mathrm{FD}} - F| = 5.216\times 10^{-8}\text{ kJ mol}^{-1}\text{ nm}^{-1}$ (fixed solver: $5.105\times 10^{-8}$, relative $1.554\times 10^{-10}$).
- **NVE symplectic drift ($\gamma = 0$, $\Delta t = 5\text{ fs}$, 50 ps):** $7.557\times 10^{-3}\text{ kJ mol}^{-1}$ (original), $3.460\times 10^{-3}\text{ kJ mol}^{-1}$ (fixed, $E_0 = 122.726\text{ kJ mol}^{-1}$).
- **Apparent $-0.30$ to $-0.46\text{ K}$ kinetic-temperature offset:** NOT a thermostat bug. For BAOAB (Leimkuhler & Matthews 2013), discrete-timestep sampling reduces the kinetic temperature of harmonic modes of frequency $\omega_\alpha$ by $1 - \omega_\alpha^2 \Delta t^2 / 4$. Using the exact trace over the $N-1$ longitudinal bond modes,
  $$T_{\mathrm{LM}} = T\left(1 - \frac{\Delta t^2}{12 N} \sum_{i=0}^{N-2} k_b\left(\frac{1}{m_i} + \frac{1}{m_{i+1}}\right)\right),$$
  gives `292.59 K` (`aSyn` 293 K), `322.55 K` (`aSyn` 323 K), `292.67 K` (`Hst5` 293 K), and `292.70 K` (`EK50` 293 K). Across all 63 clean original conditions, $\max|T_{\mathrm{kin}} - T_{\mathrm{LM}}| = 0.080\text{ K}$!
- **Potentials, cutoffs, `SIG[20]`, Nygaard (2017) constants, Debye $P(q)$, and Das–Pappu $\kappa$:** All match their published formulas; recomputed $\kappa$ matches every `EK50` label to $< 10^{-3}$.

### 3.2 Three Defects Found and Fixed

1. **Bug 1 — Corrupted hybrid `LAM[20]` stickiness table** (and $\le 0.02\text{ Da}$ rounding on `A, P, T, W` masses). Comparing `solve.cpp` against `KULL-Centre/CALVADOS` `calvados/data/residues.csv` (commit `1e3424934f61256df36b2c621ae438731580a0ed`) and the legacy C1/C2 table (`residues.csv`, commit `9db1b0d6`):
   - **13/20 match CALVADOS2** (truncated to 4 decimals): `R, N, D, C, Q, E, G, H, S, T, W, Y, V`.
   - **3/20 match CALVADOS1 verbatim:** `A` (`0.0011` vs. C2 `0.2743`, $\Delta = -0.2732$), `K` (`0.0586` vs. C2 `0.1790`, $\Delta = -0.1204$), `M` (`0.7460` vs. C2 `0.5308`, $\Delta = +0.2152$).
   - **3/20 are near-CALVADOS1:** `L` (`0.5401` vs. C2 `0.6440`, C1 `0.5563`), `F` (`0.9128` vs. C2 `0.8672`, C1 `0.9217`), `P` (`0.3756` vs. C2 `0.3593`, C1 `0.3730`).
   - **1/20 matches neither:** `I` (`0.1766` vs. C2 `0.5424`, C1 `0.6075`, $\Delta = -0.3658$).
   - **Fix:** Replaced `LAM[20]` and `MAS[20]` verbatim with official CALVADOS2 values from `calvados/data/residues.csv`.

2. **Bug 2 — Inverted C-terminus Henderson–Hasselbalch charge.** Line 75 of `solve.cpp` wrote `q[N-1] -= 1/(1+pow(10,pH-3.6))` (the *protonated* fraction rather than the deprotonated $-\mathrm{COO}^-$ fraction). At pH 7.4 this left the C-terminus essentially neutral (`-0.00016` instead of `-0.99984`), shifting net charge $Q$ by:
   - `aSyn` pH 7.4 (tasks 0, 15): `-8.164` $\to$ **`-9.163`** ($\Delta Q = -1.000\,e$).
   - `aSyn` pH 3.0 (task 14): `+14.204` $\to$ **`+14.803`** ($\Delta Q = +0.599\,e$).
   - `Hst5` pH 7.0 (task 1): `+6.546` $\to$ **`+5.547`** ($\Delta Q = -0.999\,e$).
   - `EK50` pH 7.0 (tasks 2–13): `+0.932` $\to$ **`-0.067`** ($\Delta Q = -0.999\,e$, removing a spurious $+1\,e$ net charge on the nominal charge-neutral polyampholytes).
   - **Fix:** Changed line 75 to `q[N-1] -= 1/(1+pow(10,3.6-pH))`.

3. **Bug 3 — Silent overlap acceptance in `init_chain()` (root cause of shard-15 blow-up).** After 1000 failed random-walk trials, `init_chain()` fell through and silently accepted the last colliding bead position ($r < 0.45\text{ nm}$). In our diagnostic reproduction, task 15 (`aSyn_pH7.4_323K`, `I = 0.050 M`) replica 1 immediately initialized with $r_{\min} = 0.2365\text{ nm}$, $U_0 = 129{,}293.35\text{ kJ mol}^{-1}$, and $\max|F| = 3.76\times 10^6\text{ kJ mol}^{-1}\text{ nm}^{-1}$, heating to $T_{\mathrm{kin,max}} = 1.345\times 10^{14}\text{ K}$ (`-O3`) and $1.315\times 10^{14}\text{ K}$ (`-O2`) at $t = 0.4\text{ ns}$. In the original run, an even tighter initial clash survived 10 ns of equilibration (`gamma = 0.01/ps`), yielding **`Rg = 5.339e15 nm`**, **`T_kin = 4.227e40 K`**, **`U = 7.411e40 kJ/mol`**, and **`2,983,260 / 62,094,260` histogram overflows**. Even `EK50` (`kappa = 0.020`, `I = 0.010 M`) spiked to `T_kin_max = 723 K` at `t = 0.2 ns` before cooling.
   - **Fix:** Restart chain generation (up to 200 attempts, deterministic clash-free zig-zag fallback) until all nonbonded pairs satisfy $r \ge 0.50\text{ nm}$, assert finite energy and $\max|F| < 10^4$, and fail closed on any non-finite value, $T_{\mathrm{kin}} > 20 T$, or $R_g > 50\text{ nm}$. Across 200 `aSyn` seeds (including the shard-15 `I = 0.050 M` family), worst-case `min_r = 0.5000 nm` and `max|F|_init = 1423.22`.

## 4. Corrected Fixed-Step Run Protocol

All 16 tasks × 4 ionic strengths (`64` conditions, `8` independent replicas/condition) were rerun deterministically with `solve_fixed.cpp` (compiled on NERSC Perlmutter, x86-64 AMD EPYC 7713, using **`g++ (SUSE Linux) 14.3.0`** [`gcc-native/14`]; see Section 9 for the GCC 13/14-safe `-fno-tree-vectorize` build command), `OMP_NUM_THREADS=8`, $\Delta t = 10\text{ fs}$, $\gamma = 0.01\text{ ps}^{-1}$, sampling every 100 steps, $P(q)$ every 20 samples, 8 equal production blocks for stationarity tracking:

- `Hst5` (task 1, `N = 24`): `eq = 200,000` (2 ns), `prod = 1,800,000` (18 ns/rep = 144 ns/condition).
- `EK50` (tasks 2–13, `N = 50`): `eq = 200,000` (2 ns), `prod = 400,000` (4 ns/rep = 32 ns/condition).
- `aSyn` (tasks 0, 14, 15, `N = 140`): `eq = 300,000` (3 ns), `prod = 500,000` (5 ns/rep = 40 ns/condition).

Result: **64/64 clean conditions**, `0` blow-ups, `0` histogram overflows, `init_min_r >= 0.500 nm`, `min_r_nonbond >= 0.372 nm`, `max_Tkin <= 624 K`, and ensemble mean $T_{\mathrm{kin}} - T_{\mathrm{LM}} = +0.301\text{ K}$ (max single-condition $|\Delta T| = 4.33\text{ K}$ over finite 32 ns sampling).

## 5. Differential Ablation and Termini Sensitivity

2×2 `LAM × C-term` ablation (8 replicas, identical seeds per sequence/salt):

| Case | pH | $I$ (M) | $Q$ ($e$) | `LAM` | `C-term` | $R_g$ (nm) | $R_h^{\mathrm{K}}$ (nm) | $T_{\mathrm{kin}}$ (K) |
|---|---:|---:|---:|---|---|---:|---:|---:|
| `Hst5_pH7.5_I0.150_fixed` | 7.5 | 0.150 | +4.9711 | CALVADOS2 | fixed | 1.3419 ± 0.0039 | 1.1665 | 292.68 |
| `Hst5_pH7.0_I0.040_fixed` | 7.0 | 0.040 | +5.5466 | CALVADOS2 | fixed | 1.3650 ± 0.0034 | 1.1764 | 293.54 |
| `Hst5_I0.010_oldLAM_oldC` | 7.0 | 0.010 | +6.5458 | old | old | 1.4548 ± 0.0033 | 1.2130 | 293.03 |
| `Hst5_I0.010_newLAM_oldC` | 7.0 | 0.010 | +6.5458 | CALVADOS2 | old | 1.4515 ± 0.0042 | 1.2110 | 289.95 |
| `Hst5_I0.010_oldLAM_newC` | 7.0 | 0.010 | +5.5466 | old | fixed | 1.3834 ± 0.0046 | 1.1845 | 293.04 |
| `Hst5_I0.010_newLAM_newC` | 7.0 | 0.010 | +5.5466 | CALVADOS2 | fixed | 1.3788 ± 0.0044 | 1.1814 | 292.37 |
| `EK02_I0.010_oldLAM_oldC` | 7.0 | 0.010 | +0.9322 | old | old | 2.2663 ± 0.0169 | 1.7800 | 293.23 |
| `EK02_I0.010_newLAM_oldC` | 7.0 | 0.010 | +0.9322 | CALVADOS2 | old | 2.2422 ± 0.0181 | 1.7651 | 294.24 |
| `EK02_I0.010_oldLAM_newC` | 7.0 | 0.010 | -0.0670 | old | fixed | 2.2761 ± 0.0110 | 1.7832 | 292.20 |
| `EK02_I0.010_newLAM_newC` | 7.0 | 0.010 | -0.0670 | CALVADOS2 | fixed | 2.2786 ± 0.0152 | 1.7764 | 290.54 |

- On **`Hst5` (`I = 0.010 M`)**, total shift (`newLAM_newC − oldLAM_oldC`) is `−0.0760 ± 0.0056 nm` (`−13.69σ`): Bug #2 (inverted C-terminus, `−0.0713 ± 0.0056 nm`, `−12.65σ`) accounts for ~94% of the shift, while the Bug #1 (`K, A` stickiness) contrasts alone are within `1σ` (`−0.0033 ± 0.0053 nm`, `−0.62σ` at old C-term; `−0.0046 ± 0.0064 nm`, `−0.73σ` at fixed C-term — not resolved individually at 144 ns).
- **Reconciliation of `EK50` (`kappa = 0.020`, `I = 0.010 M`) between Section 5 and Section 6 — effect unresolved:** Two separate corrected-code runs exist in the repository with different production lengths:
  - **Section 6 (`data/results_fixed_2.json.gz`):** `8` replicas, `eq = 200,000` (2 ns), **`prod = 400,000` (4 ns/rep = 32 ns total)**, $T_{\mathrm{kin}} = 293.205\text{ K}$, $R_g = 2.2374 \pm 0.0153\text{ nm}$. Against the long original run (`data/results_2.json.gz`: `32` replicas × `459,380,000` steps, `2.2886 ± 0.0002 nm`), this gives `−0.0512 ± 0.0153 nm` (`−2.24% ± 0.67%`, `−3.34σ`).
  - **Section 5 ablation (`data/convergence_checks.json.gz`, `EK02_I0.010_newLAM_newC`):** `8` replicas, `eq = 200,000` (2 ns), **`prod = 600,000` (6 ns/rep = 48 ns total)**, $T_{\mathrm{kin}} = 290.538\text{ K}$ (`−2.16 K` below $T_{\mathrm{LM}} = 292.70\text{ K}$), $R_g = 2.2786 \pm 0.0152\text{ nm}$. Against its paired 48 ns old-code run (`EK02_I0.010_oldLAM_oldC`: `2.2663 ± 0.0169 nm`, itself `−0.0223 ± 0.0169 nm` / `−1.32σ` below the long original run), this gives **`+0.0123 ± 0.0228 nm` (`+0.54σ`)**; all single-bug contrasts in this 2×2 table are also `< 1.6σ` (`LAM` at old C-term: `−0.0241 ± 0.0248 nm`, `−0.97σ`; `C-term` at old `LAM`: `+0.0099 ± 0.0202 nm`, `+0.49σ`; `LAM` at new C-term: `+0.0024 ± 0.0188 nm`, `+0.13σ`; `C-term` at new `LAM`: `+0.0364 ± 0.0237 nm`, `+1.54σ`).
  - **Consistency & status:** The two corrected-code runs differ by **`+0.0411 ± 0.0216 nm` (`+1.91σ`)**, consistent with finite-sampling variance over 32–48 ns. An inverse-variance-weighted pool of both fixed runs (`80 ns` total, assuming statistical independence — note the ablation driver script is not archived, so any shared seed prefix would make this pooled SE slightly optimistic) gives **`2.2582 ± 0.0108 nm`**, which sits **`−0.0305 ± 0.0108 nm` (`−1.33% ± 0.47%`, `−2.83σ`)** below the long original run (`data/results_2.json.gz`) and **`−0.0082 ± 0.0201 nm` (`−0.41σ`)** below the 48 ns ablation old-code run. Because neither contrast settles the sign at `3σ`, **the bug-fix effect on `EK50` (`kappa = 0.020`, `I = 0.010 M`) is unresolved at the present sampling.**
- Across the full 64-condition sweep (Section 6), the largest apparent percentage shift (`aSyn_pH7.4_293K`, `I = 0.010 M`: `−0.2760 ± 0.1025 nm`, `−8.72% ± 3.24%`) is **`2.69σ`** (not resolved at `3σ`); the largest **resolved (`>= 3σ`)** shifts are `aSyn_pH7.4_323K`, `I = 0.010 M` (`−0.2654 ± 0.0793 nm`, `−8.32% ± 2.48%`, `3.35σ`) and, in `EK50`, `kappa = 0.149`, `I = 0.050 M` (`−0.1391 ± 0.0116 nm`, `−7.92% ± 0.66%`, `12.04σ`) and `kappa = 0.300`, `I = 0.150 M` (`−0.1288 ± 0.0254 nm`, `−6.57% ± 1.30%`, `5.06σ`).

**Fixed-termini sensitivity on `Hst5` (`pH 7.0, 293 K`, `N-term = +1, C-term = -1, flexHis`):**

| $I$ (M) | $Q_{\mathrm{HH}}$ | $R_g^{\mathrm{HH}}$ (nm) | $Q_{\mathrm{fixedTerm}}$ | $R_g^{\mathrm{fixedTerm}}$ (nm) | $\Delta R_g$ (nm) |
|---:|---:|---:|---:|---:|---:|
| 0.010 | +5.5466 | 1.3771 ± 0.0070 | +5.6364 | 1.3839 ± 0.0025 | +0.0068 |
| 0.050 | +5.5466 | 1.3627 ± 0.0034 | +5.6364 | 1.3600 ± 0.0020 | -0.0028 |
| 0.150 | +5.5466 | 1.3416 ± 0.0029 | +5.6364 | 1.3471 ± 0.0053 | +0.0056 |
| 0.500 | +5.5466 | 1.3152 ± 0.0047 | +5.6364 | 1.3150 ± 0.0029 | -0.0002 |

The difference between Henderson–Hasselbalch termini and CALVADOS2 fixed termini at pH 7.0 is $\le 0.0068\text{ nm}$ ($< 0.5\%$).

## 6. Full 64-Condition Comparison (Original vs. Fixed CALVADOS2)

Combined standard errors are computed in quadrature as $\sigma_{\mathrm{comb}} = \sqrt{\sigma_{\mathrm{orig}}^2 + \sigma_{\mathrm{fixed}}^2}$, with relative-shift SE $100\,\sigma_{\mathrm{comb}}/R_g^{\mathrm{orig}}$ (within `0.0002%` of the full ratio delta method across all 63 non-blow-up conditions). Shifts with $|\Delta R_g|/\sigma_{\mathrm{comb}} < 3$ are marked **not resolved** (`<2σ` when below 2, `<3σ` when in $[2, 3)$) and are **not** claimed as established effects of the bug fixes.

| Task | Label | $T$ (K) | pH | $I$ (M) | $Q$ (orig $\to$ fixed) | $R_g^{\mathrm{orig}}$ (nm) | $R_g^{\mathrm{fixed}}$ (nm) | $\Delta R_g \pm \sigma_{\mathrm{comb}}$ (nm) | $\Delta R_g / R_g^{\mathrm{orig}}$ (%) | $|\Delta|/\sigma_{\mathrm{comb}}$ | Status | $\langle R_{ee}^2\rangle/\langle R_g^2\rangle$ | $R_h^{\mathrm{K}} / R_h^{\mathrm{N}}$ (nm) | $\nu_{\mathrm{fit}}^{\mathrm{fixed}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|
| T00 | `aSyn_pH7.4_293K` | 293 | 7.4 | 0.010 | -8.164 -> -9.163 | 3.1650 ± 0.0024 | 2.8890 ± 0.1025 | -0.2760 ± 0.1025 | -8.72 ± 3.24% | 2.69 | not resolved (<3σ) | 4.300 | 2.449 / 3.107 | +0.354 |
| T00 | `aSyn_pH7.4_293K` | 293 | 7.4 | 0.050 | -8.164 -> -9.163 | 3.5938 ± 0.0018 | 3.3404 ± 0.0671 | -0.2534 ± 0.0671 | -7.05 ± 1.87% | 3.78 | resolved | 6.097 | 2.651 / 3.340 | +0.497 |
| T00 | `aSyn_pH7.4_293K` | 293 | 7.4 | 0.150 | -8.164 -> -9.163 | 3.7694 ± 0.0018 | 3.6684 ± 0.0742 | -0.1010 ± 0.0742 | -2.68 ± 1.97% | 1.36 | not resolved (<2σ) | 6.326 | 2.773 / 3.493 | +0.567 |
| T00 | `aSyn_pH7.4_293K` | 293 | 7.4 | 0.500 | -8.164 -> -9.163 | 3.8055 ± 0.0014 | 3.7404 ± 0.0305 | -0.0651 ± 0.0305 | -1.71 ± 0.80% | 2.13 | not resolved (<3σ) | 6.581 | 2.810 / 3.520 | +0.582 |
| T01 | `Hst5_pH7.0_293K` | 293 | 7.0 | 0.010 | +6.546 -> +5.547 | 1.4576 ± 0.0001 | 1.3771 ± 0.0070 | -0.0806 ± 0.0070 | -5.53 ± 0.48% | 11.44 | resolved | 6.247 | 1.181 / 1.465 | +0.647 |
| T01 | `Hst5_pH7.0_293K` | 293 | 7.0 | 0.050 | +6.546 -> +5.547 | 1.4199 ± 0.0001 | 1.3627 ± 0.0034 | -0.0572 ± 0.0035 | -4.02 ± 0.24% | 16.56 | resolved | 6.263 | 1.176 / 1.462 | +0.636 |
| T01 | `Hst5_pH7.0_293K` | 293 | 7.0 | 0.150 | +6.546 -> +5.547 | 1.3803 ± 0.0001 | 1.3416 ± 0.0029 | -0.0387 ± 0.0029 | -2.81 ± 0.21% | 13.53 | resolved | 6.292 | 1.167 / 1.458 | +0.624 |
| T01 | `Hst5_pH7.0_293K` | 293 | 7.0 | 0.500 | +6.546 -> +5.547 | 1.3398 ± 0.0001 | 1.3152 ± 0.0047 | -0.0246 ± 0.0047 | -1.83 ± 0.35% | 5.23 | resolved | 6.320 | 1.157 / 1.453 | +0.607 |
| T02 | `EK50_kappa0.020_target0.02` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 2.2886 ± 0.0002 | 2.2374 ± 0.0153 | -0.0512 ± 0.0153 | -2.24 ± 0.67% | 3.34 | resolved* | 6.339 | 1.765 / 2.119 | +0.612 |
| T02 | `EK50_kappa0.020_target0.02` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 2.3076 ± 0.0003 | 2.2742 ± 0.0119 | -0.0334 ± 0.0119 | -1.45 ± 0.51% | 2.81 | not resolved (<3σ) | 6.574 | 1.779 / 2.130 | +0.626 |
| T02 | `EK50_kappa0.020_target0.02` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 2.3262 ± 0.0003 | 2.2879 ± 0.0140 | -0.0383 ± 0.0140 | -1.65 ± 0.60% | 2.74 | not resolved (<3σ) | 6.530 | 1.789 / 2.133 | +0.624 |
| T02 | `EK50_kappa0.020_target0.02` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.3446 ± 0.0003 | 2.2968 ± 0.0172 | -0.0478 ± 0.0172 | -2.04 ± 0.74% | 2.77 | not resolved (<3σ) | 6.660 | 1.796 / 2.136 | +0.629 |
| T03 | `EK50_kappa0.047_target0.05` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 2.2192 ± 0.0003 | 2.1642 ± 0.0097 | -0.0550 ± 0.0097 | -2.48 ± 0.44% | 5.67 | resolved | 5.905 | 1.725 / 2.096 | +0.598 |
| T03 | `EK50_kappa0.047_target0.05` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 2.2677 ± 0.0002 | 2.1825 ± 0.0225 | -0.0851 ± 0.0225 | -3.75 ± 0.99% | 3.78 | resolved | 6.129 | 1.739 / 2.102 | +0.601 |
| T03 | `EK50_kappa0.047_target0.05` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 2.3118 ± 0.0003 | 2.2809 ± 0.0208 | -0.0308 ± 0.0208 | -1.33 ± 0.90% | 1.48 | not resolved (<2σ) | 6.513 | 1.784 / 2.131 | +0.628 |
| T03 | `EK50_kappa0.047_target0.05` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.3471 ± 0.0002 | 2.3201 ± 0.0173 | -0.0271 ± 0.0173 | -1.15 ± 0.74% | 1.56 | not resolved (<2σ) | 6.643 | 1.803 / 2.143 | +0.633 |
| T04 | `EK50_kappa0.102_target0.10` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.9212 ± 0.0004 | 1.8851 ± 0.0086 | -0.0361 ± 0.0086 | -1.88 ± 0.45% | 4.19 | resolved | 4.632 | 1.599 / 1.996 | +0.467 |
| T04 | `EK50_kappa0.102_target0.10` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 2.0508 ± 0.0004 | 2.0325 ± 0.0277 | -0.0183 ± 0.0277 | -0.89 ± 1.35% | 0.66 | not resolved (<2σ) | 5.189 | 1.660 / 2.053 | +0.534 |
| T04 | `EK50_kappa0.102_target0.10` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 2.2504 ± 0.0003 | 2.1919 ± 0.0154 | -0.0585 ± 0.0154 | -2.60 ± 0.68% | 3.80 | resolved | 6.066 | 1.740 / 2.105 | +0.597 |
| T04 | `EK50_kappa0.102_target0.10` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.3517 ± 0.0003 | 2.3028 ± 0.0248 | -0.0488 ± 0.0248 | -2.08 ± 1.05% | 1.97 | not resolved (<2σ) | 6.536 | 1.794 / 2.138 | +0.627 |
| T05 | `EK50_kappa0.149_target0.15` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.6239 ± 0.0002 | 1.5269 ± 0.0103 | -0.0970 ± 0.0103 | -5.98 ± 0.64% | 9.40 | resolved | 1.988 | 1.451 / 1.832 | +0.187 |
| T05 | `EK50_kappa0.149_target0.15` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.7560 ± 0.0002 | 1.6169 ± 0.0115 | -0.1391 ± 0.0116 | -7.92 ± 0.66% | 12.04 | resolved | 2.951 | 1.493 / 1.879 | +0.288 |
| T05 | `EK50_kappa0.149_target0.15` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 2.0319 ± 0.0003 | 1.9090 ± 0.0173 | -0.1229 ± 0.0173 | -6.05 ± 0.85% | 7.13 | resolved | 4.970 | 1.618 / 2.007 | +0.488 |
| T05 | `EK50_kappa0.149_target0.15` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.2936 ± 0.0002 | 2.2431 ± 0.0081 | -0.0505 ± 0.0081 | -2.20 ± 0.36% | 6.20 | resolved | 6.783 | 1.768 / 2.120 | +0.619 |
| T06 | `EK50_kappa0.202_target0.20` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.6299 ± 0.0002 | 1.5712 ± 0.0098 | -0.0587 ± 0.0099 | -3.60 ± 0.60% | 5.96 | resolved | 5.193 | 1.467 / 1.854 | +0.335 |
| T06 | `EK50_kappa0.202_target0.20` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.7588 ± 0.0002 | 1.6765 ± 0.0097 | -0.0823 ± 0.0097 | -4.68 ± 0.55% | 8.47 | resolved | 5.572 | 1.513 / 1.907 | +0.401 |
| T06 | `EK50_kappa0.202_target0.20` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 2.0078 ± 0.0003 | 1.8801 ± 0.0183 | -0.1277 ± 0.0183 | -6.36 ± 0.91% | 6.97 | resolved | 5.814 | 1.604 / 1.995 | +0.483 |
| T06 | `EK50_kappa0.202_target0.20` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.3165 ± 0.0003 | 2.2731 ± 0.0219 | -0.0434 ± 0.0219 | -1.87 ± 0.95% | 1.98 | not resolved (<2σ) | 6.530 | 1.779 / 2.131 | +0.620 |
| T07 | `EK50_kappa0.300_target0.30` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.7104 ± 0.0004 | 1.6743 ± 0.0315 | -0.0360 ± 0.0315 | -2.11 ± 1.84% | 1.14 | not resolved (<2σ) | 3.887 | 1.479 / 1.910 | +0.418 |
| T07 | `EK50_kappa0.300_target0.30` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.7919 ± 0.0003 | 1.7456 ± 0.0204 | -0.0462 ± 0.0204 | -2.58 ± 1.14% | 2.26 | not resolved (<3σ) | 4.074 | 1.513 / 1.941 | +0.449 |
| T07 | `EK50_kappa0.300_target0.30` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.9595 ± 0.0003 | 1.8308 ± 0.0254 | -0.1288 ± 0.0254 | -6.57 ± 1.30% | 5.06 | resolved | 4.416 | 1.566 / 1.976 | +0.479 |
| T07 | `EK50_kappa0.300_target0.30` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.2732 ± 0.0003 | 2.2051 ± 0.0130 | -0.0682 ± 0.0130 | -3.00 ± 0.57% | 5.23 | resolved | 6.158 | 1.751 / 2.109 | +0.599 |
| T08 | `EK50_kappa0.398_target0.40` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.6459 ± 0.0001 | 1.6286 ± 0.0039 | -0.0173 ± 0.0039 | -1.05 ± 0.24% | 4.42 | resolved | 7.554 | 1.471 / 1.878 | +0.390 |
| T08 | `EK50_kappa0.398_target0.40` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.6848 ± 0.0001 | 1.6652 ± 0.0069 | -0.0195 ± 0.0069 | -1.16 ± 0.41% | 2.85 | not resolved (<3σ) | 7.357 | 1.491 / 1.896 | +0.400 |
| T08 | `EK50_kappa0.398_target0.40` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.7797 ± 0.0001 | 1.7361 ± 0.0086 | -0.0435 ± 0.0086 | -2.45 ± 0.48% | 5.05 | resolved | 6.885 | 1.533 / 1.929 | +0.414 |
| T08 | `EK50_kappa0.398_target0.40` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.2100 ± 0.0003 | 2.2055 ± 0.0342 | -0.0045 ± 0.0342 | -0.20 ± 1.55% | 0.13 | not resolved (<2σ) | 6.849 | 1.748 / 2.111 | +0.600 |
| T09 | `EK50_kappa0.500_target0.50` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.4650 ± 0.0001 | 1.4496 ± 0.0026 | -0.0154 ± 0.0026 | -1.05 ± 0.18% | 5.88 | resolved | 6.476 | 1.397 / 1.787 | +0.288 |
| T09 | `EK50_kappa0.500_target0.50` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.4928 ± 0.0001 | 1.4787 ± 0.0035 | -0.0142 ± 0.0035 | -0.95 ± 0.23% | 4.05 | resolved | 6.069 | 1.416 / 1.803 | +0.287 |
| T09 | `EK50_kappa0.500_target0.50` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.5951 ± 0.0001 | 1.5490 ± 0.0078 | -0.0461 ± 0.0078 | -2.89 ± 0.49% | 5.94 | resolved | 6.035 | 1.456 / 1.840 | +0.320 |
| T09 | `EK50_kappa0.500_target0.50` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.1953 ± 0.0003 | 2.0915 ± 0.0129 | -0.1038 ± 0.0129 | -4.73 ± 0.59% | 8.03 | resolved | 6.431 | 1.697 / 2.073 | +0.556 |
| T10 | `EK50_kappa0.602_target0.60` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.4473 ± 0.0001 | 1.4182 ± 0.0071 | -0.0292 ± 0.0071 | -2.01 ± 0.49% | 4.13 | resolved | 4.587 | 1.369 / 1.772 | +0.210 |
| T10 | `EK50_kappa0.602_target0.60` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.5128 ± 0.0002 | 1.4498 ± 0.0159 | -0.0630 ± 0.0159 | -4.17 ± 1.05% | 3.96 | resolved | 5.216 | 1.389 / 1.790 | +0.242 |
| T10 | `EK50_kappa0.602_target0.60` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.6673 ± 0.0002 | 1.6108 ± 0.0148 | -0.0565 ± 0.0148 | -3.39 ± 0.89% | 3.82 | resolved | 5.221 | 1.461 / 1.875 | +0.339 |
| T10 | `EK50_kappa0.602_target0.60` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.1215 ± 0.0003 | 2.0361 ± 0.0188 | -0.0855 ± 0.0188 | -4.03 ± 0.89% | 4.55 | resolved | 6.195 | 1.670 / 2.053 | +0.533 |
| T11 | `EK50_kappa0.702_target0.70` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.3854 ± 0.0001 | 1.3903 ± 0.0050 | +0.0049 ± 0.0050 | +0.36 ± 0.36% | 0.99 | not resolved (<2σ) | 4.364 | 1.352 / 1.756 | +0.093 |
| T11 | `EK50_kappa0.702_target0.70` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.4305 ± 0.0001 | 1.4407 ± 0.0072 | +0.0102 ± 0.0072 | +0.71 ± 0.50% | 1.42 | not resolved (<2σ) | 4.646 | 1.378 / 1.784 | +0.137 |
| T11 | `EK50_kappa0.702_target0.70` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.5555 ± 0.0002 | 1.5302 ± 0.0162 | -0.0253 ± 0.0162 | -1.63 ± 1.04% | 1.56 | not resolved (<2σ) | 5.744 | 1.422 / 1.833 | +0.226 |
| T11 | `EK50_kappa0.702_target0.70` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.0214 ± 0.0003 | 1.9395 ± 0.0146 | -0.0819 ± 0.0146 | -4.05 ± 0.72% | 5.61 | resolved | 6.178 | 1.635 / 2.018 | +0.461 |
| T12 | `EK50_kappa0.847_target0.85` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.4425 ± 0.0018 | 1.4355 ± 0.0092 | -0.0070 ± 0.0094 | -0.49 ± 0.65% | 0.75 | not resolved (<2σ) | 4.774 | 1.356 / 1.781 | +0.096 |
| T12 | `EK50_kappa0.847_target0.85` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.4663 ± 0.0006 | 1.4518 ± 0.0065 | -0.0145 ± 0.0065 | -0.99 ± 0.44% | 2.24 | not resolved (<3σ) | 4.992 | 1.370 / 1.790 | +0.108 |
| T12 | `EK50_kappa0.847_target0.85` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.5190 ± 0.0003 | 1.4944 ± 0.0051 | -0.0245 ± 0.0051 | -1.62 ± 0.34% | 4.79 | resolved | 5.199 | 1.403 / 1.812 | +0.152 |
| T12 | `EK50_kappa0.847_target0.85` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 1.8885 ± 0.0004 | 1.7963 ± 0.0261 | -0.0923 ± 0.0261 | -4.89 ± 1.38% | 3.54 | resolved | 5.748 | 1.573 / 1.958 | +0.356 |
| T13 | `EK50_kappa1.000_target1.00` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.3402 ± 0.0006 | 1.3397 ± 0.0157 | -0.0005 ± 0.0157 | -0.04 ± 1.17% | 0.03 | not resolved (<2σ) | 3.079 | 1.302 / 1.729 | -0.041 |
| T13 | `EK50_kappa1.000_target1.00` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.3681 ± 0.0006 | 1.3624 ± 0.0085 | -0.0057 ± 0.0085 | -0.42 ± 0.62% | 0.67 | not resolved (<2σ) | 3.055 | 1.319 / 1.742 | -0.028 |
| T13 | `EK50_kappa1.000_target1.00` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.4345 ± 0.0002 | 1.4183 ± 0.0086 | -0.0162 ± 0.0086 | -1.13 ± 0.60% | 1.89 | not resolved (<2σ) | 3.605 | 1.359 / 1.774 | +0.021 |
| T13 | `EK50_kappa1.000_target1.00` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 1.7663 ± 0.0004 | 1.7221 ± 0.0127 | -0.0442 ± 0.0127 | -2.50 ± 0.72% | 3.48 | resolved | 5.365 | 1.531 / 1.929 | +0.297 |
| T14 | `aSyn_pH3.0_293K` | 293 | 3.0 | 0.010 | +14.204 -> +14.803 | 4.1151 ± 0.0011 | 4.1037 ± 0.0545 | -0.0115 ± 0.0545 | -0.28 ± 1.32% | 0.21 | not resolved (<2σ) | 6.413 | 2.960 / 3.672 | +0.607 |
| T14 | `aSyn_pH3.0_293K` | 293 | 3.0 | 0.050 | +14.204 -> +14.803 | 4.0179 ± 0.0014 | 4.0366 ± 0.0430 | +0.0186 ± 0.0430 | +0.46 ± 1.07% | 0.43 | not resolved (<2σ) | 6.514 | 2.918 / 3.646 | +0.614 |
| T14 | `aSyn_pH3.0_293K` | 293 | 3.0 | 0.150 | +14.204 -> +14.803 | 3.9211 ± 0.0015 | 3.6916 ± 0.0372 | -0.2295 ± 0.0373 | -5.85 ± 0.95% | 6.16 | resolved | 6.092 | 2.816 / 3.493 | +0.558 |
| T14 | `aSyn_pH3.0_293K` | 293 | 3.0 | 0.500 | +14.204 -> +14.803 | 3.8346 ± 0.0010 | 3.7772 ± 0.0530 | -0.0574 ± 0.0530 | -1.50 ± 1.38% | 1.08 | not resolved (<2σ) | 6.509 | 2.823 / 3.531 | +0.587 |
| T15 | `aSyn_pH7.4_323K` | 323 | 7.4 | 0.010 | -8.164 -> -9.163 | 3.1918 ± 0.0025 | 2.9263 ± 0.0793 | -0.2654 ± 0.0793 | -8.32 ± 2.48% | 3.35 | resolved | 4.091 | 2.483 / 3.122 | +0.348 |
| T15 | `aSyn_pH7.4_323K` | 323 | 7.4 | 0.050 | -8.164 -> -9.163 | 5.34e15 (BLOW-UP) | 3.4427 ± 0.0795 | N/A | N/A | N/A | blow-up restored | 5.799 | 2.691 / 3.395 | +0.511 |
| T15 | `aSyn_pH7.4_323K` | 323 | 7.4 | 0.150 | -8.164 -> -9.163 | 3.8112 ± 0.0011 | 3.6317 ± 0.0546 | -0.1795 ± 0.0546 | -4.71 ± 1.43% | 3.29 | resolved | 6.185 | 2.778 / 3.472 | +0.552 |
| T15 | `aSyn_pH7.4_323K` | 323 | 7.4 | 0.500 | -8.164 -> -9.163 | 3.8422 ± 0.0015 | 3.7488 ± 0.0520 | -0.0934 ± 0.0520 | -2.43 ± 1.35% | 1.80 | not resolved (<2σ) | 6.285 | 2.817 / 3.526 | +0.578 |

\*`T02 EK50_kappa0.020_target0.02` at `I = 0.010 M` reaches `3.34σ` in the Section 6 comparison alone (`prod = 400,000`, `32 ns`), **but is not confirmed by the separate 48 ns Section 5 paired ablation** (`2.2786 ± 0.0152 nm`, `+0.0123 ± 0.0228 nm`, `+0.54σ`; IVW pool vs. original `−0.0305 ± 0.0108 nm`, `−2.83σ`). As detailed in Section 5, the bug-fix effect sign at this condition is **unresolved**.

**Summary across the 63 non-blow-up conditions (`19/63 < 2σ`, `27/63 < 3σ`, `36/63 >= 3σ` — all 36 resolved shifts negative; all 3 positive point estimates are `< 1.5σ`):**
- **All 63 conditions (includes 27 unresolved shifts):**
  - Maximum $|\Delta R_g / R_g^{\mathrm{orig}}|$: `8.72% ± 3.24%` (`−0.2760 ± 0.1025 nm`, `2.69σ`, `aSyn_pH7.4_293K`, `I = 0.010 M`) — **not resolved at `3σ`**.
  - Median $|\Delta R_g / R_g^{\mathrm{orig}}|$: `2.24% ± 0.67%` (`−0.0512 ± 0.0153 nm`, `3.34σ` in Section 6 alone, `T02 EK50_kappa0.020_target0.02`, `I = 0.010 M`) — **unresolved in Section 5 vs. Section 6 reconciliation** (see above). Median $|\Delta R_g|$ is `0.0478 ± 0.0172 nm` (`2.77σ`, `T02`, `I = 0.500 M`, **not resolved**).
  - Mean $|\Delta R_g / R_g^{\mathrm{orig}}|$: `2.88% ± 0.13%` (signed mean `−2.83% ± 0.13%`; mean $|\Delta R_g| = 0.0652 ± 0.0037\text{ nm}$, signed mean `−0.0641 ± 0.0037 nm`; quadrature SE assuming independent conditions).
- **Resolved subset only ($|\Delta R_g|/\sigma_{\mathrm{comb}} \ge 3$, `36/63` conditions; `36` negative, `0` positive):**
  - Maximum $|\Delta R_g / R_g^{\mathrm{orig}}|$: `8.32% ± 2.48%` (`−0.2654 ± 0.0793 nm`, `3.35σ`, `aSyn_pH7.4_323K`, `I = 0.010 M`).
  - Median $|\Delta R_g / R_g^{\mathrm{orig}}|$: `3.68% ± 0.58%` (mean of ranks 18 and 19: `T06 I=0.010 M` `3.60%` and `T03 I=0.050 M` `3.75%`).
  - Mean $|\Delta R_g / R_g^{\mathrm{orig}}|$: `3.87% ± 0.15%` (mean $|\Delta R_g| = 0.0835 ± 0.0040\text{ nm}$; quadrature SE assuming independent conditions).
- Shard 15 `I = 0.050 M` is restored from `5.34e15 nm` to `3.4427 ± 0.0795 nm`.

## 7. Comparison with Verified Literature and Experimental Data

1. **Histatin 5 (`Hst5`) — in-sample consistency check** (in CALVADOS2 training set, Table 1 of Tesei & Lindorff-Larsen 2023, `doi:10.12688/openreseurope.14967.2`: 293 K, $c_s = 0.15\text{ M}$, pH 7.5, $R_g = 1.38 \pm 0.05\text{ nm}$, ref. 45 [Jephthah et al. 2019]; also compared against Pesce & Lindorff-Larsen 2023, *J. Phys. Chem. B* 127:6277–6286, `doi:10.1021/acs.jpcb.3c01862`; data `KULL-Centre/_2023_Pesce_Hst5`, `SAXS_exp/saxs_293K.txt.bift`, commit `020207093134d421cc94df9a72f4720cd38b9f59`, pH 7.5, $I \approx 0.150\text{ M}$):

   Weighted Guinier fits ($q \in [0.10, q_{\max}]\text{ nm}^{-1}$):

   | $q$ range ($\mathrm{nm}^{-1}$) | Points | $R_g^{\mathrm{exp}}$ (nm) | $q_{\max} R_g$ | $\chi^2_{\mathrm{red}}$ |
   |---|---:|---:|---:|---:|
   | [0.10, 0.70] | 128 | 1.3950 ± 0.0129 | 0.98 | 0.88 |
   | [0.10, 0.80] | 149 | 1.3668 ± 0.0093 | 1.09 | 0.93 |
   | [0.10, 0.90] | 170 | 1.3540 ± 0.0070 | 1.22 | 0.94 |
   | [0.10, 1.00] | 192 | 1.3331 ± 0.0055 | 1.33 | 1.05 |

   - Because `Hst5` at `(293 K, 0.15 M, pH 7.5)` is included in the CALVADOS2 training set (Table 1 of `doi:10.12688/openreseurope.14967.2`), this agreement is an **in-sample consistency check**, not an independent out-of-sample test. Fixed CALVADOS2 at the matching condition (`Hst5`, pH 7.5, $I = 0.150\text{ M}$, 293 K; $Q = +4.9711$) gives **$R_g = 1.3419 \pm 0.0039\text{ nm}$**: `−0.038 nm` (`−2.8%`, `−0.76σ` combined) relative to the Table 1 value `1.38 ± 0.05 nm`, and within `0.012–0.025 nm` (`0.9%–1.8%`) of the $q_{\max} = 0.80$–$0.90\text{ nm}^{-1}$ Guinier fits (`0.053 nm` / `3.8%` below `qmax = 0.70 nm^-1`; `+0.009 nm` / `+0.7%` above `qmax = 1.00 nm^-1`). Note that the original buggy pH 7.0 `I = 0.150 M` result (`1.3803 nm`) appeared *artificially closer* to `1.38 nm` due to error cancellation between the inverted C-terminus (`+1.0 e`), lowered `K/A` stickiness, and pH 7.0 vs. 7.5 histidine ionization (`7` His residues).
   - **Comparison with published CALVADOS2 `Hst5` simulations (Pesce & Lindorff-Larsen 2023, `doi:10.1021/acs.jpcb.3c01862`, Table S1):** In addition to the SAXS curve cited above, Pesce & Lindorff-Larsen (2023) ran CALVADOS2 (`IDRLab` Google Colab implementation) on `Hst5` across the SAXS/NMR buffer conditions. Table S1 (verified in the authors' open bioRxiv preprint SI, `doi:10.1101/2023.03.04.531094v2`, *Supporting Figures and Tables*, p. 10) reports:

     | Condition | Pesce & Lindorff-Larsen (2023) Table S1 $R_g$ (nm) | Our fixed CALVADOS2 at `293 K` $R_g$ (nm) | $\Delta R_g$ (ours − Table S1, nm) | $|\Delta|/\sigma_{\mathrm{comb}}$ |
     |---|---:|---:|---:|---:|
     | pH 7.0, `40 mM` | `1.290 ± 0.008` | `1.3650 ± 0.0034` | `+0.0750 ± 0.0087` (`+5.8%`) | `8.62` |
     | pH 7.0, `150 mM` | `1.278 ± 0.008` | `1.3416 ± 0.0029` | `+0.0636 ± 0.0085` (`+5.0%`) | `7.48` |
     | pH 7.5, `40 mM` | `1.287 ± 0.008` | not simulated | — | — |
     | pH 7.5, `150 mM` | `1.282 ± 0.008` | `1.3419 ± 0.0039` | `+0.0599 ± 0.0089` (`+4.7%`) | `6.71` |

     Both studies agree that shifting pH from `7.0` to `7.5` at `150 mM` has negligible effect (`+0.0040 ± 0.0113 nm`, `+0.35σ` in Table S1 vs. `+0.0003 ± 0.0049 nm`, `+0.07σ` here). At pH 7.0 from `40` to `150 mM`, Table S1 contracts by `−0.0120 ± 0.0113 nm` (`−0.9%`, `−1.06σ`), while our `293 K` runs contract by `−0.0234 ± 0.0045 nm` (`−1.7%`, `−5.26σ`; and `−0.0618 ± 0.0085 nm`, `−7.31σ` over `10 → 500 mM`). However, our absolute $R_g$ values are systematically **`+0.060` to `+0.075 nm` (`+4.7%` to `+5.8%`, `6.7–8.6σ`) larger** than Table S1. Because Table S1 does not print the simulation temperature, histidine titration mode, or mass-weighted vs. geometric $R_g$ convention (and the `IDRLab` run files are not archived in `KULL-Centre/_2023_Pesce_Hst5`), we flag this systematic offset as unreconciled rather than attributing it to a specific setting.

2. **$\alpha$-Synuclein (`αSyn`) — in-sample consistency check at neutral pH, published CALVADOS2 ionic-strength series, and pH 3.0 failure mode:**
   - **Neutral pH (in-sample consistency check):** `αSyn` at `(293 K, c_s = 0.2 M, pH 7.4, Rg = 3.55 ± 0.1 nm)` is **also in the CALVADOS2 training set** (Table 1 of Tesei & Lindorff-Larsen 2023, `doi:10.12688/openreseurope.14967.2`, ref. 59 [Ahmed et al. 2021]). A separate earlier literature study (`Uversky, Li & Fink 2001`, *J. Biol. Chem.* 276:10737–10744) reports `Rg = 4.0 ± 0.1 nm` (`40 ± 1 Å`). Fixed CALVADOS2 at pH 7.4, 293 K, $I = 0.150\text{ M}$ (closest simulated ionic strength to $0.2\text{ M}$; $0.500\text{ M}$ gives $3.7404 \pm 0.0305\text{ nm}$) yields **$3.6684 \pm 0.0742\text{ nm}$** — **`+0.118 nm` (`+3.3%`, `+0.95σ` combined) vs. the Table 1 training-set value `3.55 ± 0.1 nm`**, and **`−0.332 nm` (`−8.3%`, `−2.66σ`) vs. the Uversky et al. (2001) value `4.0 ± 0.1 nm`**. Because `αSyn` is in the CALVADOS2 training set, the neutral-pH agreement is an **in-sample consistency check**, not an independent test. At low salt ($I = 0.010\text{ M}$), N–C charge-asymmetry attraction compacts `aSyn` to `2.889 ± 0.102 nm` ($\nu = 0.354$); screening with salt expands it monotonically to `3.740 ± 0.030 nm` at $0.500\text{ M}$.
   - **Comparison with published CALVADOS2 `αSyn` ionic-strength simulations (Dewison et al. 2025, *J. Am. Chem. Soc.* 147(44):40519–40536, `doi:10.1021/jacs.5c12366`, open-access `PMC12593362`):** Dewison, Taylor, Brockwell & Radford (2025) combined FIDA hydrodynamic radii with single-chain CALVADOS2 simulations (`310 K`, pH 7.4, `700 ps` eq, `350 ns` prod, `5000` frames) of full-length `αSynFL` and splice variants (`αSynΔ3`, `αSynΔ5`, `αSynΔ3Δ5`) across ionic strengths (with `49 mM` IS corresponding to `20 mM` sodium phosphate, `0 mM` NaCl). Experimentally, `αSynFL` compacts from $R_h = 3.28 \pm 0.03\text{ nm}$ (`400 mM` NaCl) to $3.05 \pm 0.02\text{ nm}$ (`0 mM` NaCl), whereas exon-5-deleted `αSynΔ5` (missing 10 acidic residues) shows virtually no salt-driven compaction (`2.91 ± 0.02` vs. `2.88 ± 0.01 nm`); their CALVADOS2 series reproduces low-salt compaction with $\nu < 0.5$ for `αSynFL`/`αSynΔ3` versus $\nu = 0.54$ for `αSynΔ5`/`αSynΔ3Δ5`. Our fixed `aSyn` pH 7.4 runs reproduce the same qualitative low-salt compaction and monotonic expansion at both `293 K` ($2.889 \pm 0.102 \to 3.740 \pm 0.030\text{ nm}$, $\nu = 0.354 \to 0.582$, $R_h^{\mathrm{N}} = 3.107 \to 3.520\text{ nm}$, $R_h^{\mathrm{K}} = 2.449 \to 2.810\text{ nm}$) and `323 K` ($2.926 \pm 0.079 \to 3.749 \pm 0.052\text{ nm}$, $\nu = 0.348 \to 0.578$, $R_h^{\mathrm{N}} = 3.122 \to 3.526\text{ nm}$, $R_h^{\mathrm{K}} = 2.483 \to 2.817\text{ nm}$). At `I = 0.050 M` (closest to their `49 mM` IS), we obtain $\nu = 0.497$ (`293 K`) / `0.511` (`323 K`) and $R_h^{\mathrm{N}} = 3.340\text{ nm}$ / $3.395\text{ nm}$ (vs. FIDA `3.05 ± 0.02 nm`, while self-term-free $R_h^{\mathrm{K}} = 2.651$–`2.691 nm` lies below FIDA). *(Note: Table S13 $R_g$ values in `ja5c12366_si_001.pdf` were not opened because ACS returned HTTP 403 and the PMC PDF viewer was PoW-gated; comparison uses main-text FIDA $R_h$ and CALVADOS2 $\nu$/compaction findings verified in `PMC12593362` XML.)*
   - **pH 3.0 failure mode:** `Uversky, Li & Fink (2001)` reports strong compaction to $R_g = 3.0 \pm 0.1\text{ nm}$ (`30 ± 1 Å`). Fixed-pKa Henderson–Hasselbalch CALVADOS2 predicts the **opposite direction** (**`3.69–4.10 nm`** at `Q = +14.803`, expanding with decreasing salt), because uniform repulsion from protonated `15 K + 1 H + N-term` lacks site-specific $\mathrm{p}K_a$ shifts, secondary-structure propensity, and molten-globule hydrophobic collapse.

3. **Separate literature context — CALVADOS2 proteome-scale benchmark (`Tesei et al. 2024`, *Nature*, `doi:10.1038/s41586-023-07004-5`; `KULL-Centre/_2023_Tesei_IDRome`, `md_simulations/data/tests/rg_test_data.csv`, commit `9beeb94b09b753a47375905ff8e4cb715092c7ae`):**
   - Independently computed across the 65 held-out proteins in that repository's test table: median $|\Delta R_g / R_g^{\mathrm{exp}}| = 6.35\%$, mean $= 8.44\%$, $\mathrm{RMSE} = 0.407\text{ nm}$, Pearson $r = 0.9401$, reduced $\chi^2 = 76.02$. These figures are cited strictly as **background out-of-sample benchmark context**: `Hst5` and `αSyn` are **not** evaluated against this held-out error distribution as independent tests, because both appear in the CALVADOS2 training set (Table 1 of `doi:10.12688/openreseurope.14967.2`).

4. **Das & Pappu (2013) charge-patterning physics (`PNAS` 110:13392–13397, `doi:10.1073/pnas.1304749110`):**
   - Across `EK50` ($\kappa \in [0.020, 1.000]$, `Q = -0.067`), low-salt ($I = 0.010\text{ M}$) $R_g$ drops from `2.237 ± 0.015 nm` (Section 6; Section 5 48 ns ablation gives `2.279 ± 0.015 nm`, $\nu = 0.612$, $\langle R_{ee}^2\rangle/\langle R_g^2\rangle = 6.34$ in Sec. 6) to `1.340 ± 0.016 nm` (hairpin collapse, $\langle R_{ee}^2\rangle/\langle R_g^2\rangle = 3.08$), while high salt ($0.500\text{ M}$) screens the diblock attraction and expands $\kappa = 1.000$ to `1.722 ± 0.013 nm`.

5. **What is new relative to the closest published CALVADOS2 studies:**
   - We do **not** claim novelty for `αSyn` low-salt compaction ($\nu < 0.5$ at low salt / salt-induced expansion; previously shown with CALVADOS2 and FIDA by Dewison et al. 2025, `doi:10.1021/jacs.5c12366`), nor for weak `Hst5` pH 7.0–7.5 / `40–150 mM` sensitivity (previously simulated with CALVADOS2 in Pesce & Lindorff-Larsen 2023, `doi:10.1021/acs.jpcb.3c01862`, Table S1), nor for `Hst5`/`αSyn` neutral-pH experimental agreement (both are in the CALVADOS2 training set, Table 1 of `doi:10.12688/openreseurope.14967.2`).
   - Relative to those studies, the **new contributions** of this partial result are:
     1. **Forensic audit, root-cause reproduction, and patch of three concrete implementation bugs** in a standalone C++ single-chain CALVADOS2 solver (hybrid `LAM[20]`, inverted C-terminus Henderson–Hasselbalch charge, and silent overlap acceptance causing the shard-15 `5.34e15 nm` blow-up), plus the exact Leimkuhler–Matthews BAOAB kinetic-temperature trace diagnostic (`max|T_kin - T_LM| = 0.080 K`).
     2. **Controlled quantification (with full combined SEs and `< 3σ` resolution flags)** of those bugs across a unified 64-condition grid adding `αSyn` pH 3.0 (not in Dewison et al. 2025), a wider 50× `Hst5` salt span (`0.010–0.500 M` vs. `40–150 mM` in Pesce & Lindorff-Larsen 2023 Table S1, plus `2×2` bug ablation and HH vs. fixed-termini check), and the 12-variant Das–Pappu `EK50` series ($\kappa \in [0.020, 1.000]$).
     3. **Self-contained pure-stdlib verification** (`verify.sh` / `verify.py`) with manifest SHA-256 sealing, `8/8` real-observable tamper tests, and a verified GCC 13/14-safe build command (`-fno-tree-vectorize`).

6. **Context on related models:** CALVADOS1 (`Tesei et al. 2021`, *PNAS* 118:e2111696118, `doi:10.1073/pnas.2111696118`) and CALVADOS2 (`Tesei & Lindorff-Larsen 2023`, *Open Research Europe* 2:94, `doi:10.12688/openreseurope.14967.2`) provide physics-based ensembles across conditions; sequence-only deep predictors such as ALBATROSS (`Lotthammer et al. 2024`, *Nature Methods* 21:465–476, `doi:10.1038/s41592-023-02159-5`) accelerate proteome-scale property prediction without explicit salt/pH/temperature Hamiltonian control.

## 8. Honest Scope Limits

- **Unresolved bug-fix shifts at finite sampling:** Because the fixed rerun uses `40 ns/condition` (`aSyn`), `32 ns/condition` (`EK50`; `48 ns` in Sec. 5 ablation), and `144 ns/condition` (`Hst5`), **19/63** before/after shifts are `< 2σ` and **27/63** are `< 3σ` (including the headline max `T00 aSyn_pH7.4_293K`, `I = 0.010 M`, `−0.2760 ± 0.1025 nm`, `2.69σ`), and `EK50 (kappa = 0.020, I = 0.010 M)` has opposite-signed apparent shifts between Section 6 (`−0.0512 ± 0.0153 nm` vs. original) and the Section 5 ablation (`+0.0123 ± 0.0228 nm` vs. paired 48 ns old-code run; IVW pool vs. original `−0.0305 ± 0.0108 nm`, `−2.83σ`). Shifts `< 3σ` and `EK50 (kappa = 0.020, I = 0.010 M)` are explicitly treated as unresolved; this also accounts for the small non-monotonic fluctuation in `aSyn pH 3.0` between `I = 0.150 M` (`3.692 ± 0.037 nm`) and `I = 0.500 M` (`3.777 ± 0.053 nm`).
- **Unreconciled `Hst5` offset vs. Pesce & Lindorff-Larsen (2023) Table S1:** Our fixed `293 K` `Hst5` `Rg` (`1.342–1.365 nm`) lies `+0.060` to `+0.075 nm` (`6.7–8.6σ`) above Table S1 (`1.278–1.290 ± 0.008 nm`); Table S1 does not specify temperature, His titration mode, or mass-weighting.
- **In-sample status of `Hst5` and `αSyn`:** Both `Hst5` (293 K, 0.15 M, pH 7.5, $R_g = 1.38 \pm 0.05\text{ nm}$) and `αSyn` (293 K, 0.2 M, pH 7.4, $R_g = 3.55 \pm 0.1\text{ nm}$) are in the CALVADOS2 training set (Table 1 of Tesei & Lindorff-Larsen 2023, `doi:10.12688/openreseurope.14967.2`), so their neutral-pH comparisons are in-sample consistency checks rather than independent out-of-sample tests.
- **Partial result only:** Tests three protein systems (`aSyn`, `Hst5`, `EK50` patterning series) under a single residue-level implicit-solvent model; does not resolve `PC-789` broadly across folded–disordered multidomain proteins, post-translational modifications, NMR chemical shifts/PREs/RDCs, or explicit-solvent water/ion-specific effects.
- **Apparent negative $\nu_{\mathrm{fit}}$ on segregated hairpins:** For `EK50` $\kappa = 1.000$ at $I = 0.010$–$0.050\text{ M}$, the `E25–K25` hairpin bends back so $R_{ij}$ turns over before $|i-j| = 45$, making a naive power-law fit over $5 \le |i-j| \le 45$ negative (`-0.041`, `-0.028`).
- **Off-diagonal Kirkwood $R_h^{\mathrm{K}}$:** Omits the bead hydrodynamic self-term ($N^{-1} a^{-1}$), so $R_h^{\mathrm{K}} < R_h^{\mathrm{N}}$ systematically.
- **Missing pH 3.0 collapse & unmodeled chemistry:** Fixed-$\mathrm{p}K_a$ HH misses site-specific $\mathrm{p}K_a$ shifts and secondary structure, causing the qualitative mismatch for `aSyn` at pH 3.0.
- **Direct SAXS $I(q)$ forward model not fitted:** Only Debye form factor $P(q)$ of $C_\alpha$ beads (without hydration-layer scattering or residue form factors) is computed; comparisons to `saxs_293K.txt.bift` use weighted Guinier $R_g$.

## 9. Verification & Reproducibility

### Building `data/solve_fixed.cpp.gz` (GCC 13 and GCC 14+)

The stored results (`data/results_fixed_0.json.gz`–`data/results_fixed_15.json.gz`) and `data/convergence_checks.json.gz` were compiled on NERSC Perlmutter (x86-64, AMD EPYC 7713) with **`g++ (SUSE Linux) 14.3.0`** (`gcc-native/14`). Use the following portable build command on both GCC 13 and GCC 14+:

```bash
g++ -O3 -march=native -fno-tree-vectorize -fopenmp -std=c++17 solve_fixed.cpp -o solve_fixed
```

**Why `-fno-tree-vectorize` is required on GCC 13 (and safe on GCC 14+):**
- Line 113 of `solve_fixed.cpp` guards the harmonic bond loop with `_Pragma("GCC novector")` to work around a GCC auto-vectorizer miscompilation of the adjacent-bead force update (`F[3*(i+1)+a] += ...; F[3*i+a] -= ...`). GCC supports `novector` only starting in **GCC 14**.
- Without `-fno-tree-vectorize`, **GCC 13.2.1** (`gcc-native/13.2`, x86-64 AMD EPYC 7713) ignores the pragma and reproduces the miscompilation (`max|F_fd - F| = 7.042e+15`, `NVE drift = 1.023e+49 kJ/mol`, and an `Hst5` smoke run aborts with `FATAL numerical instability: U=1.530e+39 rg=1.476e+17 Tkin=3.681e+40 (T=293.0)`, exit code 2). Stripping `_Pragma("GCC novector")` on GCC 14.3.0 produces the exact same `7.042e+15` failure; ASan+UBSan (`-O1 -g -fsanitize=address,undefined`) on GCC 14.3.0 reports zero undefined-behavior or memory errors.
- Adding `-fno-tree-vectorize` restores `max|F_fd - F| = 5.105e-08` (`rel = 1.554e-10`) and `NVE drift = 3.460e-03 kJ/mol` (`E0 = 122.726 kJ/mol`) on both **GCC 13.2.1** and **GCC 14.3.0**, runs `Hst5` cleanly on GCC 13.2.1 (`0` overflows), and produces **byte-identical** `Hst5` smoke-run JSON output to the stored-results build on GCC 14.3.0. (Line 10 of `data/solve_fixed.cpp.gz` retains its original build comment without `-fno-tree-vectorize` so the archived source stays byte-identical to the stored-results build, SHA-256 `7754b67edb76b2dffc9a43313a6a4c12f9e4c643ae9a09be61a4890df6c2e18f`. Note that GCC 12.3.0 fails to compile line 333 due to missing `#include <tuple>`, so GCC 13+ with `-fno-tree-vectorize` is the verified build range.)

### Verifier

Run `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (pure Python 3 stdlib, compatible with Python 3.6+). It verifies all 36 SHA-256 entries in `data/manifest.json`, parses `LAM`/`SIG`/`MAS`/C-term expressions directly from `data/solve.cpp.gz` and `data/solve_fixed.cpp.gz`, checks Debye/Bjerrum lengths, Henderson–Hasselbalch charges, Das–Pappu $\kappa$, the Leimkuhler–Matthews BAOAB kinetic-temperature trace formula, the exact Lagrange identity $\langle R_g^2\rangle = N^{-2} \sum_{s=1}^{N-1}(N-s)\langle R_s^2\rangle$, Debye–Guinier small-$q$ scattering, Nygaard (2017) $R_h$, OLS $\nu_{\mathrm{fit}}$, histogram normalization/mean, physical trends, Pesce (2023) SAXS agreement, combined-SE shift-resolution counts (`19/63 < 2σ`, `27/63 < 3σ`, `36/63 >= 3σ`), `EK50 (kappa = 0.020, I = 0.010 M)` Section 5 vs. Section 6 reconciliation, FD/NVE/init checks, and rejects **`8/8` real-observable tamper tests**. Output (`check_output.txt`, SHA-256 `5dcb1fe56aaa6e28c486d648cc99369dff957ab53a20365c9c58425becc1616c`) is byte-identical across repeated runs.
