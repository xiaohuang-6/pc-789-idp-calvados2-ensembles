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

- On **`Hst5` (`I = 0.010 M`)**, Bug #2 (inverted C-terminus, $\Delta R_g = -0.0714\text{ nm}$) accounts for ~94% of the total $-0.0760\text{ nm}$ shift; Bug #1 (`K, A` stickiness) adds $-0.0033\text{ nm}$ to $-0.0046\text{ nm}$.
- On **`EK50` (`kappa = 0.020`, `I = 0.010 M`)**, the individual shifts are comparable to the 48 ns statistical SE (`±0.011–0.018 nm`), whereas in the full 64-condition sweep across `aSyn` (rich in `A, K, L, I, M, F, P`) and intermediate-$\kappa$ `EK50` (`kappa = 0.15–0.50`, `I = 0.15 M`), fixing Bugs 1–2 shifts $R_g$ by up to **$-0.276\text{ nm}$ ($-8.72\%$)** (`aSyn_pH7.4_293K`, `I = 0.010 M`) and **$-0.129\text{ nm}$ ($-6.6\%$)** (`EK50`, `kappa = 0.300`, `I = 0.150 M`).

**Fixed-termini sensitivity on `Hst5` (`pH 7.0, 293 K`, `N-term = +1, C-term = -1, flexHis`):**

| $I$ (M) | $Q_{\mathrm{HH}}$ | $R_g^{\mathrm{HH}}$ (nm) | $Q_{\mathrm{fixedTerm}}$ | $R_g^{\mathrm{fixedTerm}}$ (nm) | $\Delta R_g$ (nm) |
|---:|---:|---:|---:|---:|---:|
| 0.010 | +5.5466 | 1.3771 ± 0.0070 | +5.6364 | 1.3839 ± 0.0025 | +0.0068 |
| 0.050 | +5.5466 | 1.3627 ± 0.0034 | +5.6364 | 1.3600 ± 0.0020 | -0.0028 |
| 0.150 | +5.5466 | 1.3416 ± 0.0029 | +5.6364 | 1.3471 ± 0.0053 | +0.0056 |
| 0.500 | +5.5466 | 1.3152 ± 0.0047 | +5.6364 | 1.3150 ± 0.0029 | -0.0002 |

The difference between Henderson–Hasselbalch termini and CALVADOS2 fixed termini at pH 7.0 is $\le 0.0068\text{ nm}$ ($< 0.5\%$).

## 6. Full 64-Condition Comparison (Original vs. Fixed CALVADOS2)

| Task | Label | $T$ (K) | pH | $I$ (M) | $Q$ (orig $\to$ fixed) | $R_g^{\mathrm{orig}}$ (nm) | $R_g^{\mathrm{fixed}}$ (nm) | $\Delta R_g$ (%) | $\langle R_{ee}^2\rangle/\langle R_g^2\rangle$ | $R_h^{\mathrm{K}} / R_h^{\mathrm{N}}$ (nm) | $\nu_{\mathrm{fit}}^{\mathrm{fixed}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T00 | `aSyn_pH7.4_293K` | 293 | 7.4 | 0.010 | -8.164 -> -9.163 | 3.1650 ± 0.0024 | 2.8890 ± 0.1025 | -0.2760 (-8.72%) | 4.300 | 2.449 / 3.107 | +0.354 |
| T00 | `aSyn_pH7.4_293K` | 293 | 7.4 | 0.050 | -8.164 -> -9.163 | 3.5938 ± 0.0018 | 3.3404 ± 0.0671 | -0.2534 (-7.05%) | 6.097 | 2.651 / 3.340 | +0.497 |
| T00 | `aSyn_pH7.4_293K` | 293 | 7.4 | 0.150 | -8.164 -> -9.163 | 3.7694 ± 0.0018 | 3.6684 ± 0.0742 | -0.1011 (-2.68%) | 6.326 | 2.773 / 3.493 | +0.567 |
| T00 | `aSyn_pH7.4_293K` | 293 | 7.4 | 0.500 | -8.164 -> -9.163 | 3.8055 ± 0.0014 | 3.7404 ± 0.0305 | -0.0651 (-1.71%) | 6.581 | 2.810 / 3.520 | +0.582 |
| T01 | `Hst5_pH7.0_293K` | 293 | 7.0 | 0.010 | +6.546 -> +5.547 | 1.4576 ± 0.0001 | 1.3771 ± 0.0070 | -0.0805 (-5.53%) | 6.247 | 1.181 / 1.465 | +0.647 |
| T01 | `Hst5_pH7.0_293K` | 293 | 7.0 | 0.050 | +6.546 -> +5.547 | 1.4199 ± 0.0001 | 1.3627 ± 0.0034 | -0.0571 (-4.02%) | 6.263 | 1.176 / 1.462 | +0.636 |
| T01 | `Hst5_pH7.0_293K` | 293 | 7.0 | 0.150 | +6.546 -> +5.547 | 1.3803 ± 0.0001 | 1.3416 ± 0.0029 | -0.0387 (-2.81%) | 6.292 | 1.167 / 1.458 | +0.624 |
| T01 | `Hst5_pH7.0_293K` | 293 | 7.0 | 0.500 | +6.546 -> +5.547 | 1.3398 ± 0.0001 | 1.3152 ± 0.0047 | -0.0246 (-1.83%) | 6.320 | 1.157 / 1.453 | +0.607 |
| T02 | `EK50_kappa0.020_target0.02` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 2.2886 ± 0.0002 | 2.2374 ± 0.0153 | -0.0512 (-2.24%) | 6.339 | 1.765 / 2.119 | +0.612 |
| T02 | `EK50_kappa0.020_target0.02` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 2.3076 ± 0.0003 | 2.2742 ± 0.0119 | -0.0334 (-1.45%) | 6.574 | 1.779 / 2.130 | +0.626 |
| T02 | `EK50_kappa0.020_target0.02` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 2.3262 ± 0.0003 | 2.2879 ± 0.0140 | -0.0383 (-1.65%) | 6.530 | 1.789 / 2.133 | +0.624 |
| T02 | `EK50_kappa0.020_target0.02` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.3446 ± 0.0003 | 2.2968 ± 0.0172 | -0.0478 (-2.04%) | 6.660 | 1.796 / 2.136 | +0.629 |
| T03 | `EK50_kappa0.047_target0.05` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 2.2192 ± 0.0003 | 2.1642 ± 0.0097 | -0.0550 (-2.48%) | 5.905 | 1.725 / 2.096 | +0.598 |
| T03 | `EK50_kappa0.047_target0.05` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 2.2677 ± 0.0002 | 2.1825 ± 0.0225 | -0.0852 (-3.75%) | 6.129 | 1.739 / 2.102 | +0.601 |
| T03 | `EK50_kappa0.047_target0.05` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 2.3118 ± 0.0003 | 2.2809 ± 0.0208 | -0.0308 (-1.33%) | 6.513 | 1.784 / 2.131 | +0.628 |
| T03 | `EK50_kappa0.047_target0.05` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.3471 ± 0.0002 | 2.3201 ± 0.0173 | -0.0271 (-1.15%) | 6.643 | 1.803 / 2.143 | +0.633 |
| T04 | `EK50_kappa0.102_target0.10` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.9212 ± 0.0004 | 1.8851 ± 0.0086 | -0.0362 (-1.88%) | 4.632 | 1.599 / 1.996 | +0.467 |
| T04 | `EK50_kappa0.102_target0.10` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 2.0508 ± 0.0004 | 2.0325 ± 0.0277 | -0.0183 (-0.89%) | 5.189 | 1.660 / 2.053 | +0.534 |
| T04 | `EK50_kappa0.102_target0.10` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 2.2504 ± 0.0003 | 2.1919 ± 0.0154 | -0.0585 (-2.60%) | 6.066 | 1.740 / 2.105 | +0.597 |
| T04 | `EK50_kappa0.102_target0.10` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.3517 ± 0.0003 | 2.3028 ± 0.0248 | -0.0488 (-2.08%) | 6.536 | 1.794 / 2.138 | +0.627 |
| T05 | `EK50_kappa0.149_target0.15` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.6239 ± 0.0002 | 1.5269 ± 0.0103 | -0.0970 (-5.98%) | 1.988 | 1.451 / 1.832 | +0.187 |
| T05 | `EK50_kappa0.149_target0.15` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.7560 ± 0.0002 | 1.6169 ± 0.0115 | -0.1391 (-7.92%) | 2.951 | 1.493 / 1.879 | +0.288 |
| T05 | `EK50_kappa0.149_target0.15` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 2.0319 ± 0.0003 | 1.9090 ± 0.0173 | -0.1229 (-6.05%) | 4.970 | 1.618 / 2.007 | +0.488 |
| T05 | `EK50_kappa0.149_target0.15` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.2936 ± 0.0002 | 2.2431 ± 0.0081 | -0.0505 (-2.20%) | 6.783 | 1.768 / 2.120 | +0.619 |
| T06 | `EK50_kappa0.202_target0.20` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.6299 ± 0.0002 | 1.5712 ± 0.0098 | -0.0587 (-3.60%) | 5.193 | 1.467 / 1.854 | +0.335 |
| T06 | `EK50_kappa0.202_target0.20` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.7588 ± 0.0002 | 1.6765 ± 0.0097 | -0.0823 (-4.68%) | 5.572 | 1.513 / 1.907 | +0.401 |
| T06 | `EK50_kappa0.202_target0.20` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 2.0078 ± 0.0003 | 1.8801 ± 0.0183 | -0.1277 (-6.36%) | 5.814 | 1.604 / 1.995 | +0.483 |
| T06 | `EK50_kappa0.202_target0.20` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.3165 ± 0.0003 | 2.2731 ± 0.0219 | -0.0434 (-1.87%) | 6.530 | 1.779 / 2.131 | +0.620 |
| T07 | `EK50_kappa0.300_target0.30` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.7104 ± 0.0004 | 1.6743 ± 0.0315 | -0.0360 (-2.11%) | 3.887 | 1.479 / 1.910 | +0.418 |
| T07 | `EK50_kappa0.300_target0.30` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.7919 ± 0.0003 | 1.7456 ± 0.0204 | -0.0462 (-2.58%) | 4.074 | 1.513 / 1.941 | +0.449 |
| T07 | `EK50_kappa0.300_target0.30` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.9595 ± 0.0003 | 1.8308 ± 0.0254 | -0.1288 (-6.57%) | 4.416 | 1.566 / 1.976 | +0.479 |
| T07 | `EK50_kappa0.300_target0.30` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.2732 ± 0.0003 | 2.2051 ± 0.0130 | -0.0682 (-3.00%) | 6.158 | 1.751 / 2.109 | +0.599 |
| T08 | `EK50_kappa0.398_target0.40` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.6459 ± 0.0001 | 1.6286 ± 0.0039 | -0.0173 (-1.05%) | 7.554 | 1.471 / 1.878 | +0.390 |
| T08 | `EK50_kappa0.398_target0.40` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.6848 ± 0.0001 | 1.6652 ± 0.0069 | -0.0196 (-1.16%) | 7.357 | 1.491 / 1.896 | +0.400 |
| T08 | `EK50_kappa0.398_target0.40` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.7797 ± 0.0001 | 1.7361 ± 0.0086 | -0.0435 (-2.45%) | 6.885 | 1.533 / 1.929 | +0.414 |
| T08 | `EK50_kappa0.398_target0.40` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.2100 ± 0.0003 | 2.2055 ± 0.0342 | -0.0045 (-0.20%) | 6.849 | 1.748 / 2.111 | +0.600 |
| T09 | `EK50_kappa0.500_target0.50` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.4650 ± 0.0001 | 1.4496 ± 0.0026 | -0.0154 (-1.05%) | 6.476 | 1.397 / 1.787 | +0.288 |
| T09 | `EK50_kappa0.500_target0.50` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.4928 ± 0.0001 | 1.4787 ± 0.0035 | -0.0142 (-0.95%) | 6.069 | 1.416 / 1.803 | +0.287 |
| T09 | `EK50_kappa0.500_target0.50` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.5951 ± 0.0001 | 1.5490 ± 0.0078 | -0.0461 (-2.89%) | 6.035 | 1.456 / 1.840 | +0.320 |
| T09 | `EK50_kappa0.500_target0.50` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.1953 ± 0.0003 | 2.0915 ± 0.0129 | -0.1038 (-4.73%) | 6.431 | 1.697 / 2.073 | +0.556 |
| T10 | `EK50_kappa0.602_target0.60` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.4473 ± 0.0001 | 1.4182 ± 0.0071 | -0.0292 (-2.01%) | 4.587 | 1.369 / 1.772 | +0.210 |
| T10 | `EK50_kappa0.602_target0.60` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.5128 ± 0.0002 | 1.4498 ± 0.0159 | -0.0630 (-4.17%) | 5.216 | 1.389 / 1.790 | +0.242 |
| T10 | `EK50_kappa0.602_target0.60` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.6673 ± 0.0002 | 1.6108 ± 0.0148 | -0.0565 (-3.39%) | 5.221 | 1.461 / 1.875 | +0.339 |
| T10 | `EK50_kappa0.602_target0.60` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.1215 ± 0.0003 | 2.0361 ± 0.0188 | -0.0855 (-4.03%) | 6.195 | 1.670 / 2.053 | +0.533 |
| T11 | `EK50_kappa0.702_target0.70` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.3854 ± 0.0001 | 1.3903 ± 0.0050 | +0.0049 (+0.36%) | 4.364 | 1.352 / 1.756 | +0.093 |
| T11 | `EK50_kappa0.702_target0.70` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.4305 ± 0.0001 | 1.4407 ± 0.0072 | +0.0102 (+0.71%) | 4.646 | 1.378 / 1.784 | +0.137 |
| T11 | `EK50_kappa0.702_target0.70` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.5555 ± 0.0002 | 1.5302 ± 0.0162 | -0.0253 (-1.63%) | 5.744 | 1.422 / 1.833 | +0.226 |
| T11 | `EK50_kappa0.702_target0.70` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 2.0214 ± 0.0003 | 1.9395 ± 0.0146 | -0.0819 (-4.05%) | 6.178 | 1.635 / 2.018 | +0.461 |
| T12 | `EK50_kappa0.847_target0.85` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.4425 ± 0.0018 | 1.4355 ± 0.0092 | -0.0070 (-0.49%) | 4.774 | 1.356 / 1.781 | +0.096 |
| T12 | `EK50_kappa0.847_target0.85` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.4663 ± 0.0006 | 1.4518 ± 0.0065 | -0.0145 (-0.99%) | 4.992 | 1.370 / 1.790 | +0.108 |
| T12 | `EK50_kappa0.847_target0.85` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.5190 ± 0.0003 | 1.4944 ± 0.0051 | -0.0245 (-1.62%) | 5.199 | 1.403 / 1.812 | +0.152 |
| T12 | `EK50_kappa0.847_target0.85` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 1.8885 ± 0.0004 | 1.7963 ± 0.0261 | -0.0923 (-4.89%) | 5.748 | 1.573 / 1.958 | +0.356 |
| T13 | `EK50_kappa1.000_target1.00` | 293 | 7.0 | 0.010 | +0.932 -> -0.067 | 1.3402 ± 0.0006 | 1.3397 ± 0.0157 | -0.0005 (-0.04%) | 3.079 | 1.302 / 1.729 | -0.041 |
| T13 | `EK50_kappa1.000_target1.00` | 293 | 7.0 | 0.050 | +0.932 -> -0.067 | 1.3681 ± 0.0006 | 1.3624 ± 0.0085 | -0.0057 (-0.42%) | 3.055 | 1.319 / 1.742 | -0.028 |
| T13 | `EK50_kappa1.000_target1.00` | 293 | 7.0 | 0.150 | +0.932 -> -0.067 | 1.4345 ± 0.0002 | 1.4183 ± 0.0086 | -0.0162 (-1.13%) | 3.605 | 1.359 / 1.774 | +0.021 |
| T13 | `EK50_kappa1.000_target1.00` | 293 | 7.0 | 0.500 | +0.932 -> -0.067 | 1.7663 ± 0.0004 | 1.7221 ± 0.0127 | -0.0442 (-2.50%) | 5.365 | 1.531 / 1.929 | +0.297 |
| T14 | `aSyn_pH3.0_293K` | 293 | 3.0 | 0.010 | +14.204 -> +14.803 | 4.1151 ± 0.0011 | 4.1037 ± 0.0545 | -0.0115 (-0.28%) | 6.413 | 2.960 / 3.672 | +0.607 |
| T14 | `aSyn_pH3.0_293K` | 293 | 3.0 | 0.050 | +14.204 -> +14.803 | 4.0179 ± 0.0014 | 4.0366 ± 0.0430 | +0.0186 (+0.46%) | 6.514 | 2.918 / 3.646 | +0.614 |
| T14 | `aSyn_pH3.0_293K` | 293 | 3.0 | 0.150 | +14.204 -> +14.803 | 3.9211 ± 0.0015 | 3.6916 ± 0.0372 | -0.2295 (-5.85%) | 6.092 | 2.816 / 3.493 | +0.558 |
| T14 | `aSyn_pH3.0_293K` | 293 | 3.0 | 0.500 | +14.204 -> +14.803 | 3.8346 ± 0.0010 | 3.7772 ± 0.0530 | -0.0574 (-1.50%) | 6.509 | 2.823 / 3.531 | +0.587 |
| T15 | `aSyn_pH7.4_323K` | 323 | 7.4 | 0.010 | -8.164 -> -9.163 | 3.1918 ± 0.0025 | 2.9263 ± 0.0793 | -0.2654 (-8.32%) | 4.091 | 2.483 / 3.122 | +0.348 |
| T15 | `aSyn_pH7.4_323K` | 323 | 7.4 | 0.050 | -8.164 -> -9.163 | 5.34e15 (BLOW-UP) | 3.4427 ± 0.0795 | N/A | 5.799 | 2.691 / 3.395 | +0.511 |
| T15 | `aSyn_pH7.4_323K` | 323 | 7.4 | 0.150 | -8.164 -> -9.163 | 3.8112 ± 0.0011 | 3.6317 ± 0.0546 | -0.1795 (-4.71%) | 6.185 | 2.778 / 3.472 | +0.552 |
| T15 | `aSyn_pH7.4_323K` | 323 | 7.4 | 0.500 | -8.164 -> -9.163 | 3.8422 ± 0.0015 | 3.7488 ± 0.0520 | -0.0934 (-2.43%) | 6.285 | 2.817 / 3.526 | +0.578 |

Across the 63 non-blow-up conditions: median $|\Delta R_g / R_g^{\mathrm{orig}}| = 2.24\%$, mean $= 2.88\%$, max $= 8.72\%$ (`aSyn_pH7.4_293K`, `I = 0.010 M`). Shard 15 `I = 0.050 M` is restored from `5.34e15 nm` to `3.4427 ± 0.0795 nm`.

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

2. **$\alpha$-Synuclein (`αSyn`) — in-sample consistency check at neutral pH vs. pH 3.0 failure mode:**
   - **Neutral pH (in-sample consistency check):** `αSyn` at `(293 K, c_s = 0.2 M, pH 7.4, Rg = 3.55 ± 0.1 nm)` is **also in the CALVADOS2 training set** (Table 1 of Tesei & Lindorff-Larsen 2023, `doi:10.12688/openreseurope.14967.2`, ref. 59 [Ahmed et al. 2021]). A separate earlier literature study (`Uversky, Li & Fink 2001`, *J. Biol. Chem.* 276:10737–10744) reports `Rg = 4.0 ± 0.1 nm` (`40 ± 1 Å`). Fixed CALVADOS2 at pH 7.4, 293 K, $I = 0.150\text{ M}$ (closest simulated ionic strength to $0.2\text{ M}$; $0.500\text{ M}$ gives $3.7404 \pm 0.0305\text{ nm}$) yields **$3.6684 \pm 0.0742\text{ nm}$** — **`+0.118 nm` (`+3.3%`, `+0.95σ` combined) vs. the Table 1 training-set value `3.55 ± 0.1 nm`**, and **`−0.332 nm` (`−8.3%`) vs. the Uversky et al. (2001) value `4.0 ± 0.1 nm`**. Because `αSyn` is in the CALVADOS2 training set, the neutral-pH agreement is an **in-sample consistency check**, not an independent test. At low salt ($I = 0.010\text{ M}$), N–C charge-asymmetry attraction compacts `aSyn` to `2.889 ± 0.102 nm` ($\nu = 0.354$); screening with salt expands it monotonically to `3.740 ± 0.030 nm` at $0.500\text{ M}$.
   - **pH 3.0 failure mode:** `Uversky, Li & Fink (2001)` reports strong compaction to $R_g = 3.0 \pm 0.1\text{ nm}$ (`30 ± 1 Å`). Fixed-pKa Henderson–Hasselbalch CALVADOS2 predicts the **opposite direction** (**`3.69–4.10 nm`** at `Q = +14.803`, expanding with decreasing salt), because uniform repulsion from protonated `15 K + 1 H + N-term` lacks site-specific $\mathrm{p}K_a$ shifts, secondary-structure propensity, and molten-globule hydrophobic collapse.

3. **Separate literature context — CALVADOS2 proteome-scale benchmark (`Tesei et al. 2024`, *Nature*, `doi:10.1038/s41586-023-07004-5`; `KULL-Centre/_2023_Tesei_IDRome`, `md_simulations/data/tests/rg_test_data.csv`, commit `9beeb94b09b753a47375905ff8e4cb715092c7ae`):**
   - Independently computed across the 65 held-out proteins in that repository's test table: median $|\Delta R_g / R_g^{\mathrm{exp}}| = 6.35\%$, mean $= 8.44\%$, $\mathrm{RMSE} = 0.407\text{ nm}$, Pearson $r = 0.9401$, reduced $\chi^2 = 76.02$. These figures are cited strictly as **background out-of-sample benchmark context**: `Hst5` and `αSyn` are **not** evaluated against this held-out error distribution as independent tests, because both appear in the CALVADOS2 training set (Table 1 of `doi:10.12688/openreseurope.14967.2`).

4. **Das & Pappu (2013) charge-patterning physics (`PNAS` 110:13392–13397, `doi:10.1073/pnas.1304749110`):**
   - Across `EK50` ($\kappa \in [0.020, 1.000]$, `Q = -0.067`), low-salt ($I = 0.010\text{ M}$) $R_g$ drops from `2.237 ± 0.015 nm` ($\nu = 0.613$, $\langle R_{ee}^2\rangle/\langle R_g^2\rangle = 6.34$) to `1.340 ± 0.016 nm` (hairpin collapse, $\langle R_{ee}^2\rangle/\langle R_g^2\rangle = 3.08$), while high salt ($0.500\text{ M}$) screens the diblock attraction and expands $\kappa = 1.000$ to `1.722 ± 0.013 nm`.

5. **Context on related models:** CALVADOS1 (`Tesei et al. 2021`, *PNAS* 118:e2111696118, `doi:10.1073/pnas.2111696118`) and CALVADOS2 (`Tesei & Lindorff-Larsen 2023`, *Open Research Europe* 2:94, `doi:10.12688/openreseurope.14967.2`) provide physics-based ensembles across conditions; sequence-only deep predictors such as ALBATROSS (`Lotthammer et al. 2024`, *Nature Methods* 21:465–476, `doi:10.1038/s41592-023-02159-5`) accelerate proteome-scale property prediction without explicit salt/pH/temperature Hamiltonian control.

## 8. Honest Scope Limits

- **In-sample status of `Hst5` and `αSyn`:** Both `Hst5` (293 K, 0.15 M, pH 7.5, $R_g = 1.38 \pm 0.05\text{ nm}$) and `αSyn` (293 K, 0.2 M, pH 7.4, $R_g = 3.55 \pm 0.1\text{ nm}$) are in the CALVADOS2 training set (Table 1 of Tesei & Lindorff-Larsen 2023, `doi:10.12688/openreseurope.14967.2`), so their neutral-pH comparisons are in-sample consistency checks rather than independent out-of-sample tests.
- **Partial result only:** Tests three protein systems (`aSyn`, `Hst5`, `EK50` patterning series) under a single residue-level implicit-solvent model; does not resolve `PC-789` broadly across folded–disordered multidomain proteins, post-translational modifications, NMR chemical shifts/PREs/RDCs, or explicit-solvent water/ion-specific effects.
- **Finite production length in the fixed rerun:** `aSyn` (`40 ns/condition`) and `EK50` (`32 ns/condition`) have replica SEs `0.003–0.102 nm` (compared with `0.0001–0.0025 nm` in the much longer original run); this accounts for the small non-monotonic fluctuation in `aSyn pH 3.0` between `I = 0.150 M` (`3.692 ± 0.037 nm`) and `I = 0.500 M` (`3.777 ± 0.053 nm`).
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

Run `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (pure Python 3 stdlib, compatible with Python 3.6+). It verifies all 36 SHA-256 entries in `data/manifest.json`, parses `LAM`/`SIG`/`MAS`/C-term expressions directly from `data/solve.cpp.gz` and `data/solve_fixed.cpp.gz`, checks Debye/Bjerrum lengths, Henderson–Hasselbalch charges, Das–Pappu $\kappa$, the Leimkuhler–Matthews BAOAB kinetic-temperature trace formula, the exact Lagrange identity $\langle R_g^2\rangle = N^{-2} \sum_{s=1}^{N-1}(N-s)\langle R_s^2\rangle$, Debye–Guinier small-$q$ scattering, Nygaard (2017) $R_h$, OLS $\nu_{\mathrm{fit}}$, histogram normalization/mean, physical trends, Pesce (2023) SAXS agreement, FD/NVE/init checks, and rejects **`8/8` real-observable tamper tests**. Output (`check_output.txt`, SHA-256 `ced2cce23707601610ea647cd5071f4350592ebd82210443262d06b951d8e481`) is byte-identical across repeated runs.
