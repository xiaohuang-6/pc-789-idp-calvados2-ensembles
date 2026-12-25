#!/usr/bin/env python3
"""Pure-stdlib verifier for PC-789 (CALVADOS2 IDP conformational ensembles).

Audits:
  1. SHA-256 manifest integrity for all files in data/.
  2. Source-level parameter & charge verification of solve.cpp (original original)
     and solve_fixed.cpp (official CALVADOS2 lambdas/masses, fixed C-term HH,
     clash-free init_chain).
  3. Independent electrostatics (Debye length, Bjerrum length), Henderson-Hasselbalch
     net charge, and Das-Pappu kappa checks.
  4. Analytical Leimkuhler-Matthews (2013) BAOAB harmonic-chain kinetic-temperature
     prediction via exact trace Tr(M^-1 H) = sum_i k * (1/m_i + 1/m_{i+1}).
  5. Exact polymer-physics identities on every clean condition:
     - Lagrange identity: <Rg^2> == (1/N^2) * sum_{s=1}^{N-1} (N - s) <R_s^2>
     - Cauchy-Schwarz: Rg_rms >= Rg_mean
     - Debye-Guinier small-q scattering: P(q_0) matches 1 - (q_0 * Rg_rms)^2 / 3
     - Nygaard et al. (2017) Rg->Rh relation
     - OLS Flory scaling exponent nu_fit from Rij_rms_vs_sep_nm (5 <= s <= N-5)
     - Histogram normalization and mean consistency
     - Contact probabilities in [0, 1] and positive pair distances
  6. Reproduction of all 3 original defects (hybrid LAM, inverted C-term HH,
     shard-15 I=0.050 M overlap blow-up) and verification of the fixed 16-task rerun.
  7. Physical trend checks (Hst5, aSyn pH 7.4/3.0, EK50 patterning), Pesce &
     Lindorff-Larsen (2023) SAXS comparison, and convergence/ablation checks.
  8. 8 fail-closed tamper tests perturbing real observables in memory.
"""
import copy
import gzip
import hashlib
import json
import math
import os
import re
import sys

AA = "ARNDCQEGHILKMFPSTWYV"
# Official CALVADOS2 parameters (KULL-Centre/CALVADOS calvados/data/residues.csv,
# commit 1e3424934f61256df36b2c621ae438731580a0ed)
LAM_C2 = {
    "A": 0.2743297969040348, "R": 0.7307624767517166, "N": 0.4255859009787713, "D": 0.0416040480605567,
    "C": 0.5615435099141777, "Q": 0.3934318551056041, "E": 0.0006935460962935, "G": 0.7058843733666401,
    "H": 0.4663667290557992, "I": 0.5423623610671892, "L": 0.6440005007782226, "K": 0.1790211738990582,
    "M": 0.5308481134337497, "F": 0.8672358982062975, "P": 0.3593126576364644, "S": 0.4625416811611541,
    "T": 0.3713162976273964, "W": 0.9893764740371644, "Y": 0.9774611449343455, "V": 0.2083769608174481,
}
SIG_C2 = {
    "A": 0.504, "R": 0.656, "N": 0.568, "D": 0.558, "C": 0.548, "Q": 0.602, "E": 0.592, "G": 0.450,
    "H": 0.608, "I": 0.618, "L": 0.618, "K": 0.636, "M": 0.618, "F": 0.636, "P": 0.556, "S": 0.518,
    "T": 0.562, "W": 0.678, "Y": 0.646, "V": 0.586,
}
MW_C2 = {
    "A": 71.07, "R": 156.19, "N": 114.10, "D": 115.09, "C": 103.14, "Q": 128.13, "E": 129.11, "G": 57.05,
    "H": 137.14, "I": 113.16, "L": 113.16, "K": 128.17, "M": 131.20, "F": 147.18, "P": 97.12, "S": 87.08,
    "T": 101.11, "W": 186.22, "Y": 163.18, "V": 99.13,
}
LAM_W5_EXPECTED = [
    0.0011, 0.7307, 0.4255, 0.0417, 0.5612, 0.3934, 0.0006, 0.7058, 0.4663, 0.1766,
    0.5401, 0.0586, 0.7460, 0.9128, 0.3756, 0.4625, 0.3710, 0.9890, 0.9774, 0.2083,
]
KB_BOND = 8033.0
DT_PS = 0.01


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gz_json(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def load_gz_text(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return f.read()


def check_finite(obj, path=""):
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            if isinstance(v, (float, dict, list)):
                check_finite(v, f"{path}[{i}]")


def parse_cpp_array(src, name):
    m = re.search(rf"static const D {name}\[20\]\s*=\s*\{{([^}}]+)\}};", src)
    if not m:
        raise ValueError(f"Array {name}[20] not found in C++ source")
    vals = [float(x.strip()) for x in m.group(1).split(",") if x.strip()]
    if len(vals) != 20:
        raise ValueError(f"Array {name} length {len(vals)} != 20")
    return vals


def electrostatics(T, I):
    er = 5321.0 / T + 233.76 - 0.9297 * T + 1.417e-3 * T * T - 8.292e-7 * T * T * T
    lB = 16710.0 / (er * T)
    kap = math.sqrt(8.0 * math.pi * lB * 0.602214076 * I)
    return lB, 1.0 / kap


def net_charge_hh(seq, pH, invert_cterm):
    q = 0.0
    for a in seq:
        if a == "K":
            q += 1.0 / (1.0 + 10.0 ** (pH - 10.5))
        elif a == "R":
            q += 1.0
        elif a == "D":
            q -= 1.0 / (1.0 + 10.0 ** (3.9 - pH))
        elif a == "E":
            q -= 1.0 / (1.0 + 10.0 ** (4.1 - pH))
        elif a == "H":
            q += 1.0 / (1.0 + 10.0 ** (pH - 6.0))
    q += 1.0 / (1.0 + 10.0 ** (pH - 8.0))
    q -= 1.0 / (1.0 + 10.0 ** ((pH - 3.6) if invert_cterm else (3.6 - pH)))
    return q


def kappa_g(seq, g):
    n = len(seq)
    fp = sum(c in "KR" for c in seq) / n
    fm = sum(c in "ED" for c in seq) / n
    st = (fp - fm) ** 2 / (fp + fm) if (fp + fm) > 0 else 0.0
    nb = n - g + 1
    d = 0.0
    for b in range(nb):
        bl = seq[b : b + g]
        p = sum(c in "KR" for c in bl) / g
        m = sum(c in "ED" for c in bl) / g
        sb = (p - m) ** 2 / (p + m) if (p + m) > 0 else 0.0
        d += (sb - st) ** 2
    return d / nb


def das_pappu_kappa(seq):
    ne = sum(c in "ED" for c in seq)
    ref = "E" * ne + "K" * (len(seq) - ne)
    return 0.5 * (kappa_g(seq, 5) / kappa_g(ref, 5) + kappa_g(seq, 6) / kappa_g(ref, 6))


def baoab_tkin_pred(seq, T):
    # Exact Leimkuhler-Matthews (2013) harmonic-chain BAOAB kinetic-temperature shift
    # along the N-1 longitudinal bond modes: Tr(M^-1 H) = sum_{i=0}^{N-2} k*(1/m_i + 1/m_{i+1}).
    m = [MW_C2[c] for c in seq]
    m[0] += 2.0
    m[-1] += 16.0
    tr_w2 = sum(KB_BOND * (1.0 / m[i] + 1.0 / m[i + 1]) for i in range(len(m) - 1))
    return T * (1.0 - (tr_w2 * DT_PS * DT_PS / 4.0) / (3.0 * len(m)))


def nygaard_rh_nm(N, Rg_rms_nm):
    RgA = Rg_rms_nm * 10.0
    a1, a2, a3 = 0.216, 4.06, 0.821
    return RgA / (a1 * (RgA - a2 * (N ** 0.33)) / (N ** 0.6 - N ** 0.33) + a3) / 10.0


def fit_nu(rij_rms, N):
    xs, ys = [], []
    for s in range(5, N - 4):
        xs.append(math.log(s))
        ys.append(math.log(rij_rms[s - 1]))
    np_ = len(xs)
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    nu = (np_ * sxy - sx * sy) / (np_ * sxx - sx * sx)
    b0 = math.exp((sy - nu * sx) / np_)
    return nu, b0


def verify_condition_physics(c, invert_cterm, is_fixed, tag):
    """Verify all exact physics invariants for one clean condition; return Tkin - Tpred."""
    N = c["N"]
    seq = c["seq"]
    if len(seq) != N:
        raise ValueError(f"{tag}: seq length {len(seq)} != N={N}")
    lB_p, lD_p = electrostatics(c["T_K"], c["ionic_strength_M"])
    if abs(c["bjerrum_nm"] - lB_p) > 1.5e-3:
        raise ValueError(f"{tag}: bjerrum_nm={c['bjerrum_nm']} vs pred={lB_p:.5f}")
    if abs(c["debye_length_nm"] - lD_p) > 2e-3:
        raise ValueError(f"{tag}: debye_length_nm={c['debye_length_nm']} vs pred={lD_p:.5f}")
    q_p = net_charge_hh(seq, c["pH"], invert_cterm=invert_cterm)
    if abs(c["net_charge"] - q_p) > 1.5e-3:
        raise ValueError(f"{tag}: net_charge={c['net_charge']} vs pred={q_p:.5f}")

    # Cauchy-Schwarz: sqrt(<Rg^2>) >= <Rg>
    if c["Rg_rms_nm"] + 1e-5 < c["Rg_nm"]:
        raise ValueError(f"{tag}: Rg_rms={c['Rg_rms_nm']} < Rg={c['Rg_nm']}")

    # Exact Lagrange identity: <Rg^2> = (1/N^2) * sum_{s=1}^{N-1} (N - s) <R_s^2>
    rij = c["Rij_rms_vs_sep_nm"]
    if len(rij) != N - 1:
        raise ValueError(f"{tag}: len(Rij_rms_vs_sep_nm)={len(rij)} != {N-1}")
    rg2_lag = sum((N - s) * (rij[s - 1] ** 2) for s in range(1, N)) / (N * N)
    rg_lag = math.sqrt(rg2_lag)
    if abs(rg_lag - c["Rg_rms_nm"]) > 2.5e-3:
        raise ValueError(f"{tag}: Lagrange Rg_rms={rg_lag:.5f} vs reported={c['Rg_rms_nm']:.5f}")

    # Nygaard et al. (2017) Rg->Rh
    rh_p = nygaard_rh_nm(N, c["Rg_rms_nm"])
    if abs(rh_p - c["Rh_nygaard_nm"]) > 1.5e-3:
        raise ValueError(f"{tag}: Rh_nygaard={c['Rh_nygaard_nm']} vs pred={rh_p:.5f}")

    # OLS internal scaling nu_fit & b_fit_nm
    nu_p, b_p = fit_nu(rij, N)
    if abs(nu_p - c["nu_fit"]) > 1.5e-3:
        raise ValueError(f"{tag}: nu_fit={c['nu_fit']} vs pred={nu_p:.5f}")
    if abs(b_p - c["b_fit_nm"]) > 3e-3:
        raise ValueError(f"{tag}: b_fit_nm={c['b_fit_nm']} vs pred={b_p:.5f}")

    # Debye-Guinier small-q scattering check: P(q) = 1 - (q*Rg_rms)^2 / 3 + O(q^4)
    qgrid = c["q_nm-1"]
    pq = c["Pq"]
    if len(qgrid) != 60 or len(pq) != 60:
        raise ValueError(f"{tag}: Pq length != 60")
    if any(not (0.0 < v <= 1.0001) for v in pq):
        raise ValueError(f"{tag}: P(q) outside (0, 1]")
    if pq[0] <= pq[1]:
        raise ValueError(f"{tag}: P(q) not decreasing at low q ({pq[0]} <= {pq[1]})")
    q0 = qgrid[0]
    p_guinier = 1.0 - (q0 * c["Rg_rms_nm"]) ** 2 / 3.0
    if abs(pq[0] - p_guinier) > 5e-3:
        raise ValueError(f"{tag}: P({q0})={pq[0]:.5f} vs Guinier {p_guinier:.5f}")

    # Histogram checks
    h = c["Rg_hist_bin0.025nm"]
    hsum = sum(h)
    if hsum != c["samples"]:
        raise ValueError(f"{tag}: hist sum {hsum} != samples {c['samples']}")
    hmean = sum((idx + 0.5) * 0.025 * cnt for idx, cnt in enumerate(h)) / hsum
    if abs(hmean - c["Rg_nm"]) > 0.02:
        raise ValueError(f"{tag}: hist mean {hmean:.4f} vs Rg={c['Rg_nm']:.4f}")

    # Distance & contact maps
    npair = N * (N - 1) // 2
    rm = c["Rij_mean_nm_upper"]
    cp = c["contact_prob_0.8nm_upper"]
    if len(rm) != npair or len(cp) != npair:
        raise ValueError(f"{tag}: upper-triangle len mismatch")
    if any(v <= 0.0 for v in rm):
        raise ValueError(f"{tag}: non-positive mean distance")
    if any(not (0.0 <= v <= 1.0) for v in cp):
        raise ValueError(f"{tag}: contact probability outside [0, 1]")

    # Kirkwood Rh sanity
    if not (0.0 < c["Rh_kirkwood_nm"] <= 1.1 * c["Rg_nm"]):
        raise ValueError(f"{tag}: Rh_kirkwood={c['Rh_kirkwood_nm']} vs Rg={c['Rg_nm']}")

    # BAOAB harmonic-chain kinetic temperature check
    t_pred = baoab_tkin_pred(seq, c["T_K"])
    dt = c["T_kinetic_K"] - t_pred
    tol_t = 5.0 if is_fixed else 0.15
    if abs(dt) > tol_t:
        raise ValueError(f"{tag}: T_kin={c['T_kinetic_K']:.3f} vs BAOAB pred={t_pred:.3f} (diff={dt:+.3f} > {tol_t})")

    if is_fixed:
        if c["hist_overflow"] != 0:
            raise ValueError(f"{tag}: hist_overflow={c['hist_overflow']}")
        if c["init_min_r_nonbond_nm"] < 0.50:
            raise ValueError(f"{tag}: init_min_r_nonbond_nm={c['init_min_r_nonbond_nm']} < 0.50")
        if c["init_max_absF"] >= 1e4:
            raise ValueError(f"{tag}: init_max_absF={c['init_max_absF']} >= 1e4")
        if c["min_r_nonbond_nm"] <= 0.30:
            raise ValueError(f"{tag}: min_r_nonbond_nm={c['min_r_nonbond_nm']} <= 0.30")
        if c["max_Tkin_K"] >= 1000.0:
            raise ValueError(f"{tag}: max_Tkin_K={c['max_Tkin_K']} >= 1000")
        if len(c["replica_Rg_nm"]) != c["n_replicas"]:
            raise ValueError(f"{tag}: replica_Rg_nm len mismatch")
        if len(c["block_Rg_nm"]) != 8:
            raise ValueError(f"{tag}: block_Rg_nm len != 8")
        rmean = sum(c["replica_Rg_nm"]) / len(c["replica_Rg_nm"])
        if abs(rmean - c["Rg_nm"]) > 1e-4:
            raise ValueError(f"{tag}: replica mean Rg {rmean:.5f} != {c['Rg_nm']:.5f}")
    return dt


def verify_all(w5, fx, solve_w5, solve_fx, conv):
    # 1. Source parameter audit
    lam_w5 = parse_cpp_array(solve_w5, "LAM")
    lam_fx = parse_cpp_array(solve_fx, "LAM")
    sig_fx = parse_cpp_array(solve_fx, "SIG")
    mas_fx = parse_cpp_array(solve_fx, "MAS")
    for i, a in enumerate(AA):
        if abs(lam_w5[i] - LAM_W5_EXPECTED[i]) > 1e-12:
            raise ValueError(f"original LAM[{a}] mismatch")
        if abs(lam_fx[i] - LAM_C2[a]) > 1e-12:
            raise ValueError(f"Fixed LAM[{a}] mismatch vs CALVADOS2")
        if abs(sig_fx[i] - SIG_C2[a]) > 1e-12:
            raise ValueError(f"Fixed SIG[{a}] mismatch vs CALVADOS2")
        if abs(mas_fx[i] - MW_C2[a]) > 1e-12:
            raise ValueError(f"Fixed MAS[{a}] mismatch vs CALVADOS2")
    if "pow(10,pH-3.6)" not in solve_w5:
        raise ValueError("original C-term bug signature missing")
    if "pow(10,3.6-pH)" not in solve_fx:
        raise ValueError("Fixed C-term HH expression missing")

    # 2. original 16-shard forensic verification
    if len(w5) != 16 or len(fx) != 16:
        raise ValueError("Expected 16 original and 16 fixed shards")
    w5_dt = []
    blowups = []
    for tid in range(16):
        dw = w5[tid]
        check_finite(dw, f"w5[{tid}]")
        if not dw["complete"] or len(dw["conditions"]) != 4:
            raise ValueError(f"w5[{tid}] incomplete")
        for c in dw["conditions"]:
            if tid == 15 and abs(c["ionic_strength_M"] - 0.05) < 1e-6:
                hsum = sum(c["Rg_hist_bin0.025nm"])
                if not (c["Rg_nm"] > 1e15 and c["T_kinetic_K"] > 1e40 and hsum < c["samples"]):
                    raise ValueError("Expected original shard-15 I=0.050 M overlap blow-up signature")
                blowups.append((tid, c["ionic_strength_M"], c["samples"] - hsum))
                continue
            dt = verify_condition_physics(c, invert_cterm=True, is_fixed=False, tag=f"w5[{tid}] I={c['ionic_strength_M']}")
            w5_dt.append(dt)
    if len(blowups) != 1:
        raise ValueError(f"Expected 1 original blow-up, found {len(blowups)}")

    # 3. Fixed 16-shard verification (all 64/64 clean!)
    fx_dt = []
    fx_by_key = {}
    for tid in range(16):
        df = fx[tid]
        check_finite(df, f"fx[{tid}]")
        if not df["complete"] or len(df["conditions"]) != 4:
            raise ValueError(f"fx[{tid}] incomplete")
        if 2 <= tid <= 13:
            seq_f = df["conditions"][0]["seq"]
            seq_w = w5[tid]["conditions"][0]["seq"]
            if seq_f != seq_w:
                raise ValueError(f"EK50 sequence mismatch at task {tid}")
            k_re = das_pappu_kappa(seq_f)
            m = re.search(r"kappa([0-9.]+)_", df["label"])
            if not m or abs(float(m.group(1)) - k_re) > 1e-3:
                raise ValueError(f"EK50 kappa mismatch task {tid}: label={df['label']} recomputed={k_re:.4f}")
        for c in df["conditions"]:
            dt = verify_condition_physics(c, invert_cterm=False, is_fixed=True, tag=f"fx[{tid}] I={c['ionic_strength_M']}")
            fx_dt.append(dt)
            fx_by_key[(tid, round(c["ionic_strength_M"], 3))] = c

    # 4. Physical trend checks on fixed CALVADOS2
    hst5 = [fx_by_key[(1, s)]["Rg_nm"] for s in (0.01, 0.05, 0.15, 0.5)]
    if not (hst5[0] > hst5[1] > hst5[2] > hst5[3]):
        raise ValueError(f"Hst5 salt-screening trend violated: {hst5}")
    asyn3 = [fx_by_key[(14, s)]["Rg_nm"] for s in (0.01, 0.05, 0.15, 0.5)]
    if not (asyn3[0] > asyn3[1] > asyn3[3] and asyn3[0] - asyn3[3] > 0.25):
        raise ValueError(f"aSyn pH 3.0 salt-compaction trend violated: {asyn3}")
    asyn7 = [fx_by_key[(0, s)]["Rg_nm"] for s in (0.01, 0.05, 0.15, 0.5)]
    if not (asyn7[0] < asyn7[1] < asyn7[2] < asyn7[3]):
        raise ValueError(f"aSyn pH 7.4 N-C screening expansion trend violated: {asyn7}")
    ek02_01 = fx_by_key[(2, 0.01)]["Rg_nm"]
    ek10_01 = fx_by_key[(13, 0.01)]["Rg_nm"]
    ek10_50 = fx_by_key[(13, 0.5)]["Rg_nm"]
    if not (ek02_01 - ek10_01 > 0.7 and ek10_50 - ek10_01 > 0.25):
        raise ValueError(f"EK50 patterning/salt trend violated: ek02={ek02_01}, ek10_01={ek10_01}, ek10_50={ek10_50}")

    # 5. Bug-fix shift checks (fixed vs original)
    w5_asyn01 = w5[0]["conditions"][0]["Rg_nm"]
    w5_hst501 = w5[1]["conditions"][0]["Rg_nm"]
    if not (fx_by_key[(0, 0.01)]["Rg_nm"] < w5_asyn01 - 0.10):
        raise ValueError("Expected fixed aSyn pH 7.4 I=0.010 M Rg below original by >0.10 nm")
    if not (fx_by_key[(1, 0.01)]["Rg_nm"] < w5_hst501 - 0.05):
        raise ValueError("Expected fixed Hst5 I=0.010 M Rg below original by >0.05 nm")

    # 5b. Combined-SE uncertainty audit across all 63 non-blow-up shifts
    shifts = []
    for tid in range(16):
        for ci in range(4):
            cw = w5[tid]["conditions"][ci]
            cf = fx[tid]["conditions"][ci]
            if tid == 15 and abs(cw["ionic_strength_M"] - 0.05) < 1e-6:
                continue
            d = cf["Rg_nm"] - cw["Rg_nm"]
            se_c = math.sqrt(cw["Rg_sem_nm"] ** 2 + cf["Rg_sem_nm"] ** 2)
            z = abs(d) / se_c
            pct = 100.0 * d / cw["Rg_nm"]
            pct_se = 100.0 * se_c / cw["Rg_nm"]
            shifts.append((tid, cw["ionic_strength_M"], d, se_c, pct, pct_se, z))
    n_lt2 = sum(s[6] < 2.0 for s in shifts)
    n_lt3 = sum(s[6] < 3.0 for s in shifts)
    n_ge3 = sum(s[6] >= 3.0 for s in shifts)
    if len(shifts) != 63 or n_lt2 != 19 or n_lt3 != 27 or n_ge3 != 36:
        raise ValueError(f"Shift resolution counts mismatch: n={len(shifts)}, <2s={n_lt2}, <3s={n_lt3}, >=3s={n_ge3}")
    by_apct = sorted(shifts, key=lambda s: abs(s[4]))
    med_s = by_apct[31]
    max_s = by_apct[-1]
    mean_apct = sum(abs(s[4]) for s in shifts) / len(shifts)
    se_mean_pct = math.sqrt(sum(s[5] ** 2 for s in shifts)) / len(shifts)

    # 5c. EK50 (kappa=0.020, I=0.010 M) Section 5 vs Section 6 reconciliation
    ab_map = {x["case"]: x for x in conv["ablation"]}
    w2_01 = w5[2]["conditions"][0]
    f2_01 = fx[2]["conditions"][0]
    ab_old = ab_map["EK02_I0.010_oldLAM_oldC"]
    ab_fix = ab_map["EK02_I0.010_newLAM_newC"]
    s6_prod = f2_01["steps_per_replica"] - f2_01["eq_steps"]
    if ab_fix["prod"] != 600000 or s6_prod != 400000:
        raise ValueError(f"Unexpected EK02 prod lengths: sec5={ab_fix['prod']}, sec6={s6_prod}")
    d_56 = ab_fix["Rg_nm"] - f2_01["Rg_nm"]
    se_56 = math.sqrt(ab_fix["Rg_sem_nm"] ** 2 + f2_01["Rg_sem_nm"] ** 2)
    d_ab = ab_fix["Rg_nm"] - ab_old["Rg_nm"]
    se_ab = math.sqrt(ab_fix["Rg_sem_nm"] ** 2 + ab_old["Rg_sem_nm"] ** 2)
    d_s6 = f2_01["Rg_nm"] - w2_01["Rg_nm"]
    se_s6 = math.sqrt(f2_01["Rg_sem_nm"] ** 2 + w2_01["Rg_sem_nm"] ** 2)
    wf_ = 1.0 / (f2_01["Rg_sem_nm"] ** 2)
    wa_ = 1.0 / (ab_fix["Rg_sem_nm"] ** 2)
    pool_rg = (wf_ * f2_01["Rg_nm"] + wa_ * ab_fix["Rg_nm"]) / (wf_ + wa_)
    pool_se = math.sqrt(1.0 / (wf_ + wa_))
    d_pool = pool_rg - w2_01["Rg_nm"]
    se_pool = math.sqrt(pool_se ** 2 + w2_01["Rg_sem_nm"] ** 2)
    if abs(d_56) / se_56 >= 2.0 or abs(d_ab) / se_ab >= 1.0 or abs(d_pool) / se_pool >= 3.0:
        raise ValueError("EK02 reconciliation statistics outside expected unresolved bounds")

    # 6. Convergence, FD force, NVE, init_chain, SAXS & ablation checks
    check_finite(conv, "convergence_checks")
    fd = conv["force_fd_check"]
    if not (fd["max_abs_err"] < 1e-6 and fd["rel_err"] < 1e-8):
        raise ValueError(f"FD force check failed: {fd}")
    if abs(conv["nve_drift_50ps_dt5fs_kJmol"]["drift_kJmol"]) > 0.05:
        raise ValueError("NVE drift check failed")
    if conv["init_chain_aSyn_200_seeds"]["min_r_nonbond_nm"] < 0.50:
        raise ValueError("init_chain 200-seed clash-free check failed")
    # Experimental Hst5 SAXS agreement at 293 K (Pesce & Lindorff-Larsen 2023)
    saxs_rg = conv["pesce_2023_hst5_saxs_293K"]["guinier_qmax_0.80_nm-1"]["Rg_nm"]
    hst5_75 = next(x["Rg_nm"] for x in conv["ablation"] if x["case"] == "Hst5_pH7.5_I0.150_fixed")
    if abs(hst5_75 - saxs_rg) > 0.10:
        raise ValueError(f"Hst5 pH 7.5 I=0.150 Rg={hst5_75:.3f} vs SAXS={saxs_rg:.3f}")
    mean_fx_dt = sum(fx_dt) / len(fx_dt)
    if abs(mean_fx_dt) > 0.5:
        raise ValueError(f"Fixed ensemble mean Tkin-Tpred={mean_fx_dt:+.3f} K exceeds 0.5 K")

    return {
        "w5_clean": len(w5_dt),
        "w5_blowups": len(blowups),
        "w5_max_abs_Tkin_err_K": max(abs(x) for x in w5_dt),
        "fx_clean": len(fx_dt),
        "fx_mean_Tkin_err_K": mean_fx_dt,
        "fx_max_abs_Tkin_err_K": max(abs(x) for x in fx_dt),
        "hst5_pH7.5_I0.150_Rg_nm": hst5_75,
        "saxs_Rg_nm": saxs_rg,
        "shift_n": len(shifts),
        "shift_lt2": n_lt2,
        "shift_lt3": n_lt3,
        "shift_ge3": n_ge3,
        "shift_max": max_s,
        "shift_med": med_s,
        "shift_mean_apct": mean_apct,
        "shift_mean_apct_se": se_mean_pct,
        "ek02_s6": (f2_01["Rg_nm"], f2_01["Rg_sem_nm"], d_s6, se_s6),
        "ek02_s5": (ab_fix["Rg_nm"], ab_fix["Rg_sem_nm"], d_ab, se_ab),
        "ek02_56": (d_56, se_56, d_56 / se_56),
        "ek02_pool": (d_pool, se_pool, d_pool / se_pool),
    }


def main():
    root = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(root, "data")

    # Manifest SHA-256 audit
    manifest = json.load(open(os.path.join(data_dir, "manifest.json"), encoding="utf-8"))
    for fn, meta in sorted(manifest["files"].items()):
        p = os.path.join(data_dir, fn)
        if not os.path.isfile(p):
            raise FileNotFoundError(f"Missing data file: {fn}")
        digest = sha256_file(p)
        if digest != meta["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {fn}: {digest} != {meta['sha256']}")
    print(f"MANIFEST_OK: {len(manifest['files'])} files SHA-256 verified")

    w5 = [load_gz_json(os.path.join(data_dir, f"results_{i}.json.gz")) for i in range(16)]
    fx = [load_gz_json(os.path.join(data_dir, f"results_fixed_{i}.json.gz")) for i in range(16)]
    solve_w5 = load_gz_text(os.path.join(data_dir, "solve.cpp.gz"))
    solve_fx = load_gz_text(os.path.join(data_dir, "solve_fixed.cpp.gz"))
    conv = load_gz_json(os.path.join(data_dir, "convergence_checks.json.gz"))
    _ = load_gz_json(os.path.join(data_dir, "problem.json.gz"))

    stats = verify_all(w5, fx, solve_w5, solve_fx, conv)
    print(f"SOURCE_AUDIT_OK: original LAM (13 C2, 3 C1, 3 ~C1, 1 NONE[I]) + inverted C-term confirmed; Fixed LAM/SIG/MAS exact vs CALVADOS2")
    print(f"ORIG_AUDIT_OK: clean={stats['w5_clean']}/64, blowups={stats['w5_blowups']}/64 (task=15 I=0.050M), max|Tkin-T_LM|={stats['w5_max_abs_Tkin_err_K']:.3f} K")
    print(f"FIXED_AUDIT_OK: clean={stats['fx_clean']}/64, overflow=0, mean(Tkin-T_LM)={stats['fx_mean_Tkin_err_K']:+.3f} K, max|Tkin-T_LM|={stats['fx_max_abs_Tkin_err_K']:.3f} K")
    print(f"SAXS_CHECK_OK: Hst5(pH7.5,0.15M,293K) Rg={stats['hst5_pH7.5_I0.150_Rg_nm']:.4f} nm vs Pesce2023 Guinier {stats['saxs_Rg_nm']:.4f} nm")
    mx = stats["shift_max"]
    md = stats["shift_med"]
    print(
        f"SHIFT_UNCERTAINTY_OK: n={stats['shift_n']}, <2sigma={stats['shift_lt2']}, <3sigma={stats['shift_lt3']}, "
        f">=3sigma={stats['shift_ge3']}, max={mx[2]:+.4f}+/-{mx[3]:.4f} nm ({mx[4]:+.2f}+/-{mx[5]:.2f}%, {mx[6]:.2f}sigma, "
        f"not resolved), med={md[2]:+.4f}+/-{md[3]:.4f} nm ({md[4]:+.2f}+/-{md[5]:.2f}%, {md[6]:.2f}sigma [T{md[0]:02d} I={md[1]:.3f}]), "
        f"mean|pct|={stats['shift_mean_apct']:.2f}+/-{stats['shift_mean_apct_se']:.2f}%"
    )
    e6, e5, e56, ep = stats["ek02_s6"], stats["ek02_s5"], stats["ek02_56"], stats["ek02_pool"]
    print(
        f"EK02_RECONCILE_OK: Sec6(400k,32ns)={e6[0]:.4f}+/-{e6[1]:.4f} nm ({e6[2]:+.4f}+/-{e6[3]:.4f} vs orig), "
        f"Sec5(600k,48ns)={e5[0]:.4f}+/-{e5[1]:.4f} nm ({e5[2]:+.4f}+/-{e5[3]:.4f} vs abl-old), "
        f"diff={e56[0]:+.4f}+/-{e56[1]:.4f} nm ({e56[2]:+.2f}sigma), "
        f"ivw_pool_vs_orig={ep[0]:+.4f}+/-{ep[1]:.4f} nm ({ep[2]:+.2f}sigma) -> unresolved"
    )
    print(f"FD_NVE_INIT_OK: max|F_fd-F|={conv['force_fd_check']['max_abs_err']:.3e}, NVE_drift={conv['nve_drift_50ps_dt5fs_kJmol']['drift_kJmol']:.3e} kJ/mol, init200_min_r={conv['init_chain_aSyn_200_seeds']['min_r_nonbond_nm']:.4f} nm")

    # 8 fail-closed tamper tests perturbing real physics observables
    def make_tamper(name, mutator):
        fx_t = copy.deepcopy(fx)
        mutator(fx_t)
        return name, fx_t

    tampers = [
        make_tamper("T1_Rg_rms_Lagrange_+5pct", lambda d: d[0]["conditions"][2].__setitem__("Rg_rms_nm", d[0]["conditions"][2]["Rg_rms_nm"] * 1.05)),
        make_tamper("T2_Pq0_Guinier_-3pct", lambda d: d[0]["conditions"][2]["Pq"].__setitem__(0, d[0]["conditions"][2]["Pq"][0] * 0.97)),
        make_tamper("T3_net_charge_HH_+0.5e", lambda d: d[2]["conditions"][0].__setitem__("net_charge", d[2]["conditions"][0]["net_charge"] + 0.5)),
        make_tamper("T4_nu_fit_OLS_+0.05", lambda d: d[1]["conditions"][2].__setitem__("nu_fit", d[1]["conditions"][2]["nu_fit"] + 0.05)),
        make_tamper("T5_T_kinetic_BAOAB_+15K", lambda d: d[0]["conditions"][2].__setitem__("T_kinetic_K", d[0]["conditions"][2]["T_kinetic_K"] + 15.0)),
        make_tamper("T6_Rh_nygaard_+0.2nm", lambda d: d[0]["conditions"][2].__setitem__("Rh_nygaard_nm", d[0]["conditions"][2]["Rh_nygaard_nm"] + 0.2)),
        make_tamper("T7_Hst5_salt_trend_flip", lambda d: d[1]["conditions"][0].__setitem__("Rg_nm", d[1]["conditions"][3]["Rg_nm"] - 0.05)),
        make_tamper("T8_debye_length_+5pct", lambda d: d[0]["conditions"][1].__setitem__("debye_length_nm", d[0]["conditions"][1]["debye_length_nm"] * 1.05)),
    ]
    rejected = 0
    for name, fx_t in tampers:
        try:
            verify_all(w5, fx_t, solve_w5, solve_fx, conv)
        except ValueError as exc:
            rejected += 1
            print(f"TAMPER_REJECTED {name}: {exc}")
        else:
            raise RuntimeError(f"Tamper test {name} was NOT rejected!")
    print(f"TAMPER_SUMMARY: {rejected}/{len(tampers)} rejected")
    print("VERIFICATION_PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
