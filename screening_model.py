"""Hiring standards under pay compression: calibration, audit, counterfactuals and figure data.

Two worker types, a in {0, A}, with shares 1-mu and mu. Potential firms have ranks q in [0,1].
Given the assumed base-wage ladder and pay rule, the flow profit of a type-a job at rank q is
(1-phi) a + m(q), with linear margin m(q) = q0 - q (units chosen so the slope is one), so the
compression wedge W = (1-phi) A is measured in units of the margin slope.

Firms see a binary signal: high workers always signal high; low workers signal high with
probability eps. A firm learns true ability at rate theta and dismisses a worker whose flow profit
is negative. Firm q hires a high-signal applicant iff the expected discounted profit
    rho(q) J_H(q) + (1 - rho(q)) J_L(q) >= 0,
    J_H(q) = (W + q0 - q) / (r + delta + lE (1 - F(q))),
    J_L(q) = (q0 - q) / (r + delta + theta + lE eps (1 - F(q))),
where rho(q) is the share of high workers among high-signal applicants arriving at q. The top of
the active ladder, qH, is the rank at which this expected profit is zero. Contacts arrive at rates
lU and lE per worker and are spread uniformly over active firms [0, qH].
"""
import json, os
import numpy as np
from scipy.optimize import least_squares

OUT = "output/paper_final/model"
N = 40000   # rank cells; fine enough that sorting and flow moments change by < 0.01 pp on refinement
grid = (np.arange(N) + 0.5) / N
R = 0.05   # annual discount rate, conventional value


def below(x):
    """Share of each grid cell lying below x (smooth in x, so calibration has gradients)."""
    return np.clip(x * N - np.arange(N), 0.0, 1.0)


# Data moments, NLSY79 1994-2000 (output/friction_model/data_moments.csv,
# output/m1/minimal/validation.csv; the EE gap is on the same 1994-2000 flow spells as the EE
# rate, output/paper_final/ee_gap.csv). Groups are a median split of Q, so mu = 1/2.
DATA = dict(UE=1.80029324635686, EE=0.0763839025564067, EU=0.0568859063775345,
            LargeGap=0.115019990961374, LargeGapLo=0.0904190442634583, LargeGapHi=0.13962093765929,
            EEGap=0.00282609125587745, EEGapLo=-0.00592249171702459, EEGapHi=0.0115746742287795,
            LargeShare=0.420773714891339)
MS = "output/paper_final/median_split.csv"    # median-split hazards (paper_final_median.R)
MU = 0.5
NORM = dict(theta=1.0, qH=0.8, B=1.0, g=0.02)  # normalizations


def stationary(a, mis, lU, lE, dlt, theta):
    """Stationary distribution of one type over U and the rank grid. a[i] is the rate per contact
    of landing in cell i and being hired there; mis[i] is the share of those hires that are mistakes.
    Flow balance into and out of the cells at or above each rank gives a forward recursion."""
    s = dlt + theta * mis
    T = np.cumsum(a[::-1])[::-1]; T1 = np.append(T[1:], 0.0)   # hiring chances at or above / strictly above
    c = a / (s + lE * T1)
    X = lU * np.concatenate([[1.0], np.cumprod(1 + lE * c)[:-1]])
    e = c * X; u = 1 / (1 + e.sum())
    return dict(u=u, e=e * u, ee=lE * T1, sep=s, ue=lU * T[0])


def solve(par, qH, large_cut=None):
    """Stationary allocation given parameters and the top of the active ladder."""
    q0, eps, lE, lU, dlt, th = par["q0"], par["eps"], par["lE"], par["lU"], par["delta"], par["theta"]
    fa = below(qH); w = fa / fa.sum()               # contacts spread uniformly over active ranks
    f0 = np.minimum(below(q0), fa)                   # active part of each cell lying below q0
    hi = stationary(w, np.zeros(N), lU, lE, dlt, th)
    hired_lo = f0 + eps * (fa - f0)
    lo = stationary(w * np.where(fa > 0, hired_lo / np.maximum(fa, 1e-300), 0.0),
                    np.where(hired_lo > 0, eps * (fa - f0) / np.maximum(hired_lo, 1e-300), 0.0), lU, lE, dlt, th)
    ty = dict(H=hi, L=lo); mass = dict(H=MU, L=1 - MU)
    emp = sum(mass[t] * (1 - ty[t]["u"]) * ty[t]["e"] / ty[t]["e"].sum() for t in ty)
    if large_cut is None:  # highest ranks holding the data's large-workplace employment share
        above = np.cumsum(emp[::-1])[::-1] / emp.sum()
        large_cut = grid[np.argmax(above <= DATA["LargeShare"])]
    large = grid >= large_cut
    out = dict(large_cut=large_cut, qH=qH)
    for t, s in ty.items():
        e = s["e"]; E = e.sum(); eL = e[large].sum()
        out[t] = dict(u=s["u"], UE=s["ue"], EE=(e * s["ee"]).sum() / E, EU=(e * s["sep"]).sum() / E,
                      large=eL / E, EULarge=(e[large] * s["sep"][large]).sum() / eL,
                      EELarge=(e[large] * s["ee"][large]).sum() / eL,
                      EUSmall=(e[~large] * s["sep"][~large]).sum() / e[~large].sum(),
                      EESmall=(e[~large] * s["ee"][~large]).sum() / e[~large].sum(),
                      rank=(e * grid).sum() / E, dens=e / E, cdf=np.cumsum(e) / E)
    wE = {t: mass[t] * (1 - out[t]["u"]) for t in ty}; wU = {t: mass[t] * out[t]["u"] for t in ty}
    out["EE"] = sum(wE[t] * out[t]["EE"] for t in ty) / sum(wE.values())
    out["EU"] = sum(wE[t] * out[t]["EU"] for t in ty) / sum(wE.values())
    out["UE"] = sum(wU[t] * out[t]["UE"] for t in ty) / sum(wU.values())
    out["LargeGap"] = out["H"]["large"] - out["L"]["large"]
    out["EEGap"] = out["H"]["EE"] - out["L"]["EE"]
    out["EULargeRatio"] = out["L"]["EULarge"] / out["H"]["EULarge"]
    out["EELargeRatio"] = out["H"]["EELarge"] / out["L"]["EELarge"]
    for k in ("EU", "EE", "UE", "EUSmall", "EESmall", "EULarge", "EELarge"):   # high/low, as in the data
        out[f"HL_{k}"] = out["H"][k] / out["L"][k]
    return out


def posterior(par, o):
    """Share of high workers among high-signal applicants arriving at each rank."""
    c = {}
    for t, m in (("H", MU), ("L", (1 - MU) * par["eps"])):
        s = o[t]
        below_q = np.concatenate([[0.0], s["cdf"][:-1]])   # employed strictly below the rank
        c[t] = m * (par["lU"] * s["u"] + par["lE"] * (1 - s["u"]) * below_q)
    return c["H"] / (c["H"] + c["L"])


def margin_terms(par, o, W):
    """J_H, J_L and expected profit of a high-signal hire at each rank."""
    q0, qH, eps, lE, dlt, th = par["q0"], o["qH"], par["eps"], par["lE"], par["delta"], par["theta"]
    F = np.minimum(grid / qH, 1.0)
    JH = (W + q0 - grid) / (R + dlt + lE * (1 - F))
    JL = (q0 - grid) / (R + dlt + th + lE * eps * (1 - F))
    rho = posterior(par, o)
    return JH, JL, rho, rho * JH + (1 - rho) * JL


def wedge_at(par, o):
    """Compression wedge W that makes expected profit zero at the top active firm qH."""
    rho = posterior(par, o)[-1]
    q0, qH, dlt, th = par["q0"], o["qH"], par["delta"], par["theta"]
    return (qH - q0) * (1 + (1 - rho) * (R + dlt) / (rho * (R + dlt + th)))


def top_given_wedge(par, W, qH_start, large_cut):
    """Fixed point: the top active firm is where expected profit is zero, given W."""
    qH = qH_start
    for _ in range(200):
        o = solve(par, qH, large_cut)
        rho = posterior(par, o)[-1]
        q0, dlt, th = par["q0"], par["delta"], par["theta"]
        new = min(1.0, q0 + W / (1 + (1 - rho) * (R + dlt) / (rho * (R + dlt + th))))
        if abs(new - qH) < 1e-9:
            break
        qH = 0.5 * qH + 0.5 * new
    return solve(par, qH, large_cut)


def unpack(z, norm):
    return dict(q0=norm["qH"] / (1 + np.exp(-z[0])), eps=1 / (1 + np.exp(-z[1])), lE=np.exp(z[2]),
                lU=np.exp(z[3]), delta=np.exp(z[4]), theta=norm["theta"])


def calibrate(target, norm, z0=None):
    """Five parameters to five moments: aggregate UE, EU, EE, the sorting gap, and the
    low/high ratio of exits to nonemployment from large workplaces."""
    def resid(z):
        o = solve(unpack(z, norm), norm["qH"])
        return [(o["UE"] - DATA["UE"]) / 0.05, (o["EU"] - DATA["EU"]) / 0.002, (o["EE"] - DATA["EE"]) / 0.002,
                (o["LargeGap"] - DATA["LargeGap"]) / 0.0125, (o["EULargeRatio"] - target) / 0.1]
    starts = [z0] if z0 is not None else [[3.3, 0.0, np.log(0.35), np.log(1.85), np.log(0.05)],
                                           [3.4, 0.1, np.log(0.37), np.log(1.82), np.log(0.054)]]
    fit = min((least_squares(resid, z, diff_step=1e-3) for z in starts), key=lambda f: f.cost)
    return unpack(fit.x, norm), fit


def growth_terms(o, B):
    """Employment, mean ability, mean firm productivity and their covariance among employed workers,
    with A = 1 and pi(q) = 1 + B q; growth is proportional to n * E[a pi]."""
    nH, nL = MU * (1 - o["H"]["u"]), (1 - MU) * (1 - o["L"]["u"])
    piH, piL = 1 + B * o["H"]["rank"], 1 + B * o["L"]["rank"]
    n = nH + nL; abar = nH / n; pibar = (nH * piH + nL * piL) / n
    Eapi = nH * piH / n
    return dict(n=n, abar=abar, pibar=pibar, cov=Eapi - abar * pibar, Eapi=Eapi, level=n * Eapi)


def run(norm, target, large_cut=None, z0=None):
    par, fit = calibrate(target, norm, z0)
    base = solve(par, norm["qH"])
    W = wedge_at(par, base)
    return par, fit, base, W


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    import csv
    ms = {}
    for row in csv.DictReader(open(MS)):   # Poisson hazard ratios High/Low, year effects only, cluster CIs
        if row["Block"].startswith("Poisson") and row["Controls"] == "Year FE only":
            ms[(row["Sample"], row["Split"], row["Event"])] = tuple(float(row[k]) for k in
                                                                    ("Estimate", "ClusterLower", "ClusterUpper"))
    target = 1 / ms[("Large", "Q median", "EU")][0]   # low/high exit to nonemployment at large workplaces
    norm = dict(NORM)
    par, fit, base, W = run(norm, target)

    # Audit: expected profit of a high-signal hire is nonnegative on (q0, qH], negative above qH;
    # known-high jobs are profitable on [0, qH]; dismissal after learning is optimal above q0.
    JH, JL, rho, V = margin_terms(par, base, W)
    act = (grid > par["q0"]) & (grid <= norm["qH"])
    audit = dict(min_expected_profit_active=float(V[act].min()),
                 max_expected_profit_above_qH=float(V[grid > norm["qH"] + 1 / N].max()) if norm["qH"] < 1 else None,
                 min_JH_active=float(JH[grid <= norm["qH"]].min()),
                 low_flow_profit_above_q0_max=float((par["q0"] - grid[grid > par["q0"]]).max()),
                 min_expected_profit_interior=float(V[act & (grid <= par["q0"] + 0.9 * (norm["qH"] - par["q0"]))].min()),
                 min_expected_profit_check=float(V[act].min()),
                 rho_top=float(rho[-1]), calibration_residuals=[float(x) for x in fit.fun],
                 flows=dict(UE=base["UE"], EU=base["EU"], EE=base["EE"]))

    # Diagnostic: if each rank were one employer, employer size is employment per active rank
    # (Burdett-Mortensen firm size). Pick the largest employers holding the same employment share.
    def size_gap(o):
        fa = below(o["qH"]); emp = {t: o[t]["dens"] for t in ("H", "L")}
        tot = MU * (1 - o["H"]["u"]) * emp["H"] + (1 - MU) * (1 - o["L"]["u"]) * emp["L"]
        size = np.where(fa > 0, tot / np.maximum(fa, 1e-300) * fa.sum() / tot.sum(), -1.0)   # relative to mean
        order = np.argsort(-size); cum = np.cumsum(tot[order]) / tot.sum()
        big = np.zeros(N, bool); big[order[:np.searchsorted(cum, DATA["LargeShare"]) + 1]] = True
        return emp["H"][big].sum() - emp["L"][big].sum(), size
    SizeGap, size_profile = size_gap(base)
    size_drop = dict(below_q0=float(size_profile[(grid < par["q0"]) & (grid > par["q0"] - 0.01)].mean()),
                     above_q0=float(size_profile[(grid > par["q0"]) & (grid < norm["qH"])].mean()))
    # Duration learning: among unrevealed high-signal hires at rank q, the odds of high ability fall at
    # rate (1 - eps) lE (1 - F(q)) because high workers get more acceptable outside offers.
    drift_max = (1 - par["eps"]) * par["lE"] * (1 - par["q0"] / norm["qH"])

    # Counterfactual: scale the compression wedge, re-solve the top of the active ladder and
    # the stationary allocation; the base-wage ladder and every other parameter stay fixed.
    rows, grid_rows = [], []
    def cf(s):
        o = top_given_wedge(par, s * W, norm["qH"], base["large_cut"]) if s > 0 else solve(par, par["q0"], base["large_cut"])
        return o
    gb = {Bv: growth_terms(base, Bv) for Bv in (1.0, 3.0)}
    for s in np.round(np.linspace(0, 2.5, 51), 4):
        o = cf(s)
        g1 = norm["g"] * growth_terms(o, 1.0)["level"] / gb[1.0]["level"]
        g3 = norm["g"] * growth_terms(o, 3.0)["level"] / gb[3.0]["level"]
        r = dict(wedge=float(s), qH=o["qH"], LargeGap=o["LargeGap"], EEGap=o["EEGap"], uH=o["H"]["u"],
                 uL=o["L"]["u"], largeH=o["H"]["large"], largeL=o["L"]["large"], g1=g1, g3=g3,
                 **{k: v for k, v in growth_terms(o, 1.0).items()})
        grid_rows.append(r)
        if s in (0.0, 0.5, 1.0, 1.5, 2.0):
            rows.append(r)

    # Growth accounting between the baseline and 50% more compression (B = 1):
    # g = gamma * n * (abar * pibar + cov); log changes of each factor.
    gA, gC = growth_terms(base, 1.0), [r for r in grid_rows if r["wedge"] == 1.5][0]
    acct = dict(dlog_g=np.log(gC["level"] / gA["level"]), dlog_n=np.log(gC["n"] / gA["n"]),
                dlog_abar=np.log(gC["abar"] / gA["abar"]), dlog_pibar=np.log(gC["pibar"] / gA["pibar"]),
                cov_share_base=gA["cov"] / gA["Eapi"], cov_share_cf=gC["cov"] / gC["Eapi"])
    acct["dlog_cov_part"] = acct["dlog_g"] - acct["dlog_n"] - np.log((gC["abar"] * gC["pibar"] + gA["cov"]) /
                                                                        (gA["abar"] * gA["pibar"] + gA["cov"]))
    acct["dlog_level_part"] = acct["dlog_g"] - acct["dlog_n"] - acct["dlog_cov_part"]

    # Low workers' unemployment under 50% more compression, u = EU / (EU + UE): change one flow at a time.
    cLo = top_given_wedge(par, 1.5 * W, norm["qH"], base["large_cut"])
    cL, bL = cLo["L"], base["L"]
    ur = lambda eu, ue: eu / (eu + ue)
    above_q0 = grid > par["q0"]
    udec = dict(u_base=ur(bL["EU"], bL["UE"]), u_only_UE=ur(bL["EU"], cL["UE"]), u_only_EU=ur(cL["EU"], bL["UE"]),
                u_both=ur(cL["EU"], cL["UE"]), EU_base=bL["EU"], EU_cf=cL["EU"], UE_base=bL["UE"], UE_cf=cL["UE"],
                above_q0_base=bL["dens"][above_q0].sum(), above_q0_cf=cLo["L"]["dens"][above_q0].sum())
    udec["EU_share"] = (udec["u_only_EU"] - udec["u_base"]) / (udec["u_both"] - udec["u_base"])

    # Sensitivity: recalibrate under alternative normalizations; report the effect of 50% more compression
    sens = []
    for name, ch in [("Baseline", {}), ("theta = 0.5", dict(theta=0.5)), ("theta = 2", dict(theta=2.0)),
                     ("qH = 0.7", dict(qH=0.7)), ("qH = 0.9", dict(qH=0.9))]:
        nm = dict(NORM, **ch)
        p2, f2, b2, W2 = run(nm, target)
        c2 = top_given_wedge(p2, 1.5 * W2, nm["qH"], b2["large_cut"])
        sens.append(dict(case=name, eps=p2["eps"], x0=p2["q0"] / nm["qH"], EEGap=b2["EEGap"],
                         EELargeRatio=b2["EELargeRatio"], dGap=c2["LargeGap"] - b2["LargeGap"],
                         duL=c2["L"]["u"] - b2["L"]["u"],
                         dg1=norm["g"] * (growth_terms(c2, 1.0)["level"] / growth_terms(b2, 1.0)["level"] - 1),
                         dg3=norm["g"] * (growth_terms(c2, 3.0)["level"] / growth_terms(b2, 3.0)["level"] - 1),
                         maxres=float(np.abs(f2.fun).max())))

    # Screening error from zero to its calibrated value, holding the wedge and all other parameters fixed.
    eps_rows = []
    for e in np.linspace(0.0, par["eps"], 21):
        o = top_given_wedge(dict(par, eps=e), W, norm["qH"], base["large_cut"])
        eps_rows.append(dict(eps=float(e), qH=o["qH"], LargeGap=o["LargeGap"], EEGap=o["EEGap"],
                             EULargeRatio=o["EULargeRatio"], uL=o["L"]["u"]))
    perfect = top_given_wedge(dict(par, eps=0.0), W, norm["qH"], base["large_cut"])
    strip = lambda o: {k: v for k, v in o.items() if k not in ("dens", "cdf")}
    summary = dict(parameters=dict(par, W=W, r=R, mu=MU, **{f"norm_{k}": v for k, v in NORM.items()}),
                   target_EULargeRatio=target, audit=audit,
                   baseline=dict(UE=base["UE"], EU=base["EU"], EE=base["EE"], LargeGap=base["LargeGap"],
                                 EEGap=base["EEGap"], EULargeRatio=base["EULargeRatio"],
                                 EELargeRatio=base["EELargeRatio"], large_cut=base["large_cut"],
                                 H=strip(base["H"]), L=strip(base["L"])),
                   perfect=dict(LargeGap=perfect["LargeGap"], EEGap=perfect["EEGap"],
                                EULargeRatio=perfect["EULargeRatio"]),
                   size_diagnostic=dict(SizeGap=SizeGap, **size_drop), duration_drift_max=drift_max,
                   counterfactual=rows, growth_accounting=acct, unemployment_low=udec, sensitivity=sens, data=DATA)
    json.dump(summary, open(f"{OUT}/results.json", "w"), indent=1, default=float)

    # Figure data
    with open(f"{OUT}/fig_density.csv", "w") as fh:
        fh.write("q,type,density\n")
        for t, lab in (("H", "High"), ("L", "Low")):
            k = N // 400                       # 400 bins for the figure
            for q, d in zip(grid.reshape(-1, k).mean(1), base[t]["dens"].reshape(-1, k).sum(1) * 400):
                fh.write(f"{q:.5f},{lab},{d:.6f}\n")
    with open(f"{OUT}/fig_eps.csv", "w") as fh:
        keys = ["eps", "qH", "LargeGap", "EEGap", "EULargeRatio", "uL"]
        fh.write(",".join(keys) + "\n")
        for r in eps_rows:
            fh.write(",".join(f"{r[k]:.6f}" for k in keys) + "\n")
    with open(f"{OUT}/fig_wedge.csv", "w") as fh:
        keys = ["wedge", "qH", "LargeGap", "EEGap", "uL", "uH", "largeH", "largeL", "g1", "g3"]
        fh.write(",".join(keys) + "\n")
        for r in grid_rows:
            fh.write(",".join(f"{r[k]:.6f}" for k in keys) + "\n")
    json.dump(dict(large_cut=base["large_cut"], q0=par["q0"], qH=norm["qH"],
                   perfect=dict(LargeGap=perfect["LargeGap"], EEGap=perfect["EEGap"]),
                   calibrated=dict(LargeGap=base["LargeGap"], EEGap=base["EEGap"])),
              open(f"{OUT}/fig_points.json", "w"), indent=1, default=float)

    # LaTeX macros
    f2, f3, f4 = (lambda x: f"{x:.2f}"), (lambda x: f"{x:.3f}"), (lambda x: f"{x:.4f}")
    pp = lambda x: f"{100 * x:.1f}"
    b = summary["baseline"]
    mac = dict(ParXzero=f3(par["q0"] / norm["qH"]), ParReject=pp(1 - par["q0"] / norm["qH"]),
               ParEps=f2(par["eps"]), ParLE=f3(par["lE"]), ParLU=f2(par["lU"]), ParDelta=f4(par["delta"]),
               ParTheta=f2(norm["theta"]), ParWedge=f3(W), ParRhoTop=f2(audit["rho_top"]), ParR=f2(R),
               FitUE=f2(b["UE"]), FitEU=f4(b["EU"]), FitEE=f4(b["EE"]), FitGap=pp(b["LargeGap"]),
               FitEULargeRatio=f2(b["EULargeRatio"]), DataEULargeRatio=f2(target),
               FitEEGap=f4(b["EEGap"]), FitEELargeRatio=f2(b["EELargeRatio"]),
               FitEULargeH=f3(b["H"]["EULarge"]), FitEULargeL=f3(b["L"]["EULarge"]),
               FitEELargeH=f3(b["H"]["EELarge"]), FitEELargeL=f3(b["L"]["EELarge"]),
               FitEUH=f4(b["H"]["EU"]), FitEUL=f4(b["L"]["EU"]), FitUEH=f2(b["H"]["UE"]), FitUEL=f2(b["L"]["UE"]),
               PerfEEGap=f4(summary["perfect"]["EEGap"]), PerfGap=pp(summary["perfect"]["LargeGap"]),
               PerfEURatio=f2(perfect["EULargeRatio"]),
               EpsEEZero=f"{float(np.interp(DATA['EEGapLo'], [r['EEGap'] for r in eps_rows][::-1], [r['eps'] for r in eps_rows][::-1])):.2f}",
               AuditMinProfit=f"{audit['min_expected_profit_active']:.3f}",
               AuditMinProfitInterior=f"{audit['min_expected_profit_interior']:.3f}",
               SizeGap=pp(SizeGap), SizeBelowQzero=f"{size_drop['below_q0']:.2f}", SizeAboveQzero=f"{size_drop['above_q0']:.2f}",
               DriftMax=f3(drift_max), DataEEGap=f4(DATA["EEGap"]), DataEEGapLo=f4(DATA["EEGapLo"]), DataEEGapHi=f4(DATA["EEGapHi"]),
               DataLargeShare=pp(DATA["LargeShare"]),
               GrowthDlog=f"{100 * acct['dlog_g']:.2f}", GrowthDlogN=f"{100 * acct['dlog_n']:.2f}",
               GrowthDlogLevel=f"{100 * acct['dlog_level_part']:.2f}", GrowthDlogCov=f"{100 * acct['dlog_cov_part']:.2f}",
               GrowthCovShareBase=pp(acct["cov_share_base"]), GrowthCovShareCf=pp(acct["cov_share_cf"]),
               ParQzero=f3(par["q0"]), DecUOnlyUE=f"{100 * udec['u_only_UE']:.2f}",
               DecUOnlyEU=f"{100 * udec['u_only_EU']:.2f}", DecUBase=f"{100 * udec['u_base']:.2f}",
               DecUBoth=f"{100 * udec['u_both']:.2f}", DecEUShare=f"{100 * udec['EU_share']:.0f}",
               DecEUBase=f4(udec["EU_base"]), DecEUCf=f4(udec["EU_cf"]),
               DecUEBase=f2(udec["UE_base"]), DecUECf=f2(udec["UE_cf"]),
               DecAboveBase=f"{100 * udec['above_q0_base']:.2f}", DecAboveCf=f"{100 * udec['above_q0_cf']:.2f}")
    val = [("ValEULarge", ("Large", "Q median", "EU"), "HL_EULarge"), ("ValEUSmall", ("Small", "Q median", "EU"), "HL_EUSmall"),
           ("ValEUAll", ("All", "Q median", "EU"), "HL_EU"), ("ValEELarge", ("Large", "Q median", "EE"), "HL_EELarge"),
           ("ValEESmall", ("Small", "Q median", "EE"), "HL_EESmall"), ("ValEEAll", ("All", "Q median", "EE"), "HL_EE")]
    validation = []
    for tag, key, mk in val:
        est, lo, hi = ms[key]
        mv = base[mk]
        mac.update({f"{tag}Data": f2(est), f"{tag}Lo": f2(lo), f"{tag}Hi": f2(hi), f"{tag}Model": f2(mv),
                    f"{tag}In": "Yes" if lo <= mv <= hi else "No"})
        validation.append(dict(moment=tag, data=est, lower=lo, upper=hi, model=mv))
    mac.update(ValUEModel=f2(base["HL_UE"]))
    for ev in ("EU", "EUinv", "EE"):
        for sp, nm in (("Q median", "Q"), ("AFQT median", "A")):
            est, lo, hi = ms[("Large", sp, ev)]
            mac.update({f"HR{nm}{ev.replace('inv', 'Inv')}": f2(est), f"HR{nm}{ev.replace('inv', 'Inv')}Lo": f2(lo),
                        f"HR{nm}{ev.replace('inv', 'Inv')}Hi": f2(hi)})
    json.dump(validation, open(f"{OUT}/validation.json", "w"), indent=1)
    for r, tag in zip(rows, ["Zero", "Half", "Base", "OneHalf", "Two"]):
        mac.update({f"Cf{tag}Gap": pp(r["LargeGap"]), f"Cf{tag}EEGap": f4(r["EEGap"]), f"Cf{tag}qH": f3(r["qH"]),
                    f"Cf{tag}uL": f"{100 * r['uL']:.2f}", f"Cf{tag}uH": f"{100 * r['uH']:.2f}",
                    f"Cf{tag}LargeL": pp(r["largeL"]), f"Cf{tag}LargeH": pp(r["largeH"]),
                    f"Cf{tag}g": f"{100 * r['g1']:.2f}", f"Cf{tag}gSteep": f"{100 * r['g3']:.2f}",
                    f"Cf{tag}n": f3(r["n"]), f"Cf{tag}abar": f3(r["abar"]), f"Cf{tag}pibar": f3(r["pibar"]),
                    f"Cf{tag}cov": f4(r["cov"])})
    for i, s in enumerate(sens):
        tag = "ABCDE"[i]
        mac.update({f"Sens{tag}Eps": f2(s["eps"]), f"Sens{tag}EEGap": f4(s["EEGap"]),
                    f"Sens{tag}dGap": pp(s["dGap"]), f"Sens{tag}duL": f"{100 * s['duL']:.2f}",
                    f"Sens{tag}dg": f"{100 * s['dg1']:.3f}", f"Sens{tag}dgSteep": f"{100 * s['dg3']:.3f}",
                    f"Sens{tag}EELarge": f2(s["EELargeRatio"])})
    with open(f"{OUT}/numbers.tex", "w") as fh:
        fh.write("% Generated by screening_model.py; do not edit by hand.\n")
        for k, v in mac.items():
            fh.write(f"\\newcommand{{\\{k}}}{{{v.replace('-', '$-$')}}}\n")
    print(json.dumps(dict(parameters=summary["parameters"], audit=audit, baseline={k: v for k, v in b.items() if k not in "HL"},
                          perfect=summary["perfect"], growth_accounting=acct, sensitivity=sens), indent=1, default=float))
