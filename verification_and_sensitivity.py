"""Phenytoin early-level simulation: verification and sensitivity (Python 3, numpy, scipy, pandas).
1) Checks the R Euler results (typical_subject_grid.csv) against a high-accuracy LSODA solution.
2) Repeats the population simulation (65% Vmax reduction, 500 virtual patients, seed 2026) with a second
   published parameter set (Odani 1996: Vmax 9.80 mg/kg/day, Km 9.19 mg/L) at the same dose/Vmax ratios.
Run:  python verification_and_sensitivity.py   (needs typical_subject_grid.csv in the same folder)
Writes sensitivity_parameter_sets.csv. Simulation only."""
import numpy as np, pandas as pd
from scipy.integrate import solve_ivp

KA = 0.5; DT = 0.05; WT = 65; V0 = 0.61 * WT

def trough_series(dose, vmax_day, km, v, days):
    vmax = vmax_day / 24.0
    def f(t, y):
        dep, cen = y; cp = cen / v
        return [-KA * dep, KA * dep - vmax * cp / (km + cp)]
    y = [0.0, 0.0]; out = []
    for _ in range(days):
        y[0] += dose
        s = solve_ivp(f, [0, 24], y, method="LSODA", rtol=1e-10, atol=1e-12)
        y = list(s.y[:, -1]); out.append(y[1] / v)
    return np.array(out)

def verification(grid_csv="typical_subject_grid.csv"):
    grid = pd.read_csv(grid_csv); KM = 5.33; rows = []
    for dose in (75, 100, 125):
        t = trough_series(dose, 6.12 * WT * 0.35, KM, V0, 200)
        g = grid[(grid.reduction == 0.65) & (grid.dose == dose)].iloc[0]
        for d in (10, 28, 60, 180):
            rows.append(dict(dose=dose, day=d, R_euler=g[f"c_d{d}"], lsoda=t[d - 1],
                             pct_diff=100 * (g[f"c_d{d}"] - t[d - 1]) / t[d - 1]))
    out = pd.DataFrame(rows); print(out.round(3).to_string(index=False))
    print("max abs % difference:", round(out.pct_diff.abs().max(), 3))

def pop(dose, vmax_day, km, N=500, seed=2026, days=180):
    r = np.random.default_rng(seed); f = lambda: np.exp(r.normal(0, 0.2, N))
    vm = vmax_day / 24 * f(); k = km * f(); v = V0 * f()
    cen = np.zeros(N); dep = np.zeros(N); out = {}; n = int(round(24 / DT))
    for d in range(days):
        dep += dose
        for _ in range(n):
            cp = cen / v; e = vm * cp / (k + cp)
            cen = np.maximum(cen + (KA * dep - e) * DT, 0); dep = dep - KA * dep * DT
        if d in (9, 179): out[d + 1] = cen / v
    a, b = out[10], out[180]
    return dict(med10=np.median(a), med180=np.median(b), win10=np.mean((a >= 5) & (a <= 10)),
                win180=np.mean((b >= 5) & (b <= 10)), above180=np.mean(b > 10),
                misleads=np.mean((a <= 10) & (b > 10)))

def sensitivity():
    sets = {"Alqahtani (6.12, 5.33)": (6.12, 5.33), "Odani (9.80, 9.19)": (9.80, 9.19)}
    rows = []
    for name, (vm, km) in sets.items():
        vred = vm * WT * 0.35
        for p in (0.36, 0.48, 0.54, 0.65, 0.72, 0.90):
            r = pop(p * vred, vred, km); r.update(set=name, rho=p, dose=round(p * vred)); rows.append(r)
    df = pd.DataFrame(rows)[["set", "rho", "dose", "med10", "med180", "win10", "win180", "above180", "misleads"]]
    print(df.round(3).to_string(index=False)); df.to_csv("sensitivity_parameter_sets.csv", index=False)

def ludden_variability():
    """Variability from Table I of Ludden et al. 1977 (Clin Pharmacol Ther 21:287; 12 patients)."""
    vmax = np.array([5.27, 8.29, 12.4, 7.42, 10.2, 9.73, 10.2, 9.23, 7.00, 6.74, 8.39, 7.54])
    km = np.array([10.8, 7.73, 16.2, 3.97, 11.4, 14.3, 11.6, 4.98, 3.73, 1.03, 7.11, 8.13])
    lv, lk = np.log(vmax), np.log(km); sdv, sdk, corr = lv.std(ddof=1), lk.std(ddof=1), np.corrcoef(lv, lk)[0, 1]
    print("SD(ln Vmax) %.2f, SD(ln Km) %.2f, corr %.2f" % (sdv, sdk, corr))
    rows = []
    for label, (a, b, c) in {"assumed 20% SD": (0.2, 0.2, 0.0), "Ludden-based SD & corr": (sdv, sdk, corr)}.items():
        for dose in (50, 67, 75, 90, 100, 125):
            rr = np.random.default_rng(2026)
            z = rr.multivariate_normal([0, 0], [[a**2, c*a*b], [c*a*b, b**2]], 500)
            vm = 6.12 * WT * 0.35 / 24 * np.exp(z[:, 0]); k = 5.33 * np.exp(z[:, 1]); v = V0 * np.exp(rr.normal(0, 0.2, 500))
            cen = np.zeros(500); dep = np.zeros(500); out = {}; n = int(round(24 / DT))
            for d in range(180):
                dep += dose
                for _ in range(n):
                    cp = cen / v; e = vm * cp / (k + cp)
                    cen = np.maximum(cen + (KA * dep - e) * DT, 0); dep = dep - KA * dep * DT
                if d in (9, 179): out[d + 1] = cen / v
            x, y = out[10], out[180]
            rows.append(dict(variability=label, dose=dose, med10=np.median(x), med180=np.median(y),
                             win10=np.mean((x >= 5) & (x <= 10)), win180=np.mean((y >= 5) & (y <= 10)),
                             above180=np.mean(y > 10), misleads=np.mean((x <= 10) & (y > 10))))
    df = pd.DataFrame(rows); print(df.round(3).to_string(index=False)); df.to_csv("sensitivity_variability_ludden.csv", index=False)

def allen_set():
    """Mean parameters of Allen et al. 1979 (Clin Pharmacol Ther 26:445; 4 subjects): Vmax 7.04 mg/kg/day, Km 2.46 mg/L, Vd 0.82 L/kg."""
    rows = []
    vred = 7.04 * WT * 0.35
    for rho in (0.36, 0.48, 0.54, 0.65, 0.72, 0.90):
        rr = np.random.default_rng(2026); f = lambda: np.exp(rr.normal(0, 0.2, 500))
        vm = vred / 24 * f(); k = 2.46 * f(); v = 0.82 * WT * f()
        cen = np.zeros(500); dep = np.zeros(500); out = {}; n = int(round(24 / DT))
        for d in range(180):
            dep += rho * vred
            for _ in range(n):
                cp = cen / v; e = vm * cp / (k + cp)
                cen = np.maximum(cen + (KA * dep - e) * DT, 0); dep = dep - KA * dep * DT
            if d in (9, 179): out[d + 1] = cen / v
        x, y = out[10], out[180]
        rows.append(dict(rho=rho, dose=round(rho * vred), med10=np.median(x), med180=np.median(y),
                         win10=np.mean((x >= 5) & (x <= 10)), win180=np.mean((y >= 5) & (y <= 10)),
                         above180=np.mean(y > 10), misleads=np.mean((x <= 10) & (y > 10))))
    df = pd.DataFrame(rows); print(df.round(3).to_string(index=False)); df.to_csv("sensitivity_allen1979.csv", index=False)

def _simulate(dose, N, seed, sdv=0.2, sdk=0.2, corr=0.0, sdvol=0.2, cv_assay=0.10):
    days_out = (3, 5, 7, 10, 14, 21, 28, 42, 60, 90, 180)
    r = np.random.default_rng(seed)
    z = r.multivariate_normal([0, 0], [[sdv**2, corr*sdv*sdk], [corr*sdv*sdk, sdk**2]], N)
    vm = 6.12 * WT * 0.35 / 24 * np.exp(z[:, 0]); k = 5.33 * np.exp(z[:, 1]); v = V0 * np.exp(r.normal(0, sdvol, N))
    cen = np.zeros(N); dep = np.zeros(N); out = {}; n = int(round(24 / DT))
    for d in range(1, 181):
        dep += dose
        for _ in range(n):
            cp = cen / v; e = vm * cp / (k + cp)
            cen = np.maximum(cen + (KA * dep - e) * DT, 0); dep = dep - KA * dep * DT
        if d in days_out: out[d] = cen / v
    obs = {d: out[d] * np.exp(r.normal(0, cv_assay, N)) for d in days_out if d < 180}   # 10% assay error on early levels
    return obs, out[180]

def _pooled(seed, var, doses=(75, 90, 100, 125), N=1500):
    O = {}; T = []
    for i, dose in enumerate(doses):
        o, t = _simulate(dose, N, seed + i, **var); T.append(t)
        for d in o: O.setdefault(d, []).append(o[d])
    return {d: np.concatenate(v) for d, v in O.items()}, np.concatenate(T)

def followup_thresholds():
    """Day-specific cut-offs on an early trough that flag 90% of patients whose day-180 trough will exceed 10 mg/L.
    Cut-off set on a training sample (seeds 100+), applied to a separate test sample (seeds 200+)."""
    rows = []
    for label, var in {"main (20% variability)": {}, "Ludden-based variability": dict(sdv=0.2297, sdk=0.7551, corr=0.51)}.items():
        trO, trT = _pooled(100, var); teO, teT = _pooled(200, var); ytr = trT > 10; yte = teT > 10
        for d in (5, 7, 10, 14, 21, 28, 42):
            thr = np.quantile(trO[d][ytr], 0.10)
            for rule, cut in (("threshold for 90% sensitivity", thr), ("usual cut-off (above 10 = concern)", 10.0)):
                flag = teO[d] >= cut if rule.startswith("threshold") else teO[d] > cut
                rows.append(dict(variability=label, day=d, rule=rule, threshold_mgL=cut, sens=flag[yte].mean(),
                                 spec=(~flag)[~yte].mean(), ppv=yte[flag].mean() if flag.any() else np.nan,
                                 npv=(~yte)[~flag].mean(), share_flagged=flag.mean()))
    df = pd.DataFrame(rows); print(df.round(3).to_string(index=False)); df.to_csv("followup_thresholds.csv", index=False)
    # Single versus combined early levels (AUC), 2000 patients per dose, logistic regression fitted on training sample
    from scipy.optimize import minimize
    def auc(s, y):
        rk = pd.Series(s).rank().values; n1 = y.sum(); n0 = (~y).sum(); return (rk[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    def fit(X, y):
        X1 = np.c_[np.ones(len(X)), X]
        nll = lambda b: np.sum(np.log1p(np.exp(X1 @ b)) - y * (X1 @ b)) + 1e-3 * np.sum(b[1:] ** 2)
        return minimize(nll, np.zeros(X1.shape[1]), method="BFGS").x
    sets = {"single level, day 7": [7], "single level, day 10": [10], "single level, day 14": [14], "single level, day 21": [21],
            "single level, day 28": [28], "single level, day 42": [42], "two levels, day 7 + 10": [7, 10], "two levels, day 5 + 10": [5, 10],
            "two levels, day 10 + 14": [10, 14], "two levels, day 10 + 21": [10, 21], "three levels, day 5 + 7 + 10": [5, 7, 10]}
    rows = []
    for dose in (90, 100, 125):
        tro, trt = _simulate(dose, 2000, 11); teo, tet = _simulate(dose, 2000, 22)
        for name, ds in sets.items():
            Xtr = np.c_[[np.log(tro[d]) for d in ds]].T; Xte = np.c_[[np.log(teo[d]) for d in ds]].T
            b = fit(Xtr, (trt > 10).astype(float))
            rows.append(dict(dose=dose, rule=name, prevalence_above10=(tet > 10).mean(), AUC=auc(np.c_[np.ones(len(Xte)), Xte] @ b, tet > 10)))
    df2 = pd.DataFrame(rows); print(df2.round(3).to_string(index=False)); df2.to_csv("followup_rule_substudy.csv", index=False)

if __name__ == "__main__":
    verification(); sensitivity(); ludden_variability(); allen_set(); followup_thresholds()
