"""
Version 4.2. ENSO and the Pacific Decadal Oscillation.

Does the dependence of the tropical-storm trend on the start year reflect
interannual and decadal climate variability? The annual count of main-track
storms that any agency rates tropical storm or stronger (the series of
calibrate.py) is regressed, over 1951-2023, on the year and on the June-November
means of the Nino-3.4 sea surface temperature anomaly and of the Pacific Decadal
Oscillation (PDO) index, both computed by NOAA from ERSSTv5:

    count = a + b*year + c*N34 + d*PDO + e

The adjusted count, count - c*N34 - d*PDO with c and d estimated over 1951-2023
and held fixed for later start years, has a 1951-2023 least-squares slope equal
to b. It is tested like the counts themselves with multiverse.fit for every
start year from 1951 to 2000. Because the indices trend over 1951-2023 (the
Nino-3.4 anomaly is taken against a fixed 1991-2020 base), the difference
between b and the slope of the count is the trend of each index times its
coefficient; data/modes_regression.csv records those trends.

For windows starting in 1951, 1961 and 1977 the year coefficient of the same
regression, refitted within the window, gets a two-sided p-value calibrated as
in calibrate.py (noise models fitted to the 1951-2023 regression residuals, same
seeds and replicates), with the index coefficients re-estimated in every
simulated series, so their uncertainty is part of the null distribution.

Inputs
    data/storm_flags.csv                     from threshold.py
    INDEX_DIR/ersst5.nino.mth.91-20.ascii    NOAA Climate Prediction Center, monthly ERSSTv5
                                             Nino indices with anomalies from 1991-2020,
                                             https://www.cpc.ncep.noaa.gov/data/indices/ersst5.nino.mth.91-20.ascii
    INDEX_DIR/ersst.v5.pdo.dat               NOAA National Centers for Environmental Information,
                                             monthly ERSSTv5 PDO index,
                                             https://www.ncei.noaa.gov/pub/data/cmb/ersst/v5/index/ersst.v5.pdo.dat

Outputs
    data/modes_indices.csv      June-November means of the two indices, 1951-2023
    data/modes_regression.csv   coefficients, standard errors and p-values, with and without the indices
    data/modes_trends.csv       slope, no-trend band and verdict of the count and of the adjusted
                                count, every start year 1951-2000
    data/modes_calibrated_p.csv calibrated two-sided p-values of the year coefficient, index
                                coefficients re-estimated in every simulated series

Usage
    python src/modes.py data/storm_flags.csv data/indices data/
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm

from calibrate import R_P, arma_sim, detrended, fitted_models
from classes import annual, any4, fit_many, load_flags
from multiverse import fit

warnings.filterwarnings("ignore")
SEASON_MONTHS = (6, 7, 8, 9, 10, 11)
Y0, Y1 = 1951, 2023


def nino34(path):
    """June-November mean Nino-3.4 anomaly per year (last column of the CPC file)."""
    rows = []
    with open(path) as f:
        for line in f:
            p = line.split()
            if len(p) == 10 and p[0].isdigit() and p[1].isdigit():
                rows.append((int(p[0]), int(p[1]), float(p[9])))
    m = pd.DataFrame(rows, columns=["year", "month", "v"])
    assert m.groupby("year").size().loc[Y0:Y1].eq(12).all(), "Nino-3.4 file incomplete"
    return m[m.month.isin(SEASON_MONTHS)].groupby("year").v.mean().loc[Y0:Y1]


def pdo(path):
    """June-November mean PDO index per year; values of 99.99 or more mark missing months."""
    rows = []
    with open(path) as f:
        for line in f:
            p = line.split()
            if len(p) == 13 and p[0].isdigit() and len(p[0]) == 4:
                for k, v in enumerate(p[1:], start=1):
                    v = float(v)
                    rows.append((int(p[0]), k, np.nan if v >= 99 else v))
    m = pd.DataFrame(rows, columns=["year", "month", "v"])
    s = m[m.month.isin(SEASON_MONTHS)].groupby("year").v.agg(["mean", "count"]).loc[Y0:Y1]
    assert s["count"].eq(len(SEASON_MONTHS)).all(), "PDO file incomplete"
    return s["mean"]


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else "data/storm_flags.csv"
    idx = sys.argv[2] if len(sys.argv) > 2 else "data/indices"
    out = sys.argv[3] if len(sys.argv) > 3 else "data"
    n34 = nino34(os.path.join(idx, "ersst5.nino.mth.91-20.ascii"))
    pd_ = pdo(os.path.join(idx, "ersst.v5.pdo.dat"))
    I = pd.DataFrame({"nino34_jjason": n34, "pdo_jjason": pd_})
    I.index.name = "SEASON"
    I.to_csv(os.path.join(out, "modes_indices.csv"))
    print(f"indices {Y0}-{Y1}: correlation of Nino-3.4 and PDO {np.corrcoef(n34, pd_)[0, 1]:+.2f}")

    reg, trends, calp = [], [], []
    for dom in ("WNP basin", "PAR"):
        fl = load_flags(src, dom)
        y = annual(fl, any4(fl, "TS")).loc[Y0:Y1].astype(float)
        yr = np.arange(Y0, Y1 + 1, dtype=float)
        X0 = sm.add_constant(pd.DataFrame({"year": yr}, index=y.index))
        X1 = sm.add_constant(pd.DataFrame({"year": yr, "nino34": n34.values, "pdo": pd_.values}, index=y.index))
        m0, m1 = sm.OLS(y, X0).fit(), sm.OLS(y, X1).fit()
        for lab, m in (("year only", m0), ("year, Nino-3.4, PDO", m1)):
            for term in m.params.index:
                reg.append(dict(domain=dom, model=lab, term=term, coef=m.params[term], se=m.bse[term],
                                p=m.pvalues[term], r2=m.rsquared, n=int(m.nobs)))
        partial = (m0.ssr - m1.ssr) / m0.ssr
        for name, idx in (("nino34", n34), ("pdo", pd_)):
            tr = np.polyfit(yr, idx.values, 1)[0]
            reg.append(dict(domain=dom, model="index trend", term=f"{name} per decade, 1951-2023", coef=10 * tr,
                            se=np.nan, p=np.nan, r2=np.nan, n=len(yr)))
            reg.append(dict(domain=dom, model="index trend", term=f"{name} contribution to the slope change",
                            coef=-m1.params[name] * tr, se=np.nan, p=np.nan, r2=np.nan, n=len(yr)))
        f_test = m1.compare_f_test(m0)
        reg.append(dict(domain=dom, model="indices jointly", term="partial R2 of the indices", coef=partial,
                        se=np.nan, p=f_test[1], r2=m1.rsquared, n=int(m1.nobs)))
        adj = y - m1.params["nino34"] * n34.values - m1.params["pdo"] * pd_.values
        assert abs(fit(adj)[0] - m1.params["year"]) < 1e-10, "adjusted slope must equal the year coefficient"
        print(f"{dom:10s} TS or stronger: slope {m0.params['year']:+.4f} -> adjusted {m1.params['year']:+.4f}; "
              f"Nino-3.4 {m1.params['nino34']:+.3f} (p {m1.pvalues['nino34']:.3f}), "
              f"PDO {m1.params['pdo']:+.3f} (p {m1.pvalues['pdo']:.3f}); indices explain "
              f"{100 * partial:.1f}% of the residual variance of the trend fit (F-test p {f_test[1]:.3f})")
        for name, s in (("TS or stronger", y), ("TS or stronger, adjusted", adj)):
            for y0 in range(1951, 2001):
                sl, lo, hi, vd = fit(s.loc[y0:Y1])
                trends.append(dict(domain=dom, series=name, start=y0, slope=sl, lo=lo, hi=hi, verdict=vd))
        models = fitted_models(m1.resid.to_numpy(float))
        for y0 in (1951, 1961, 1977):
            w = slice(y0 - Y0, None)
            vv, tt = y.to_numpy(float)[w], yr[w]
            X = np.column_stack([np.ones(len(vv)), n34.values[w], pd_.values[w]])
            tr = tt - X @ np.linalg.lstsq(X, tt, rcond=None)[0]   # year with the index terms partialled out
            b_obs = (vv @ tr) / (tr @ tr)                          # year coefficient refitted in the window
            for lab, (ar, ma, sig) in models.items():
                # an ARMA fit at the invertibility boundary is not used, as in the article (Section 2.4)
                boundary = bool(len(ma) and np.max(np.abs(ma)) > 0.99)
                Z = arma_sim(ar, ma, sig, len(vv), R_P, np.random.default_rng(900 + y0))
                b_sim = Z @ tr / (tr @ tr)                         # same regression on every simulated series
                p = float(np.mean(np.abs(b_sim) >= abs(b_obs)))
                calp.append(dict(domain=dom, series="TS or stronger, year coefficient with Nino-3.4 and PDO",
                                 start=y0, slope=b_obs,
                                 model=lab.split(" ")[0] if "AIC" in lab else lab,
                                 model_role="AIC" if "AIC" in lab else "ARMA(1,1)",
                                 params="ar=" + ",".join(f"{c:.3f}" for c in ar) + " ma=" + ",".join(f"{c:.3f}" for c in ma),
                                 boundary=boundary, p_two_sided=np.nan if boundary else p))
    pd.DataFrame(reg).to_csv(os.path.join(out, "modes_regression.csv"), index=False)
    T = pd.DataFrame(trends)
    T.to_csv(os.path.join(out, "modes_trends.csv"), index=False)
    C = pd.DataFrame(calp)
    C.to_csv(os.path.join(out, "modes_calibrated_p.csv"), index=False)
    S = T.groupby(["domain", "series"]).agg(sd_slope=("slope", "std"), min_slope=("slope", "min"),
                                             max_slope=("slope", "max"),
                                             declines=("verdict", lambda v: int((v == "-").sum())),
                                             negative=("slope", lambda v: int((v < 0).sum())))
    pd.set_option("display.width", 200)
    print(S.round(4).to_string())
    print(C.round(4).to_string(index=False))
    print(f"written: modes_indices, modes_regression, modes_trends, modes_calibrated_p in {out}/")


if __name__ == "__main__":
    main()
