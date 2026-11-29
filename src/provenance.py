"""
Version 4.1. Where the ungraded entries come from, and what happens if JTWC
tracks without a wind are counted as graded.

A storm is graded by an agency if that agency assigns it, at a fix inside the
domain, a positive wind or, for JMA, a grade of 2 to 5 or 9 (classes.py). The
'graded by no agency' class of decompose.py holds the main-track storms that no
agency grades. For each of them from 1951, this script records which sources
IBTrACS carries for the storm inside the domain: any of the four agencies, or
only the legacy collections TD9636, DS824 and TD9635 described in the IBTrACS
technical documentation.

It also counts, season by season, the basin storms that have a JTWC track but
no JTWC wind at any fix, and the storms that JTWC grades but never rates as a
tropical storm. Before 1971 JTWC assigns a wind only to storms that reach
tropical-storm strength in its record; its other tracks carry no wind, and most
of them are labelled as tropical depressions (USA_STATUS TD).

Finally it refits the threshold grid of threshold.py with every JTWC track
labelled as a tropical depression counted as graded by JTWC, at the all-systems
and depression thresholds, and repeats the class decomposition of decompose.py
under that rule. The tropical-storm threshold is unchanged by construction.

Outputs
    data/ungraded_sources.csv        one row per ungraded main-track storm, 1951-2023, both domains
    data/jtwc_without_wind.csv       basin main-track storms by season, 1945-2023
    data/grid_jtwc_status.csv        the six requirements x three thresholds x four counting rules
                                     x fifty start years, both domains, with JTWC depression tracks
                                     counted as graded (7,200 rows)
    data/decomposition_jtwc_status.csv  the class decomposition from 1951 under the same rule

Usage
    python src/provenance.py ibtracs.WP.list.v04r01.csv par_clipped.csv data/
"""
import os
import sys
import warnings

import pandas as pd

from classes import REQUIREMENTS, THRESHOLDS, annual, any4, requirement, storm_flags
from multiverse import FIRST, LAST, STARTS, counting_rules, fit

warnings.filterwarnings("ignore", category=RuntimeWarning)  # np.corrcoef on all-zero series

AGENCY_POS = {"JMA": "TOKYO_LAT", "JTWC": "USA_LAT", "CMA": "CMA_LAT", "HKO": "HKO_LAT"}
LEGACY_POS = {"TD9636": "TD9636_LAT", "DS824": "DS824_LAT", "TD9635": "TD9635_LAT"}


def present(s):
    """True where a column holds a value; IBTrACS writes missing values as blanks."""
    return s.astype(str).str.strip().replace("nan", "") != ""


def labels(s):
    return "/".join(sorted(set(s.astype(str).str.strip()) - {"", "nan"}))


def jtwc_depression_track(sub):
    """Per storm: a JTWC position labelled as a tropical depression at some fix."""
    row = present(sub.USA_LAT) & (sub.USA_STATUS.astype(str).str.strip() == "TD")
    return row.groupby(sub.SID).any()


def with_jtwc_depressions(fl, sub):
    """The flags of classes.storm_flags with JTWC depression tracks counted as graded."""
    extra = jtwc_depression_track(sub).reindex(fl.index).fillna(False).astype(bool)
    alt = fl.copy()
    alt["JTWC_all"] = alt["JTWC_all"] | extra
    alt["JTWC_TD"] = alt["JTWC_TD"] | extra
    return alt


def ungraded_sources(dom, main, fl):
    al = any4(fl, "all")
    sids = fl.index[(~al) & fl.SEASON.between(1951, LAST)]
    rows = []
    for sid, g in main[main.SID.isin(sids)].groupby("SID"):
        r = {"domain": dom, "SID": sid, "SEASON": int(g.SEASON.iloc[0])}
        for a, c in AGENCY_POS.items():
            r[a] = int(present(g[c]).any())
        for a, c in LEGACY_POS.items():
            r[a] = int(present(g[c]).any())
        if not any(r[a] for a in AGENCY_POS):
            r["source"] = "legacy collections only"
        elif r["JTWC"]:
            r["source"] = "JTWC track without wind"
        elif r["CMA"]:
            r["source"] = "CMA track without wind"
        else:
            r["source"] = "other agency track without grade"
        r["USA_STATUS"] = labels(g.USA_STATUS)
        r["CMA_CAT"] = labels(g.CMA_CAT)
        rows.append(r)
    return rows


def jtwc_without_wind(main, fl):
    g = main.groupby("SID")
    track = g.USA_LAT.apply(lambda v: present(v).any())
    wind = g.USA_WIND.apply(lambda v: (pd.to_numeric(v, errors="coerce") > 0).any())
    td = jtwc_depression_track(main)
    s = pd.DataFrame({"SEASON": fl.SEASON, "track": track.reindex(fl.index), "wind": wind.reindex(fl.index),
                      "td": td.reindex(fl.index), "below_ts": fl.JTWC_all & ~fl.JTWC_TS})
    s = s.fillna(False)
    years = range(1945, LAST + 1)
    count = lambda m: s[m].groupby("SEASON").size().reindex(years).fillna(0).astype(int)
    out = pd.DataFrame({"storms": count(pd.Series(True, index=s.index)),
                        "jtwc_track": count(s.track.astype(bool)),
                        "jtwc_track_without_wind": count(s.track.astype(bool) & ~s.wind.astype(bool)),
                        "of_which_labelled_TD": count(s.track.astype(bool) & ~s.wind.astype(bool) & s.td.astype(bool)),
                        "jtwc_graded_below_ts": count(s.below_ts.astype(bool))})
    out.index.name = "SEASON"
    return out.reset_index()


def decomposition(dom, fl):
    ts, td, al = any4(fl, "TS"), any4(fl, "TD"), any4(fl, "all")
    cls = {"total": pd.Series(True, index=fl.index), "ts_or_stronger": ts, "depression_only": td & ~ts,
           "below_depression": al & ~td, "no_intensity": ~al}
    tot = fit(annual(fl, cls["total"]).loc[1951:LAST])[0]
    rows = []
    for k, sel in cls.items():
        s = annual(fl, sel).loc[1951:LAST]
        sl, lo, hi, vd = fit(s)
        rows.append(dict(domain=dom, start=1951, cls=k, slope=sl, verdict=vd, share_of_total_pct=100 * sl / tot,
                         storms=int(sel[fl.SEASON.between(1951, LAST)].sum())))
    return rows


def main():
    wnp = sys.argv[1] if len(sys.argv) > 1 else "ibtracs.WP.list.v04r01.csv"
    par = sys.argv[2] if len(sys.argv) > 2 else "par_clipped.csv"
    out = sys.argv[3] if len(sys.argv) > 3 else "data"

    basin = pd.read_csv(wnp, low_memory=False, skiprows=[1])
    clip = pd.read_csv(par, low_memory=False)

    src_rows, grid_rows, dec_rows = [], [], []
    for dom, d in [("WNP basin", basin), ("PAR", clip)]:
        d = d[(d.SEASON >= FIRST) & (d.SEASON <= LAST)].copy()
        for rule, sub in counting_rules(d).items():
            fl = storm_flags(sub)
            alt = with_jtwc_depressions(fl, sub)
            if rule == "main track":
                src_rows += ungraded_sources(dom, sub, fl)
                dec_rows += decomposition(dom, alt)
                if dom == "WNP basin":
                    jtwc_without_wind(sub, fl).to_csv(os.path.join(out, "jtwc_without_wind.csv"), index=False)
            for t in THRESHOLDS:
                for req in REQUIREMENTS:
                    s = annual(alt, requirement(alt, req, t))
                    for y in STARTS:
                        slope, lo, hi, verdict = fit(s.loc[y:LAST])
                        grid_rows.append(dict(domain=dom, rule=rule, requirement=req, threshold=t, start=y,
                                              slope=slope, lo=lo, hi=hi, verdict=verdict))

    src = pd.DataFrame(src_rows)
    src.to_csv(os.path.join(out, "ungraded_sources.csv"), index=False)
    pd.DataFrame(grid_rows).to_csv(os.path.join(out, "grid_jtwc_status.csv"), index=False)
    pd.DataFrame(dec_rows).to_csv(os.path.join(out, "decomposition_jtwc_status.csv"), index=False)

    for dom, g in src.groupby("domain", sort=False):
        print(f"{dom:10s} ungraded storms 1951-{LAST}: {len(g)}, before 1971: {int((g.SEASON < 1971).sum())}; "
              + ", ".join(f"{k} {v}" for k, v in g.source.value_counts().items()))
    print(f"written: {out}/ungraded_sources.csv, {out}/jtwc_without_wind.csv, {out}/grid_jtwc_status.csv "
          f"({len(grid_rows)} rows), {out}/decomposition_jtwc_status.csv")


if __name__ == "__main__":
    main()
