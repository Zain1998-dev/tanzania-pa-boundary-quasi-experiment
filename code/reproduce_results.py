#!/usr/bin/env python3
"""Reproduce the headline and key robustness results.

Paper: Do Protected Areas Buffer Vegetation Against Drought? Evidence From a
Matched Boundary Design in Tanzania (Muhammad Zain Ul Abidin and Mohsin Raza).

Estimator: the pair-event fixed-effects model is estimated in pair-difference
form. For each matched inside-outside pair and drought event, pair_diff is the
inside resistance minus the outside resistance, where resistance is the
vegetation index in the drought-onset year minus the mean of the two preceding
years. The estimate is the mean of pair_diff; standard errors are clustered by
site with the fixest-style adjustment G/(G-1) * (N-1)/(N-K), and p-values and
confidence intervals use the t(G-1) distribution.

Usage:  python3 code/reproduce_results.py
Requires: numpy, pandas, scipy. Writes results/reproduced_results.csv and
prints a comparison against data/expected_results.csv.
"""
import os
import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")


def estimate(df):
    """Mean of pair_diff with site-clustered SE (fixest-style adjustment)."""
    y = df["pair_diff"].to_numpy(float)
    n = len(y)
    est = y.mean()
    resid = y - est
    scores = pd.Series(resid).groupby(df["site_pid"].to_numpy()).sum().to_numpy()
    g = len(scores)
    var = (scores @ scores) / n**2
    if g > 1 and n > 1:
        var *= (g / (g - 1)) * ((n - 1) / (n - 1))
    se = float(np.sqrt(var))
    p = float(2 * stats.t.sf(abs(est / se), g - 1))
    crit = stats.t.ppf(0.975, g - 1)
    return dict(n_pair_events=n, n_sites=int(df["site_pid"].nunique()),
                estimate=float(est), se=se, p_value=p,
                ci_lo=float(est - crit * se), ci_hi=float(est + crit * se),
                outside_mean=float(df["outside_value"].mean()),
                inside_mean=float(df["inside_value"].mean()))


def drought_reconstruction(pe, outcome_mask_label, drought_flag):
    """Rebuild pair-events under an alternative drought definition.

    Onsets: drought year with no drought in the two preceding years, onset
    years 2003-2022, at least five years between onsets at a site. Resistance
    uses point-year vegetation values at t-2, t-1, t where available.
    """
    syd = pd.read_csv(os.path.join(DATA, "site_year_drought.csv"))
    syd = syd.sort_values(["site_pid", "year"])
    syd["site_pct"] = syd.groupby("site_pid")["site_rainfall_mm"].rank(pct=True) * 100
    syd["dr"] = drought_flag(syd).astype(int)
    syd["l1"] = syd.groupby("site_pid")["dr"].shift(1)
    syd["l2"] = syd.groupby("site_pid")["dr"].shift(2)
    onset = syd[(syd.dr == 1) & (syd.l1 == 0) & (syd.l2 == 0)
                & (syd.year >= 2003) & (syd.year <= 2022)]
    keep = []
    for site, grp in onset.groupby("site_pid"):
        last = -10**9
        for year in sorted(grp.year.astype(int)):
            if year - last >= 5:
                keep.append((int(site), int(year)))
                last = year
    events = pd.DataFrame(keep, columns=["site_pid", "event_year"])
    pairs = (pe[(pe.outcome == "evi") & (pe.clean_primary == True)]  # noqa: E712
             .drop_duplicates("pair_id")[["site_pid", "pair_id", "inside_pid", "outside_pid"]])
    cand = pairs.merge(events, on="site_pid", how="inner")
    panel = pd.read_csv(os.path.join(DATA, "point_year_vegetation.csv"))
    pv = {(r.pid, int(r.year)): (r.ndvi, r.evi)
          for r in panel.drop_duplicates(["pid", "year"]).itertuples()}
    rows = {"evi": [], "ndvi": []}
    for r in cand.itertuples():
        try:
            inn = [pv[(r.inside_pid, r.event_year + k)] for k in (-2, -1, 0)]
            out = [pv[(r.outside_pid, r.event_year + k)] for k in (-2, -1, 0)]
        except KeyError:
            continue
        for j, oc in enumerate(["ndvi", "evi"]):
            ir = inn[2][j] - (inn[0][j] + inn[1][j]) / 2
            orr = out[2][j] - (out[0][j] + out[1][j]) / 2
            rows[oc].append(dict(site_pid=r.site_pid, event_year=r.event_year,
                                 pair_id=r.pair_id, inside_value=ir,
                                 outside_value=orr, pair_diff=ir - orr))
    return {oc: pd.DataFrame(v) for oc, v in rows.items()}


def main():
    pe = pd.read_csv(os.path.join(DATA, "pair_event_resistance.csv"))
    clean = pe[pe.clean_primary == True]  # noqa: E712
    specs = [
        ("Headline (clean primary, 426 sites)", clean),
        ("Original sample (432 sites, sensitivity)", pe),
        ("Exclude either point cropland/built-up",
         clean[~clean.in_wc2021.isin([40, 50]) & ~clean.out_wc2021.isin([40, 50])]),
        ("Same land-cover class both points",
         clean[clean.in_wc2021 == clean.out_wc2021]),
        ("Both points tree/shrub/grassland",
         clean[clean.in_wc2021.isin([10, 20, 30]) & clean.out_wc2021.isin([10, 20, 30])]),
        ("Designated at least 2 years before onset", clean[clean.designated_ge2y == True]),  # noqa: E712
        ("Designated pre-2001 (known year)", clean[clean.pre2001 == True]),  # noqa: E712
        ("Donut: both points >=250 m from boundary",
         clean[(clean.inside_abs_dist_m >= 250) & (clean.outside_abs_dist_m >= 250)]),
        ("Donut: both points >=500 m from boundary",
         clean[(clean.inside_abs_dist_m >= 500) & (clean.outside_abs_dist_m >= 500)]),
    ]
    rows = []
    for label, df in specs:
        for oc in ["evi", "ndvi"]:
            rows.append(dict(specification=label, index=oc,
                             **estimate(df[df.outcome == oc])))
    syd = pd.read_csv(os.path.join(DATA, "site_year_drought.csv"))
    zthr = float(syd["rain_z_tza"].quantile(0.20))
    alt = [
        ("Site-percentile drought (p20, reconstructed)",
         lambda s: s.site_pct <= 20),
        ("Standardized-anomaly drought (p20, reconstructed)",
         lambda s: s.rain_z_tza <= zthr),
    ]
    for label, flag in alt:
        rebuilt = drought_reconstruction(pe, label, flag)
        for oc in ["evi", "ndvi"]:
            rows.append(dict(specification=label, index=oc, **estimate(rebuilt[oc])))

    out = pd.DataFrame(rows)
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    out.to_csv(os.path.join(ROOT, "results", "reproduced_results.csv"), index=False)

    expected = pd.read_csv(os.path.join(DATA, "expected_results.csv"))
    merged = out.merge(expected, on=["specification", "index"], suffixes=("", "_expected"))
    merged["abs_diff_estimate"] = (merged.estimate - merged.estimate_expected).abs()
    merged["abs_diff_se"] = (merged.se - merged.se_expected).abs()
    pd.set_option("display.width", 200)
    print(merged[["specification", "index", "n_pair_events", "n_sites",
                  "estimate", "se", "p_value", "abs_diff_estimate", "abs_diff_se"]]
          .to_string(index=False, float_format=lambda v: f"{v:.6f}"))
    max_diff = max(merged.abs_diff_estimate.max(), merged.abs_diff_se.max())
    print(f"\nMax |reproduced - expected| across estimates and SEs: {max_diff:.3e}")
    assert (merged.n_pair_events == merged.n_pair_events_expected).all()
    assert (merged.n_sites == merged.n_sites_expected).all()
    assert max_diff < 1e-9, "Reproduction differs from expected results"
    print("All headline and robustness results reproduced exactly.")


if __name__ == "__main__":
    main()
