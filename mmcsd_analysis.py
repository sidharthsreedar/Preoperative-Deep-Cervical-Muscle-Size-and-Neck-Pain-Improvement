"""
Deep cervical muscle size and neck pain improvement after anterior cervical surgery (MMCSD).
Reproduces every number in the manuscript: Table 1, Table 2, Table 3, quartiles (Figure 3),
model checks, outlier review, and exploratory analyses.

Run from this folder:   python mmcsd_analysis.py
Outputs:                results/results.txt  (full log)
                        results/table1.csv, table2.csv, table3.csv

Inputs (data/):
  high_pain_text.xlsx        Original MMCSD clinical file from the repository (github.com/sjyzy/CSMD).
                             Sheet2 is the repository codebook. Clinical variables are re-derived from
                             this file below and checked against the master dataset.
  SPONDY_MASTER_DATASET.csv  One row per patient (n = 277). Clinical variables plus imaging measures
                             from MuscleMap (muscle volume, CSA, intramuscular fat) and TotalSegmentator
                             (vertebral, disc, cord volumes) and spinal canal measures, with QC flags.
                             The segmentation steps that produced these columns are upstream of this script.
"""
import os, sys, warnings, json
import numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor
from statsmodels.stats.proportion import proportion_confint
from scipy import stats

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
DATA, OUT = os.path.join(HERE, "data"), os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)
LOG = open(os.path.join(OUT, "results.txt"), "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n")
def hdr(t): say("\n" + "=" * 78 + "\n" + t + "\n" + "=" * 78)
fp = lambda p: "<0.001" if p < 0.001 else f"{p:.3f}"

say(f"Python {sys.version.split()[0]} | pandas {pd.__version__} | numpy {np.__version__} | "
    f"scipy {stats.__version__ if hasattr(stats,'__version__') else __import__('scipy').__version__} | statsmodels {sm.__version__ if hasattr(sm,'__version__') else __import__('statsmodels').__version__}")

# ---------------------------------------------------------------------------
# 1. Load data and derive clinical variables from the original repository file
# ---------------------------------------------------------------------------
raw = pd.read_excel(os.path.join(DATA, "high_pain_text.xlsx"), "sheet1")
raw.columns = ["ID", "age_raw", "sex_raw", "csm_raw", "csr_raw", "vas_pre_raw", "approach",
               "C2_3", "C3_4", "C4_5", "C5_6", "C6_7", "C7_T1", "vas_post_raw"]
raw["ID"] = pd.to_numeric(raw["ID"], errors="coerce")
raw = raw.dropna(subset=["ID"]).astype({"ID": int})
# Repository codebook (Sheet2): sex 1 = male, 2 = female; syndrome 1 = present, 2 = absent;
# surgical approach 1 = ACDF, 2 = ACCF, 3 = combined ACDF and ACCF; lesion columns 1 = segment involved.
raw["myelopathy_raw"] = (raw.csm_raw == 1).astype(int)
raw["radiculopathy_raw"] = (raw.csr_raw == 1).astype(int)
raw["n_levels_raw"] = raw[["C2_3", "C3_4", "C4_5", "C5_6", "C6_7", "C7_T1"]].sum(axis=1)

m = pd.read_csv(os.path.join(DATA, "SPONDY_MASTER_DATASET.csv"))
d = m.merge(raw, on="ID", how="left", validate="one_to_one")
assert len(d) == 277, len(d)

# Consistency check: master dataset clinical columns vs values re-derived from the repository file
checks = {"Age": "age_raw", "vas_pre": "vas_pre_raw", "vas_post": "vas_post_raw",
          "myelopathy": "myelopathy_raw", "radiculopathy": "radiculopathy_raw", "n_levels": "n_levels_raw"}
hdr("1. Data checks (master dataset vs original repository file)")
for a, b in checks.items():
    say(f"  {a:14s} mismatches: {(d[a] != d[b]).sum()}")
say(f"  accf == (approach == 2) for all rows: {bool((d.accf == (d.approach == 2).astype(int)).all())}")
say(f"  sex coding: female = repository code 2 (codebook). Female n = {(d.sex_raw == 2).sum()} of 277")

# Outcomes
d["met"] = ((d.vas_pre - d.vas_post) >= 2.6).astype(int)            # primary: MCID (>= 2.6-point reduction)
assert (d.met == 1 - d.fail_mcid3).all()
d["met50"] = ((d.vas_pre - d.vas_post) / d.vas_pre >= 0.5).astype(int)  # secondary: >= 50% reduction
say(f"  VAS recorded as integers: {bool((d.vas_pre % 1 == 0).all() and (d.vas_post % 1 == 0).all())} "
    f"-> >=2.6 and >=3 thresholds classify identically: {bool((d.met == ((d.vas_pre - d.vas_post) >= 3)).all())}")

# Covariates
d["female"] = (d.sex_raw == 2).astype(int)
d["corp"] = d.approach.isin([2, 3]).astype(int)     # primary coding: ACDF alone vs any corpectomy
d["accf_only"] = (d.approach == 2).astype(int)
d["combined"] = (d.approach == 3).astype(int)
BASE = ["Age", "female", "n_levels", "myelopathy", "radiculopathy"]
COV = ["corp"] + BASE

# Imaging measures (MuscleMap; "Longus_Colli" label covers longus colli and longus capitis)
C = lambda mus, s: d[f"CSA_{mus}_{s}_mm2"]
MF, LC = "Multifidus_Semispinalis_Cervicis", "Longus_Colli"
d["mfss_csa"] = C(MF, "L") + C(MF, "R")
d["flex_csa"] = C(LC, "L") + C(LC, "R")
d["RQ1"] = (d[f"IMF_{MF}_L"] + d[f"IMF_{MF}_R"]) / 2                       # MFSS fatty infiltration
d["RQ2"] = d.flex_csa / d.mfss_csa                                          # deep flexor : deep extensor CSA
d["RQ3"] = (C(MF, "L") - C(MF, "R")).abs() / ((C(MF, "L") + C(MF, "R")) / 2)  # MFSS CSA asymmetry
ext = [MF, "Semispinalis_Capitis", "Splenius_Capitis"]
gL, gR = sum(C(x, "L") for x in ext), sum(C(x, "R") for x in ext)
d["RQ4"] = (gL - gR).abs() / ((gL + gR) / 2)                                # extensor group CSA asymmetry
assert np.allclose(d.loc[d.has_imaging == 1, "RQ3"], d.loc[d.has_imaging == 1, f"asym_CSA_{MF}"])

im = d[d.has_imaging == 1].copy()
RQS = ["RQ1", "RQ2", "RQ3", "RQ4"]
LAB = {"RQ1": "MFSS fatty infiltration", "RQ2": "Deep flexor to deep extensor CSA ratio",
       "RQ3": "MFSS CSA asymmetry", "RQ4": "Extensor group CSA asymmetry",
       "mfss_csa": "MFSS CSA", "flex_csa": "Longus colli and capitis CSA"}
RQNAME = {k: f"Research Question {k[-1]}" for k in RQS}                     # labels used in output files
MU = {k: im[k].mean() for k in LAB}; SD = {k: im[k].std() for k in LAB}   # standardize to imaging cohort

def fit(df, x, cov=COV, y="met", extra=()):
    df = df.dropna(subset=[x, y] + cov + list(extra)).copy()
    df["z"] = (df[x] - MU[x]) / SD[x]
    r = sm.Logit(df[y], sm.add_constant(df[["z"] + cov + list(extra)].astype(float))).fit(disp=0)
    lo, hi = np.exp(r.conf_int().loc["z"])
    return dict(n=len(df), events=int((df[y] == 0).sum()), OR=float(np.exp(r.params["z"])),
                lo=float(lo), hi=float(hi), p=float(r.pvalues["z"]))
fmt = lambda r: f"OR {r['OR']:.2f} ({r['lo']:.2f}-{r['hi']:.2f}), P = {fp(r['p'])}, n = {r['n']}, events = {r['events']}"

# ---------------------------------------------------------------------------
# 2. Descriptive statistics (Table 1)
# ---------------------------------------------------------------------------
hdr("2. Descriptive statistics (Table 1)")
g1, g0 = d[d.met == 1], d[d.met == 0]
say(f"  Full cohort n = {len(d)}; met MCID {len(g1)} ({len(g1)/len(d)*100:.1f}%), did not {len(g0)}")
say(f"  Imaging cohort n = {len(im)}; met MCID {im.met.sum()} ({im.met.mean()*100:.1f}%), did not {(im.met==0).sum()}")
t1 = []
def ms(s): return f"{s.mean():.2f} ± {s.std():.2f}"
def npct(s): return f"{int(s.sum())} ({s.mean()*100:.1f})"
def chi(col):
    return stats.chi2_contingency(pd.crosstab(d[col], d.met))[1]
t1.append(["Age, y, mean ± SD", f"{d.Age.mean():.1f} ± {d.Age.std():.1f}", f"{g1.Age.mean():.1f} ± {g1.Age.std():.1f}",
           f"{g0.Age.mean():.1f} ± {g0.Age.std():.1f}", stats.ttest_ind(g1.Age, g0.Age, equal_var=False).pvalue])
d["male"] = 1 - d.female; g1, g0 = d[d.met == 1], d[d.met == 0]
t1.append(["Male sex, n (%)", npct(d.male), npct(g1.male), npct(g0.male), chi("male")])
t1.append(["Surgical approach, n (%)", "", "", "", chi("approach")])
for code, lab in [(1, "ACDF"), (2, "ACCF"), (3, "Combined ACDF and ACCF")]:
    t1.append(["   " + lab, npct(d.approach == code), npct(g1.approach == code), npct(g0.approach == code), None])
d["syndrome"] = np.select([(d.myelopathy == 1) & (d.radiculopathy == 0), (d.myelopathy == 0) & (d.radiculopathy == 1),
                           (d.myelopathy == 1) & (d.radiculopathy == 1)], ["Myelopathy only", "Radiculopathy only", "Both"], "Neither")
g1, g0 = d[d.met == 1], d[d.met == 0]
t1.append(["Presenting syndrome, n (%)", "", "", "", chi("syndrome")])
for lab in ["Myelopathy only", "Radiculopathy only", "Both", "Neither"]:
    t1.append(["   " + lab, npct(d.syndrome == lab), npct(g1.syndrome == lab), npct(g0.syndrome == lab), None])
t1.append(["Levels fused, mean ± SD", ms(d.n_levels), ms(g1.n_levels), ms(g0.n_levels), stats.mannwhitneyu(g1.n_levels, g0.n_levels).pvalue])
t1.append(["Preoperative VAS, mean ± SD", ms(d.vas_pre), ms(g1.vas_pre), ms(g0.vas_pre), stats.mannwhitneyu(g1.vas_pre, g0.vas_pre).pvalue])
t1.append(["One-year VAS, mean ± SD", ms(d.vas_post), ms(g1.vas_post), ms(g0.vas_post), None])
t1.append(["Preoperative MRI available, n (%)", npct(d.has_imaging), npct(g1.has_imaging), npct(g0.has_imaging), chi("has_imaging")])
i1, i0 = im[im.met == 1], im[im.met == 0]
def mi(s, k=3): return f"{s.median():.{k}f} ({s.quantile(.25):.{k}f}-{s.quantile(.75):.{k}f})"
t1.append([f"Preoperative MRI measures (n = {len(im)}), median (IQR)", "", "", "", None])
for k, dec in [("RQ2", 3), ("mfss_csa", 1), ("flex_csa", 1), ("RQ1", 3), ("RQ3", 3), ("RQ4", 3)]:
    t1.append(["   " + LAB[k], mi(im[k], dec), mi(i1[k], dec), mi(i0[k], dec), stats.mannwhitneyu(i1[k], i0[k]).pvalue])
T1 = pd.DataFrame(t1, columns=["Characteristic", "Overall", "Met MCID", "Did not meet MCID", "P"])
T1["P"] = T1.P.map(lambda p: "" if p is None or pd.isna(p) else fp(p))
say(T1.to_string(index=False)); T1.to_csv(os.path.join(OUT, "table1.csv"), index=False)
say(f"\n  MCID met, imaging vs no imaging: {im.met.mean()*100:.1f}% vs {d[d.has_imaging==0].met.mean()*100:.1f}% "
    f"(chi-square P = {fp(chi('has_imaging'))})")
say(f"  Floor effect: baseline VAS = 3 in {(d.vas_pre==3).sum()} of 277; MCID met {d[d.vas_pre==3].met.mean()*100:.1f}% "
    f"at VAS = 3 vs {d[d.vas_pre>3].met.mean()*100:.1f}% at VAS > 3")

# ---------------------------------------------------------------------------
# 3. Primary models (Table 2)
# ---------------------------------------------------------------------------
hdr("3. Primary models (Table 2): logistic regression, OR per 1 SD, adjusted for " + ", ".join(COV))
say(f"  Bonferroni alpha for 4 research questions = {0.05/4}")
t2 = []
for k in RQS + ["mfss_csa", "flex_csa"]:
    r = fit(im, k); t2.append([LAB[k], r["n"], f"{r['OR']:.2f}", f"{r['lo']:.2f}-{r['hi']:.2f}", fp(r["p"])])
    say(f"  {LAB[k]:40s} {fmt(r)}")
pd.DataFrame(t2, columns=["MRI measure", "n", "Adjusted OR per SD", "95% CI", "P"]).to_csv(os.path.join(OUT, "table2.csv"), index=False)
say(f"  Unadjusted ratio comparison: Mann-Whitney P = {fp(stats.mannwhitneyu(i1.RQ2, i0.RQ2).pvalue)}, "
    f"Welch P = {fp(stats.ttest_ind(i1.RQ2, i0.RQ2, equal_var=False).pvalue)}")

say("\n  MCID by quartile of the flexor:extensor ratio (Figure 3)")
im["q"] = pd.qcut(im.RQ2, 4, labels=False)
for qq in range(4):
    s = im[im.q == qq]; k, n = int(s.met.sum()), len(s); lo, hi = proportion_confint(k, n, method="wilson")
    say(f"   Q{qq+1}: ratio {s.RQ2.min():.2f}-{s.RQ2.max():.2f}  {k}/{n} = {k/n*100:.1f}%  (Wilson 95% CI {lo*100:.1f}-{hi*100:.1f})")
r = sm.Logit(im.met, sm.add_constant(im.q.astype(float))).fit(disp=0)
say(f"   Unadjusted P for trend across quartiles = {fp(r.pvalues['q'])}")

# ---------------------------------------------------------------------------
# 4. Model checks
# ---------------------------------------------------------------------------
hdr("4. Model checks")
say("  Box-Tidwell (x*ln(x) term added to the adjusted model):")
for k in RQS + ["mfss_csa", "flex_csa"]:
    df = im[COV + ["met"]].copy(); x = im[k]; df["x"], df["xl"] = x, x * np.log(x)
    r = sm.Logit(df.met, sm.add_constant(df[["x", "xl"] + COV].astype(float))).fit(disp=0)
    say(f"    {LAB[k]:40s} P = {fp(r.pvalues['xl'])}")
say("  Variance inflation factors:")
for k in RQS:
    X = sm.add_constant(im[[k] + COV].astype(float))
    say(f"    {RQNAME[k]} ({LAB[k]}): " + ", ".join(f"{RQNAME.get(c, c)} {variance_inflation_factor(X.values, i):.2f}" for i, c in enumerate(X.columns) if c != "const"))
say(f"  Syndrome in imaging cohort: neither {((im.myelopathy==0)&(im.radiculopathy==0)).sum()}, both {((im.myelopathy==1)&(im.radiculopathy==1)).sum()}")
say("  Shapiro-Wilk:")
for k in RQS + ["mfss_csa", "flex_csa"]:
    say(f"    {LAB[k]:40s} P = {fp(stats.shapiro(im[k]).pvalue)}")
say("  Mann-Whitney vs Welch (met vs did not meet):")
for k in RQS + ["mfss_csa", "flex_csa"]:
    say(f"    {LAB[k]:40s} MW P = {fp(stats.mannwhitneyu(i1[k], i0[k]).pvalue)}  Welch P = {fp(stats.ttest_ind(i1[k], i0[k], equal_var=False).pvalue)}")

# ---------------------------------------------------------------------------
# 5. Outlier review
# ---------------------------------------------------------------------------
hdr("5. Outlier review")
def iqr_flags(s):
    q1, q3 = s.quantile([.25, .75]); i = q3 - q1; return s[(s < q1 - 1.5 * i) | (s > q3 + 1.5 * i)]
for k in RQS:
    say(f"  1.5xIQR flags, {LAB[k]}: IDs {sorted(im.loc[iqr_flags(im[k]).index, 'ID'].tolist())}")
OUTLIERS = [79, 152, 163, 237]   # implausible values judged on review of segmentation output
cols = ["ID", f"Vol_{LC}_L_mm3", f"AI_CSA_{LC}", f"AI_Vol_{LC}", "n_compressed_positions", f"asym_IMF_{MF}", "qc_any_flag"]
say(im.loc[im.ID.isin(OUTLIERS), cols].to_string(index=False))
say(f"  Smallest left longus colli volumes: {[round(v,1) for v in im[f'Vol_{LC}_L_mm3'].nsmallest(3)]}")
say(f"  Median compressed positions: {im.n_compressed_positions.median():.0f}")
say(f"  Largest MFSS IMF asymmetry (ID: value): "
    f"{[(int(a), round(float(b),3)) for a,b in im.nlargest(3, f'asym_IMF_{MF}')[['ID', f'asym_IMF_{MF}']].values]}")
for q in ["qc_canal_implausible", "qc_cord_vol_outlier", "qc_occupation_ceiling", "qc_any_flag"]:
    say(f"  {q}: {int(im[q].sum())}")
say(f"  qc_mscc_saturated: {int(im.qc_mscc_saturated.sum())} of {len(im)} (MSCC unusable; not analyzed)")
excl = im[(im.qc_any_flag == 0) & ~im.ID.isin(OUTLIERS)]
say(f"  Sensitivity cohort after excluding outliers and QC failures: n = {len(excl)} "
    f"(outlier ID 79 also failed QC; 25 + 3 = {len(im) - len(excl)})")

# ---------------------------------------------------------------------------
# 6. Sensitivity analyses (Table 3)
# ---------------------------------------------------------------------------
hdr("6. Sensitivity analyses (Table 3)")
SPEC = [("Primary model", lambda k: fit(im, k)),
        ("Adjusted for preoperative VAS", lambda k: fit(im, k, extra=["vas_pre"])),
        ("Baseline VAS > 3", lambda k: fit(im[im.vas_pre > 3], k)),
        ("Outliers and QC failures excluded", lambda k: fit(excl, k)),
        (">=50% reduction in VAS", lambda k: fit(im, k, y="met50")),
        ("Combined coded as ACDF", lambda k: fit(im, k, cov=["accf_only"] + BASE)),
        ("Combined as separate category", lambda k: fit(im, k, cov=["accf_only", "combined"] + BASE)),
        ("Combined excluded", lambda k: fit(im[im.approach != 3], k, cov=["accf_only"] + BASE)),
        ("All four measures in one model (mutual adjustment)", lambda k: fit(im, k, extra=[x for x in RQS if x != k]))]
rows = []
for name, f in SPEC:
    res = {k: f(k) for k in RQS}
    rows.append([name, res["RQ1"]["n"], res["RQ1"]["events"]] +
                sum([[f"{res[k]['OR']:.2f} ({res[k]['lo']:.2f}-{res[k]['hi']:.2f})", fp(res[k]["p"])] for k in RQS], []))
B = 2000
boot = {}
for k in RQS:
    rng = np.random.default_rng(42); ors = []
    for _ in range(B):
        s = im.sample(len(im), replace=True, random_state=int(rng.integers(1e9)))
        try: ors.append(fit(s, k)["OR"])
        except Exception: pass
    boot[k] = (np.percentile(ors, 2.5), np.percentile(ors, 97.5), len(ors))
rows.append([f"Bootstrap 95% CI ({B} resamples)", len(im), int((im.met == 0).sum())] +
            sum([[f"({boot[k][0]:.2f}-{boot[k][1]:.2f})", "-"] for k in RQS], []))
T3 = pd.DataFrame(rows, columns=["Analysis", "n", "Events"] + sum([[f"{RQNAME[k]} OR (95% CI)", f"{RQNAME[k]} P"] for k in RQS], []))
say(T3.to_string(index=False)); T3.to_csv(os.path.join(OUT, "table3.csv"), index=False)
say(f"  Combined ACDF+ACCF in imaging cohort: {int((im.approach == 3).sum())} (full cohort {int((d.approach == 3).sum())})")

# ---------------------------------------------------------------------------
# 7. Exploratory analyses
# ---------------------------------------------------------------------------
hdr("7. Exploratory analyses (Mann-Whitney U, met vs did not meet MCID)")
asym = [c for c in im.columns if c.startswith("asym_") and "mean_all" not in c]
say(f"  {len(asym)} left-right asymmetry indices; Bonferroni alpha = {0.05/len(asym):.4f}")
ps = {c: stats.mannwhitneyu(im.loc[im.met == 1, c].dropna(), im.loc[im.met == 0, c].dropna()).pvalue for c in asym}
for c, p in sorted(ps.items(), key=lambda kv: kv[1]): say(f"    {c:45s} P = {fp(p)}")
canal = ["mean_occupation_ratio", "global_occupation_ratio", "min_canal_diam_mm", "mean_canal_diam_mm",
         "n_compressed_positions", "total_canal_vol_mm3", "Total_Spinal_Cord_Vol_mm3", "Total_Vertebrae_Vol_mm3", "Total_Disc_Vol_mm3"]
say("  Canal, cord and vertebral/disc volume measures:")
for c in canal:
    s = im[[c, "met"]].dropna()
    say(f"    {c:45s} P = {fp(stats.mannwhitneyu(s.loc[s.met == 1, c], s.loc[s.met == 0, c]).pvalue)}")

say("\nDone.")
LOG.close()
