"""
Sorghum multi-environment trial analysis in Python
---------------------------------------------------------------------------
The same analysis as R/sorghum_analysis.R, so you can compare the two languages
step by step. Both scripts give identical numbers.

Design : 20 genotypes x 3 locations x 3 reps, RCBD within each location
Steps  : 1. import & check data   2. descriptive statistics
         3. ANOVA (per location and combined)
         4. variance components & broad-sense heritability
         5. trait correlations     6. figures
Data   : data/sorghum_met_trial.csv (SIMULATED, for teaching only)

Run from the project folder:   python python/sorghum_analysis.py
Packages: pandas, numpy, scipy, statsmodels, matplotlib, seaborn
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # save figures to files without opening windows
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.anova import anova_lm

Path("results").mkdir(exist_ok=True)
Path("figures").mkdir(exist_ok=True)

TRAITS = ["grain_yield_t_ha", "days_to_flowering", "plant_height_cm",
          "anthracnose_1to9", "grain_mold_1to9", "kernel_wt_1000_g"]

# ---------------------------------------------------------------------------
# 1. Import and check the data
# ---------------------------------------------------------------------------
dat = pd.read_csv("data/sorghum_met_trial.csv")

# Design columns must be categories, not numbers (same reason as in R).
for col in ["location", "rep", "genotype"]:
    dat[col] = dat[col].astype("category")

print(dat.dtypes, "\n")
print("Missing values per column:\n", dat.isna().sum(), "\n")
print("Plots per genotype x location (should all be 3):")
print(pd.crosstab(dat["genotype"], dat["location"]).head(), "\n")

assert dat["anthracnose_1to9"].between(1, 9).all()
assert dat["grain_mold_1to9"].between(1, 9).all()

# ---------------------------------------------------------------------------
# 2. Descriptive statistics
# ---------------------------------------------------------------------------
desc = dat[TRAITS].agg(["mean", "std", "min", "max"]).T
desc["CV_percent"] = 100 * desc["std"] / desc["mean"]
print("Descriptive statistics (all plots):\n", desc.round(2), "\n")
desc.round(3).to_csv("results/py_descriptive_stats.csv")

print("Grain yield mean by location:")
print(dat.groupby("location", observed=True)["grain_yield_t_ha"].mean().round(2), "\n")

geno_means = (dat.groupby("genotype", observed=True)[TRAITS].mean()
                 .sort_values("grain_yield_t_ha", ascending=False))
print("Top 5 genotypes for grain yield:")
print(geno_means[["grain_yield_t_ha", "anthracnose_1to9"]].head().round(2), "\n")
geno_means.to_csv("results/py_genotype_means.csv")

# ---------------------------------------------------------------------------
# 3. Analysis of variance
# ---------------------------------------------------------------------------
# 3a. Per location (RCBD): y = rep + genotype + error
print("--- RCBD ANOVA for grain yield at each location ---")
for loc, sub in dat.groupby("location", observed=True):
    fit = smf.ols("grain_yield_t_ha ~ C(rep) + C(genotype)", data=sub).fit()
    print(f"\n{loc}\n", anova_lm(fit).round(4))

# 3b. Combined over locations, with the correct F-tests for random locations
FORMULA = "{y} ~ C(location) + C(location):C(rep) + C(genotype) + C(genotype):C(location)"
TERMS = {"loc": "C(location)", "rep": "C(location):C(rep)",
         "g": "C(genotype)", "gl": "C(genotype):C(location)", "err": "Residual"}


def combined_anova(trait):
    tab = anova_lm(smf.ols(FORMULA.format(y=trait), data=dat).fit())

    def test(term, error_term):
        F = tab.loc[term, "mean_sq"] / tab.loc[error_term, "mean_sq"]
        tab.loc[term, "F"] = F
        tab.loc[term, "PR(>F)"] = stats.f.sf(F, tab.loc[term, "df"], tab.loc[error_term, "df"])

    test(TERMS["loc"], TERMS["rep"])   # location vs rep(location)
    test(TERMS["g"], TERMS["gl"])      # genotype vs G x L
    return tab


print("\n--- Combined ANOVA for grain yield (correct F-tests) ---")
print(combined_anova("grain_yield_t_ha").round(4), "\n")

# ---------------------------------------------------------------------------
# 4. Variance components and broad-sense heritability (entry-mean basis)
# ---------------------------------------------------------------------------
# MS_G = s2_e + r*s2_ge + r*e*s2_g ; MS_GxL = s2_e + r*s2_ge ; MS_err = s2_e
# H2 = s2_g / (s2_g + s2_ge/e + s2_e/(r*e))
e = dat["location"].nunique()
r = dat["rep"].nunique()


def heritability(trait):
    ms = anova_lm(smf.ols(FORMULA.format(y=trait), data=dat).fit())["mean_sq"]
    s2_e = ms[TERMS["err"]]
    s2_ge = max((ms[TERMS["gl"]] - s2_e) / r, 0)
    s2_g = max((ms[TERMS["g"]] - ms[TERMS["gl"]]) / (r * e), 0)
    H2 = s2_g / (s2_g + s2_ge / e + s2_e / (r * e))
    return pd.Series({"var_G": s2_g, "var_GxL": s2_ge, "var_error": s2_e,
                      "H2": H2, "GCV_percent": 100 * np.sqrt(s2_g) / dat[trait].mean()})


h2 = pd.DataFrame({t: heritability(t) for t in TRAITS}).T
print("Variance components and heritability:\n", h2.round(3), "\n")
h2.round(4).to_csv("results/py_heritability.csv")

# ---------------------------------------------------------------------------
# 5. Trait correlations (on genotype means)
# ---------------------------------------------------------------------------
cor_mat = geno_means[TRAITS].corr()
p_mat = pd.DataFrame(
    [[stats.pearsonr(geno_means[a], geno_means[b])[1] for b in TRAITS] for a in TRAITS],
    index=TRAITS, columns=TRAITS)
print("Phenotypic correlations among genotype means:\n", cor_mat.round(2), "\n")
cor_mat.round(3).to_csv("results/py_correlations.csv")
p_mat.map(lambda v: float(f"{v:.3g}")).to_csv("results/py_correlation_pvalues.csv")

# ---------------------------------------------------------------------------
# 6. Figures
# ---------------------------------------------------------------------------
sns.set_theme(style="whitegrid", font_scale=1.05)

# 6a. Yield distribution by location
fig, ax = plt.subplots(figsize=(6, 4.5))
sns.boxplot(data=dat, x="location", y="grain_yield_t_ha", hue="location",
            showfliers=False, boxprops={"alpha": 0.6}, legend=False, dodge=False, ax=ax)
sns.stripplot(data=dat, x="location", y="grain_yield_t_ha", color="black",
              size=3, alpha=0.6, jitter=0.15, ax=ax)
ax.set(xlabel="", ylabel="Grain yield (t/ha)", title="Grain yield by location")
fig.tight_layout(); fig.savefig("figures/py_yield_by_location.png", dpi=150); plt.close(fig)

# 6b. G x E interaction plot
gxl = (dat.groupby(["genotype", "location"], observed=True)["grain_yield_t_ha"]
          .mean().unstack())
top5 = list(geno_means.index[:5])
fig, ax = plt.subplots(figsize=(7, 4.5))
for g, row in gxl.iterrows():
    if g in top5:
        ax.plot(row.index, row.values, marker="o", lw=2, label=g)
    else:
        ax.plot(row.index, row.values, marker="o", ms=3, lw=1, color="0.75", zorder=0)
ax.set(ylabel="Mean grain yield (t/ha)", title="Genotype x location interaction")
ax.legend(title="Top 5", bbox_to_anchor=(1.02, 1), loc="upper left")
fig.tight_layout(); fig.savefig("figures/py_gxe_interaction.png", dpi=150); plt.close(fig)

# 6c. Correlation heatmap
fig, ax = plt.subplots(figsize=(7, 6))
sns.heatmap(cor_mat, annot=True, fmt=".2f", cmap="RdBu", vmin=-1, vmax=1,
            square=True, linewidths=0.5, cbar_kws={"label": "r"}, ax=ax)
ax.set_title("Correlations among genotype means")
fig.tight_layout(); fig.savefig("figures/py_correlation_heatmap.png", dpi=150); plt.close(fig)

# 6d. Yield vs anthracnose
fig, ax = plt.subplots(figsize=(6.5, 4.5))
sns.regplot(data=geno_means, x="anthracnose_1to9", y="grain_yield_t_ha",
            scatter_kws={"s": 35, "color": "#2166AC"}, line_kws={"color": "0.3"}, ax=ax)
for g, row in geno_means.iterrows():
    ax.annotate(g, (row["anthracnose_1to9"], row["grain_yield_t_ha"]),
                textcoords="offset points", xytext=(0, 6), ha="center", fontsize=8)
ax.set(xlabel="Anthracnose severity (1 = resistant, 9 = susceptible)",
       ylabel="Mean grain yield (t/ha)", title="Yield vs anthracnose (genotype means)")
fig.tight_layout(); fig.savefig("figures/py_yield_vs_anthracnose.png", dpi=150); plt.close(fig)

print("Done. Tables are in results/ and figures are in figures/.")
