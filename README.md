# Sorghum Breeding Data Analysis (R & Python)

[![Run analysis](https://github.com/diribac/sorghum-breeding-data-analysis/actions/workflows/run-analysis.yml/badge.svg)](https://github.com/diribac/sorghum-breeding-data-analysis/actions/workflows/run-analysis.yml)

A beginner-friendly, reproducible analysis of a **sorghum multi-environment yield trial**, written twice, once in **R** and once in **Python**, so the two languages can be compared line by line. Both scripts give identical results.

> **Note:** the dataset is **simulated** for teaching. It mimics a typical sorghum breeding trial but contains no real breeding-program data.

---

## 🌾 The trial

| Item | Details |
|---|---|
| Genotypes | 20 entries (G01–G20) |
| Locations | 3 (Manhattan, Hays, Garden City, Kansas) |
| Design | Randomized complete block design (RCBD), 3 replications per location |
| Plots | 180 |
| Traits | Grain yield (t/ha), days to flowering, plant height (cm), anthracnose severity (1–9), grain mold severity (1–9), 1000-kernel weight (g) |

## 🔬 What the analysis does

1. **Import and check the data**: convert design columns to factors, look for missing values, confirm the design is balanced, check disease scores are on the 1–9 scale.
2. **Descriptive statistics**: mean, SD, range and CV for each trait, plus location and genotype means.
3. **Analysis of variance**
   - RCBD ANOVA within each location: `y = rep + genotype + error`
   - Combined ANOVA across locations: `y = location + rep(location) + genotype + genotype×location + error`, with the **correct F-tests** when locations are random (genotype is tested against G×L, not against the residual)
4. **Variance components and broad-sense heritability** (entry-mean basis), from expected mean squares:

   $$H^2 = \frac{\sigma^2_G}{\sigma^2_G + \sigma^2_{GL}/e + \sigma^2_\varepsilon/(re)}$$

   The R script cross-checks these against a mixed model fitted with `lme4`.
5. **Trait correlations** among genotype means, with p-values.
6. **Figures**: yield by location, a G×E interaction plot, a correlation heatmap, and yield vs. anthracnose.

## 📊 Key results

| Trait | σ²G | σ²GL | σ²e | H² |
|---|---|---|---|---|
| Grain yield (t/ha) | 0.269 | 0.133 | 0.180 | 0.81 |
| Days to flowering | 14.98 | 0.80 | 2.90 | 0.96 |
| Plant height (cm) | 155.7 | 15.4 | 39.9 | 0.94 |
| Anthracnose (1–9) | 1.49 | 0.34 | 0.67 | 0.89 |
| Grain mold (1–9) | 0.92 | 0.22 | 0.70 | 0.86 |
| 1000-kernel weight (g) | 6.14 | 0.47 | 1.35 | 0.95 |

- **Locations differed strongly** in yield (Manhattan 6.73, Hays 5.40, Garden City 5.16 t/ha).
- **G×L interaction was significant** for yield (p < 0.001): genotype rankings shift between locations, which is why multi-location testing matters.
- **Yield and anthracnose were negatively correlated** (r = −0.64): susceptible entries lost yield.
- **A breeding insight:** G08 had the highest mean yield but a high grain mold score (6), while G07 combined near-top yield with low anthracnose and grain mold. That makes G07 the more balanced selection.

## 📈 Figures

![Genotype x location interaction](figures/R_gxe_interaction.png)
![Yield vs anthracnose](figures/R_yield_vs_anthracnose.png)
![Correlation heatmap](figures/R_correlation_heatmap.png)
![Yield by location](figures/R_yield_by_location.png)

## 📁 Repository structure

```
sorghum-breeding-data-analysis/
├── .github/workflows/run-analysis.yml   # automation
├── data/
│   └── sorghum_met_trial.csv     # simulated trial data (180 plots)
├── R/
│   └── sorghum_analysis.R        # full analysis in R
├── python/
│   ├── sorghum_analysis.py       # same analysis in Python
│   └── simulate_data.py          # how the dataset was generated
├── requirements.txt              # Python packages
├── results/                      # tables written by the scripts
└── figures/                      # plots written by the scripts
```

## ▶️ How to run

Run each script from the main project folder, so the paths to `data/` work.

**R** (tested with R 4.x)

```r
install.packages(c("ggplot2", "lme4"))   # one time only
source("R/sorghum_analysis.R")           # in RStudio, or:  Rscript R/sorghum_analysis.R
```

**Python** (tested with Python 3.13)

```bash
pip install -r requirements.txt          # one time only
python python/sorghum_analysis.py
```

Each script creates `results/` (CSV tables) and `figures/` (PNG plots). R outputs start with `R_` and Python outputs start with `py_`, so you can compare them.

### ⚙️ Automated with GitHub Actions

Every change to the code or data triggers [`.github/workflows/run-analysis.yml`](.github/workflows/run-analysis.yml). On GitHub's servers it runs both scripts and commits the updated `results/` and `figures/` back to the repository.

## 🧠 Notes for learners

- **Why factors matter:** if `rep` is left as a number, R and Python fit it as a slope rather than a block effect, and the ANOVA is wrong.
- **Why the F-test changes across locations:** when locations are a random sample of the target region, the genotype effect has to be larger than its own inconsistency across locations (G×L), not just larger than plot-to-plot noise.
- **Entry-mean heritability** tells you how reliable genotype means are for selection in *this* trial. It rises with more reps and more locations.

## 👤 Author

**Diriba Chere**, Plant Breeder & Quantitative Geneticist, Kansas State University
[GitHub profile](https://github.com/diribac) · [Google Scholar](https://scholar.google.com/citations?user=E4BavlcAAAAJ&hl=en) · [ORCID](https://orcid.org/0000-0002-3040-284X)
