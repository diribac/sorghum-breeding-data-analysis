"""
Simulate a sorghum multi-environment yield trial (METs).

Design : 20 genotypes x 3 locations x 3 replications (RCBD within each location)
Traits : grain yield, days to flowering, plant height, anthracnose severity,
         grain mold severity, 1000-kernel weight

All values are SIMULATED for teaching. They are not real breeding-program data.
Run from the project folder:  python python/simulate_data.py
"""
import numpy as np
import pandas as pd

rng = np.random.default_rng(2026)

genotypes = [f"G{i:02d}" for i in range(1, 21)]
locations = ["Manhattan", "Hays", "Garden City"]
reps = [1, 2, 3]

# ---- Trait set-up: overall mean, location shifts, and variance components ----
traits = {
    #  name                 mean   loc shifts            sd_G   sd_GxE  sd_block sd_error
    "grain_yield_t_ha":   (6.0,  [0.6, -0.3, -0.8],    0.55,  0.30,   0.15,    0.45),
    "days_to_flowering":  (68.0, [-1.0, 0.5, 2.0],     3.00,  1.00,   0.50,    1.50),
    "plant_height_cm":    (125., [5.0, -3.0, -6.0],   12.00,  4.00,   2.00,    6.00),
    "anthracnose_1to9":   (4.0,  [1.0, -0.5, -1.0],    1.30,  0.50,   0.20,    0.80),
    "grain_mold_1to9":    (4.0,  [0.8, -0.2, -0.8],    1.10,  0.50,   0.20,    0.80),
    "kernel_wt_1000_g":   (27.0, [0.5, 0.0, -1.0],     2.50,  0.80,   0.30,    1.20),
}
names = list(traits)

# Genetic correlations among genotype effects (order = names above).
# Yield is lower in disease-susceptible and very late genotypes.
R = np.array([
    # yld   dtf   ht    anth  mold  kwt
    [1.00, 0.20, 0.35, -0.55, -0.45, 0.40],
    [0.20, 1.00, 0.40,  0.10,  0.25, 0.00],
    [0.35, 0.40, 1.00, -0.10,  0.00, 0.15],
    [-0.55, 0.10, -0.10, 1.00, 0.45, -0.20],
    [-0.45, 0.25, 0.00, 0.45, 1.00, -0.30],
    [0.40, 0.00, 0.15, -0.20, -0.30, 1.00],
])
sd_G = np.array([traits[t][2] for t in names])
cov_G = R * np.outer(sd_G, sd_G)
G_eff = pd.DataFrame(rng.multivariate_normal(np.zeros(len(names)), cov_G, size=len(genotypes)),
                     index=genotypes, columns=names)

rows = []
for li, loc in enumerate(locations):
    gxe = {t: rng.normal(0, traits[t][3], len(genotypes)) for t in names}
    block = {t: rng.normal(0, traits[t][4], len(reps)) for t in names}
    for r_i, rep in enumerate(reps):
        order = rng.permutation(len(genotypes))  # randomization within each block
        for plot_in_block, gi in enumerate(order, start=1):
            g = genotypes[gi]
            rec = {"location": loc, "rep": rep,
                   "plot": (li + 1) * 1000 + rep * 100 + plot_in_block,
                   "genotype": g}
            for t in names:
                mean, shifts, _, _, _, sd_e = traits[t]
                val = (mean + shifts[li] + G_eff.loc[g, t] + gxe[t][gi]
                       + block[t][r_i] + rng.normal(0, sd_e))
                rec[t] = val
            rows.append(rec)

df = pd.DataFrame(rows)

# Make values look like field data
df["grain_yield_t_ha"] = df["grain_yield_t_ha"].clip(lower=1).round(2)
df["days_to_flowering"] = df["days_to_flowering"].round().astype(int)
df["plant_height_cm"] = df["plant_height_cm"].round().astype(int)
for t in ["anthracnose_1to9", "grain_mold_1to9"]:
    df[t] = df[t].round().clip(1, 9).astype(int)
df["kernel_wt_1000_g"] = df["kernel_wt_1000_g"].round(1)

df = df.sort_values(["location", "rep", "plot"]).reset_index(drop=True)
df.to_csv("data/sorghum_met_trial.csv", index=False)
print(f"Wrote data/sorghum_met_trial.csv: {df.shape[0]} plots x {df.shape[1]} columns")
