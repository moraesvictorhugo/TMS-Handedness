import pandas as pd
import numpy as np
from pymer4.models import Lmer

df = pd.read_csv("data/results_reprocessed_all_trials.csv")

# --- preparação ---
df = df.dropna(subset=["MEP_amplitude"])
df = df[df["MEP_amplitude"] > 0]
df["log_mep"] = np.log(df["MEP_amplitude"])

for c in ["subject", "hemisphere", "type", "condition", "muscle"]:
    df[c] = df[c].astype(str)

mod = Lmer(
    "log_mep ~ hemisphere * type * condition * muscle + (1 + hemisphere | subject)",
    data=df,
)
mod.fit(
    factors={
        "hemisphere": sorted(df["hemisphere"].unique()),
        "type": ["R", "C"],
        "condition": sorted(df["condition"].unique()),
        "muscle": ["FRC", "ECR", "FPB"],
    },
    REML=True, summarize=False,
)
print(mod.anova(force_orthogonal=True))

mm, con = mod.post_hoc(
    marginal_vars="hemisphere",
    grouping_vars=["muscle", "type"],
    p_adjust="tukey",
)
print(con)

# efeitos na escala original (razão de amplitudes)
con["ratio"] = np.exp(con["Estimate"])
print(con[["Contrast", "muscle", "type", "ratio", "P-val"]])






import matplotlib.pyplot as plt
import numpy as np

# médias marginais estimadas (escala log) por hemisfério x tipo, só FPB
mm_fpb, _ = mod.post_hoc(
    marginal_vars=["hemisphere", "type"],
    grouping_vars=["muscle"],
    p_adjust="tukey",
)
d = mm_fpb[mm_fpb["muscle"] == "FPB"].copy()
d["mep"]  = np.exp(d["Estimate"])
d["lo"]   = np.exp(d["2.5_ci"])
d["hi"]   = np.exp(d["97.5_ci"])

fig, ax = plt.subplots(figsize=(5, 4))
types  = ["R", "C"]
hemis  = ["HD", "HE"]
colors = {"HD": "#2b6cb0", "HE": "#c53030"}
x = np.arange(len(types)); w = 0.35

for i, h in enumerate(hemis):
    s = d.set_index(["type", "hemisphere"]).loc[[(t, h) for t in types]]
    ax.bar(x + (i - 0.5) * w, s["mep"], w, label=h, color=colors[h],
           yerr=[s["mep"] - s["lo"], s["hi"] - s["mep"]],
           capsize=4, error_kw=dict(lw=1))

ax.set_xticks(x); ax.set_xticklabels(["R", "C"])
ax.set_xlabel("Type"); ax.set_ylabel("MEP amplitude (mV, back-transformed)")
ax.set_title("FPB — reversal of hemispheric asymmetry")
ax.legend(title="Hemisphere", frameon=False)
ax.spines[["top", "right"]].set_visible(False)

# anotações de significância
for xi, p in zip(x, ["p = 0.021", "p = 0.026"]):
    ytop = d[d["type"] == types[list(x).index(xi)]]["hi"].max()
    ax.plot([xi - w/2, xi + w/2], [ytop*1.05]*2, color="k", lw=1)
    ax.text(xi, ytop*1.07, p, ha="center", fontsize=9)

plt.tight_layout()
plt.savefig("figs/fpb_asymmetry.png", dpi=300)
plt.show()


