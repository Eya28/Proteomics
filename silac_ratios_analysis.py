"""SILAC ratio analysis of a MaxQuant proteinGroups table.

Course exercise on SILAC labeling: cells were treated with cisplatin,
cisplatin + nicotinamide (PARP inhibition), or left untreated, and the
heavy/medium/light (H/M/L) SILAC ratios were quantified per protein.

Sections:
  1. load and clean the proteinGroups table
  2. ratio distributions before vs after MaxQuant normalization
  3. pipetting error (median log2 ratio per ratio type)
  4. H/L vs M/L comparison, with regulated proteins labeled
  5. p53 (P04637) and Rad23 (P54725) lookup
  6. SILAC pair hunt: labeled intensities per student sample
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from adjustText import adjust_text

sns.set_theme(style="ticks")

# ------------------------------------------------------------------
# 1. load and clean
# ------------------------------------------------------------------

# MaxQuant proteinGroups.txt output
data = pd.read_csv("proteinGroups_uni.txt", sep="\t")

# keep the sample of interest (sample 2) plus the QC flag columns
selected_data = data[
    ["Protein.IDs"]
    + [c for c in data.columns if c.endswith(".2")]
    + ["Reverse", "Potential.contaminant"]
]

# which proteins are flagged as contaminants?
print(selected_data.loc[selected_data["Potential.contaminant"] == "+", "Protein.IDs"])

# drop contaminants and reversed (decoy) hits
selected_data = selected_data[
    (selected_data["Potential.contaminant"] != "+") & (selected_data["Reverse"] != "+")
]

# ------------------------------------------------------------------
# 2. ratio distributions, before vs after normalization
# ------------------------------------------------------------------

RATIO_COLS = ["Ratio.H.L.2", "Ratio.M.L.2", "Ratio.H.M.2"]
RATIO_COLS_NORM = [
    "Ratio.H.L.normalized.2",
    "Ratio.M.L.normalized.2",
    "Ratio.H.M.normalized.2",
]


def long_ratios(df, cols):
    """Wide -> long: one row per protein and ratio type, with log2 ratio."""
    d = df.melt(id_vars="Protein.IDs", value_vars=cols, var_name="name", value_name="value").dropna()
    d["logRatio"] = np.log2(d["value"])
    return d


d_l = long_ratios(selected_data, RATIO_COLS)        # raw ratios
d_l_n = long_ratios(selected_data, RATIO_COLS_NORM)  # normalized ratios

# raw ratios: the three distributions sit at different medians
fig, ax = plt.subplots()
for name, grp in d_l.groupby("name"):
    sns.kdeplot(grp["logRatio"], fill=True, alpha=0.3, label=name, ax=ax)
ax.set_xlabel("log2 ratio")
ax.legend()
fig.savefig("density_raw_ratios.png", dpi=300, bbox_inches="tight")

# after normalization the distributions should be centered on 0
fig, ax = plt.subplots()
for name, grp in d_l_n.groupby("name"):
    sns.kdeplot(grp["logRatio"], fill=True, alpha=0.3, label=name, ax=ax)
ax.set_xlabel("log2 ratio")
ax.legend()
fig.savefig("density_normalized_ratios.png", dpi=300, bbox_inches="tight")

# ------------------------------------------------------------------
# 3. pipetting error
# ------------------------------------------------------------------
# median log2 ratio per ratio type; 2^median converts back to the linear
# scale -> how far the typical mixing deviates from the expected 1:1:1

pipetting = (
    d_l.assign(logRatio=np.log2(d_l["value"]))
    .groupby("name")["logRatio"]
    .agg(median_of_population="median")
)
pipetting["pipetting_error"] = 2 ** pipetting["median_of_population"]
print(pipetting)

# ------------------------------------------------------------------
# 4. H/L vs M/L comparison
# ------------------------------------------------------------------

wide = (
    d_l_n[d_l_n["name"] != "Ratio.H.M.normalized.2"]
    .pivot(index="Protein.IDs", columns="name", values="logRatio")
    .reset_index()
)

fig, ax = plt.subplots()
ax.scatter(wide["Ratio.H.L.normalized.2"], wide["Ratio.M.L.normalized.2"], alpha=0.3, s=10)
ax.set_xlabel("ratio H/L normalized")
ax.set_ylabel("ratio M/L normalized")
fig.savefig("HL_vs_ML.png", dpi=300, bbox_inches="tight")

# ------------------------------------------------------------------
# 5. same plot, with regulated proteins labeled
# ------------------------------------------------------------------

plot_df = (
    d_l_n[d_l_n["name"] != "Ratio.H.M.normalized.2"]
    .copy()
    # short gene name from the MaxQuant protein ID
    .assign(
        protein_name=lambda d: d["Protein.IDs"].str.replace(r"_.*$", "", regex=True).str.replace(
            r"^.*\|", "", regex=True
        ),
        regulated=lambda d: np.where(d["logRatio"].abs() > 1, "regulated", "not regulated"),
        plot_label=lambda d: np.where(d["regulated"] == "regulated", d["protein_name"], ""),
    )
    .pivot_table(
        index=["Protein.IDs", "protein_name", "regulated", "plot_label"],
        columns="name",
        values="logRatio",
    )
    .reset_index()
)

fig, ax = plt.subplots()
for status, color in [("regulated", "#E41A1C"), ("not regulated", "grey")]:
    sub = plot_df[plot_df["regulated"] == status]
    ax.scatter(
        sub["Ratio.H.L.normalized.2"],
        sub["Ratio.M.L.normalized.2"],
        alpha=0.3,
        s=10,
        color=color,
        label=status,
    )
ax.set_xlabel("ratio H/L normalized")
ax.set_ylabel("ratio M/L normalized")
ax.legend(title="")

# repel the labels (equivalent of ggrepel)
labels = plot_df[plot_df["plot_label"] != ""]
texts = [
    ax.text(x, y, lab, size=6, color="black")
    for x, y, lab in zip(
        labels["Ratio.H.L.normalized.2"], labels["Ratio.M.L.normalized.2"], labels["plot_label"]
    )
]
adjust_text(texts, ax=ax)
fig.savefig("HL_vs_ML_labeled.png", dpi=300, bbox_inches="tight")

# ------------------------------------------------------------------
# 6. p53 and Rad23
# ------------------------------------------------------------------
# p53   = P04637
# rad23 = P54725

print(data.loc[data["Protein.IDs"].str.contains("P04637", na=False), "Protein.IDs"])

print(d_l.loc[d_l["Protein.IDs"].str.contains("P54725", na=False), "Protein.IDs"].unique())

# Rad23 intensity across the three treatments
intensity_cols = [c for c in selected_data.columns if c.startswith("Intensity.")]
rad23 = (
    selected_data[selected_data["Protein.IDs"].str.contains("P54725", na=False)]
    .loc[:, ["Protein.IDs"] + intensity_cols]
    .melt(id_vars="Protein.IDs", var_name="name", value_name="Intensity")
)
rad23["sample_treatment"] = np.select(
    [rad23["name"].str.contains("H"), rad23["name"].str.contains("M")],
    ["cisplatin + nicotin", "cisplatin"],
    default="untreated",
)

order = ["untreated", "cisplatin", "cisplatin + nicotin"]
fig, ax = plt.subplots()
rad23.groupby("sample_treatment")["Intensity"].sum().reindex(order).plot.bar(ax=ax)
ax.set_xlabel("treatment")
ax.set_ylabel("Intensity")
fig.savefig("rad23_intensities.png", dpi=300, bbox_inches="tight")

# ------------------------------------------------------------------
# 7. SILAC pair hunt
# ------------------------------------------------------------------
# how many heavy / medium / light labeled proteins each student sample has

pair_hunt = (
    data[(data["Reverse"] != "+") & (data["Potential.contaminant"] != "+")]
    .loc[:, ["Protein.IDs"] + [c for c in data.columns if c.startswith("Intensity.")]]
    .melt(id_vars="Protein.IDs", var_name="name", value_name="value")
)
pair_hunt = pair_hunt[pair_hunt["value"] > 0]
pair_hunt["student"] = pair_hunt["name"].str.extract(r"(\d+)$")
pair_hunt["label"] = np.select(
    [pair_hunt["name"].str.contains("H"), pair_hunt["name"].str.contains("M")],
    ["Heavy", "Medium"],
    default="Light",
)

g = sns.displot(
    pair_hunt,
    x="label",
    hue="label",
    col="student",
    col_wrap=4,
    height=2.5,
    facet_kws={"sharey": False},
    palette=["#3A67E0", "#433AE0", "#AF3AE0"],
    hue_order=["Heavy", "Medium", "Light"],
)
g.set_axis_labels("", "count")
g.savefig("silac_pair_hunt.png", dpi=300, bbox_inches="tight")

plt.show()
