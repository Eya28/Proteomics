# SILAC ratio analysis in Python (MaxQuant proteinGroups)

## Background

This is a proteomics exercise on SILAC (stable isotope labeling with
amino acids in cell culture). In SILAC, proteins from three cell
populations are labeled with different amino acid isotopes — heavy (H),
medium (M) and light (L) — so that when the samples are mixed and
measured together, the mass spectrometer reports a ratio per protein
instead of an absolute intensity. Ratios are the strength of SILAC:
mixing errors cancel out and relative changes between conditions are
measured directly.

The experiment compares cells treated with cisplatin (a DNA-damaging
chemotherapy drug), cisplatin + nicotinamide (which inhibits PARP
enzymes), and untreated cells. The exercise looks at how the p53
response changes under PARP inhibition — p53 (P04637) and its repair
partner Rad23 (P54725) are the proteins of interest.

The input is a MaxQuant `proteinGroups.txt` output table: one row per
protein group, with H/M/L ratios and intensities per sample, plus flags
for contaminants and reversed (decoy) hits.

## What the script does

`silac_ratios_analysis.py` walks through the questions you ask of a
SILAC experiment:

1. **Cleaning** — drop contaminants and reversed hits; keep the columns
   for the sample of interest.
2. **Normalization check** — density plots of the log2 H/L, M/L and
   H/M ratio distributions before and after MaxQuant normalization.
   Before normalization the three distributions sit at different
   medians (unequal mixing of the three labeled populations); after
   normalization they should be centered on zero.
3. **Pipetting error** — the median log2 ratio per ratio type,
   converted back to the linear scale, tells you how far the typical
   mixing deviates from the expected 1:1:1 ratio.
4. **H/L vs M/L scatter** — comparing two ratios against each other;
   proteins regulated in both comparisons stand out, and regulated
   proteins (|log2 ratio| > 1) are labeled with gene names.
5. **Target lookup** — pulling p53 and Rad23 out of the table and
   plotting Rad23 intensity across the three treatments.
6. **SILAC pair hunt** — a bar chart of how many heavy/medium/light
   labeled proteins each student's sample contains, per labeled
   fraction.

## Files

```
silac_ratios_analysis.py    the analysis (pandas, seaborn, matplotlib, adjustText)
proteinGroups_uni.txt       input data (not included, see below)
```

## Data

The MaxQuant output table is not in the repository. Place your own
`proteinGroups_uni.txt` (standard MaxQuant proteinGroups format, with
columns like `Ratio.H.L.normalized.2`, `Intensity.H.2`,
`Potential.contaminant`, `Reverse`) next to the script, or adapt the
filename at the top of the script.

## Requirements

```
pandas, numpy, matplotlib, seaborn, adjustText
```

Run with:

```
python silac_ratios_analysis.py
```

Figures are written to the working directory as PNG files.
