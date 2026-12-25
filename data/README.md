# Data provenance

## Source (not redistributed here)

`Supplementary Dataset S1` from:

> Duffy S, Sykes ML, Jones AJ, Shelper TB, Simpson M, Lang R, Poulsen S-A,
> Sleebs BE, Avery VM. *Screening the Medicines for Malaria Venture Pathogen Box
> across Multiple Pathogens Reclassifies Starting Points for Open-Source Drug
> Discovery.* Antimicrob Agents Chemother. 2017;61(9):e00379-17.
> https://doi.org/10.1128/AAC.00379-17 — PMC5571359

The article is open access under CC BY 4.0. The supplementary workbook is not
committed to this repository; download it from the article page and place it at
`data/raw/supp_dataset_s1.xlsx` before running `src/tidy.py`.

Filename as downloaded: `AAC.00379-17_zac009176504sd1.xlsx`
Sheets: `Heatmap` (375 compounds x 55 columns), `colour code`, `References`.

## Derived files (committed, CC BY 4.0, attribution as above)

| File | What it is |
| --- | --- |
| `pathogenbox_tidy.csv` | One row per compound x assay. 7,480 rows. Produced by `src/tidy.py`. |
| `selectivity_index.csv` | 138 compound x organism pairs with a selectivity index. Produced by `src/selectivity.py`. |

### Columns in `pathogenbox_tidy.csv`

| Column | Meaning |
| --- | --- |
| `compound_id` | MMV identifier |
| `chembl_id` | ChEMBL identifier where given |
| `disease_set` | Disease set the compound was assigned to in the Pathogen Box |
| `measurement` | `potency`, or `toxicity_CC50` / `toxicity_CC20` / `toxicity_IC50` / `toxicity_flag` |
| `organism` | Pathogen species, or cell line for toxicity rows |
| `stage` | Life stage assayed, where the source distinguishes one |
| `data_source` | `this paper` (the five screens reported by Duffy et al.) or `original PBox` (values carried over from MMV) |
| `value_uM` | Concentration in µM. Empty when no number could be recovered. |
| `censor` | `>` or `<` when the source reported a bound rather than a value |
| `note` | Why `value_uM` is empty: `not tested`, `inactive (no value)`, `known to be active, no value`, `empty` |

The `censor` and `note` columns exist so that a bound is never silently treated
as a measurement, and so that "not tested" is never confused with "tested and
inactive". Both distinctions change the result (see the top-level README).
