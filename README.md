# Pathogen Box screening data: what happens to the hit list when censored values are kept

A small reanalysis of the published multi-pathogen screen of the MMV Pathogen
Box (Duffy et al., *Antimicrob Agents Chemother* 2017). The question is narrow
and methodological: **how does the ranking of compounds change depending on how
you treat cytotoxicity values that were reported as a bound rather than a
number?**

## The finding

Of the 73 compounds that have both a potency value and a HepG2 cytotoxicity
value, only **19** have an exact CC50. For the other **54**, the source reports
something like `>10` or `>100`: the cells survived the highest dose tested.

A pipeline that reads the spreadsheet with default settings turns those cells
into missing values and drops them. That filter is not neutral. It keeps the
compounds that *were* toxic enough to measure and discards the ones that were
not, which is the opposite of what a selectivity analysis is looking for.

Concretely:

| | Best compound by selectivity index |
| --- | --- |
| Exact values only | MMV688122, SI 130 |
| Censored values kept as lower bounds | MMV010576, SI **>152** |

MMV010576 does not appear anywhere in the first ranking. Neither do MMV085499
(SI >105) or MMV085071 (SI >97).

![Censored cytotoxicity values sit at the assay ceiling](figures/fig_censoring.png)

Open circles are lower bounds. They cluster at the top test concentration
because that is where the experiment stopped, not because the compounds
converge on one potency.

## What the code does

1. `src/tidy.py` — reads the supplementary workbook and writes one row per
   compound x assay. A value like `>32` is stored as `32` in `value_uM` with `>`
   in `censor`. `NT`, `IA` and `KTBA` are recorded in `note` rather than being
   flattened into blanks, so "not tested" stays distinguishable from "tested and
   inactive".
2. `src/selectivity.py` — computes SI = CC50 / IC50 per compound and organism,
   labels each one `exact` or `lower bound`, and drops pairs where the compound
   was inactive against that organism (an SI built on a `>` potency value is not
   interpretable).
3. `src/fig_censoring.py` — draws the figure above.

```
pip install -r requirements.txt
python src/tidy.py data/raw/supp_dataset_s1.xlsx data/pathogenbox_tidy.csv
python src/selectivity.py data/pathogenbox_tidy.csv data/selectivity_index.csv
python src/fig_censoring.py data/pathogenbox_tidy.csv figures/fig_censoring.png
```

See `data/README.md` for how to obtain the source workbook and for the column
definitions.

## Limits

- The assay matrix is sparse by design. Each compound was screened against the
  panel for its own disease set, so the 15 potency columns are not a complete
  matrix and cross-pathogen counts reflect what was tested as much as what was
  active. 145 of the 225 compounds with any potency value have one for a single
  organism only.
- Potency and cytotoxicity come from different laboratories and assay formats.
  A selectivity index built across them is a triage number, not a measurement.
- HepG2 CC50 was used as the cytotoxicity denominator because it has the widest
  coverage (159 compounds). The HEK293 data reported in the paper covers fewer
  compounds and is mostly an inactive/active flag.
- No attempt is made here to re-derive IC50 values from raw dose-response
  curves; the analysis starts from the summary values in the published table.

## Licence and attribution

Source data: Duffy S, Sykes ML, Jones AJ, Shelper TB, Simpson M, Lang R,
Poulsen S-A, Sleebs BE, Avery VM. Antimicrob Agents Chemother 2017;61(9):
e00379-17. https://doi.org/10.1128/AAC.00379-17 — CC BY 4.0.

Code in this repository: MIT.
