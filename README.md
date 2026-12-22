# ExCorr 2.0

ExCorr 2.0 is an extended database of corrosion modulators: inhibition efficiencies of compounds on metals, with
the medium, the test conditions, the method, the source and the place in the source where the value is printed.
It is the second release of ExCorr.

**Status (December 2026).** The repository accompanies the manuscript "ExCorr 2.0: An Extended Database of
Corrosion Modulators and What Predictive Models Can Learn from It". The values were read from the papers by
language models and checked in several passes. A check by hand of all rows of 20 randomly drawn papers (603 rows)
found no valid value that differs from its paper; a sample of this size excludes frequent errors but not rare ones
(section 8 of the guide). The build in `data/` is the one the experiments of the manuscript use (build of
2 December 2026: 62,858 rows, 58,723 valid values, 57,040 in the default filter; file hash of the parquet file
starting `f51ccae9a5cf`). In this build the structure column is `isomeric_SMILES`, which carries the configuration
that is known or assumed (section 5b of the guide).

## Contents

| | |
|---|---|
| [`DATASET_GUIDE.md`](DATASET_GUIDE.md) | how to read the dataset: rows, blocks, which rows to use, every column, flags, conventions, limits |
| [`data/`](data) | the dataset, the tables of molecules, papers, materials and test setups, the stereochemistry tables, the values that were read but left out, and the statistics and the stamp of the build |
| [`experiments/`](experiments) | the code and the results of the experiments of the paper |
| [`corrections/`](corrections) | the entries of ExCorr 1.0, CORDATA and the collection of Gong et al. that differ from our reading of the papers, field by field, and the outcome of every entry |
| [`protocols/`](protocols) | the written protocols and prompts that the readings followed |
| [`paper/`](paper) | the manuscript as a preprint: [the PDF](paper/ExCorr2.0_preprint_2026-12-14.pdf) built from the source that was submitted to arXiv on 14 December 2026 |
| [`build/`](build) | the code that builds the dataset from the readings. It documents the rules; the readings themselves hold text of the papers and are not distributed, so the dataset cannot be rebuilt from the repository alone |

The [ExCorr Workbench](https://github.com/MatthiasHBusch/ExCorrWorkbench) is a local application to browse, filter
and map the dataset and to predict for new compounds; it downloads the dataset from this repository.

ExCorr can also be looked at online at [excorr.web.app](https://excorr.web.app/); at the time of this release that
page shows ExCorr 1.0.

## Reading the dataset

```python
import pandas as pd

df = pd.read_parquet("data/excorr_v2_0.parquet")    # or pd.read_csv("data/excorr_v2_0.csv.zip")
use = df[df["default_filter"]]                       # one compound dissolved in the test medium, on a bare metal
```

`default_filter` marks the rows that every block of the dataset shares in scope; `value_ok` marks all valid values.
Section 4 of the guide says which rows to use for which purpose. The efficiency is in the column `IE` (percent);
negative values are accelerators.

## Licence and citation

The content of this repository (the dataset, the documents, the protocols, the code and the results of
the experiments) is licensed under the Creative Commons Attribution 4.0 International licence (CC BY 4.0); the full
text is in [`LICENSE`](LICENSE). The papers that the values were read from are not part of the repository and keep
their own terms. The lists in `corrections/` quote, for the entries that differ, the values of the earlier
collections; these collections keep their own terms.
The manuscript in `paper/` is not covered by this licence; all rights remain with its authors.

How to cite the dataset follows with the paper.
