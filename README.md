# Partial-Distance Fuzzy c-Means for Incomplete Data: A Majorization–Minimization Algorithm with Matrix Updates

MATLAB code and experiment scripts for the manuscript
*Partial-Distance Fuzzy c-Means for Incomplete Data: A Majorization–Minimization
Algorithm with Matrix Updates*.

## Introduction

1. The folder `prog` contains the function files of the proposed methods:

   | file | method |
   | ---- | ------ |
   | `fcm_misx_sparse.m` | **PDS-E**, the element-wise partial-distance solver |
   | `pdse_par.m` | **PDS-E_par**, the same solver with the three outer loops run in `parfor` |
   | `fcm_misx_sparse_MM_variants.m` | **MMPDS**, the matrix-form MM solver (`opts.MMvariant = 'MM'`), together with its sample-block (`'MM_block'`), cluster-block, sparse and weighted variants |
   | `fcm_misx_sparse_BMM.m` | **BMMPDS** (MMPDS-C), the cluster-block implementation |
   | `clustering_init.m`, `wkmpp_Xm.m` | initialisation: random seeds and WKPP |
   | `ClusteringMetrics.m`, `bestMap.m`, `purFuc.m`, `hungarian.m`, `MutualInfo.m`, `randindex.m`, `Fmeasure.m` | evaluation indices |

2. The folder `expr` contains the scripts that reproduce the tables and
   figures of the paper.
3. Each `demo_*` script reads a pre-computed result file from `expr/result`
   and prints the corresponding table or draws the corresponding figure.

## Reproducing the results of the paper

| Script | Output |
| ------ | ------ |
| `demo_table1` | Table 1 : peak working memory per MMPDS iteration |
| `demo_table2` | Table 2 : the data sets used in the experiments |
| `demo_table3` | Table 3 : five benchmark datasets, three missing rates |
| `demo_table4` | Table 4 : Pendigits with c = 10 and c = 15 |
| `demo_table5` | Table 5 : SVHN, ten clusters, observed error and wall-clock time |
| `demo_table6` | Table 6 : per-iteration timing on SVHN versus the number of clusters |
| `demo_fig1`   | Figure 1 : scaling with sample size and feature dimension |
| `demo_fig2`   | Figure 2 : iteration time and estimated working-array storage |
| `demo_seeds` | Seeds at 25%, 50% and 75% missing: the protocol of Tables 3 and 4 |
| `demo_all`    | runs all of the above in turn |

`demo_seeds` is the shortest entry point that uses real data.  It follows the
protocol above on the Seeds data and reproduces the Seeds rows of Table 3:

| missing rate | ACC | CE x 100 / nnz(O) |
| ------------ | --- | ----------------- |
| 25% | 0.890 | 27.37 |
| 50% | 0.767 | 25.78 |
| 75% | 0.722 (PDS-E), 0.729 (MMPDS) | 20.88 (PDS-E), 20.80 (MMPDS) |

At 25% and 50% the two PDS methods select initialisations that reach the same
objective; at 75% they settle in different local minima, which is why the
paper reports the two methods in a single column only up to the displayed
precision.

## Running

Run them from the `expr` directory:

```matlab
cd expr
demo_all
```

`demo_table3` and `demo_table4` follow the layout of the paper: repeated
dataset and missing-rate labels are blanked, and the two times in the
`PDS-E/MMPDS` column are the PDS-E and MMPDS run times, in that order.

## Experimental protocol

The protocol of Tables 3 and 4 is the following.

* For each combination of dataset, cluster count and missing rate one
  missingness mask is drawn with the cyclic rank-based design of
  Section 6.1 and kept fixed across all methods and all repetitions.
* Each configuration is repeated five times with ten initial centres per
  repetition.  The first five seeds select sample indices at random and the
  remaining five use WKPP on the mean-imputed copy of the data; all methods
  share the same ten sets of initial centres within a repetition.
* For each method the run with the lowest final objective among the ten
  starts is kept, and the reported accuracy, clustering error and time are
  the mean of the five selected runs.
* The fuzzifier is $f=2$ for all fuzzy methods, the relative tolerance is
  $10^{-8}$ and the iteration limit is 2000.

Tables 5 and 6 report medians over iterations 2–10 of a ten-iteration timing
run, after discarding the first iteration as warm-up.

## Data

No data files are distributed with this package, because the experiments use
large public data sets.

| data set | source |
| -------- | ------ |
| Tea, Seeds, WiFi, Dermatology, Dry Bean, Pendigits, Covertype | UCI Machine Learning Repository, <https://archive.ics.uci.edu/> |
| SVHN | <https://ufldl.stanford.edu/housenumbers/> |
| SVHN_a, ORL_a | built from SVHN and ORL by the nine geometric transformations of Section 6.4.1 |

Each data set is stored as a MATLAB file with the fields `X` (p-by-n, missing
entries stored as zero), `O` (observation mask, one for an observed entry) and
`Labels` (n-by-one reference labels, used for evaluation only).

## Result files

`expr/result` holds one `.mat` file per table and per figure:

```
table1.mat ... table6.mat     the numbers reported in the paper
fig1.mat, fig2.mat            the curves of the two figures
tables.json                   the six tables in plain text (JSON)
```

The tables are stored as the strings printed in the paper, so the demo
scripts reproduce the table text verbatim.  The figure files store, for every
panel, the abscissa, the ordinate and the legend entry of each curve.

## Regenerating the result files

```matlab
cd expr
build_package     % result/tables.json -> result/table1.mat ... table6.mat
```

The figure files `result/fig1.mat` and `result/fig2.mat` were exported from
the final figure files of the paper and are not regenerated by
`build_package`.

## Reference

G. Xu
Partial-Distance Fuzzy c-Means for Incomplete Data: A Majorization–Minimization
Algorithm with Matrix Updates.
