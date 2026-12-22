# Reproducible benchmarks

This directory keeps the runners, inputs, annotations, and machine-readable
outputs together. All application code and benchmark code use only the Python
standard library.

## Run

```bash
python3 benchmark/spectra.py
python3 benchmark/run.py
```

The first command writes `results/spectra.json`; the second writes
`results/structure.json`. Both record the software version/revision, parameters,
data checksums, Python/platform information, and runtime. Runtime depends on the
machine, so it is kept in the result files and not quoted here. Together the two
scripts take less than ten seconds.

## Spectral analysis

### Controlled synthetic 1D data

`spectra.py` generates five Lorentzian lines, including a resolved two-line
overlap, on an 8,192-point 500 MHz axis. Each replicate adds deterministic
Gaussian noise and a low curved baseline. SNR is defined as the highest noiseless
intensity divided by the injected noise standard deviation. Twenty independent
replicates are run at each SNR. Peak matching is one-to-one within 0.003 ppm;
uncertainty intervals are normal-approximation 95% confidence intervals across
replicates.

The stored result is:

| SNR | precision | recall | F1 | position MAE (ppm) | integration MAPE | fit area MAPE | fit relative RMSE |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0.000 | 0.000 | 0.000 | — | 0.439 | 0.290 | 0.209 |
| 10 | 1.000 | 0.490 | 0.652 | 0.000289 | 0.169 | 0.128 | 0.118 |
| 20 | 1.000 | 0.970 | 0.983 | 0.000265 | 0.076 | 0.060 | 0.062 |
| 50 | 1.000 | 1.000 | 1.000 | 0.000115 | 0.042 | 0.024 | 0.023 |
| 100 | 1.000 | 1.000 | 1.000 | 0.000059 | 0.020 | 0.013 | 0.012 |

MAPE and relative RMSE are fractions: 0.042 means 4.2%. The SNR 5 result is a
useful failure boundary, not a missing value: with the normal sensitivity of 8,
no true line consistently clears the noise-scaled threshold. The fit is supplied
the known component count and annotated initial centers, matching the
researcher-supervised GUI workflow; it is not a blind model-selection benchmark.

### Experimentally acquired 1D data

The archived NMRium ethylbenzene JCAMP-DX file is evaluated in two unambiguous
aliphatic windows. Seven dominant quartet/triplet positions come from the TopSpin
PeakList embedded in the source file. The default sensitivity finds all seven and
three satellite/local maxima: precision 0.700, recall 1.000, F1 0.824, and matched
position MAE 0.000245 ppm. Areas in fixed aromatic/CH2/CH3 regions, least-squares
scaled to the 5:2:3 proton ratio, have MAPE 0.022. A four-line fit of the quartet
has relative RMSE 0.011. The crowded aromatic region is included in the
area test but deliberately excluded from line-level precision/recall.

### Experimentally acquired 2D data

The NMRium subset also retains raw Bruker `ser` data for a QF `¹H–¹H` COSY and
an Echo–Antiecho `¹H–¹³C` HSQC. End-to-end tests and `spectra.py` verify decoding,
quadrature mode, nuclei, finite matrices, positive/negative HSQC intensities,
peak-picking execution, runtime, and agreement of axis offsets/sweep widths with
the vendor processing files. The archived files contain no independent expert
cross-peak list, so these checks validate format and axes, not 2D assignment
accuracy. The COSY reaches the 400-peak cap of the picker at sensitivity 12; that fact
is recorded rather than presented as an accuracy result.

The real files come from NMRium tag `v0.45.0`, commit
`f691630425d9fca04fc2026db879867f21b6422c`, archived as
[Zenodo 10.5281/zenodo.10203766](https://doi.org/10.5281/zenodo.10203766).
They remain under NMRium's MIT license. `data/nmrium-v0.45.0/manifest.json`
contains per-file SHA-256 checksums and the complete annotation scope.

## Structure consistency and ranking

[nmrshiftdb2](https://nmrshiftdb.nmr.uni-koeln.de/) distributes assigned ¹H
NMReDATA. `extract.py` collapses atom assignments into measured `(shift, proton
count)` signals, retaining only complete assignments that the program can scale
to a formula.

The archived derivative uses the 15 March 2026 snapshot. Of 64,723 source
records, 1,302 pass the declared filters; 581 share a molecular formula with at
least one other retained compound. With seed 0 and at most five decoys per true
compound, the stored result is:

| measurement | cases | result |
|---|---:|---:|
| binary true-structure acceptance (sensitivity) | 581 | 0.028 |
| binary decoy rejection (specificity) | 1,156 | 0.996 |
| pairwise ranking, all same-formula decoys | 1,156 | AUC 0.663 |
| pairwise ranking, different proton-count multisets | 406 | AUC 0.845 |

The binary rule requires every measured signal to match and every predicted
environment to be consumed. Its very low sensitivity means it must not be used as
confirmation. Ranking uses `verify.score`: a Hungarian minimum-cost assignment
over proton-count and shift-window mismatch, with explicit unmatched penalties.
The reported AUC is the probability that the true structure receives a lower
score than its sampled same-formula decoy, with half credit for ties.

Up to version 1.6.1 this file quoted 0.060, 0.988, 0.660 and 0.799 for these four
rows. They could not be reproduced: with the script of that time, version 1.6.1 gives
0.028 and 0.996 on this dataset, and the script did not compute an AUC.

The restricted 0.845 row excludes 750 pairs with identical predicted proton-count
multisets. It is a diagnostic of cases where integral group sizes contain
discriminating information, not a general structure-identification accuracy.
The application still asks the researcher for one proposed SMILES and exposes a
binary consistency check; it does not present a candidate-ranking interface.

### Rebuild the structure dataset

```bash
curl -L \
  https://sourceforge.net/projects/nmrshiftdb2/files/data/nmrshiftdb2.nmredata.sd/download \
  -o nmrshiftdb2.nmredata.sd
python3 benchmark/extract.py nmrshiftdb2.nmredata.sd
python3 benchmark/run.py
```

The source snapshot SHA-256 is
`831a31e78b004a308c7c40989e27d30698a34c506e722a91c78b6ed448fc4720`.
The filtered derivative, extraction statistics, source URL, and license notice
are stored in `data/nmrshiftdb2/structures.json` and `NOTICE.md`. They are made
available under the [nmrshiftdb2 Database
License](https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/nmrshiftdb2datalicense.txt).
