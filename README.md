# 2I-FQR forward variance forecasting

Reproducible research code and frozen numerical outputs for **Depth-Weighted
Shape-Constrained Quantile Forecasting with Block-Calibrated Bands for
Cumulative Forward Variance Paths**.

The target is the cumulative sum of future squared daily log returns. The
pipeline combines response-path depth weighting, quantile regression,
Dykstra projection onto joint shape constraints, and moving-block calibration
of simultaneous prediction bands. It also includes a distributional
Student-t GARCH(1,1) benchmark and historical forecasts.

## Contents

| Path | Purpose |
| --- | --- |
| `analysis/2IFQR_v2_1_R1_Full_Pipeline.R` | Original integrated R pipeline, preserved byte for byte |
| `analysis/data_raw/` | Five frozen Yahoo Finance adjusted-price series |
| `analysis/tables_csv/` | Archived empirical, sensitivity, and simulation outputs |
| `analysis/logs/` | Original configuration, versions, checksums, and numerical checks |
| `scripts/verify_replication.py` | Independent file-integrity and loss-aggregation checks |
| `scripts/rebuild_figures.py` | Reconstruct the original 13 plots from CSV files |
| `MANIFEST_SHA256.txt` | SHA-256 digests for this replication distribution |
| `numerics/` | Selection audit, paired inference, component and depth comparisons |
| `temporal/` | Nine-candidate reconstruction and 2025 evaluation with frozen inputs |

## Original study configuration

- Assets: PAVE, KO, BTC-USD, PPLT, GLD.
- Requested price window: January 2019 through December 2024.
- Forecast horizon: 30 return observations, respecting each asset's native calendar.
- Quantile levels: 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95.
- Chronological training, calibration, and testing, with 30-origin embargoes.
- Master seed: 20260818, with deterministic offsets. Seeds can recur across tasks and origins.
- Full simulation: six designs with 500 replications each.

## Get the code

```bash
git clone https://github.com/caglarsozen/2ifqr-forward-variance.git
cd 2ifqr-forward-variance
```

For citation and replication, record the full commit identifier returned by
`git rev-parse HEAD`. The paper title above identifies the associated study.

## Reproduce the additional analyses

Use Linux with Python 3.12 and g++ with C++17 support. The Python package
versions used for the calculations are pinned in `requirements-extra.txt`.
Run the following commands from the repository root, in a fresh environment.
Check the manifest before recomputing. Refitting overwrites the derived CSV
files in the working copy and numerical environments can change their bytes.

```bash
python3 -m pip install -r requirements-extra.txt
python3 scripts/verify_replication.py
python3 temporal/verify.py
python3 temporal/verify_ranges.py
```

These commands validate the archived inputs and outputs without refitting.
The last check reconstructs 108 paired percentile ranges using the frequency
of each calendar day in each resample. Leave Python assertions enabled.

### Selection and five-asset comparisons

The recorded screen covers 100 assets. Nine passed validation. The five
detailed cases are the five largest test gains among those nine. The inputs
`numerics/output/screen100.csv` and `screen9.csv` contain archived summaries.
`numerics/inputs/history.csv` gives historical minus selected loss and
`calibration.csv` gives calibration changes in percentage points.
`case_audit.py` reconstructs the counts and all 126 five-of-nine subsets
from these records. The archive contains summary records for the full screen.

To refit the component comparisons, rerun paired inference and rebuild the
plots and table fragments in `numerics/output/`, use the following order.

```bash
python3 numerics/ablation.py analysis
python3 numerics/paired.py analysis
python3 numerics/paired_figures.py
python3 numerics/paired_tables.py analysis
python3 numerics/case_audit.py
python3 numerics/geometry_study.py analysis
python3 numerics/components.py analysis
```

For the five-asset loss comparisons, `paired.py` uses 50,000 draws at
block lengths of 10, 20, 30, 45 and 60 origins. At length 30 it checks the
first 2,000 draws against the archived R summaries for the original
comparisons. The main band calibration uses 2,000 resamples. The nine-asset
analysis uses calendar days, as specified in `temporal/protocol.txt`.

For the paired GARCH comparison, `paired.py` reads the supplied
`numerics/output/garch_origin_losses.csv`. To regenerate this input from the
archived coefficients and simulation seeds, run
`Rscript numerics/regenerate_garch.R analysis numerics/output` before
`paired.py`. The six centrality rules use the same quantile model, solver,
training split and tuning grid. The comparisons adapt the weighting rules of
the earlier studies to a common target. The original studies used different
forecast targets and loss functions.

### All nine candidates

The [temporal protocol](temporal/protocol.txt) uses one adjusted-price
vintage for the earlier reconstruction and 2025. It retains the historical
shortlist and fixes the fitted static models and thresholds across windows.
The [run instructions](temporal/README.md) cover refitting, the projection
diagnostic, GARCH simulation, resampling, tables and graphics. The files
under `temporal/comparison_prices/` serve only to check historical overlap.
Four of those inputs are proxies from other archives.

The primary 2025 comparison averages the nine asset-specific percentage
reductions in pinball loss against separately tuned terminal ranks. The estimate is 0.59%,
with a 95% paired range of −0.72% to 2.07% for 45-day blocks. This falls
short of the protocol's 1% margin and positive lower endpoint. The extension
is retrospective and conditional on the nine selected assets.

For the separate projection diagnostic, `temporal/verify.py` groups the
2025 rows of `temporal/results/projection.csv` by asset. It sums the
forecast-based lower bounds and the observed loss reductions, then divides
each total by that asset's total realized raw loss. The nine percentages
average 0.0047% for the bound and 0.0140% for the reduction. The median
reduction is 0.0037%. The absolute bound is available at forecast time.
The percentages use observed outcomes for scaling.

### Article figures

| Article | Source after reproduction |
| --- | --- |
| Figures 1–3 | `numerics/output/fig01_*.pdf` through `fig03_*.pdf` |
| Figure 4 | `figures/fig04_*.pdf` |
| Figure 5 | `temporal/results/fig14_nine.pdf` |
| Figure 6 | `figures/fig05_*.pdf` |
| Figures A.1–A.8 | `figures/fig06_*.pdf` through `fig13_*.pdf` |

Run `python3 scripts/rebuild_figures.py` to produce the `figures/` directory
from the original CSVs. Use the newer files above for Figures 1–3 and 5.


## Original R setup

The archived run used R 4.5.0 on Windows. Full package versions are in
`analysis/logs/sessionInfo.txt`; the main packages include quantreg 6.1,
quantmod 0.4.28, xts 0.14.1, zoo 1.8-15, ggplot2 4.0.2, and scales 1.4.0.
The following command installs available versions; it does not recreate a
fully locked historical R environment.

```r
install.packages(c("quantmod", "xts", "zoo", "quantreg", "ggplot2", "scales"))
```

The conditional Student-t GARCH likelihood, filtering, and return-path simulation
are implemented in the pipeline; no additional `rugarch` installation is required.

## Quick deterministic check

Open R or RStudio **at the repository root** and run:

```r
Sys.setenv(
  TWOIFQR_RUN_MODE = "selftest",
  TWOIFQR_DATA_CACHE = normalizePath("analysis/data_raw", mustWork = TRUE),
  TWOIFQR_OUTPUT = file.path(getwd(), "results", "selftest")
)
source("analysis/2IFQR_v2_1_R1_Full_Pipeline.R")
```

This diagnostic does not produce empirical manuscript evidence. The `smoke`
mode is a small synthetic integration check, not a replacement for a full run.

## Reproduce the original R analysis

From a fresh R session at the repository root:

```r
Sys.setenv(
  TWOIFQR_RUN_MODE = "full",
  TWOIFQR_CODE_REPOSITORY_URL = "https://github.com/caglarsozen/2ifqr-forward-variance",
  TWOIFQR_DATA_CACHE = normalizePath("analysis/data_raw", mustWork = TRUE),
  TWOIFQR_OUTPUT = file.path(getwd(), "results", "full")
)
source("analysis/2IFQR_v2_1_R1_Full_Pipeline.R")
```

Full mode includes regression fitting and selection, the 20,000-path GARCH
forecasts, sensitivity analyses, and all six simulation designs. It is a
substantial computation. Compatible checkpoints are reused when the same
output directory is used again. `TWOIFQR_CORES` controls simulation workers.

The explicit frozen cache avoids silently replacing the research sample with
a new provider download. Data source: [Yahoo Finance](https://finance.yahoo.com/).
The source series use columns `Date`, `Asset`, and `Adjusted`. Fresh downloads
and changed numerical environments can produce different results.

Outputs appear under `results/full/`, including `tables_csv`, `tables_latex`,
`figures`, `objects`, and `logs`. The archived fitted R objects are not included;
the full pipeline can regenerate them. Inspect the completion and audit records
before treating a new run as complete.

## Verify the archived files without R

Python 3.9 or newer is sufficient; no third-party Python packages are needed:

```bash
python scripts/verify_replication.py
```

This checks the manifest, the original R and data checksums, separate Holm
families, WIS identities, and independent aggregation of 43,380 origin-horizon
and 1,050 horizon-quantile loss records. It does not refit the models or rerun
the Monte Carlo experiment.

## Sensitivity of the loss comparisons

Run `python3 scripts/simulation_influence.py` to check Table 10 using the
archived replication scores. For each design, the script omits each matched
pair in turn and recomputes the ratio of the two remaining mean losses.
The full-sample change is negative when depth weighting reduces loss.
The only sign reversal among 3,000 omissions is replication 124 in S6.
The full 500-pair estimate is −9.05% and the corresponding 499-pair estimate
is +1.30%. The table uses all pairs throughout.

The original R simulation uses consecutive seeds for consecutive return
series within each scenario. The offsets for calibration (11, 29, 41 and
59) and oracle simulation (71) can reuse seeds from other replications.
The reported Monte Carlo standard errors use the usual approximation
that ignores any dependence this creates.

For the five historical GARCH benchmarks, some origins also share the same
R seed. To check the impact on test losses and marginal calibration, run
`python3 temporal/garch_stream_check.py` with the numerical packages in
`requirements-extra.txt`. It uses the original estimates, prices, state
recursion, 20,000 paths per origin and type 8 quantiles. A child stream of
NumPy SeedSequence(20261227) advances across test dates for each asset.
The script writes CSV to standard output. The archived result is in
`temporal/garch_stream_check.csv`. The largest absolute changes across the
five assets are 0.17% in mean pinball loss and 0.035 percentage points in
calibration MAE. Rankings against the selected regression agree on both
measures. This sensitivity check covers the 1,446 test origins.

## Reconstruct the original figures

```bash
python -m pip install -r requirements-figures.txt
python scripts/rebuild_figures.py
```

The reconstructed figures are written to `figures/`. The plotting script uses
the archived CSV results; it does not fit statistical models.

## Interpretation

The historical results concern a selected five-asset panel and the stated
simulation designs. Weighting gains, calibration errors, and benchmark rankings are
heterogeneous. The moving-block guard does not establish a general finite-sample
coverage guarantee under unrestricted dependence or distribution shift.
The two five-asset Holm families do not correct for all benchmarks, all horizons,
or earlier asset/model screening. BTC-USD's GARCH persistence estimate reaches
its transformed numerical ceiling. These limits are retained in the study.

## Provenance

The R pipeline, input prices and numerical CSV files under `analysis/` are
preserved from the final research package dated 26 October 2026. The
[original snapshot](https://github.com/caglarsozen/2ifqr-forward-variance/tree/f830e600975fc4e8b52ddf08b6c8e4b156aefbe0)
contains that pipeline. The additional scripts retain the archived inputs and
report the new empirical comparisons separately.

## License and data attribution

The code is distributed under the [MIT License](LICENSE) selected for this
repository. Frozen adjusted prices are attributed to Yahoo Finance; the code
license does not grant additional rights in third-party data.
