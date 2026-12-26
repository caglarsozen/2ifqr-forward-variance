# Nine-candidate temporal evaluation

The primary contrast and time windows are recorded in protocol.txt. The local record in lock.json predates the retrieval of the nine price files used in this analysis and the computation of the extension results. It is an internal record. The historical candidate scores were known before this exercise. The 2025 results are retrospective and conditional on that shortlist.

The first line of the public protocol omits an administrative identifier. The original timestamp and digest are preserved in lock.json. The public_sha256 field checks the distributed text. This internal timestamp is not an external registration.

## Additional comparisons

The primary contrast remains Path against independently tuned Terminal. The additional paired ranges for W, Scale, H40, H80 and TerminalCommon are exploratory summaries computed after examining the original results. They reuse the same predictions, calendar, seed and resampling scheme. The 48 original ranges and the 60 additional ranges are independently checked. None of the additional comparisons was used to choose candidates, settings or the primary criterion. The last panel of Table A.34 counts series meeting the two-sided target separately for single paths and consecutive groups using the Coverage, Groups5 and Groups20 fields in bands.csv.

## Reproduction

The scripts use Python 3.12 with NumPy, SciPy, pandas and Matplotlib, plus g++ with C++17 support on Linux. Work from a copy of this directory. To check existing outputs run:

    python3 check_prices.py
    python3 verify.py
    python3 verify_ranges.py

To recompute, run these commands in order:

    python3 check_prices.py
    python3 run_panel.py
    python3 projection.py
    python3 garch.py
    python3 compare.py
    python3 exhibits.py
    python3 verify.py
    python3 verify_ranges.py

The scripts use relative paths. run_panel.py and projection.py each build qr.so from qr.cpp. Run those two scripts sequentially. The model fits and GARCH simulations are the longest steps. The independent day-count check compares all 108 bootstrap ranges. The projection diagnostics are exploratory applications of the existing corollary.

## Inputs

prices/ contains the nine adjusted-close series used in both evaluations. price_sources.csv gives the Yahoo chart URLs, retrieval times and digests. The script download.py accepts a new output directory argument and requires curl. It is optional and creates a new vintage. The frozen CSVs are the inputs for reproduction. Crypto observations outside the requested calendar span are excluded. No missing returns are filled.

For 2019–2024, comparison_prices/ contains the historical R2 price series for the focal five and comparison snapshots from separate research archives for the remaining four. The latter are proxies for unavailable original screening inputs. comparison_sources.csv gives provenance labels and checksums. screen9.csv holds the original rounded shortlist summaries. These files support overlap checks only.

## Results

- splits.csv, tuning.csv and solver_checks.csv document timing, the 540 validation scores, selected rules and optimizer checks.
- losses.csv and garch.csv hold paired origin losses keyed by asset and date. Full training, rolling and diagnostic fits share each origin. GARCH uses a separate Python likelihood implementation and fresh pseudo-random draws. garch_validation.csv records parameters and calibration errors.
- scores.csv, bands.csv and projection.csv record loss, calibration error, simultaneous coverage and the pathwise projection diagnostic. The earlier and 2025 windows share the same calibration cutoffs per asset.
- contrasts.csv and groups.csv give estimates in percent. Positive entries favor Target. ranges.csv gives calendar-block uncertainty for nine comparisons and three groups in 2025. range_checks.csv, overlap.csv and reconstruction.csv verify resampling, prices and earlier gains.
- The four nine-*.tex tables are embedded directly in Appendix G of the manuscript. fig14_nine.pdf is the source graphic for the temporal comparison. Article numbering follows placement.

