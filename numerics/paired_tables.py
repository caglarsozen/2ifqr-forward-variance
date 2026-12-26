"""Format the paired-loss tables from paired.py and the archived width summaries."""
import argparse
import csv
from pathlib import Path

ASSETS = ["PAVE", "KO", "BTC-USD", "PPLT", "GLD"]
LENGTHS = (10, 20, 30, 45, 60)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def pvalue(row, key="HolmP"):
    p = float(row[key])
    if p < .0002 and key == "HolmP":
        return r"$0.0002^{\dagger}$"
    if p < .0001:
        return r"$<0.0001$"
    return f"{p:.4f}"


def interval(row, historical=False, precision=2):
    if historical:
        lo, hi = float(row["Lower95"])*1e4, float(row["Upper95"])*1e4
    else:
        lo, hi = float(row["LowerPct"]), float(row["UpperPct"])
    return f"[{lo:.{precision}f}, {hi:.{precision}f}]"


def table(dest, name, caption, label, form, header, rows, note):
    text = [r"\begin{table}[!htbp]", r"\centering", r"\caption{" + caption + "}",
            r"\label{tab:" + label + "}",
            r"\footnotesize\setlength{\tabcolsep}{3.3pt}\renewcommand{\arraystretch}{1.12}",
            r"\begin{tabular}{" + form + "}", r"\toprule", header+r" \\", r"\midrule"]
    for row in rows:
        text.append(" & ".join(row) + r" \\" if row else r"\addlinespace[3pt]")
    text += [r"\bottomrule",r"\end{tabular}",r"\pubnote{" + note + "}",r"\end{table}"]
    (dest / (name + ".tex")).write_text("\n".join(text)+"\n", encoding="utf-8")


def build(base, output, dest):
    dest.mkdir(parents=True, exist_ok=True)
    data = {(r["Asset"], r["Comparator"], int(r["BlockLength"])):r
            for r in read(output / "paired_baseline.csv")}
    calibration = {r["Asset"]:r for r in read(base / "tables_csv" / "fixed_panel_adjusted_inference.csv")}
    primary, garch, historical, sensitivity = [], [], [], []
    for asset in ASSETS:
        u = data[asset, "Unweighted", 30]
        a = calibration[asset]
        count = f'{u["TestN"]}/{u["FullBlocks"]}'
        primary.append([asset, count, f'{float(u["GainPct"]):.2f}', interval(u), pvalue(u),
                        f'{float(a["TwoSidedWidthReductionPct"]):.2f}',
                        f'{float(a["TestCalibrationMAEChange"])*100:.2f}'])
        for method in ("Climatology", "Persistence", "Rolling"):
            h = data[asset, method, 30]
            historical.append([asset, method, count, f'{float(h["MeanGain"])*1e4:.4f}',
                               interval(h, True, 4), pvalue(h, "RawP")])
        g = data[asset, "GARCH", 30]
        garch.append([asset, count, f'{float(g["GainPct"]):.2f}', interval(g), pvalue(g,"RawP"),pvalue(g)])
        if sensitivity:
            sensitivity.append([])
        for length in LENGTHS:
            u, g = (data[asset, method, length] for method in ("Unweighted", "GARCH"))
            sensitivity.append([asset if length == 10 else "", str(length), u["FullBlocks"],
                                interval(u, precision=3), pvalue(u), interval(g, precision=3), pvalue(g)])
    counts = (r"$n/b$ lists test origins and complete nonoverlapping blocks of length 30. "
              r"The corresponding ratios $n/30$ are 8.73 and 13.27. ")
    table(dest,"primary","Predictive gains and associated calibration and size changes.","primary",
          "lrrrrrr",r"Asset & $n/b$ & Gain (\%) & 95\% range (\%) & $p_{\rm Holm}$ & \shortstack{Width\\reduction (\%)} & \shortstack{$\Delta$ cal. MAE\\(pp)}",
          primary,counts + r"Positive gains and width reductions indicate lower loss and narrower two-sided bands for Selected \fqr\ relative to projected unweighted regression. Calibration MAE is selected minus unweighted in percentage points. Intervals are unadjusted paired percentiles from 50,000 draws. $\dagger$ denotes a zero smaller-tail count. The adjusted floor is $10/50{,}001$.")
    table(dest,"garch","Paired selected-versus-GARCH pinball-loss comparisons.","garch-inference",
          "lrrrrr",r"Asset & $n/b$ & Gain (\%) & 95\% range (\%) & $p_{\rm raw}$ & $p_{\rm Holm}$",
          garch,counts + r"Positive gains favor Selected \fqr. Percentages use the observed GARCH mean loss. Intervals are unadjusted paired percentiles from 50,000 draws. Holm adjustment is across the five GARCH comparisons.")
    table(dest,"historical","Descriptive paired inference against historical benchmarks.","other-inference",
          "llrrrr",r"Asset & Comparator & $n/b$ & Gain $\times10^4$ & 95\% range $\times10^4$ & $p_{\rm raw}$",
          historical,counts + r"Gains are comparator minus Selected \fqr\ loss. Probabilities and percentile intervals use 50,000 paired draws without multiplicity adjustment. The two-sided probability floor is $2/50{,}001$.")
    table(dest,"paired","Sensitivity of paired pinball-loss comparisons to the resampling block length.",
          "paired-sensitivity","lrrrrrr",r"Asset & $L$ & $b$ & QR 95\% range (\%) & $p_{\rm Holm}$ & GARCH 95\% range (\%) & $p_{\rm Holm}$",
          sensitivity, r"QR is projected unweighted regression. Each interval is for the mean loss of the comparator minus the loss of Selected \fqr, as a percentage of the observed comparator mean. "
          r"$b=\lfloor n/L\rfloor$ counts complete disjoint blocks in the test window. Resampling uses overlapping blocks, truncating the last draw to $n$ origins. Intervals are pointwise percentiles from 50,000 draws. Holm adjustment is applied separately to five assets within each comparator and $L$. The additional lengths are sensitivity checks. $\dagger$ marks a zero smaller-tail count and the adjusted resolution limit $10/50{,}001$.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "output")
    parser.add_argument("--dest", type=Path, default=Path(__file__).resolve().parent / "output")
    args = parser.parse_args()
    build(args.analysis, args.output, args.dest)
