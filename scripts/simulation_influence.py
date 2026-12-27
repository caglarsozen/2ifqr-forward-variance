"""Recompute Table 10 panel A after omitting each paired replication in turn."""
import csv
import math
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / "analysis" / "tables_csv" / "simulation_replication_level.csv"
DESIGNS = {
    "Gaussian moderate persistence": "S1",
    "Student t3.5 high persistence": "S2",
    "Student t5 high persistence": "S3",
    "Student t5 short horizon": "S4",
    "Student t5 variance regime shift": "S5",
    "Student t5 with contamination": "S6",
}
REFERENCE = "QR + exact 2I+"
WEIGHTED = "Depth QR + exact 2I+"


def paired_losses():
    losses = {name: {} for name in DESIGNS}
    with SOURCE.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            method = row["Method"]
            if method not in (REFERENCE, WEIGHTED):
                continue
            name = row["Scenario"]
            replication = int(row["Replication"])
            pair = losses[name].setdefault(replication, {})
            loss = float(row["MeanPinball"])
            if method in pair or row["Status"] != "ok" or not math.isfinite(loss) or loss <= 0:
                raise ValueError(f"Invalid or duplicate score for {name}, {replication}, {method}")
            pair[method] = loss

    for name, pairs in losses.items():
        if set(pairs) != set(range(1, 501)) or any(len(pair) != 2 for pair in pairs.values()):
            raise ValueError(f"Expected 500 complete pairs for {name}")
    return losses


def main():
    print("Design  Pairs  Full (%)   Leave-one-out range (%)   Sign reversals (omitted ID)")
    for name, pairs in paired_losses().items():
        reference = math.fsum(pair[REFERENCE] for pair in pairs.values())
        weighted = math.fsum(pair[WEIGHTED] for pair in pairs.values())
        # The common replication count cancels in each ratio of mean losses.
        full = 100 * (weighted / reference - 1)
        changes = []
        reversals = []
        for replication, pair in sorted(pairs.items()):
            ratio = (weighted - pair[WEIGHTED]) / (reference - pair[REFERENCE])
            change = 100 * (ratio - 1)
            changes.append(change)
            if change * full < 0:
                reversals.append(f"{replication} ({change:+.4f}%)")
        print(f"{DESIGNS[name]:<7} {len(pairs):>4} {full:>9.4f}   "
              f"[{min(changes):>8.4f}, {max(changes):>8.4f}]     "
              f"{', '.join(reversals) or 'none'}")


if __name__ == "__main__":
    main()
