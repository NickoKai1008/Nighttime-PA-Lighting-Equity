"""Calculate the nighttime curve summaries and pooled land-use shares in Fig. 3a-d."""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def curve_range(points):
    """Apply the onset and gain rules on the original retained radiance grid."""
    light, fitted = zip(*sorted(points))
    if len(light) < 3 or not all(math.isfinite(v) for v in (*light, *fitted)):
        raise ValueError("Expected at least three finite radiance and log-response values")
    widths = [right - left for left, right in zip(light, light[1:])]
    if min(widths) <= 0:
        raise ValueError("Radiance must be distinct within each curve")

    peak = fitted.index(max(fitted))
    gain = fitted[peak] - fitted[0]
    if gain <= 0:
        return dict(onset=None, L50=None, L90=None, onset_rule="no_positive_gain")

    def first_gain(fraction):
        return next(i for i, value in enumerate(fitted) if (value - fitted[0]) / gain >= fraction)

    half, ninety = first_gain(.5), first_gain(.9)
    interior_peak = light[peak] < .9 * light[-1] and (fitted[peak] - fitted[-1]) / gain >= .10
    end = peak if interior_peak else len(light) - 1

    # Three-point derivative on an irregular grid, with one-sided endpoints.
    slopes = [(b - a) / h for a, b, h in zip(fitted, fitted[1:], widths)]
    derivative = [slopes[0]]
    for i in range(1, len(light) - 1):
        left, right = widths[i - 1], widths[i]
        derivative.append((right * slopes[i - 1] + left * slopes[i]) / (left + right))
    derivative.append(slopes[-1])
    steepest = max(range(end + 1), key=derivative.__getitem__)
    cut = .2 * derivative[steepest]
    start = end
    while start - 1 > steepest and derivative[start - 1] < cut:
        start -= 1
    if start < end and derivative[start] < cut:
        onset, rule = light[max(start, half)], "derivative20"
    else:
        onset, rule = light[ninety], "gain90"
    return dict(onset=onset, L50=light[half], L90=light[min(ninety, end)], onset_rule=rule)


def percentile(ordered, probability):
    """Linearly interpolated sample quantile (R quantile type 7)."""
    position = (len(ordered) - 1) * probability
    lower = math.floor(position)
    return ordered[lower] + (position - lower) * (ordered[math.ceil(position)] - ordered[lower])


def paired_ratios(rows):
    onsets = defaultdict(lambda: {"female": {}, "male": {}})
    for row in rows:
        values = onsets[row["scope"]][row["sex"]]
        draw, value = int(row["rep"]), float(row["onset"])
        if draw in values or not math.isfinite(value) or value <= 0:
            raise ValueError(f"Invalid onset for {row['scope']}, {row['sex']}, draw {draw}")
        values[draw] = value

    results = []
    for scope, group in sorted(onsets.items()):
        female, male = group["female"], group["male"]
        matched = female.keys() & male.keys()
        if not matched:
            raise ValueError(f"No paired draws for {scope}")
        ratios = sorted(math.log(female[i] / male[i]) for i in matched)
        median, lo, hi = [math.exp(percentile(ratios, q)) for q in (.5, .025, .975)]
        results.append(dict(scope=scope, n_paired=len(matched), female_over_male_onset=median,
                            lo=lo, hi=hi))
    return results


def compare_to_panel(rows, reference, fields):
    estimates = {r["scope"]: r for r in rows}
    if estimates.keys() != {r["scope"] for r in reference}:
        raise ValueError("The calculation and figure table contain different scopes")
    for ref in reference:
        for field in fields:
            value = estimates[ref["scope"]][field]
            if value is None or not math.isclose(value, float(ref[field]), rel_tol=1e-9, abs_tol=1e-14):
                raise ValueError(f"Calculated {ref['scope']} {field} differs from the figure table")


def combine_land_uses(data):
    """Weight each land use's shares by its grid-day count or summed radiance."""
    totals = {row["scope"]: row for row in read_rows(data / "land_use_totals.csv")}
    shares = read_rows(data / "exposure_shares.csv")
    combined = []
    measures = ("below", "within", "beyond")
    for weight, field in (("grid_days", "n_grid_days"), ("radiance", "radiance_weight")):
        rows = {r["scope"]: r for r in shares if r["weight"] == weight}
        reference = rows.pop("three_land_uses")
        if rows.keys() != totals.keys():
            raise ValueError("Land-use totals and shares have different scopes")
        weights = {s: float(r[field]) for s, r in totals.items()}
        total = sum(weights.values())
        pooled = {m: sum(weights[s] * float(r[m]) for s, r in rows.items()) / total
                  for m in measures}
        if not all(math.isclose(pooled[m], float(reference[m]), rel_tol=1e-9) for m in measures):
            raise ValueError(f"The combined {weight} shares differ from Fig. 3d")
        combined.append(dict(scope="three_land_uses", weight=weight, **pooled))
    return combined


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1],
                        help="Repository root (defaults to the parent of analysis/)")
    parser.add_argument("--output-dir", type=Path, help="Defaults to analysis/output/ in the repository")
    args = parser.parse_args()
    data = args.repo / "Figure_code" / "Fig3_nonlinear_curve_onset" / "data"
    out = args.output_dir or args.repo / "analysis" / "output"

    points = defaultdict(list)
    for row in read_rows(data / "pooled_curves.csv"):
        points[row["scope"], row["sex"]].append((float(row["L"]), float(row["f"])))
    ranges = [dict(scope=scope, sex=sex, **curve_range(curve)) for (scope, sex), curve in sorted(points.items())]
    compare_to_panel([r for r in ranges if r["sex"] == "female"],
                     read_rows(data / "female_thresholds.csv"), ("onset", "L90"))
    ratios = paired_ratios(read_rows(data / "onsets_by_draw.csv"))
    compare_to_panel(ratios, read_rows(data / "onset_ratios.csv"),
                     ("n_paired", "female_over_male_onset", "lo", "hi"))
    combined = combine_land_uses(data)

    out.mkdir(parents=True, exist_ok=True)
    write_rows(out / "curve_ranges.csv", ranges)
    write_rows(out / "paired_onset_ratios.csv", ratios)
    write_rows(out / "combined_land_use_shares.csv", combined)
    for r in ratios:
        print(f"{r['scope']}: women-to-men onset ratio {r['female_over_male_onset']:.2f} "
              f"(95% interval {r['lo']:.2f}-{r['hi']:.2f}, {r['n_paired']} paired draws)")
    print(f"Across the three land uses: {combined[0]['below']:.1%} of grid-days below onset, "
          f"{combined[1]['beyond']:.1%} of summed radiance above L90")
    print(f"Output directory: {out}")


if __name__ == "__main__":
    main()
