"""Recalculate Fig. 5e from the Hong Kong project DIDs and saved spatial placebo draws."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t


def calculate(data_dir):
    projects = pd.read_csv(data_dir / "d_project_changes.csv")
    placebos = pd.read_csv(data_dir / "ef_spatial_placebos.csv")
    day_night = projects.pivot(index="project_id", columns=["measure", "period"], values="did")
    rows = []
    for outcome in ("female_pa", "male_pa"):
        contrasts = day_night[outcome]["night"] - day_night[outcome]["day"]
        draws = placebos[(placebos["outcome"] == outcome) & (placebos["estimand"] == "ddd")]
        if contrasts.size != 12 or not np.isfinite(contrasts).all():
            raise ValueError(f"Expected paired day and night DIDs for all 12 projects ({outcome}).")
        if (draws.shape[0] != 2000 or draws["draw"].nunique() != 2000
                or not np.isfinite(draws["placebo_estimate"]).all()):
            raise ValueError(f"Expected 2,000 distinct spatial placebo draws ({outcome}).")

        estimate = contrasts.mean()
        margin = t.ppf(0.975, contrasts.size - 1) * contrasts.sem()
        extreme = (draws["placebo_estimate"].abs() >= abs(estimate)).sum()
        rows.append({
            "outcome": outcome, "n_projects": contrasts.size,
            "day_did": day_night[outcome]["day"].mean(),
            "night_did": day_night[outcome]["night"].mean(),
            "ddd": estimate, "ci_low": estimate - margin, "ci_high": estimate + margin,
            "placebo_draws": len(draws), "placebo_p_two_sided": (1 + extreme) / (1 + len(draws)),
        })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, help="optional output CSV path")
    args = parser.parse_args()
    data_dir = args.repo_root / "Figure_code" / "Fig5_longitudinal_comparison" / "data"
    result = calculate(data_dir)
    print("Hong Kong treatment-control contrasts (activity records per 200-m cell)")
    print(result.to_string(index=False, float_format=lambda value: f"{value:.4f}"))
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        result.to_csv(args.output, index=False)


if __name__ == "__main__":
    main()
