#!/usr/bin/env python3
"""Find one regularisation lambda shared by a location's available seasons.

For each season, the script runs the same lambda grid used by find-lambda.py,
then selects the shared lambda whose Chi2 values are closest to a target
(normally 1). The target-based criterion avoids selecting a lambda only
because it drives the data misfit as low as possible.
"""

import argparse
import math
from pathlib import Path

import pandas as pd


SEASONS = ("before", "during", "after")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", "-b", type=Path, help="Before-ISM .ohm data")
    parser.add_argument("--during", "-d", type=Path, help="During-ISM .ohm data")
    parser.add_argument("--after", "-a", type=Path, help="After-ISM .ohm data")
    parser.add_argument("--name", "-n", required=True, help="Location name for output files")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parent,
        help="Directory for CSV and plot outputs (default: this script's directory)",
    )
    parser.add_argument(
        "--paradepth", "-D", type=float, required=True,
        help="Parameter domain depth in metres, as used by find-lambda.py",
    )
    parser.add_argument(
        "--lambdas", nargs="+", type=float, default=[float(value) for value in range(4, 25)],
        help="Common lambda grid (default: 4 through 24)",
    )
    parser.add_argument(
        "--target-chi2", type=float, default=1.0,
        help="Desired reduced Chi2 for each season (default: 1)",
    )
    parser.add_argument("--max-iter", type=int, default=30, help="Maximum inversion iterations")
    parser.add_argument(
        "--verbose", action="store_true", help="Print pyGIMLi inversion progress"
    )
    args = parser.parse_args()

    if not any(getattr(args, season) for season in SEASONS):
        parser.error("provide at least one of --before, --during, or --after")
    if not args.lambdas or any(value <= 0 for value in args.lambdas):
        parser.error("all lambda values must be positive")
    if args.target_chi2 <= 0:
        parser.error("--target-chi2 must be positive")
    if args.max_iter < 1:
        parser.error("--max-iter must be at least 1")
    return args


def main():
    args = parse_args()
    input_files = {
        season: getattr(args, season)
        for season in SEASONS
        if getattr(args, season) is not None
    }
    for season, path in input_files.items():
        if not path.is_file():
            raise FileNotFoundError(f"{season} input does not exist: {path}")

    import matplotlib.pyplot as plt
    import pygimli.meshtools as mt
    from pygimli.physics import ert

    args.output_dir.mkdir(parents=True, exist_ok=True)
    records = []

    for season, path in input_files.items():
        print(f"Preparing {season} data: {path}")
        data = ert.load(str(path))
        data["r"] *= 1e-3  # Convert measured resistance to ohm metres.
        data["k"] = ert.createGeometricFactors(data, numerical=True)

        geometry = mt.createParaMeshPLC(data, paraDX=0.25, paraMaxCellSize=5.0)
        mesh = mt.createMesh(geometry, quality=33.7)
        manager = ert.ERTManager(sr=False)
        manager.checkData(data)
        # checkData prepares rhoa, which estimateError requires.
        data["err"] = ert.estimateError(data, absoluteError=1e-3, relativeError=1e-2)
        manager.inv._inv.setMaxIter(args.max_iter)
        manager.inv._inv.setRobustData(True)
        manager.inv._inv.setVerbose(args.verbose)

        for lam in args.lambdas:
            manager.invert(
                data,
                lam=lam,
                maxIter=args.max_iter,
                mesh=mesh,
                paraDX=0.25,
                paraMaxCellSize=5,
                paraDepth=args.paradepth,
                quality=33.7,
                robustData=True,
                blockyModel=True,
                verbose=args.verbose,
            )
            inversion = manager.inv._inv
            record = {
                "Season": season.capitalize(),
                "Lambda": inversion.getLambda(),
                "Chi2": inversion.getChi2(),
                "Phi": inversion.getPhi(),
                "PhiD": inversion.getPhiD(),
                "PhiM": inversion.getPhiM(),
                "RMS": inversion.relrms(),
            }
            records.append(record)
            print(f"  {season.capitalize():6s} lambda={record['Lambda']:g}, Chi2={record['Chi2']:.4g}")

    results = pd.DataFrame.from_records(records)
    # Average squared log-ratio gives each available season equal weight and
    # treats being above or below the target symmetrically.
    scores = (
        results.assign(_log_error=(results["Chi2"] / args.target_chi2).map(math.log) ** 2)
        .groupby("Lambda")["_log_error"]
        .mean()
    )
    best_score = scores.min()
    # If tied, prefer the larger lambda as the more regularized solution.
    optimal_lambda = max(scores[scores == best_score].index)
    results["TargetChi2"] = args.target_chi2
    results["SelectionScore"] = results["Lambda"].map(scores)
    results["Selected"] = results["Lambda"] == optimal_lambda

    stem = args.name
    metrics_path = args.output_dir / f"{stem}_blocky_lambda_metrics.csv"
    summary_path = args.output_dir / f"{stem}_blocky_optimal_lambda.csv"
    plot_path = args.output_dir / f"{stem}_blocky_lambda_chi2.png"
    results.to_csv(metrics_path, index=False)
    summary = (
        results[results["Selected"]]
        .loc[:, ["Season", "Lambda", "Chi2", "SelectionScore"]]
        .sort_values("Season")
    )
    summary.to_csv(summary_path, index=False)

    fig, ax = plt.subplots(figsize=(9, 6))
    for season, group in results.groupby("Season", sort=False):
        group = group.sort_values("Lambda")
        ax.plot(group["Lambda"], group["Chi2"], marker="o", label=season)
    ax.axhline(args.target_chi2, color="black", linestyle="--", linewidth=1,
               label=f"Target Chi2 = {args.target_chi2:g}")
    ax.axvline(optimal_lambda, color="tab:red", linestyle=":", linewidth=1.5,
               label=f"Shared lambda = {optimal_lambda:g}")
    ax.set(title=f"{stem}: Chi2 versus lambda", xlabel="Regularisation lambda", ylabel="Chi2")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(plot_path, dpi=300)
    plt.close(fig)

    selected_chi2 = results.loc[results["Selected"], ["Season", "Chi2"]]
    print(f"Shared optimal lambda: {optimal_lambda:g}")
    print(f"Selection criterion: minimum mean squared log-ratio to target Chi2 {args.target_chi2:g}")
    for row in selected_chi2.itertuples(index=False):
        print(f"  {row.Season}: Chi2={row.Chi2:.4g}")
    print(f"Metrics: {metrics_path}")
    print(f"Selection summary: {summary_path}")
    print(f"Combined plot: {plot_path}")


if __name__ == "__main__":
    main()
