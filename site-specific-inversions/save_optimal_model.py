#!/usr/bin/env python3
"""Run and save ERT inversion results for a previously selected lambda."""

import argparse
from pathlib import Path

import pandas as pd


SEASONS = ("before", "during", "after")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", "-b", type=Path, help="Before-ISM .ohm data")
    parser.add_argument("--during", "-d", type=Path, help="During-ISM .ohm data")
    parser.add_argument("--after", "-a", type=Path, help="After-ISM .ohm data")
    parser.add_argument("--name", "-n", required=True, help="Location name")
    parser.add_argument("--lambda", dest="lam", type=float, required=True,
                        help="Previously selected regularisation lambda")
    parser.add_argument("--paradepth", "-D", type=float, required=True,
                        help="Parameter domain depth in metres")
    parser.add_argument(
        "--output-dir", type=Path,
        default=Path(__file__).resolve().parent / "optimal-models",
        help="Directory for saved results (default: site-specific-inversions/optimal-models)",
    )
    parser.add_argument("--max-iter", type=int, default=30, help="Maximum inversion iterations")
    parser.add_argument(
        "--blocky", action="store_true",
        help="Use blocky model regularization instead of the smooth default",
    )
    parser.add_argument("--verbose", action="store_true", help="Print inversion progress")
    args = parser.parse_args()

    if not any(getattr(args, season) is not None for season in SEASONS):
        parser.error("provide at least one of --before, --during, or --after")
    if args.lam <= 0:
        parser.error("--lambda must be positive")
    if args.paradepth <= 0:
        parser.error("--paradepth must be positive")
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

    import pygimli.meshtools as mt
    from pygimli.physics import ert

    args.output_dir.mkdir(parents=True, exist_ok=True)
    records = []

    for season, path in input_files.items():
        print(f"Inverting {season}: {path}")
        data = ert.load(str(path))
        data["r"] *= 1e-3
        data["k"] = ert.createGeometricFactors(data, numerical=True)

        geometry = mt.createParaMeshPLC(data, paraDX=0.25, paraMaxCellSize=5.0)
        mesh = mt.createMesh(geometry, quality=33.7)
        manager = ert.ERTManager(sr=False)
        manager.checkData(data)
        data["err"] = ert.estimateError(data, absoluteError=1e-3, relativeError=1e-2)
        manager.inv._inv.setMaxIter(args.max_iter)
        manager.inv._inv.setRobustData(True)
        manager.inv._inv.setVerbose(args.verbose)

        manager.invert(
            data,
            lam=args.lam,
            maxIter=args.max_iter,
            mesh=mesh,
            paraDX=0.25,
            paraMaxCellSize=5,
            paraDepth=args.paradepth,
            quality=33.7,
            robustData=True,
            blockyModel=args.blocky,
            verbose=args.verbose,
        )

        if args.blocky:
            season_dir = args.output_dir / args.name / f"{season}_blocky"
        else:
            season_dir = args.output_dir / args.name / season
        season_dir.mkdir(parents=True, exist_ok=True)
        result_base = season_dir / f"{args.name}_{season}_lambda-{args.lam:g}"
        manager.saveResult(
            str(result_base),
            xlabel="x (m)",
            ylabel="z (m)",
            logScale=False,
            label="Log scale",
        )

        inversion = manager.inv._inv
        record = {
            "Location": args.name,
            "Season": season.capitalize(),
            "Lambda": float(inversion.getLambda()),
            "Chi2": float(inversion.getChi2()),
            "Phi": float(inversion.getPhi()),
            "PhiD": float(inversion.getPhiD()),
            "PhiM": float(inversion.getPhiM()),
            "RelRMS": float(inversion.relrms()),
            "BlockyModel": args.blocky,
            "ResultBase": str(result_base),
        }
        records.append(record)
        print(
            f"  lambda={record['Lambda']:g}, Chi2={record['Chi2']:.4g}, "
            f"RelRMS={record['RelRMS']:.4g}"
        )
        print(f"  Saved pyGIMLi result with base path: {result_base}")

    metrics_path = args.output_dir / args.name / f"{args.name}_lambda-{args.lam:g}_metrics.csv"
    pd.DataFrame.from_records(records).to_csv(metrics_path, index=False)
    print(f"Metrics: {metrics_path}")


if __name__ == "__main__":
    main()
