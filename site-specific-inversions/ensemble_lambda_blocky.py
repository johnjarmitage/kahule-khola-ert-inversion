#!/usr/bin/env python3
"""Build an RMSE-weighted ensemble of blocky ERT inversions over lambda.

Each available season is inverted independently on its own parameter mesh.
Per-lambda models and normalized weights are saved in a compressed NumPy
archive. The ensemble model is the weighted geometric mean of resistivity,
which is appropriate for the log-resistivity parameterization used by ERT.

Weights are proportional to exp(-RelRMS / rmse_scale). The default scale is
10 RelRMS percentage points to avoid an excessively concentrated ensemble.
RelRMS is measured on the same observations used for inversion, so this
weighting can favor overfitting; inspect the lambda models and consider
validation data before interpreting the ensemble as a uniquely best model.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


SEASONS = ("before", "during", "after")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", "-b", type=Path, help="Before-ISM .ohm data")
    parser.add_argument("--during", "-d", type=Path, help="During-ISM .ohm data")
    parser.add_argument("--after", "-a", type=Path, help="After-ISM .ohm data")
    parser.add_argument("--name", "-n", required=True, help="Location name for output files")
    parser.add_argument(
        "--output-dir", type=Path, default=Path(__file__).resolve().parent,
        help="Output directory (default: this script's directory)",
    )
    parser.add_argument(
        "--paradepth", "-D", type=float, required=True,
        help="Parameter domain depth in metres",
    )
    parser.add_argument(
        "--lambda_min", type=float, default=4.0,
        help="Minimum lambda value to invert",
    )
    parser.add_argument(
        "--lambda_max", type=float, default=24.0,
        help="Maximum lambda value to invert",
    )
    parser.add_argument(
        "--rmse-scale", type=float, default=10.0,
        help="Scale in RelRMS percentage points for weights exp(-RelRMS/scale), default: 10",
    )
    parser.add_argument("--max-iter", type=int, default=30, help="Maximum inversion iterations")
    parser.add_argument("--verbose", action="store_true", help="Print pyGIMLi inversion progress")
    args = parser.parse_args()

    if not any(getattr(args, season) is not None for season in SEASONS):
        parser.error("provide at least one of --before, --during, or --after")
    if not args.lambda_min or not args.lambda_max or args.lambda_min >= args.lambda_max:
        parser.error("invalid lambda range")
    if args.rmse_scale <= 0:
        parser.error("--rmse-scale must be positive")
    if args.max_iter < 1:
        parser.error("--max-iter must be at least 1")
    return args


def normalized_rmse_weights(relrms, scale):
    """Calculate normalized exp(-RelRMS/scale) weights stably."""
    relrms = np.asarray(relrms, dtype=float)
    if relrms.size == 0 or np.any(~np.isfinite(relrms)):
        raise ValueError("RelRMS values must be a non-empty finite sequence.")
    if scale <= 0:
        raise ValueError("RMSE weight scale must be positive.")
    log_weights = -relrms / scale
    log_weights -= np.max(log_weights)
    weights = np.exp(log_weights)
    return weights / weights.sum()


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
    all_metrics = []

    for season, path in input_files.items():
        print(f"Preparing {season} data: {path}")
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

        models = []
        relrms_values = []
        chi2_values = []
        phi_values = []
        season_metrics = []
        cell_centers = None

        first_inversion = True
        lambda_values = np.arange(args.lambda_min, args.lambda_max + 1, 1.0)
        for lam in lambda_values:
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

            model = np.asarray(manager.model, dtype=float).copy()
            centers = np.asarray(manager.paraDomain.cellCenters(), dtype=float).copy()
            if cell_centers is None:
                cell_centers = centers
            elif model.size != models[0].size or not np.allclose(centers, cell_centers):
                raise RuntimeError(
                    "Parameter mesh changed between lambda inversions; cannot average models."
                )
            if model.size != centers.shape[0] or np.any(~np.isfinite(model)) or np.any(model <= 0):
                raise ValueError(f"Invalid positive-resistivity model returned for lambda {lam:g}.")

            inversion = manager.inv._inv
            relrms = float(inversion.relrms())
            chi2 = float(inversion.getChi2())
            phi = float(inversion.getPhi())
            models.append(model)
            relrms_values.append(relrms)
            chi2_values.append(chi2)
            phi_values.append(phi)
            season_metrics.append({
                "Season": season.capitalize(),
                "Lambda": float(inversion.getLambda()),
                "RelRMS": relrms,
                "Chi2": chi2,
                "Phi": phi,
            })
            print(f"  {season.capitalize():6s} lambda={lam:g}, RelRMS={relrms:.4g}, Chi2={chi2:.4g}")

            if first_inversion:
                # Save the coverage, mesh nodes and triangles for later plotting.
                coverage = np.asarray(manager.coverage(), dtype=float).copy()
                para_mesh = manager.paraDomain
                mesh_nodes = np.asarray([node.pos() for node in para_mesh.nodes()])
                triangles = np.asarray([
                    [node.id() for node in cell.nodes()]
                    for cell in para_mesh.cells()
                ])

                if triangles.shape[1] != 3:
                    raise ValueError("Expected a triangular parameter mesh.")

                first_inversion = False

        models = np.stack(models)
        weights = normalized_rmse_weights(relrms_values, args.rmse_scale)
        for metric, weight in zip(season_metrics, weights):
            metric["Weight"] = float(weight)
            all_metrics.append(metric)
            print(f"    lambda={metric['Lambda']:g}: normalized RMSE weight={weight:.4f}")
        ensemble_model = np.exp(weights @ np.log(models))
        
        stem = f"{args.name}_{season}_blocky_ensemble"
        archive_path = args.output_dir / f"{stem}.npz"
        table_path = args.output_dir / f"{stem}_model.csv"

        np.savez_compressed(
            archive_path,
            season=season,
            lambdas=lambda_values,
            relrms=np.asarray(relrms_values),
            chi2=np.asarray(chi2_values),
            phi=np.asarray(phi_values),
            weights=weights,
            models=models,
            ensemble_model=ensemble_model,
            coverage=coverage,
            cell_centers=cell_centers,
            rmse_scale=args.rmse_scale,
            mesh_nodes=mesh_nodes,
            triangles=triangles,
        )
        model_table = pd.DataFrame(cell_centers, columns=("x", "y", "z")[:cell_centers.shape[1]])
        model_table["resistivity_geometric_mean"] = ensemble_model
        model_table.to_csv(table_path, index=False)

        print(f"  Weighted geometric-mean model: {archive_path}")
        print(f"  Cell-center CSV: {table_path}")

    metrics_path = args.output_dir / f"{args.name}_blocky_ensemble_metrics.csv"
    pd.DataFrame.from_records(all_metrics).to_csv(metrics_path, index=False)
    print(f"Inversion metrics: {metrics_path}")


if __name__ == "__main__":
    main()
