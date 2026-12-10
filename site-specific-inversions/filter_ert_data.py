#!/usr/bin/env python3
"""Remove ERT measurements anomalous relative to nearby pseudodepth readings.

For each a-b electrode separation, measurements are sorted by midpoint distance.
A centered moving median is calculated using log10 apparent resistivity, and a
reading is rejected when its multiplicative deviation from that median exceeds
the configured threshold. Pseudodepth grouping is an approximate heuristic.
"""

import argparse
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Input ERT .ohm file")
    parser.add_argument(
        "--output-dir", type=Path,
        help="Output directory (default: beside this script)",
    )
    parser.add_argument(
        "--median-window", type=int, default=5,
        help="Odd moving-median window size (default: 5)",
    )
    parser.add_argument(
        "--median-threshold", type=float, default=7.0,
        help="Maximum multiplicative deviation from local median, in percent (default: 7)",
    )
    parser.add_argument(
        "--show", action="store_true", help="Display the saved figure interactively"
    )
    args = parser.parse_args()

    if args.median_window < 3 or args.median_window % 2 == 0:
        parser.error("--median-window must be an odd integer of at least 3")
    if not 0 <= args.median_threshold < 100:
        parser.error("--median-threshold must be between 0 and 100")
    return args


def rolling_median_reject(values, levels, distances, eligible, window, threshold_percent):
    """Return indices differing multiplicatively from their local median."""
    import numpy as np

    rejected = np.zeros(len(values), dtype=bool)
    half = window // 2
    threshold = threshold_percent / 100.0

    for level in np.unique(levels[eligible]):
        indices = np.flatnonzero(eligible & (levels == level))
        indices = indices[np.argsort(distances[indices], kind="stable")]
        log_values = np.log10(values[indices])
        for position, index in enumerate(indices):
            start = max(0, position - half)
            stop = min(len(indices), position + half + 1)
            local_median = np.median(log_values[start:stop])
            relative_deviation = abs(10 ** (log_values[position] - local_median) - 1.0)
            if relative_deviation > threshold:
                rejected[index] = True
    return rejected


def main():
    args = parse_args()
    if not args.input.is_file():
        raise FileNotFoundError(f"Input ERT file does not exist: {args.input}")

    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import LogNorm
    from pygimli.physics import ert

    data = ert.load(str(args.input))
    if not data.haveData("r"):
        raise ValueError("Input ERT data must contain measured resistance 'r'.")

    sensors = np.asarray(data.sensorPositions())
    n_data = data.size()
    data["r"] *= 1e-3
    data["k"] = ert.createGeometricFactors(data, numerical=True)
    data["rhoa"] = data["r"] * data["k"]
    rhoa = np.asarray(data["rhoa"], dtype=float)
    a = np.asarray(data["a"], dtype=int)
    b = np.asarray(data["b"], dtype=int)

    if len(rhoa) != n_data or len(a) != n_data or len(b) != n_data:
        raise ValueError("The loaded ERT data has inconsistent measurement-field lengths.")

    x = (sensors[a, 0] + sensors[b, 0]) / 2
    pseudodepth = (sensors[a, 1] + sensors[b, 1]) / 2
    pseudodepth -= np.abs(sensors[b, 0] - sensors[a, 0]) / 2
    depth_level = np.abs(b - a)
    valid_rhoa = np.isfinite(rhoa) & (rhoa > 0)
    if not valid_rhoa.any():
        raise ValueError("No positive finite apparent resistivity values are available to filter.")

    rejected = rolling_median_reject(
        rhoa,
        depth_level,
        x,
        valid_rhoa,
        args.median_window,
        args.median_threshold,
    )
    keep = ~rejected

    output_dir = args.output_dir or Path(__file__).resolve().parent
    output_dir.mkdir(parents=True, exist_ok=True)
    plot_path = output_dir / f"{args.input.stem}_median_filter.png"
    filtered_path = output_dir / f"{args.input.stem}_filtered.ohm"

    valid_values = rhoa[valid_rhoa]
    value_min = valid_values.min()
    value_max = valid_values.max()
    if value_min == value_max:
        value_max = np.nextafter(value_max, np.inf)
    norm = LogNorm(vmin=value_min, vmax=value_max)

    fig, axes = plt.subplots(1, 2, figsize=(13, 6), sharex=True, sharey=True)
    for ax, mask, title in (
        (axes[0], valid_rhoa, "Before moving-median filter"),
        (axes[1], keep & valid_rhoa, "After moving-median filter"),
    ):
        removed = valid_rhoa & ~mask
        if removed.any():
            ax.scatter(x[removed], pseudodepth[removed], marker="x", s=20,
                       c="0.55", linewidths=0.8, label="Filtered")
        scatter = ax.scatter(
            x[mask], pseudodepth[mask], c=rhoa[mask], s=22,
            cmap="viridis", norm=norm, edgecolors="none", label="Retained",
        )
        ax.plot(sensors[:, 0], sensors[:, 1], "k.-", linewidth=0.8, markersize=2,
                label="Electrode topography")
        ax.set_title(f"{title} ({int(mask.sum())}/{n_data} valid measurements)")
        ax.set_xlabel("Distance along line (m)")
        ax.grid(True, alpha=0.2)
        ax.legend(loc="best", fontsize="small")
    axes[0].set_ylabel("Elevation (m; pseudosection positions approximate)")
    fig.colorbar(scatter, ax=axes.ravel().tolist(), label="Apparent resistivity (ohm m)",
                 shrink=0.85)
    fig.suptitle(f"ERT moving-median filter: {args.input.name}")
    fig.tight_layout()
    fig.savefig(plot_path, dpi=300)
    if args.show:
        plt.show()
    plt.close(fig)

    filtered_data = ert.load(str(args.input))
    for index in np.flatnonzero(rejected):
        filtered_data.markInvalid(int(index))
    if rejected.any():
        filtered_data.removeInvalid()
    filtered_data.save(str(filtered_path))

    print(f"Input measurements: {n_data}")
    print(f"Moving-median filter removed: {int(rejected.sum())}")
    print(f"Measurements retained: {int(keep.sum())}")
    print(f"Plot: {plot_path}")
    print(f"Filtered ERT data: {filtered_path}")


if __name__ == "__main__":
    main()
