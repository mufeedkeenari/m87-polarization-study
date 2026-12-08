"""Compare a linear-polarization ring fit across two calibrations of M87*."""

import argparse
import json
from pathlib import Path

import numpy as np

from observations import load_observations
from polarization import design, evaluate_fit, evaluate_sky, fit_polarization
from sources import observation_paths


def mode_summary(coefficient):
    return {
        "real": float(coefficient.real),
        "imag": float(coefficient.imag),
        "amplitude": float(abs(coefficient)),
        "phase_deg": float(np.angle(coefficient, deg=True)),
    }


def compare_time_blocks(data):
    """Predict each four-minute block once, keeping its stations and bands together."""
    block_set = (data["utc_s"] // 240) % 4
    folds = []
    for index in range(4):
        train = {key: value[block_set != index] for key, value in data.items()}
        test = {key: value[block_set == index] for key, value in data.items()}
        full = fit_polarization(train)
        reduced = fit_polarization(train, include_spin_two=False)
        _, held_crosshands = design(test)
        folds.append({
            "omitted_set": index,
            "training_beta2": mode_summary(full.beta2),
            "held_crosshands": len(held_crosshands),
            "all_modes": evaluate_fit(test, full),
            "without_mode_two": evaluate_fit(test, reduced),
        })

    counts = [fold["held_crosshands"] for fold in folds]
    scores = {}
    for model in ("all_modes", "without_mode_two"):
        squared = [fold[model] ** 2 for fold in folds]
        scores[model] = float(np.sqrt(np.average(squared, weights=counts)))
    return {"pooled_weighted_rms": scores, "folds": folds}


def analyze(paths):
    reductions = ("HOPS", "CASA")
    data = {name: load_observations(paths[name, "hi"], paths[name, "lo"]) for name in reductions}
    fits = {name: fit_polarization(table) for name, table in data.items()}
    results = {}
    for name, other in (("HOPS", "CASA"), ("CASA", "HOPS")):
        table, fit = data[name], fits[name]
        results[name] = {
            "crosshands": fit.n_crosshands,
            "rank": fit.rank,
            "active_complex_parameters": fit.n_parameters,
            "beta2": mode_summary(fit.beta2),
            "fitted_weighted_rms": fit.weighted_rms,
            "other_sky_with_local_leakage_weighted_rms": evaluate_sky(table, fits[other]),
            "time_block_validation": compare_time_blocks(table),
        }
    difference = fits["CASA"].beta2 * fits["HOPS"].beta2.conjugate()
    return {"observation_date": "2017-04-11", "reductions": results,
            "phase_difference_casa_minus_hops_deg": float(np.angle(difference, deg=True))}


def draw(report, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (left, right) = plt.subplots(1, 2, figsize=(9.2, 4.0))
    colors = {"HOPS": "#076e70", "CASA": "#ac572d"}
    for row, (name, summary) in enumerate(report["reductions"].items()):
        beta = summary["beta2"]
        validation = summary["time_block_validation"]
        omitted = [fold["training_beta2"] for fold in validation["folds"]]
        color = colors[name]
        left.scatter([v["phase_deg"] for v in omitted], [100*v["amplitude"] for v in omitted],
                     facecolors="none", edgecolors=color, s=42, linewidths=1.1)
        left.scatter(beta["phase_deg"], 100*beta["amplitude"], color=color,
                     s=78, marker="D", label=name)
        score = validation["pooled_weighted_rms"]
        x = [score["all_modes"], score["without_mode_two"]]
        right.plot(x, [row, row], color=color, lw=2, zorder=1)
        for value, marker, label in zip(x, ["o", "X"], ["All modes", "Mode 2 omitted"]):
            right.scatter(value, row, s=65, marker=marker, color=color, label=label if row == 0 else None)
            right.annotate(f"{value:.3f}", (value, row), xytext=(0, 10), textcoords="offset points",
                           ha="center", fontsize=9)
    left.set(title="Spin-two coefficient", xlabel="Complex phase (degrees)",
             ylabel="Amplitude (% of compact flux)")
    left.legend(frameon=False, fontsize=9)
    left.margins(.18)
    right.set(title="Predicting omitted time blocks", xlabel="Weighted RMS of cross-hand residuals",
              yticks=[0, 1], yticklabels=["HOPS", "CASA"], ylim=(-.5, 1.55))
    right.margins(x=.16)
    right.legend(frameon=False, fontsize=9, loc="lower center", ncol=2)
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("M87* linear polarization on 11 April 2017", fontweight="bold")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument("--output", type=Path, default=Path("output"))
    args = parser.parse_args()
    paths = observation_paths(args.data)
    report = analyze(paths)
    result = json.dumps(report, indent=2, allow_nan=False)
    args.output.mkdir(exist_ok=True, parents=True)
    draw(report, args.output / "polarization-comparison.png")
    (args.output / "results.json").write_text(result + "\n", encoding="utf-8")
    for name, summary in report["reductions"].items():
        beta = summary["beta2"]
        print(f"{name}: |beta2| = {beta['amplitude']:.4f}, phase = {beta['phase_deg']:.2f} degrees")


if __name__ == "__main__":
    main()
