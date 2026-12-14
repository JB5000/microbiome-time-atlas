"""Command line entry point: python -m microbiome_time_atlas.cli --out out"""

from __future__ import annotations

import argparse
import csv
import os
import statistics

from .atlas import complementarity, network_edges, pathway_trajectories
from .demo_data import generate


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="out", help="output directory")
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()

    times, abundances = generate(seed=args.seed)
    trajectories = pathway_trajectories(times, abundances)
    edges = network_edges(abundances)
    links = complementarity()

    os.makedirs(args.out, exist_ok=True)

    with open(os.path.join(args.out, "trajectories.csv"), "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["timepoint"] + [r["pathway"] for r in trajectories])
        for i, t in enumerate(times):
            writer.writerow([t] + [r["series"][i] for r in trajectories])

    with open(os.path.join(args.out, "pathway_summary.csv"), "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["pathway", "trend_spearman", "volatility_cv", "mean_relative_activity"])
        for r in trajectories:
            writer.writerow([r["pathway"], r["trend_spearman"], r["volatility_cv"], r["mean_relative_activity"]])

    with open(os.path.join(args.out, "network_edges.csv"), "w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=["taxon_a", "taxon_b", "clr_correlation", "stability", "reading"]
        )
        writer.writeheader()
        writer.writerows(edges)

    with open(os.path.join(args.out, "complementarity.csv"), "w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=["metabolite", "producer_taxon", "consumer_taxon", "reading"]
        )
        writer.writeheader()
        writer.writerows(links)

    rising = max(trajectories, key=lambda r: r["trend_spearman"])
    falling = min(trajectories, key=lambda r: r["trend_spearman"])
    strongest = edges[0] if edges else None
    with open(os.path.join(args.out, "summary.md"), "w") as fh:
        fh.write("# Microbiome time atlas — demo summary\n\n")
        fh.write(
            "Synthetic demonstration data with known ground truth. Nothing here "
            "is a biological claim about a real sample.\n\n"
        )
        fh.write(
            f"- Strongest rising pathway: **{rising['pathway']}** "
            f"(trend {rising['trend_spearman']:+.2f}).\n"
        )
        fh.write(
            f"- Strongest falling pathway: **{falling['pathway']}** "
            f"(trend {falling['trend_spearman']:+.2f}).\n"
        )
        mean_cv = statistics.mean(r["volatility_cv"] for r in trajectories)
        fh.write(f"- Mean pathway volatility (CV): **{mean_cv:.2f}**.\n")
        if strongest:
            fh.write(
                f"- Strongest stable association: {strongest['taxon_a']} with "
                f"{strongest['taxon_b']} ({strongest['reading']}, "
                f"r={strongest['clr_correlation']:+.2f}, stability "
                f"{strongest['stability']:.2f}). Association is not interaction.\n"
            )
        fh.write(f"- Predicted cross-feeding links (synthetic traits): **{len(links)}**.\n\n")
        fh.write(
            "Limitations: real microbiome data are sparse and compositional, and "
            "shared environment creates false associations. Edges here carry a "
            "bootstrap stability value and must be read with that caveat.\n"
        )

    print(f"wrote outputs to {args.out}: {len(trajectories)} pathways, {len(edges)} stable edges, {len(links)} complementarity links")


if __name__ == "__main__":
    main()
