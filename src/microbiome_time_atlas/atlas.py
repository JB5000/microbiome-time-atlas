"""Temporal trajectories, stability-checked networks and complementarity."""

from __future__ import annotations

import math
import random
import statistics

from .demo_data import METABOLITES, PATHWAYS


def _ranks(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        average_rank = (i + 1 + j + 1) / 2
        for k in range(i, j + 1):
            ranks[order[k]] = float(average_rank)
        i = j + 1
    return ranks


def spearman(x: list[float], y: list[float]) -> float:
    if len(x) != len(y) or len(x) < 3:
        return 0.0
    rx, ry = _ranks(x), _ranks(y)
    mx, my = statistics.mean(rx), statistics.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else 0.0


def pearson(x: list[float], y: list[float]) -> float:
    if len(x) != len(y) or len(x) < 3:
        return 0.0
    mx, my = statistics.mean(x), statistics.mean(y)
    num = sum((a - mx) * (b - my) for a, b in zip(x, y))
    den = math.sqrt(sum((a - mx) ** 2 for a in x) * sum((b - my) ** 2 for b in y))
    return num / den if den else 0.0


def pathway_trajectories(times, abundances):
    """Aggregate taxon abundances into pathway activity per time point."""
    rows = []
    for pathway, members in sorted(PATHWAYS.items()):
        series = [
            sum(abundances[taxon][i] for taxon in members if taxon in abundances)
            for i in range(len(times))
        ]
        mean = statistics.mean(series)
        sd = statistics.pstdev(series)
        rows.append(
            {
                "pathway": pathway,
                "trend_spearman": round(spearman([float(t) for t in times], series), 3),
                "volatility_cv": round(sd / mean, 3) if mean else 0.0,
                "mean_relative_activity": round(mean, 4),
                "series": [round(v, 4) for v in series],
            }
        )
    return rows


def _clr(series_by_taxon):
    taxa = list(series_by_taxon)
    n = len(next(iter(series_by_taxon.values())))
    out = {taxon: [] for taxon in taxa}
    for i in range(n):
        logs = [math.log(max(1e-9, series_by_taxon[t][i])) for t in taxa]
        centre = statistics.mean(logs)
        for taxon, val in zip(taxa, logs):
            out[taxon].append(val - centre)
    return out


def network_edges(abundances, n_boot=60, seed=11, min_correlation=0.45):
    """Co-occurrence edges on CLR abundances with bootstrap stability.

    An edge only survives if the sign of its correlation stays the same in at
    least 80 percent of bootstrap resamples of time points. Stability is the
    evidence strength reported, never a claim of proven interaction.
    """
    clr = _clr(abundances)
    taxa = sorted(clr)
    n = len(next(iter(clr.values())))
    rng = random.Random(seed)
    edges = []
    for a_idx, taxon_a in enumerate(taxa):
        for taxon_b in taxa[a_idx + 1 :]:
            full = pearson(clr[taxon_a], clr[taxon_b])
            if abs(full) < min_correlation:
                continue
            same_sign = 0
            for _ in range(n_boot):
                sample = [rng.randrange(n) for _ in range(n)]
                boot = pearson(
                    [clr[taxon_a][i] for i in sample],
                    [clr[taxon_b][i] for i in sample],
                )
                if (boot > 0) == (full > 0) and abs(boot) >= 0.3:
                    same_sign += 1
            stability = same_sign / n_boot
            if stability >= 0.8:
                edges.append(
                    {
                        "taxon_a": taxon_a,
                        "taxon_b": taxon_b,
                        "clr_correlation": round(full, 3),
                        "stability": round(stability, 2),
                        "reading": "positive association" if full > 0 else "negative association",
                    }
                )
    return sorted(edges, key=lambda e: -abs(e["clr_correlation"]))


def complementarity():
    rows = []
    for metabolite, (producers, consumers) in sorted(METABOLITES.items()):
        for producer in sorted(producers):
            for consumer in sorted(consumers):
                if producer != consumer:
                    rows.append(
                        {
                            "metabolite": metabolite,
                            "producer_taxon": producer,
                            "consumer_taxon": consumer,
                            "reading": "predicted cross-feeding link (synthetic traits)",
                        }
                    )
    return rows
