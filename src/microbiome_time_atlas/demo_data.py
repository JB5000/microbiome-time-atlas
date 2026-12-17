"""Synthetic demonstration time series with known ground truth.

Eight taxa over 24 time points. Two taxa rise over time, two fall after a
midpoint disturbance, two oscillate, and two stay roughly constant. Pathway
and metabolite traits are synthetic annotations attached to each taxon, so
every downstream result can be checked against a known construction.
"""

from __future__ import annotations

import math
import random

TAXA = [
    "TaxonA_riser",
    "TaxonB_riser",
    "TaxonC_faller",
    "TaxonD_faller",
    "TaxonE_oscillator",
    "TaxonF_oscillator",
    "TaxonG_stable",
    "TaxonH_stable",
]

# Synthetic traits: pathway -> producing taxa; metabolite -> producers/consumers.
PATHWAYS = {
    "short_chain_fatty_acid": {"TaxonA_riser", "TaxonG_stable"},
    "nitrogen_cycling": {"TaxonB_riser", "TaxonE_oscillator"},
    "sulfur_cycling": {"TaxonD_faller", "TaxonH_stable"},
    "vitamin_production": {"TaxonC_faller", "TaxonF_oscillator"},
}

METABOLITES = {
    "metabolite_X": ({"TaxonA_riser"}, {"TaxonE_oscillator", "TaxonG_stable"}),
    "metabolite_Y": ({"TaxonB_riser"}, {"TaxonF_oscillator"}),
    "metabolite_Z": ({"TaxonG_stable"}, {"TaxonD_faller"}),
}


def generate(n_timepoints: int = 24, seed: int = 7) -> tuple[list[int], dict[str, list[float]]]:
    """Return (timepoints, taxon -> relative abundances per timepoint)."""
    if n_timepoints < 1:
        raise ValueError(f"n_timepoints must be >= 1, got {n_timepoints}")
    rng = random.Random(seed)
    times = list(range(n_timepoints))
    raw: dict[str, list[float]] = {taxon: [] for taxon in TAXA}
    for t in times:
        disturbance = 1.0 if t < 12 else 0.35
        vals = {
            "TaxonA_riser": 0.05 + 0.010 * t,
            "TaxonB_riser": 0.04 + 0.008 * t,
            "TaxonC_faller": 0.22 * disturbance,
            "TaxonD_faller": 0.18 * disturbance,
            "TaxonE_oscillator": 0.10 + 0.05 * math.sin(t / 2.5),
            "TaxonF_oscillator": 0.09 + 0.04 * math.cos(t / 3.0),
            "TaxonG_stable": 0.12,
            "TaxonH_stable": 0.11,
        }
        for taxon, base in vals.items():
            noisy = max(0.001, base * rng.uniform(0.9, 1.1))
            raw[taxon].append(noisy)
    abundances = {taxon: [] for taxon in TAXA}
    for idx in range(n_timepoints):
        total = sum(raw[taxon][idx] for taxon in TAXA)
        for taxon in TAXA:
            abundances[taxon].append(raw[taxon][idx] / total)
    return times, abundances
