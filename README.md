# Microbiome Time Atlas

Public observation layer for temporal metagenomics: how microbial functions
change over time, which taxa move together, and where metabolic complementarity
can be inferred with uncertainty stated out loud.

This repository is a **showcase layer**. It deliberately contains only public,
synthetic demonstration data and transparent baseline methods. Consortium
selection logic, target scoring and intervention design belong to a separate
private project and are not in this repository.

## What it shows

- Pathway trajectories over time with trend and volatility per pathway.
- A co-occurrence network built on centred log-ratio abundances, with a
  bootstrap stability value per edge instead of a single fragile correlation.
- A simple metabolic complementarity table between taxa, derived from
  synthetic producer and consumer traits in the demo data.
- An honest limitations section in every generated report. Correlation is
  never presented as proven interaction or predation.

## Run the demo

No third-party packages are required. Python 3.10 or newer is enough.

```bash
PYTHONPATH=src python3 -m microbiome_time_atlas.cli --out out
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

Outputs land in `out/`: trajectories, network edges, complementarity and a
short `summary.md` written for a non-specialist reader.

## Structure

- `src/microbiome_time_atlas/demo_data.py` synthetic time series generator.
- `src/microbiome_time_atlas/atlas.py` trajectories, network and complementarity.
- `src/microbiome_time_atlas/cli.py` command line entry point.
- `docs/PUBLIC_PRIVATE_BOUNDARY.md` what is public here and what stays private.
- `tests/` standard-library tests so the demo runs anywhere.

## Limitations

Real microbiome data are sparse and compositional, and shared environment can
create associations that look like interactions. This demo shows the workflow
and the caveats on data where the ground truth is synthetic by construction.
