# Agentic transit vetting in public TESS light curves

An open, honest search for transiting planet candidates in NASA TESS full frame image light curves, built and run by AI agents (Claude Code) with a human in the loop. The goal is to measure how well a language model agent can do the vetting step that normally needs a trained person, and to submit only candidates that survive that vetting as Community TESS Objects of Interest (CTOIs) on ExoFOP.

**Status (2026-12-01): no planet candidates yet.** This repo publishes the negative results along with the code, because the false positives are the interesting part.

## What it does

1. Lists MIT Quick Look Pipeline (QLP) HLSP light curves for a TESS sector from MAST.
2. Removes stars that are already TOIs or CTOIs (ExoFOP lists).
3. Flattens each light curve (lightkurve), runs a box least squares search from 0.5 to 15 days (astropy), and computes vetting statistics: SNR, SDE, transit count, odd versus even depth, secondary eclipse depth.
4. Vetting v2 (added after the first pass) also rejects:
   - signals explained by a sinusoid at P, P/2 or 2P (pulsators, ellipsoidal binaries),
   - periods at the edge of the search grid,
   - a phase 0.5 dip deeper than 30 percent of the primary (eclipsing binaries),
   - depths over 3 percent.
5. Survivors get a diagnostic plot for agent and human review.

## Results so far

| Sectors searched | Light curves | Already known TOI/CTOI | First pass flags | Survived vetting |
|---|---|---|---|---|
| 14, 15, 16, 20 | 20,000 | 26 | 22 | 0 |

All 22 first pass flags had periods between 0.52 and 0.88 days and depths of 0.3 to 3.7 percent, a classic signature of stellar variability and close binaries rather than planets. 21 were rejected by the v2 automated vetting. TIC 320497799 passed the automated checks and was rejected on visual review: the phase 0.5 panel shows a secondary eclipse nearly as deep as the primary (an eclipsing binary). That miss led to the secondary depth ratio test now in the code.

![TIC 320497799 diagnostic](docs/tic320497799.png)

Files:
- `results/sector_*_QLP.jsonl`: one row per light curve with every statistic.
- `results/first_pass_flags.csv`: the 22 flags with their v2 vetting numbers and final verdict.
- `results/revet_log.txt`: raw output of the v2 re-vetting run.

## Run it

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
python tess_search.py --sector 20 --provenance QLP --max-targets 5000 --workers 3
```

`run_sectors.sh` runs sectors in sequence (currently 14 to 26 on a free tier cloud VM). `revet.py` re-applies the current vetting rules to earlier flags.

## Roadmap

1. Finish sectors 1 to 26 and add injection and recovery tests to measure completeness.
2. Agent vetting: Claude reads each diagnostic plus catalog context (TIC, Gaia neighbors, TESS eclipsing binary catalog) and writes a structured pass, fail or uncertain report.
3. Calibrate agent decisions against confirmed planets and known false positive TOIs, and publish that benchmark.
4. Submit surviving candidates as CTOIs only after human and, where possible, expert review.

## Data credit

This work uses TESS data from the Mikulski Archive for Space Telescopes (MAST) and the QLP High Level Science Product (Huang et al. 2020, Kunimoto et al. 2021). Known object lists come from ExoFOP TESS. TESS is funded by NASA's Science Mission Directorate.

## License

MIT
