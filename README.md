# qPCR Analysis with Python

A small, documented analysis of quantitative PCR (qPCR) data: standard-curve fitting and relative quantification by the ΔΔCt method.

> **About the data:** the datasets in `data/` are **simulated example data** created for learning (fixed random seed), modeled on a typical SYBR Green qPCR experiment with a target gene and an 18S rRNA reference gene. They are not real measurements.

## What this project does

1. **Standard curve** — fits Ct vs. log10 quantity for a 5-point serial dilution in triplicate, and reports the slope, amplification efficiency, and R². An efficiency near 100% (slope ≈ −3.32) and R² ≥ 0.98 indicate a reliable assay.
2. **ΔΔCt quantification** — normalizes the target gene to the 18S reference (ΔCt), compares each group with the control group (ΔΔCt), and converts to fold change (2^−ΔΔCt), with mean and standard deviation across biological replicates.
3. **Figures** — a standard-curve plot with the fitted line and a fold-change bar chart with error bars.

## Results (simulated data)

- Standard curve: slope ≈ −3.3, efficiency ≈ 100%, R² > 0.99.
- The simulated "treated" group shows ≈ 4-fold higher target expression than control, matching the effect built into the example data.

## How to run

```bash
pip install numpy pandas matplotlib
python3 qpcr_analysis.py
```

Outputs are written to `results/` (CSV tables and PNG figures), and the example datasets to `data/`.

## Why I built this

My bench work has centered on qPCR/RT-PCR with standard curves and reference-gene normalization (including my undergraduate thesis on Wnt/TCF1-LEF1 target genes in neonatal CD8 T cells). This project is part of my path to connect that wet-lab experience with Python-based, reproducible analysis.

## Next steps

- Accept real Ct exports (CSV) as input instead of simulated data
- Add melt-curve checks and replicate outlier flagging
- Add a simple statistical test (t-test on ΔCt values) with a clear report
