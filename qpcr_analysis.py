"""qPCR analysis with Python: standard curve + delta-delta Ct.

Learning project by Nadia Pedroza. The dataset in data/ is SIMULATED example
data created for practice (fixed random seed), modeled on a typical SYBR Green
qPCR experiment with a target gene and an 18S rRNA reference gene.

What it does:
1. Fits a standard curve from a serial dilution (Ct vs log10 quantity),
   reports slope, amplification efficiency and R^2.
2. Computes delta Ct (target - reference), delta-delta Ct vs the control
   group, and fold change (2^-ddCt) with replicate statistics.
3. Saves a results table and two figures to results/.

Run: python3 qpcr_analysis.py
"""

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RNG = np.random.default_rng(42)

# ---------------------------------------------------------------------------
# 1. Simulated example data (for practice only, not real measurements)
# ---------------------------------------------------------------------------

def make_standard_curve():
    """Serial dilution: 5 points, triplicates. True slope ~ -3.32 (100% eff)."""
    log_qty = np.repeat([5, 4, 3, 2, 1], 3)
    ct = 38.5 - 3.32 * log_qty + RNG.normal(0, 0.15, size=len(log_qty))
    return pd.DataFrame({"log10_quantity": log_qty, "ct": ct.round(2)})


def make_experiment():
    """Two groups, 4 biological replicates, target gene + 18S reference.

    The treated group is simulated with ~4x higher target expression
    (about 2 cycles lower Ct after normalization).
    """
    rows = []
    for group, shift in [("control", 0.0), ("treated", -2.0)]:
        for rep in range(1, 5):
            ref_ct = 14.5 + RNG.normal(0, 0.2)
            target_ct = 24.0 + shift + RNG.normal(0, 0.25)
            rows.append({"group": group, "replicate": rep, "gene": "18S", "ct": round(ref_ct, 2)})
            rows.append({"group": group, "replicate": rep, "gene": "TARGET", "ct": round(target_ct, 2)})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# 2. Standard curve: slope, efficiency, R^2
# ---------------------------------------------------------------------------

def fit_standard_curve(df):
    x = df["log10_quantity"].to_numpy()
    y = df["ct"].to_numpy()
    slope, intercept = np.polyfit(x, y, 1)
    y_hat = slope * x + intercept
    ss_res = ((y - y_hat) ** 2).sum()
    ss_tot = ((y - y.mean()) ** 2).sum()
    r2 = 1 - ss_res / ss_tot
    efficiency = (10 ** (-1 / slope) - 1) * 100
    return slope, intercept, r2, efficiency


# ---------------------------------------------------------------------------
# 3. Delta-delta Ct
# ---------------------------------------------------------------------------

def delta_delta_ct(df, reference="18S", target="TARGET", control="control"):
    pivot = df.pivot_table(index=["group", "replicate"], columns="gene", values="ct").reset_index()
    pivot["dct"] = pivot[target] - pivot[reference]
    control_mean = pivot.loc[pivot["group"] == control, "dct"].mean()
    pivot["ddct"] = pivot["dct"] - control_mean
    pivot["fold_change"] = 2 ** (-pivot["ddct"])
    summary = (
        pivot.groupby("group")
        .agg(dct_mean=("dct", "mean"), dct_sd=("dct", "std"),
             fold_change_mean=("fold_change", "mean"), fold_change_sd=("fold_change", "std"))
        .reset_index()
    )
    return pivot, summary


# ---------------------------------------------------------------------------
# 4. Figures
# ---------------------------------------------------------------------------

def plot_standard_curve(df, slope, intercept, r2, efficiency, path):
    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.scatter(df["log10_quantity"], df["ct"], color="#0f2a44", label="Dilution points")
    xs = np.linspace(df["log10_quantity"].min(), df["log10_quantity"].max(), 50)
    ax.plot(xs, slope * xs + intercept, color="#c0392b",
            label=f"Fit: slope = {slope:.2f}, R² = {r2:.3f}, efficiency = {efficiency:.1f}%")
    ax.set_xlabel("log10 quantity (relative)")
    ax.set_ylabel("Ct")
    ax.set_title("qPCR standard curve (simulated example data)")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_fold_change(summary, path):
    fig, ax = plt.subplots(figsize=(5, 4.5))
    ax.bar(summary["group"], summary["fold_change_mean"],
           yerr=summary["fold_change_sd"], capsize=5, color=["#7f8c8d", "#0f2a44"])
    ax.axhline(1, color="#c0392b", linestyle="--", linewidth=1)
    ax.set_ylabel("Fold change (2^-ΔΔCt)")
    ax.set_title("Relative expression vs control (simulated example data)")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    std = make_standard_curve()
    exp = make_experiment()
    std.to_csv("data/standard_curve_example.csv", index=False)
    exp.to_csv("data/experiment_example.csv", index=False)

    slope, intercept, r2, efficiency = fit_standard_curve(std)
    print(f"Standard curve: slope = {slope:.3f}, intercept = {intercept:.2f}, "
          f"R^2 = {r2:.4f}, efficiency = {efficiency:.1f}%")

    per_rep, summary = delta_delta_ct(exp)
    per_rep.to_csv("results/per_replicate_ddct.csv", index=False)
    summary.to_csv("results/summary_fold_change.csv", index=False)
    print(summary.to_string(index=False))

    plot_standard_curve(std, slope, intercept, r2, efficiency, "results/standard_curve.png")
    plot_fold_change(summary, "results/fold_change.png")
    print("Saved: data/*.csv, results/*.csv, results/standard_curve.png, results/fold_change.png")


if __name__ == "__main__":
    main()
