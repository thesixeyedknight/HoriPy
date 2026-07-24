
import argparse
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.metrics import roc_curve, precision_recall_curve, auc

def ensure_outdir(p):
    if not os.path.exists(p):
        os.makedirs(p)

def plot_roc_pr(df, outdir):
    """Generates ROC and PR curves for res_sum_nis."""
    # Filter valid
    valid = df[df["join_status"] == "ok"].copy()
    valid["hotspot"] = (valid["hotspot_label"] == 1).astype(int)
    
    y = valid["hotspot"].values
    score = valid["res_sum_nis"].fillna(0).values
    
    # ROC
    fpr, tpr, _ = roc_curve(y, score)
    roc_auc = auc(fpr, tpr)
    
    # PR
    prec, rec, _ = precision_recall_curve(y, score)
    pr_auc = auc(rec, prec)
    
    # Plot ROC
    plt.figure(figsize=(6, 6))
    plt.plot(fpr, tpr, color='darkorange', lw=2, label=f'AUC = {roc_auc:.3f}')
    plt.plot([0, 1], [0, 1], color='navy', lw=2, linestyle='--')
    plt.xlabel('False Positive Rate')
    plt.ylabel('True Positive Rate')
    plt.title('ROC Curve (SKEMPI v2 Direct)')
    plt.legend(loc="lower right")
    plt.grid(True, alpha=0.3)
    plt.savefig(os.path.join(outdir, "roc_curve.png"), dpi=300)
    plt.close()
    
    # Plot PR
    plt.figure(figsize=(6, 6))
    plt.plot(rec, prec, color='green', lw=2, label=f'AP = {pr_auc:.3f}')
    baseline = y.mean()
    plt.axhline(y=baseline, color='navy', linestyle='--', label=f'Baseline={baseline:.2f}')
    plt.xlabel('Recall')
    plt.ylabel('Precision')
    plt.title('Precision-Recall Curve (SKEMPI v2 Direct)')
    plt.legend(loc="upper right")
    plt.grid(True, alpha=0.3)
    plt.savefig(os.path.join(outdir, "pr_curve.png"), dpi=300)
    plt.close()
    
    return roc_auc, pr_auc

def plot_violin(df, outdir):
    """Violin plot of NIS scores for Hotspots vs Non-Hotspots."""
    valid = df[df["join_status"] == "ok"].copy()
    
    # Clean classification
    # Keep only Hotspots (label=1) and Clean Negatives (clean_neg_label=1)
    # Ignore the "gray zone" (0.5 < ddG < 2.0)
    
    cls = valid[(valid["hotspot_label"] == 1) | (valid["clean_neg_label"] == 1)].copy()
    cls["Class"] = cls["hotspot_label"].map({1: "Hotspot", 0: "Non-Hotspot"})
    
    plt.figure(figsize=(6, 6))
    sns.violinplot(data=cls, x="Class", y="res_sum_nis", palette="muted", inner="quartile")
    plt.ylabel("Sum NIS Score")
    plt.title("NIS Distribution (Hotspots vs Non-Hotspots)")
    plt.grid(True, axis='y', alpha=0.3)
    plt.savefig(os.path.join(outdir, "violin_nis.png"), dpi=300)
    plt.close()

def plot_enrichment(df, outdir):
    """Enrichment at Top K%."""
    valid = df[df["join_status"] == "ok"].copy()
    y = valid["hotspot_label"].fillna(0).values
    score = valid["res_sum_nis"].fillna(0).values
    
    # Sort descending
    indices = np.argsort(score)[::-1]
    y_sorted = y[indices]
    
    total_pos = y.sum()
    n = len(y)
    
    # Calculate enrichment at various cuts
    fractions = [0.01, 0.02, 0.05, 0.10, 0.20, 0.50, 1.00]
    enrichments = []
    
    for f in fractions:
        top_k = int(n * f)
        if top_k == 0: top_k = 1
        pos_in_top = y_sorted[:top_k].sum()
        precision = pos_in_top / top_k
        enrichment_factor = precision / (total_pos / n)
        enrichments.append(enrichment_factor)
        
    plt.figure(figsize=(8, 5))
    x = [f*100 for f in fractions]
    plt.plot(x, enrichments, marker='o', linestyle='-')
    plt.xlabel('Top % of Predictions')
    plt.ylabel('Enrichment Factor (over random)')
    plt.title('Enrichment Analysis (SKEMPI v2)')
    plt.grid(True, alpha=0.3)
    plt.savefig(os.path.join(outdir, "enrichment_curve.png"), dpi=300)
    plt.close()

def plot_indirect_recovery(direct_df, indirect_df, outdir):
    """
    Analyzes how many 'Zero-Direct' hotspots are recovered by Indirect signals.
    """
    # Merge on identifier?
    # Actually indirect_df usually contains all the same rows + indirect columns if produced by analyze_indirect_contacts
    # Let's check indirect columns
    
    if "bridge_count" not in indirect_df.columns:
        print("Indirect DF missing bridge_count")
        return
        
    # Just use indirect_df since it contains everything
    df = indirect_df
    valid = df[(df["join_status"] == "ok") & (df["hotspot_label"] == 1)].copy()
    
    # Zero Direct
    zero_direct = valid[valid["direct_nis"] == 0]
    recovered = zero_direct[zero_direct["bridge_count"] > 0]
    lost = zero_direct[zero_direct["bridge_count"] == 0]
    
    # Pie Chart
    plt.figure(figsize=(6, 6))
    sizes = [len(recovered), len(lost)]
    labels = [f'Recovered ({len(recovered)})', f'Lost ({len(lost)})']
    colors = ['#66b3ff', '#ff9999']
    
    plt.pie(sizes, labels=labels, colors=colors, autopct='%1.1f%%', startangle=90)
    plt.title(f"Recovery of Buried Hotspots (Total Zero-Direct: {len(zero_direct)})")
    plt.savefig(os.path.join(outdir, "indirect_recovery_pie.png"), dpi=300)
    plt.close()
    
    # Box/Swarm of Bridge Counts for Recovered
    if len(recovered) > 0:
        plt.figure(figsize=(5, 6))
        sns.stripplot(y=recovered["bridge_count"], jitter=True, color="#66b3ff", alpha=0.7)
        sns.boxplot(y=recovered["bridge_count"], color="white", fliersize=0)
        plt.ylabel("Number of Bridging Interactions")
        plt.title("Bridge Density for Recovered Hotspots")
        plt.grid(True, axis='y', alpha=0.3)
        plt.savefig(os.path.join(outdir, "recovered_bridge_counts.png"), dpi=300)
        plt.close()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--direct", required=True)
    parser.add_argument("--indirect", required=True)
    parser.add_argument("--outdir", default="figs")
    args = parser.parse_args()
    
    ensure_outdir(args.outdir)
    
    print("Loading data...")
    d_df = pd.read_parquet(args.direct)
    i_df = pd.read_parquet(args.indirect)
    
    print("Plotting ROC/PR...")
    plot_roc_pr(d_df, args.outdir)
    
    print("Plotting Violin...")
    plot_violin(d_df, args.outdir)
    
    print("Plotting Enrichment...")
    plot_enrichment(d_df, args.outdir)
    
    print("Plotting Indirect Recovery...")
    plot_indirect_recovery(d_df, i_df, args.outdir)
    
    print(f"Done. Figures saved to {args.outdir}")

if __name__ == "__main__":
    main()
