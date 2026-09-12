import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os


def generate_heatmap(
    norm_counts_file,
    output_file,
    top_n=50
):

    print("\nLoading normalized counts...")

    df = pd.read_csv(norm_counts_file)

    print(df.columns.tolist())

    if "gene_symbol" in df.columns:

        df["gene_symbol"] = df["gene_symbol"].fillna(df["Geneid"])

        df.index = df["gene_symbol"]

    elif "Geneid" in df.columns:

        df.index = df["Geneid"]

    numeric_cols = df.select_dtypes(
        include=[np.number]
    ).columns

    expr = df[numeric_cols]

    expr["variance"] = expr.var(axis=1)

    expr = expr.sort_values(
        by="variance",
        ascending=False
    )

    expr = expr.head(top_n)

    expr = expr.drop(
        columns=["variance"]
    )

    expr = expr.sub(
        expr.mean(axis=1),
        axis=0
    )

    expr = expr.div(
        expr.std(axis=1) + 1e-8,
        axis=0
    )

    plt.figure(figsize=(14, 14))

    sns.heatmap(
        expr,
        cmap="vlag",
        yticklabels=True,
        xticklabels=True
    )

    plt.title(
        "Top Variable Genes Heatmap",
        fontsize=18
    )

    plt.xlabel("Samples")

    plt.ylabel("Gene Symbols")

    plt.tight_layout()

    os.makedirs(
        os.path.dirname(output_file),
        exist_ok=True
    )

    plt.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    print(f"Heatmap saved: {output_file}")
