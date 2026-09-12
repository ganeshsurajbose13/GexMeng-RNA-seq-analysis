import pandas as pd
import numpy as np


def interpret_deseq(deseq_file):

    try:

        print("\nGenerating biological interpretation...")

        df = pd.read_csv(deseq_file)

        # =====================================
        # CLEAN DATA
        # =====================================

        df = df.replace(
            [np.inf, -np.inf],
            np.nan
        )

        df = df.dropna(
            subset=[
                "log2FoldChange",
                "padj"
            ]
        )

        # =====================================
        # CREATE GENE LABEL COLUMN
        # =====================================

        def get_gene_name(row):

            # gene_symbol
            if "gene_symbol" in df.columns:

                val = row["gene_symbol"]

                if pd.notna(val):

                    val = str(val).strip()

                    if val != "" and val.lower() != "nan":

                        return val

            # Geneid
            if "Geneid" in df.columns:

                val = row["Geneid"]

                if pd.notna(val):

                    val = str(val).strip()

                    if val != "" and val.lower() != "nan":

                        return val

            # gene_id
            if "gene_id" in df.columns:

                val = row["gene_id"]

                if pd.notna(val):

                    val = str(val).strip()

                    if val != "" and val.lower() != "nan":

                        return val

            return "Unknown_Gene"

        df["display_gene"] = df.apply(
            get_gene_name,
            axis=1
        )

        # =====================================
        # BASIC COUNTS
        # =====================================

        total_genes = len(df)

        significant = df[
            df["padj"] < 0.05
        ]

        upregulated = significant[
            significant["log2FoldChange"] > 1
        ]

        downregulated = significant[
            significant["log2FoldChange"] < -1
        ]

        # =====================================
        # TOP UPREGULATED
        # =====================================

        top_up = upregulated.sort_values(
            by="log2FoldChange",
            ascending=False
        ).head(10)

        top_up_text = []

        for _, row in top_up.iterrows():

            gene = row["display_gene"]

            fc = round(
                row["log2FoldChange"],
                3
            )

            padj = row["padj"]

            top_up_text.append(
                f"{gene} "
                f"(log2FC={fc}, "
                f"padj={padj:.3e})"
            )

        # =====================================
        # TOP DOWNREGULATED
        # =====================================

        top_down = downregulated.sort_values(
            by="log2FoldChange",
            ascending=True
        ).head(10)

        top_down_text = []

        for _, row in top_down.iterrows():

            gene = row["display_gene"]

            fc = round(
                row["log2FoldChange"],
                3
            )

            padj = row["padj"]

            top_down_text.append(
                f"{gene} "
                f"(log2FC={fc}, "
                f"padj={padj:.3e})"
            )

        # =====================================
        # FINAL REPORT
        # =====================================

        summary = f"""

RNA-seq Differential Expression Summary

==================================================

Total genes analyzed:
{total_genes}

Significantly differentially expressed genes (padj < 0.05):
{len(significant)}

Upregulated genes:
{len(upregulated)}

Downregulated genes:
{len(downregulated)}

==================================================

Top 10 Upregulated Genes

{chr(10).join(top_up_text)}

==================================================

Top 10 Downregulated Genes

{chr(10).join(top_down_text)}

==================================================

"""

        return summary

    except Exception as e:

        return (
            "Interpretation failed:\n"
            f"{str(e)}"
        )
