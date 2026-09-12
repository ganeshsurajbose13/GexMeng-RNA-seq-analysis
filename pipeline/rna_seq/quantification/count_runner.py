import subprocess
import os

GTF = "/home/ilab/gexmeng_rna/references/gencode.v45.annotation.gtf"


def run_featurecounts(
    bam_files,
    sample_names,
    output_file,
    sequencing_mode="AUTO"
):

    if not os.path.exists(GTF):
        raise FileNotFoundError(
            f"GTF not found: {GTF}"
        )

    for bam in bam_files:

        if not os.path.exists(bam):

            raise FileNotFoundError(
                f"BAM not found: {bam}"
            )

    cmd = [
        "featureCounts",
        "-T", "4",
        "-a", GTF,
        "-o", output_file,
        "-g", "gene_id",
        "-t", "exon"
    ]

    # paired-end mode
    if sequencing_mode == "PAIRED_END":

        cmd.extend([
            "-p",
            "--countReadPairs"
        ])

    cmd.extend(bam_files)

    print("\nRunning featureCounts...")
    print(" ".join(cmd))

    subprocess.run(
        cmd,
        check=True
    )

    print(f"\nCounts saved: {output_file}")
