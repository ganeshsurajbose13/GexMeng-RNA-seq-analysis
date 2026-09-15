import subprocess
import os

from core.config import GTF_FILE, FEATURECOUNTS


def run_featurecounts(
    bam_files,
    sample_names,
    output_file,
    sequencing_mode="AUTO"
):

    # Check GTF file
    if not GTF_FILE.exists():
        raise FileNotFoundError(
            f"GTF not found: {GTF_FILE}"
        )

    # Check BAM files
    for bam in bam_files:

        if not os.path.exists(bam):

            raise FileNotFoundError(
                f"BAM not found: {bam}"
            )

    # Build featureCounts command
    cmd = [
        FEATURECOUNTS,
        "-T", "4",
        "-a", str(GTF_FILE),
        "-o", output_file,
        "-g", "gene_id",
        "-t", "exon"
    ]

    # Paired-end mode
    if sequencing_mode == "PAIRED_END":

        cmd.extend([
            "-p",
            "--countReadPairs"
        ])

    # Add BAM files
    cmd.extend(bam_files)

    print("\nRunning featureCounts...")
    print(" ".join(map(str, cmd)))

    subprocess.run(
        cmd,
        check=True
    )

    print(f"\nCounts saved: {output_file}")
