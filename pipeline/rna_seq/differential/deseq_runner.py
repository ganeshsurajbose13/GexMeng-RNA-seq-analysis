import os
import subprocess

from core.config import GTF_FILE, RSCRIPT


BASE_DIR = os.path.abspath(
    os.path.join(
        os.path.dirname(__file__),
        "../../../"
    )
)


def run_deseq2(
    count_matrix,
    metadata_file,
    output_dir
):

    os.makedirs(
        output_dir,
        exist_ok=True
    )

    deseq_out = os.path.join(
        output_dir,
        "deseq_results.csv"
    )

    norm_out = os.path.join(
        output_dir,
        "normalized_counts.csv"
    )

    script_path = os.path.join(
        BASE_DIR,
        "scripts",
        "deseq2.R"
    )

    # Check required files
    if not GTF_FILE.exists():
        raise FileNotFoundError(
            f"GTF not found: {GTF_FILE}"
        )

    if not os.path.exists(count_matrix):
        raise FileNotFoundError(
            f"Count matrix not found: {count_matrix}"
        )

    if not os.path.exists(metadata_file):
        raise FileNotFoundError(
            f"Metadata file not found: {metadata_file}"
        )

    if not os.path.exists(script_path):
        raise FileNotFoundError(
            f"DESeq2 R script not found: {script_path}"
        )

    cmd = [

        RSCRIPT,

        script_path,

        count_matrix,

        metadata_file,

        deseq_out,

        norm_out,

        str(GTF_FILE)
    ]

    print("\n========== DESEQ2 ==========")
    print(" ".join(map(str, cmd)))
    print("============================\n")

    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True
    )

    print(result.stdout)

    if result.stderr:
        print(result.stderr)

    if result.returncode != 0:

        raise RuntimeError(
            "DESeq2 failed"
        )

    return deseq_out, norm_out
