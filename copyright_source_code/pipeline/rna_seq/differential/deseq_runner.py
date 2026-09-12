import os
import subprocess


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

    cmd = [

        "Rscript",

        script_path,

        count_matrix,

        metadata_file,

        deseq_out,

        norm_out
    ]

    print("\n========== DESEQ2 ==========")
    print(" ".join(cmd))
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
