import subprocess
import os
import shutil

from core.config import STAR, STAR_INDEX_DIR


def run_star(sample_dir, r1, r2, output_dir, paired=True):

    if not STAR_INDEX_DIR.exists():
        raise FileNotFoundError(
            f"STAR index not found: {STAR_INDEX_DIR}"
        )

    if not os.path.exists(r1):
        raise FileNotFoundError(
            f"R1 file missing: {r1}"
        )

    if paired:
        if r2 is None or not os.path.exists(r2):
            raise FileNotFoundError(
                f"R2 file missing: {r2}"
            )

    os.makedirs(output_dir, exist_ok=True)

    tmp_dir = os.path.join(
        output_dir,
        "_STARtmp"
    )

    cmd = [
        STAR,
        "--runThreadN", "4",
        "--genomeDir", str(STAR_INDEX_DIR),
        "--outFileNamePrefix", f"{output_dir}/",
        "--outSAMtype", "BAM", "SortedByCoordinate",
        "--limitBAMsortRAM", "6000000000",
        "--outTmpDir", tmp_dir
    ]

    if paired:

        cmd.extend([
            "--readFilesIn",
            r1,
            r2
        ])

    else:

        cmd.extend([
            "--readFilesIn",
            r1
        ])

    if r1.endswith(".gz"):

        cmd.extend([
            "--readFilesCommand",
            "zcat"
        ])

    print("\n========== STAR ==========")
    print(" ".join(map(str, cmd)))
    print("==========================\n")

    subprocess.run(
        cmd,
        check=True
    )

    bam = os.path.join(
        output_dir,
        "Aligned.sortedByCoord.out.bam"
    )

    if not os.path.exists(bam):

        raise RuntimeError(
            "STAR BAM not generated"
        )

    if os.path.exists(tmp_dir):

        shutil.rmtree(
            tmp_dir,
            ignore_errors=True
        )

    print(f"STAR complete: {bam}")

    return bam
