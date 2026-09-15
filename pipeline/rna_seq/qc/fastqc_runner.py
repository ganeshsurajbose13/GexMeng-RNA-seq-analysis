import os
import subprocess

from core.config import FASTQC


def run_fastqc(fastq_files, output_dir):

    os.makedirs(output_dir, exist_ok=True)

    cmd = [
        FASTQC,
        "-o", output_dir
    ] + fastq_files

    print("Running:", " ".join(map(str, cmd)))

    subprocess.run(
        cmd,
        check=True
    )
