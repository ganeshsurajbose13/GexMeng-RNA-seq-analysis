import os
import subprocess

def run_fastqc(fastq_files, output_dir):

    os.makedirs(output_dir, exist_ok=True)

    cmd = [
        "fastqc",
        "-o", output_dir
    ] + fastq_files

    print("Running:", " ".join(cmd))

    subprocess.run(cmd, check=True)
