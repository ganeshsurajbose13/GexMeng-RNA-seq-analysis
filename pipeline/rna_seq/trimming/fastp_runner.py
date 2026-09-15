import os
import subprocess

from core.config import FASTP


def run_fastp(
    r1,
    r2,
    outdir,
    sample_id,
    mode,
    adapter_r1=None,
    adapter_r2=None
):

    os.makedirs(outdir, exist_ok=True)

    out_r1 = os.path.join(
        outdir,
        f"{sample_id}_trim_R1.fastq.gz"
    )

    out_r2 = None

    html_report = os.path.join(
        outdir,
        f"{sample_id}_fastp.html"
    )

    json_report = os.path.join(
        outdir,
        f"{sample_id}_fastp.json"
    )

    cmd = [
        FASTP,
        "-w", "8",
        "-i", r1,
        "-o", out_r1,
        "-h", html_report,
        "-j", json_report
    ]

    # =========================
    # PAIRED-END MODE
    # =========================

    if mode == "PAIRED_END" and r2:

        out_r2 = os.path.join(
            outdir,
            f"{sample_id}_trim_R2.fastq.gz"
        )

        cmd.extend([
            "-I", r2,
            "-O", out_r2
        ])

    # =========================
    # ADAPTERS
    # =========================

    if adapter_r1:

        cmd.extend([
            "--adapter_sequence",
            adapter_r1
        ])

    if adapter_r2 and mode == "PAIRED_END":

        cmd.extend([
            "--adapter_sequence_r2",
            adapter_r2
        ])

    print("\n========== FASTP ==========")
    print(" ".join(map(str, cmd)))
    print("===========================\n")

    subprocess.run(
        cmd,
        check=True
    )

    # =========================
    # FIXED RETURN STRUCTURE
    # =========================

    return {
        "r1": out_r1,
        "r2": out_r2,
        "html": html_report,
        "json": json_report,
        "mode": mode
    }
