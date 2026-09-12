import os


def interpret_fastq(fastq_file):

    file_size = os.path.getsize(fastq_file) / (1024 * 1024)

    if file_size < 1:

        return {
            "status": "WARNING",
            "recommendation": "Check sequencing depth",
            "message": "FASTQ file is very small"
        }

    return {
        "status": "GOOD",
        "recommendation": "Proceed to trimming",
        "message": "FASTQ file uploaded successfully"
    }


def interpret_fastqc_summary(fastqc_data: dict):

    per_base_quality = fastqc_data.get(
        "per_base_quality",
        30
    )

    adapter_content = fastqc_data.get(
        "adapter_content",
        0
    )

    if per_base_quality < 25:

        return {
            "status": "POOR",
            "recommendation": "TRIMMING_REQUIRED",
            "message": "Low base quality detected"
        }

    if adapter_content > 10:

        return {
            "status": "ADAPTER_CONTAMINATION",
            "recommendation": "TRIM_ADAPTERS",
            "message": "Adapter contamination detected"
        }

    return {
        "status": "GOOD",
        "recommendation": "PROCEED",
        "message": "QC passed"
    }
