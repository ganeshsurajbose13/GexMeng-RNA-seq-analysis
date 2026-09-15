from fastapi import (
    FastAPI,
    Request,
    Form
)

from fastapi.templating import Jinja2Templates

from fastapi.responses import HTMLResponse

from fastapi.staticfiles import StaticFiles

import os
import sys
import shutil
import pandas as pd


BASE_DIR = os.path.abspath(
    os.path.join(
        os.path.dirname(__file__),
        ".."
    )
)

sys.path.append(BASE_DIR)


from pipeline.rna_seq.qc.fastqc_runner import run_fastqc

from pipeline.rna_seq.ai.qc_interpreter import (
    interpret_fastq as gexmeng_fastq
)

from pipeline.rna_seq.ai.report_interpreter import (
    interpret_deseq as gexmeng_deseq
)

from pipeline.rna_seq.trimming.fastp_runner import run_fastp

from pipeline.rna_seq.alignment.star_runner import run_star

from pipeline.rna_seq.quantification.count_runner import run_featurecounts

from pipeline.rna_seq.differential.deseq_runner import run_deseq2

from pipeline.rna_seq.visualization.heatmap import generate_heatmap


app = FastAPI()


app.mount(
    "/storage",
    StaticFiles(
        directory=os.path.join(BASE_DIR, "storage")
    ),
    name="storage"
)


templates = Jinja2Templates(
    directory=os.path.join(
        BASE_DIR,
        "templates"
    )
)


BASE_STORAGE = os.path.join(
    BASE_DIR,
    "storage/projects"
)

os.makedirs(
    BASE_STORAGE,
    exist_ok=True
)


@app.get("/", response_class=HTMLResponse)
async def home(request: Request):

    return templates.TemplateResponse(
        request=request,
        name="index.html",
        context={}
    )


@app.post("/upload")
async def upload(request: Request):

    form = await request.form()

    project_id = form.get("project_id")

    sequencing_mode = form.get("sequencing_mode")

    project_dir = os.path.join(
        BASE_STORAGE,
        project_id
    )

    samples_dir = os.path.join(
        project_dir,
        "samples"
    )

    os.makedirs(
        samples_dir,
        exist_ok=True
    )

    metadata_rows = []

    first_sample = None

    for i in range(1, 1000):

        sample_id = form.get(
            f"sample_id_{i}"
        )

        if not sample_id:
            continue

        sample_id = sample_id.lower()

        if first_sample is None:
            first_sample = sample_id

        condition = form.get(
            f"condition_{i}"
        )

        r1 = form.get(
            f"fastq_r1_{i}"
        )

        r2 = form.get(
            f"fastq_r2_{i}"
        )

        sample_dir = os.path.join(
            samples_dir,
            sample_id
        )

        raw_dir = os.path.join(
            sample_dir,
            "raw"
        )

        qc_dir = os.path.join(
            sample_dir,
            "qc"
        )

        os.makedirs(
            raw_dir,
            exist_ok=True
        )

        os.makedirs(
            qc_dir,
            exist_ok=True
        )

        r1_path = os.path.join(
            raw_dir,
            r1.filename
        )

        with open(r1_path, "wb") as f:

            shutil.copyfileobj(
                r1.file,
                f
            )

        fastq_files = [r1_path]

        r2_name = "NA"

        if sequencing_mode == "PAIRED_END" and r2:

            r2_path = os.path.join(
                raw_dir,
                r2.filename
            )

            with open(r2_path, "wb") as f:

                shutil.copyfileobj(
                    r2.file,
                    f
                )

            fastq_files.append(
                r2_path
            )

            r2_name = r2.filename

        print(
            f"\nRunning FastQC for {sample_id}"
        )

        run_fastqc(
            fastq_files,
            qc_dir
        )

        metadata_rows.append({

            "sample_id": sample_id,

            "condition": condition,

            "fastq_r1": r1.filename,

            "fastq_r2": r2_name,

            "sequencing_mode": sequencing_mode
        })

    metadata_file = os.path.join(
        project_dir,
        "metadata.csv"
    )

    pd.DataFrame(
        metadata_rows
    ).to_csv(
        metadata_file,
        index=False
    )

    sample_dir = os.path.join(
        samples_dir,
        first_sample
    )

    raw_dir = os.path.join(
        sample_dir,
        "raw"
    )

    fastq = os.path.join(
        raw_dir,
        os.listdir(raw_dir)[0]
    )

    gexmeng = gexmeng_fastq(
        fastq
    )

    return templates.TemplateResponse(
        request=request,
        name="qc_report.html",
        context={

            "project_id": project_id,

            "sample_id": first_sample,

            "fastq_file": os.path.basename(
                fastq
            ),

            "gexmeng_status": gexmeng["status"],

            "gexmeng_message": gexmeng["message"],

            "gexmeng_recommendation": gexmeng["recommendation"]
        }
    )


@app.post("/run_trimming")
async def run_trimming(
    request: Request,
    project_id: str = Form(...),
    adapter_r1: str = Form(None),
    adapter_r2: str = Form(None)
):

    project_dir = os.path.join(
        BASE_STORAGE,
        project_id
    )

    samples_dir = os.path.join(
        project_dir,
        "samples"
    )

    trimmed_samples = []

    for sample_id in sorted(os.listdir(samples_dir)):

        sample_dir = os.path.join(
            samples_dir,
            sample_id
        )

        raw_dir = os.path.join(
            sample_dir,
            "raw"
        )

        trim_dir = os.path.join(
            sample_dir,
            "trimming"
        )

        os.makedirs(
            trim_dir,
            exist_ok=True
        )

        files = sorted([
            f for f in os.listdir(raw_dir)
            if f.endswith(".fastq.gz")
        ])

        if len(files) == 0:
            continue

        r1 = os.path.join(
            raw_dir,
            files[0]
        )

        r2 = None

        if len(files) > 1:

            r2 = os.path.join(
                raw_dir,
                files[1]
            )

        mode = (
            "PAIRED_END"
            if r2 else
            "SINGLE_END"
        )

        print(
            f"\nRunning fastp for {sample_id}"
        )

        result = run_fastp(
            r1,
            r2,
            trim_dir,
            sample_id,
            mode,
            adapter_r1,
            adapter_r2
        )

        trimmed_samples.append({

            "sample": sample_id,

            "mode": mode,

            "r1": result["r1"],

            "r2": result["r2"]
        })

    return templates.TemplateResponse(
        request=request,
        name="trimming_done.html",
        context={

            "project_id": project_id,

            "trimmed_samples": trimmed_samples,

            "alignment_ready": True
        }
    )


@app.post("/run_alignment")
async def run_alignment(

    request: Request,

    project_id: str = Form(...)
):

    project_dir = os.path.join(
        BASE_STORAGE,
        project_id
    )

    samples_dir = os.path.join(
        project_dir,
        "samples"
    )

    for s in sorted(
        os.listdir(samples_dir)
    ):

        sample_dir = os.path.join(
            samples_dir,
            s
        )

        trim_dir = os.path.join(
            sample_dir,
            "trimming"
        )

        raw_dir = os.path.join(
            sample_dir,
            "raw"
        )

        align_dir = os.path.join(
            sample_dir,
            "alignment"
        )

        os.makedirs(
            align_dir,
            exist_ok=True
        )

        r1 = None
        r2 = None

        if os.path.exists(trim_dir):

            trim_fastq = sorted([

                f for f in os.listdir(trim_dir)

                if f.endswith(".fastq.gz")
            ])

            if len(trim_fastq) >= 1:

                r1 = os.path.join(
                    trim_dir,
                    trim_fastq[0]
                )

            if len(trim_fastq) >= 2:

                r2 = os.path.join(
                    trim_dir,
                    trim_fastq[1]
                )

        else:

            raw_fastq = sorted([

                f for f in os.listdir(raw_dir)

                if f.endswith(".fastq.gz")
            ])

            if len(raw_fastq) >= 1:

                r1 = os.path.join(
                    raw_dir,
                    raw_fastq[0]
                )

            if len(raw_fastq) >= 2:

                r2 = os.path.join(
                    raw_dir,
                    raw_fastq[1]
                )

        print(
            f"\nRunning STAR for sample: {s}"
        )

        run_star(
            sample_dir,
            r1,
            r2,
            align_dir,
            paired=(r2 is not None)
        )

    return templates.TemplateResponse(
        request=request,
        name="alignment_done.html",
        context={
            "project_id": project_id
        }
    )


@app.post("/run_counts")
async def run_counts(

    request: Request,

    project_id: str = Form(...)
):

    project_dir = os.path.join(
        BASE_STORAGE,
        project_id
    )

    samples_dir = os.path.join(
        project_dir,
        "samples"
    )

    merged_counts_dir = os.path.join(
        project_dir,
        "merged_counts"
    )

    os.makedirs(
        merged_counts_dir,
        exist_ok=True
    )

    bam_files = []

    sample_names = []

    for s in sorted(
        os.listdir(samples_dir)
    ):

        bam = os.path.join(
            samples_dir,
            s,
            "alignment",
            "Aligned.sortedByCoord.out.bam"
        )

        if os.path.exists(bam):

            bam_files.append(
                bam
            )

            sample_names.append(
                s
            )

    if len(bam_files) == 0:

        return HTMLResponse(
            content="No BAM files found",
            status_code=400
        )

    merged_count_file = os.path.join(
        merged_counts_dir,
        "all_samples_counts.txt"
    )

    print("\nRunning featureCounts...")

    run_featurecounts(
        bam_files,
        sample_names,
        merged_count_file
    )

    differential_dir = os.path.join(
        project_dir,
        "differential"
    )

    os.makedirs(
        differential_dir,
        exist_ok=True
    )

    metadata_file = os.path.join(
        project_dir,
        "metadata.csv"
    )

    # ---------------------------------------------------------
    # DESEQ2 METADATA VALIDATION
    # ---------------------------------------------------------

    print("\nChecking DESeq2 metadata...")

    if not os.path.exists(metadata_file):

        return HTMLResponse(
            content=(
                "Error: metadata.csv was not found "
                "for this project."
            ),
            status_code=400
        )

    try:

        metadata = pd.read_csv(
            metadata_file
        )

    except Exception as e:

        return HTMLResponse(
            content=(
                "Error: could not read metadata.csv. "
                f"{e}"
            ),
            status_code=400
        )

    if "condition" not in metadata.columns:

        return HTMLResponse(
            content=(
                "Error: metadata.csv is missing "
                "the 'condition' column."
            ),
            status_code=400
        )

    conditions = (
        metadata["condition"]
        .dropna()
        .astype(str)
        .str.strip()
    )

    conditions = conditions[
        conditions != ""
    ]

    if conditions.nunique() < 2:

        return HTMLResponse(
            content=(
                "DESeq2 requires at least two "
                "experimental conditions. "
                "Please check the sample metadata."
            ),
            status_code=400
        )

    print(
        "\nConditions detected:",
        ", ".join(
            sorted(
                conditions.unique()
            )
        )
    )

    # ---------------------------------------------------------
    # RUN DESEQ2
    # ---------------------------------------------------------

    print("\nRunning DESeq2...")

    deseq_out, norm_out = run_deseq2(
        merged_count_file,
        metadata_file,
        differential_dir
    )

    # ---------------------------------------------------------
    # GENERATE HEATMAP
    # ---------------------------------------------------------

    heatmap_file = os.path.join(
        differential_dir,
        "heatmap.png"
    )

    print("\nGenerating heatmap...")

    generate_heatmap(
        norm_out,
        heatmap_file
    )

    # ---------------------------------------------------------
    # GEXMENG INTERPRETATION
    # ---------------------------------------------------------

    print("\nGenerating GEXMENG interpretation...")

    interpretation = gexmeng_deseq(
        deseq_out
    )

    # ---------------------------------------------------------
    # WEB PATHS
    # ---------------------------------------------------------

    heatmap_web_path = (
        f"/storage/projects/"
        f"{project_id}/"
        f"differential/heatmap.png"
    )

    deseq_web_path = (
        f"/storage/projects/"
        f"{project_id}/"
        f"differential/deseq_results.csv"
    )

    normalized_web_path = (
        f"/storage/projects/"
        f"{project_id}/"
        f"differential/normalized_counts.csv"
    )

    volcano_web_path = (
        f"/storage/projects/"
        f"{project_id}/"
        f"differential/volcano.png"
    )

    pca_web_path = (
        f"/storage/projects/"
        f"{project_id}/"
        f"differential/pca.png"
    )

    return templates.TemplateResponse(
        request=request,
        name="counts_done.html",
        context={

            "project_id": project_id,

            "count_file": deseq_web_path,

            "normalized_file": normalized_web_path,

            "heatmap": heatmap_web_path,

            "volcano": volcano_web_path,

            "pca": pca_web_path,

            "interpretation": interpretation
        }
    )
