from pathlib import Path
import os

# GexMeng project root
BASE_DIR = Path(__file__).resolve().parent.parent

# Main directories
STORAGE_DIR = BASE_DIR / "storage"
PROJECTS_DIR = STORAGE_DIR / "projects"
REFERENCES_DIR = BASE_DIR / "references"
SCRIPTS_DIR = BASE_DIR / "scripts"

# Reference files
GTF_FILE = REFERENCES_DIR / "gencode.v45.annotation.gtf"
STAR_INDEX_DIR = REFERENCES_DIR / "star_index"

# External tools
FASTQC = os.environ.get("GEXMENG_FASTQC", "fastqc")
FASTP = os.environ.get("GEXMENG_FASTP", "fastp")
STAR = os.environ.get("GEXMENG_STAR", "STAR")
FEATURECOUNTS = os.environ.get("GEXMENG_FEATURECOUNTS", "featureCounts")
RSCRIPT = os.environ.get("GEXMENG_RSCRIPT", "Rscript")
