"""Project-wide constants."""
from pathlib import Path

STUDENT_NAME = "YOUR NAME HERE"          # <- change me
MATRIC_NO = ""                            # <- optional, e.g. "A23CS0012"
ENTREZ_EMAIL = "your.email@example.com"   # <- Lab 1: hard-fixed e-mail for NCBI Entrez

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"
PROCESSED_DIR = ROOT / "data" / "processed"
