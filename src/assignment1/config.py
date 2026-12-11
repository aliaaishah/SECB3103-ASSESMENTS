"""Assignment 1 constants (seed table, species, cut-offs)."""
from src.config import RAW_DIR, PROCESSED_DIR  # noqa: F401

SEEDS = {0: "CDK2", 1: "PCNA", 2: "KRAS", 3: "MAPK1", 4: "CASP3",
         5: "SOD1", 6: "RAC1", 7: "RAD51", 8: "BCL2", 9: "GSK3B"}
DEFAULT_SEED = "KRAS"                      # matric number ends with 2

# short name -> (NCBI taxon id, scientific name)
SPECIES = {
    "human": (9606, "Homo sapiens"),
    "mouse": (10090, "Mus musculus"),
    "rat": (10116, "Rattus norvegicus"),
    "bovine": (9913, "Bos taurus"),
    "chicken": (9031, "Gallus gallus"),
    "xenopus": (8355, "Xenopus laevis"),
    "zebrafish": (7955, "Danio rerio"),
    "fly": (7227, "Drosophila melanogaster"),
}
TAXON_TO_SPECIES = {tx: k for k, (tx, _) in SPECIES.items()}

STRING_SPECIES = 9606
STRING_CUTOFF = 0.7            # combined score
N_PARTNERS = 20
MIN_SPECIES = 3
MAX_HUMAN_LEN = 1000
GAP_COLUMN_LIMIT = 0.5

CENTRALITIES = ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"]
