"""Glue: run the MSA for every family (with a disk cache) and correlate with centrality."""
import hashlib
import json
import time

import pandas as pd
from scipy.stats import spearmanr

from src.assignment1.config import CENTRALITIES, PROCESSED_DIR
from src.assignment1.msa import build_msa, conservation_score, sp_score

CACHE_VERSION = "centre-star-blosum62-gap4-v1"
CACHE_FILE = PROCESSED_DIR / "msa_cache.json"


def _key(seqs):
    return hashlib.sha1((CACHE_VERSION + "|" + "|".join(seqs)).encode()).hexdigest()


def _load_cache():
    try:
        return json.loads(CACHE_FILE.read_text())
    except (FileNotFoundError, json.JSONDecodeError):
        return {}


def run_families(dataset, progress=None):
    """Align + score each of the 21 families.  Returns (summary_df, {protein: msa dict})."""
    say = progress or (lambda f, m: None)
    cache, dirty = _load_cache(), False
    rows, msas = [], {}
    proteins = dataset["proteins"]
    for n, gene in enumerate(proteins):
        fam = dataset["families"][gene]
        species = list(fam)
        seqs = [fam[s]["sequence"] for s in species]
        key = _key(seqs)
        say(n / len(proteins), f"Aligning {gene} ({len(seqs)} sequences)")
        hit = key in cache
        if not hit:
            t = time.perf_counter()
            aln = build_msa(seqs)
            cache[key] = {"alignment": aln, "seconds": time.perf_counter() - t}
            dirty = True
        aln = cache[key]["alignment"]
        msas[gene] = {"species": species, "accessions": [fam[s]["accession"] for s in species],
                      "alignment": aln}
        rows.append({
            "Protein": gene, "Sequences": len(seqs), "Alignment length": len(aln[0]),
            "Conservation": conservation_score(aln), "SP score": sp_score(aln),
            "Align time (s)": cache[key]["seconds"], "From cache": hit,
        })
    if dirty:
        PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
        CACHE_FILE.write_text(json.dumps(cache))
    df = pd.DataFrame(rows).set_index("Protein")
    df.to_csv(PROCESSED_DIR / f"{dataset['seed']}_conservation.csv")
    say(1.0, "Alignments ready")
    return df, msas


def correlations(conservation, centralities):
    """Spearman rho / p for conservation vs each centrality."""
    joined = centralities.join(conservation["Conservation"])
    out = []
    for c in CENTRALITIES:
        rho, p = spearmanr(joined[c], joined["Conservation"])
        out.append({"Centrality": c, "Spearman ρ": rho, "p-value": p, "n": len(joined)})
    return pd.DataFrame(out).set_index("Centrality")
