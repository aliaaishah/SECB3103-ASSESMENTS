"""Task 1: retrieve STRING + UniProt data once, save it with its retrieval date, reuse offline."""
import datetime as dt
import json
import time

import pandas as pd
import requests

from src.assignment1.config import (
    MAX_HUMAN_LEN, MIN_SPECIES, N_PARTNERS, RAW_DIR, SPECIES, STRING_CUTOFF,
    STRING_SPECIES, TAXON_TO_SPECIES,
)

STRING_API = "https://string-db.org/api/json/"
UNIPROT_API = "https://rest.uniprot.org/uniprotkb/search"
CALLER = "secb3103_assignment1_app"


# --------------------------------------------------------------------------- #
# STRING
# --------------------------------------------------------------------------- #
def _string_get(endpoint, params):
    params = {**params, "species": STRING_SPECIES, "caller_identity": CALLER}
    r = requests.get(STRING_API + endpoint, params=params, timeout=60)
    r.raise_for_status()
    data = r.json()
    if isinstance(data, dict):                       # STRING reports errors as a dict
        raise RuntimeError(data.get("Error") or data.get("error") or str(data))
    return data


def retrieve_ppi_string(target_protein, cutoff=STRING_CUTOFF, limit=200):
    """Human interaction partners of ``target_protein`` with combined score >= cutoff.

    Highest score first; ties keep the order returned by STRING (stable sort).
    """
    data = _string_get("interaction_partners", {
        "identifiers": target_protein,
        "required_score": int(round(cutoff * 1000)),
        "limit": limit,
    })
    df = pd.DataFrame(data)
    if df.empty:
        return df
    df = df[df["score"] >= cutoff]
    return df.sort_values("score", ascending=False, kind="stable").reset_index(drop=True)


def retrieve_string_network(genes, cutoff=STRING_CUTOFF):
    """All interactions among ``genes`` at the same cut-off (duplicates removed)."""
    data = _string_get("network", {
        "identifiers": "\r".join(genes),          # requests turns \r into %0D
        "required_score": int(round(cutoff * 1000)),
    })
    df = pd.DataFrame(data)
    if df.empty:
        return df
    key = df.apply(lambda r: frozenset((r["preferredName_A"], r["preferredName_B"])), axis=1)
    return df[~key.duplicated()].reset_index(drop=True)


# --------------------------------------------------------------------------- #
# UniProt
# --------------------------------------------------------------------------- #
def fetch_uniprot_tsv(gene):
    """Reviewed entries called ``gene`` in the eight species (one request, TSV text)."""
    organisms = " OR ".join(f"organism_id:{tx}" for tx, _ in SPECIES.values())
    params = {
        "query": f"(gene_exact:{gene}) AND (reviewed:true) AND ({organisms})",
        "fields": "accession,gene_primary,organism_id,organism_name,length,sequence",
        "format": "tsv",
        "size": 500,
    }
    r = requests.get(UNIPROT_API, params=params, timeout=60)
    r.raise_for_status()
    return r.text


def family_from_tsv(gene, tsv_text):
    """{species: record} -- one reviewed entry per species whose gene name equals ``gene``."""
    family = {}
    for line in tsv_text.strip().splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        acc, gname, taxon, organism, length, seq = parts[:6]
        if gname.strip().upper() != gene.upper():
            continue
        sp = TAXON_TO_SPECIES.get(int(taxon))
        if sp and sp not in family:
            family[sp] = {"accession": acc, "gene": gname, "organism": organism,
                          "length": int(length), "sequence": seq}
    return {sp: family[sp] for sp in SPECIES if sp in family}


def qualifies(family):
    """>= 3 species (human among them, as required) and human sequence <= 1000 aa."""
    return (len(family) >= MIN_SPECIES and "human" in family
            and family["human"]["length"] <= MAX_HUMAN_LEN)


# --------------------------------------------------------------------------- #
# Selection (works offline from the saved raw responses)
# --------------------------------------------------------------------------- #
def select_proteins(partners_df, uniprot_raw, seed, n=N_PARTNERS):
    """Walk down the STRING list, keep the first ``n`` partners that pass the filter."""
    chosen, log, seen = [], [], {seed}
    for name in partners_df["preferredName_B"]:
        if name in seen:
            continue
        seen.add(name)
        if name not in uniprot_raw:
            break                                   # retrieval stopped before this one
        fam = family_from_tsv(name, uniprot_raw[name])
        if qualifies(fam):
            chosen.append(name)
            log.append((name, "kept", f"{len(fam)} species"))
        elif not fam:
            log.append((name, "skipped", "no reviewed UniProt entry with this gene name"))
        elif "human" not in fam:
            log.append((name, "skipped", "no human entry"))
        elif fam["human"]["length"] > MAX_HUMAN_LEN:
            log.append((name, "skipped", f"human sequence {fam['human']['length']} aa > {MAX_HUMAN_LEN}"))
        else:
            log.append((name, "skipped", f"only {len(fam)} species"))
        if len(chosen) == n:
            break
    return chosen, log


# --------------------------------------------------------------------------- #
# Saving / loading
# --------------------------------------------------------------------------- #
def _path(seed, kind):
    return RAW_DIR / f"{seed}_{kind}.json"


def _save(seed, kind, data, date):
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    _path(seed, kind).write_text(json.dumps({"retrieved": date, "seed": seed, "data": data}, indent=1))


def raw_exists(seed):
    return all(_path(seed, k).exists() for k in ("string_partners", "uniprot", "string_network"))


def fetch_all(seed, progress=None):
    """Download everything for ``seed`` and save it under data/raw with today's date."""
    say = progress or (lambda frac, msg: None)
    today = dt.date.today().isoformat()

    say(0.02, f"STRING: partners of {seed} (score ≥ {STRING_CUTOFF})")
    partners = retrieve_ppi_string(seed)
    if partners.empty:
        raise RuntimeError(f"STRING returned no partners for {seed}")
    time.sleep(1)

    uniprot_raw = {seed: fetch_uniprot_tsv(seed)}
    chosen, seen = [], {seed}
    for name in partners["preferredName_B"]:
        if name in seen:
            continue
        seen.add(name)
        say(0.05 + 0.75 * len(chosen) / N_PARTNERS, f"UniProt: checking {name}  ({len(chosen)}/{N_PARTNERS} kept)")
        uniprot_raw[name] = fetch_uniprot_tsv(name)
        if qualifies(family_from_tsv(name, uniprot_raw[name])):
            chosen.append(name)
        if len(chosen) == N_PARTNERS:
            break
        time.sleep(0.2)
    if len(chosen) < N_PARTNERS:
        say(0.8, f"Only {len(chosen)} partners passed the filter")

    say(0.85, "STRING: interactions among the selected proteins")
    time.sleep(1)
    network = retrieve_string_network([seed] + chosen)

    _save(seed, "string_partners", partners.to_dict("records"), today)
    _save(seed, "uniprot", uniprot_raw, today)
    _save(seed, "string_network", network.to_dict("records"), today)
    say(1.0, "Saved to data/raw")
    return today


def load_dataset(seed):
    """Rebuild the full dataset offline from the saved raw responses (None if missing)."""
    if not raw_exists(seed):
        return None
    load = lambda k: json.loads(_path(seed, k).read_text())
    partners_j, uni_j, net_j = load("string_partners"), load("uniprot"), load("string_network")
    partners = pd.DataFrame(partners_j["data"])
    network = pd.DataFrame(net_j["data"])
    chosen, log = select_proteins(partners, uni_j["data"], seed)
    proteins = [seed] + chosen
    families = {g: family_from_tsv(g, uni_j["data"][g]) for g in proteins}
    return {
        "seed": seed, "retrieved": partners_j["retrieved"],
        "partners": partners, "network": network,
        "proteins": proteins, "families": families, "selection_log": log,
    }
