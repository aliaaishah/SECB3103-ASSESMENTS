"""Lab 3: sequence matching."""
import time

import pandas as pd
import requests
import streamlit as st

from src import ui


EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def fetch_genome(accession):
    """Return (description, sequence) for an NCBI nuccore accession."""
    accession = accession.strip()
    if not accession:
        raise ValueError("Please enter an accession.")
    r = requests.get(EFETCH, params={"db": "nuccore", "id": accession, "rettype": "fasta",
                                     "retmode": "text"}, timeout=60)
    lines = r.text.strip().splitlines()
    if r.status_code in (400, 404) or (r.ok and (not lines or not lines[0].startswith(">"))):
        raise ValueError(f"NCBI has no nucleotide record for '{accession}'. Check the accession.")
    r.raise_for_status()
    seq = []
    for line in lines[1:]:
        if line.startswith(">"):          
            break
        seq.append(line.strip())
    seq = "".join(seq).upper()
    if not seq:
        raise ValueError(f"The record for '{accession}' has no sequence.")
    return lines[0][1:], seq


def gc_content(seq):
    return 100 * (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0


def revcomp(seq):
    """Reverse the sequence, then swap A<->T and C<->G."""
    return seq[::-1].translate(COMPLEMENT)


def naive(p, t):
    """Offsets of p in t: try every alignment, compare left to right."""
    m, offsets = len(p), []
    if m == 0:
        return offsets
    for s in range(len(t) - m + 1):
        j = 0
        while j < m and t[s + j] == p[j]:
            j += 1
        if j == m:
            offsets.append(s)
    return offsets


def boyer_moore(p, t):
    """Offsets of p in t: compare right to left, shift by the bad character rule."""
    m, offsets = len(p), []
    if m == 0:
        return offsets
    # table[j][c] = rightmost position of c in p[:j]
    table, last = [], {}
    for j, c in enumerate(p):
        table.append(dict(last))
        last[c] = j
    s, end = 0, len(t) - m
    while s <= end:
        j = m - 1
        while j >= 0 and t[s + j] == p[j]:
            j -= 1
        if j < 0:
            offsets.append(s)
            s += 1
        else:
            s += j - table[j].get(t[s + j], -1)
    return offsets


ALGORITHMS = {"Naive": naive, "Boyer–Moore": boyer_moore}


def parse_fastq(text):
    """List of (name, bases) from FASTQ text (four lines per read)."""
    lines = [l.strip() for l in text.strip().splitlines()]
    if not lines or len(lines) % 4:
        raise ValueError("Not a FASTQ file: each read must take four lines.")
    reads = []
    for i in range(0, len(lines), 4):
        head, bases, sep = lines[i:i + 3]
        if not head.startswith("@") or not sep.startswith("+") or not bases:
            raise ValueError(f"Not a FASTQ file: problem near line {i + 1}.")
        reads.append((head[1:].split()[0] if head[1:].split() else f"read{i // 4 + 1}", bases.upper()))
    return reads


def match_reads(reads, genome, algorithm, progress=None):
    """Match each read and its reverse complement. Returns (rows, seconds)."""
    find = ALGORITHMS[algorithm]
    rows, seconds = [], 0.0
    for i, (name, read) in enumerate(reads):
        rc = revcomp(read)
        start = time.perf_counter()
        fwd, rev = find(read, genome), find(rc, genome)
        seconds += time.perf_counter() - start
        strand = "both" if fwd and rev else "forward" if fwd else "reverse" if rev else "none"
        rows.append({"name": name, "read": read, "forward": fwd, "reverse": rev, "strand": strand})
        if progress:
            progress((i + 1) / len(reads))
    return rows, seconds


# ---------------- page ----------------
SAMPLES = {"Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
           "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1"}

ui.inject_css()
ui.hero("Lab 3 · Sequence matching", "Retrieve a genome, match reads to it on both strands with the naive "
        "algorithm or Boyer–Moore, and summarise the result.", "Lab 3")

tab_genome, tab_match, tab_report = st.tabs(["🧬 Genome", "🔎 Matching", "📋 Report"])

with tab_genome:
    choice = st.radio("Genome", [*SAMPLES, "Another NCBI accession"])
    accession = SAMPLES.get(choice) or st.text_input("NCBI accession", placeholder="e.g. NC_001416.1")
    if st.button("Download genome", type="primary"):
        st.session_state.pop("lab3_genome", None)
        st.session_state.pop("lab3_results", None)
        try:
            with st.spinner("Contacting NCBI…"):
                description, seq = fetch_genome(accession)
            st.session_state.lab3_genome = {"accession": accession.strip(), "description": description, "seq": seq}
        except ValueError as e:
            st.error(str(e))
        except Exception as e:
            st.error(f"Could not reach NCBI. Check your connection and try again. ({e})")
    genome = st.session_state.get("lab3_genome")
    if genome:
        st.success(genome["description"])
        ui.stats_row([("Accession", genome["accession"], "NCBI nuccore"),
                      ("Length", f"{len(genome['seq']):,}", "bases"),
                      ("GC content", f"{gc_content(genome['seq']):.2f}%", "G + C")])

genome = st.session_state.get("lab3_genome")

with tab_match:
    if not genome:
        st.info("Download a genome in the Genome tab first.")
    upload = st.file_uploader("Reads file (FASTQ)", type=["fastq", "fq"])
    reads = []
    if upload:
        try:
            reads = parse_fastq(upload.getvalue().decode("utf-8"))
        except (ValueError, UnicodeDecodeError) as e:
            st.error(str(e))
    if reads and genome:
        c1, c2 = st.columns(2)
        n = c1.number_input(f"Reads to match (of {len(reads):,})", 1, len(reads), min(100, len(reads)))
        pick = c2.radio("Algorithm", [*ALGORITHMS, "Both"], index=2, horizontal=True)
        if n * len(genome["seq"]) > 20_000_000:
            st.warning("This is a large job in pure Python and may take several minutes.")
        if st.button("Match reads", type="primary"):
            results = {}
            for name in (ALGORITHMS if pick == "Both" else [pick]):
                bar = st.progress(0.0, text=f"Running {name}…")
                results[name] = match_reads(reads[:n], genome["seq"], name,
                                            lambda f: bar.progress(f, text=f"Running {name}…"))
                bar.empty()
            st.session_state.lab3_results = results

    results = st.session_state.get("lab3_results")
    if results and genome:
        for col, (name, (rows, seconds)) in zip(st.columns(len(results)), results.items()):
            col.markdown(f"##### {name}")
            col.metric("Execution time", f"{seconds:.3f} s")
            col.dataframe(pd.DataFrame([{
                "Read": r["name"], "Match": r["strand"] != "none",
                "Times": len(r["forward"]) + len(r["reverse"]), "Strand": r["strand"],
                "Offsets": "; ".join(map(str, sorted(r["forward"] + r["reverse"])))} for r in rows]),
                hide_index=True, width="stretch")

        st.markdown("##### View one read on the genome")
        rows = next(iter(results.values()))[0]
        i = st.selectbox("Read", range(len(rows)), format_func=lambda i: f"{rows[i]['name']} ({rows[i]['strand']})")
        row = rows[i]
        hits = [(o, "forward") for o in row["forward"]] + [(o, "reverse") for o in row["reverse"]]
        if not hits:
            st.info("This read does not match the genome on either strand.")
        else:
            offset, strand = st.selectbox("Match", hits, format_func=lambda h: f"offset {h[0]} ({h[1]} strand)")
            shown = row["read"] if strand == "forward" else revcomp(row["read"])
            seq, flank = genome["seq"], 10
            start = max(0, offset - flank)
            top = seq[start:offset + len(shown) + flank]
            pad = " " * (offset - start)
            bars, under = pad + "|" * len(shown), pad + shown
            blocks = [f"genome {start + k:>8}  {top[k:k + 60]}\n{'':17}{bars[k:k + 60]}\n"
                      f"read{'':13}{under[k:k + 60]}" for k in range(0, len(top), 60)]
            st.code("\n\n".join(blocks), language=None)
            if strand == "reverse":
                st.caption("Reverse strand: the line shown is the reverse complement of the read. Offsets start at 0.")
            else:
                st.caption("Forward strand: the read as it is in the file. Offsets start at 0.")

with tab_report:
    results = st.session_state.get("lab3_results")
    if not (genome and results):
        st.info("Run a match in the Matching tab to see the report.")
    else:
        rows = next(iter(results.values()))[0]
        total = len(rows)
        forward = sum(bool(r["forward"]) for r in rows)
        reverse = sum(r["strand"] == "reverse" for r in rows)
        unmatched = sum(r["strand"] == "none" for r in rows)
        st.markdown(f"**Genome:** {genome['description']}  \n**Number of reads:** {total:,}  \n"
                    f"**Algorithm:** {' and '.join(results)}")
        share = lambda k: f"{100 * k / total:.1f}% of reads"
        ui.stats_row([("Match", total - unmatched, share(total - unmatched)),
                      ("Do not match", unmatched, share(unmatched)),
                      ("Forward strand", forward, share(forward)),
                      ("Reverse complement only", reverse, share(reverse))])
        st.write("")
        ui.stats_row([(f"{name} time", f"{sec:.3f} s", "matching both strands")
                      for name, (_, sec) in results.items()])
        if len(results) == 2:
            a, b = (v[0] for v in results.values())
            if all(x["forward"] == y["forward"] and x["reverse"] == y["reverse"] for x, y in zip(a, b)):
                st.success("Both algorithms returned the same offsets.")
            else:
                st.error("The algorithms returned different offsets.")
        table = pd.DataFrame([{
            "name": r["name"], "strand": r["strand"],
            "offsets": "; ".join([f"{o}" for o in sorted(r["forward"] + r["reverse"])])} for r in rows])
        st.dataframe(table, hide_index=True, width="stretch")
        st.download_button("⬇ Download CSV", table.to_csv(index=False), "lab3_matches.csv", "text/csv")
