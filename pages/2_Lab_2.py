"""Lab 2 — Pairwise sequence alignment (global / local), implemented from scratch."""
import pandas as pd
import streamlit as st

from src import ui
from src.lab2.pairwise import align, clean_sequence
from src.lab2.render import alignment_html, matrix_figure

ui.inject_css()
ui.hero("Lab 2 · Pairwise alignment", "Needleman-Wunsch (global) and Smith-Waterman (local) written without any "
        "alignment library. Change the scoring, then follow the trace-back through the matrix.", "Lab 2")

EXAMPLES = {
    "DNA · GATTACA": ("GATTACA", "GCATGCU"),
    "Protein · motif": ("HEAGAWGHEE", "PAWHEAE"),
    "Local · embedded": ("TGTTACGG", "GGTTGACTA"),
}
for k, v in (("seq1", "GATTACA"), ("seq2", "GCATGCU")):
    st.session_state.setdefault(k, v)

with st.sidebar:
    st.markdown("#### ⚙️ Alignment settings")
    mode = st.radio("Method", ["Global", "Local"], horizontal=True,
                    help="Global = Needleman-Wunsch (end-to-end). Local = Smith-Waterman (best matching region).")
    match = st.number_input("Match score", value=1, step=1)
    mismatch = st.number_input("Mismatch score", value=-1, step=1)
    gap = st.number_input("Gap penalty", value=-2, step=1, help="Linear gap: every gap position costs this much.")
    show_path = st.toggle("Highlight trace-back path", value=True)

st.caption("Quick examples")
cols = st.columns(len(EXAMPLES) + 2)
for col, (label, (a, b)) in zip(cols, EXAMPLES.items()):
    if col.button(label, width="stretch"):
        st.session_state.seq1, st.session_state.seq2 = a, b

c1, c2 = st.columns(2)
raw1 = c1.text_area("Sequence 1", key="seq1", height=100, help="Plain text or FASTA")
raw2 = c2.text_area("Sequence 2", key="seq2", height=100, help="Plain text or FASTA")
s1, s2 = clean_sequence(raw1), clean_sequence(raw2)

if not s1 or not s2:
    st.warning("Please enter both sequences.")
    st.stop()
if len(s1) * len(s2) > 4_000_000:
    st.error("These sequences are too long for the interactive matrix (limit ≈ 2000 × 2000).")
    st.stop()

res = align(s1, s2, mode.lower(), match, mismatch, gap)

ui.stats_row([
    ("Alignment score", f"{res.score:g}", f"{mode} · match {match:+d} / mismatch {mismatch:+d} / gap {gap:+d}"),
    ("Identity", f"{res.identity:.0%}", f"{res.matches} of {res.length} columns"),
    ("Mismatches", f"{res.mismatches}", "substitutions"),
    ("Gap positions", f"{res.gaps}", f"alignment length {res.length}"),
])
st.write("")

t1, t2, t3 = st.tabs(["🧬 Alignment", "🗺️ Score matrix & trace-back", "📖 How it works"])
with t1:
    if res.length == 0:
        st.info("No positive-scoring local alignment exists with these scores.")
    else:
        if mode == "Local":
            (i0, j0), (i1, j1) = res.path[0], res.path[-1]
            st.markdown(ui.pill(f"seq 1: {i0 + 1}–{i1}", "ok") + ui.pill(f"seq 2: {j0 + 1}–{j1}", "ok"),
                        unsafe_allow_html=True)
        st.markdown(alignment_html(res), unsafe_allow_html=True)
        st.caption("Green = match · amber = mismatch · pink = gap")
with t2:
    n, m = len(s1), len(s2)
    if (n + 1) * (m + 1) > 1600:
        st.caption("Large matrix: cell values are shown on hover instead of inside each cell.")
    st.plotly_chart(matrix_figure(res, show_path), width="stretch")
    if n <= 40 and m <= 40:
        with st.expander("Matrix as a table (trace-back cells highlighted)"):
            df = pd.DataFrame(res.matrix, index=["–"] + [f"{c}{i + 1}" for i, c in enumerate(s1)],
                              columns=["–"] + [f"{c}{j + 1}" for j, c in enumerate(s2)])
            cells = set(res.path)
            style = pd.DataFrame([["background-color:#be185d;color:white;font-weight:700" if (i, j) in cells and show_path
                                   else "" for j in range(m + 1)] for i in range(n + 1)], index=df.index, columns=df.columns)
            st.dataframe(df.style.apply(lambda _: style, axis=None), width="stretch")
with t3:
    st.markdown(f"""
**1 · Fill.** Each cell takes the best of three moves: *diagonal* (previous cell + match/mismatch), *up* and *left*
(previous cell + gap).
{"Global: the first row/column hold `i × gap` and the answer is the bottom-right cell." if mode == "Global" else
 "Local: any score below 0 is reset to 0 and the answer is the highest cell in the matrix."}

**2 · Trace back.** Start at {"the bottom-right cell" if mode == "Global" else "the highest cell"} and walk back to
the cell the score came from (diagonal first, then up, then left){"." if mode == "Global" else ", stopping at a 0."}
Diagonal = aligned pair, up = gap in sequence 2, left = gap in sequence 1. When several moves tie, this app prefers
diagonal, so only one of the equally good alignments is shown.

**Cost.** O(n·m) time and memory.
""")

