"""Assignment 1 — Are well-connected proteins well conserved?"""


import pandas as pd
import streamlit as st

from src import ui
from src.assignment1 import plots
from src.assignment1.config import CENTRALITIES, DEFAULT_SEED
from src.assignment1.network import generate_network, get_centralities
from src.assignment1.pipeline import correlations, run_families
from src.assignment1.retrieval import fetch_all, load_dataset

ui.inject_css()
ui.hero("Are well-connected proteins well conserved?",
        "STRING interactions → 21 protein families from UniProt → my own multiple alignment → conservation "
        "versus five network centralities.", "Assignment 1")

# ------------------------------------------------------------------ seed ---
seed = DEFAULT_SEED            
dataset = load_dataset(seed)

with st.container(border=True):
    c1, c2 = st.columns([1, 1], vertical_alignment="bottom")
    c1.markdown(ui.stat("Seed protein", seed, "matric number ends with 2"), unsafe_allow_html=True)
    go_fetch = c2.button("⬇ Retrieve data" if dataset is None else "🔄 Re-retrieve data", width="stretch")

if go_fetch:
    bar = st.progress(0.0, text="Starting…")
    try:
        fetch_all(seed, lambda f, msg: bar.progress(min(f, 1.0), text=msg))
        bar.empty()
        st.rerun()
    except Exception as e:
        bar.empty()
        st.error(f"Retrieval failed: {e}")
        st.stop()

if dataset is None:
    st.info(f"No saved data for **{seed}** yet. Click **Retrieve data** once (internet needed). "
            "Responses are saved with the retrieval date in `data/raw/`, so afterwards the app works offline.")
    st.stop()

# ------------------------------------------------------------- computation ---
proteins = dataset["proteins"]
G = generate_network(dataset["network"], nodes=proteins)
cent = get_centralities(G)

if "msa" not in st.session_state or st.session_state.get("msa_seed") != (seed, dataset["retrieved"]):
    bar = st.progress(0.0, text="Aligning…")
    summary, msas = run_families(dataset, lambda f, msg: bar.progress(min(f, 1.0), text=msg))
    bar.empty()
    st.session_state.msa, st.session_state.msa_summary = msas, summary
    st.session_state.msa_seed = (seed, dataset["retrieved"])
msas, summary = st.session_state.msa, st.session_state.msa_summary
joined = cent.join(summary["Conservation"])
corr = correlations(summary, cent)

ui.steps([
    ("1 · Seed", seed, True),
    ("2 · Data", f"{len(proteins)} proteins · {dataset['retrieved']}", True),
    ("3 · Align", f"{len(msas)} families", True),
    ("4 · Network", f"{G.number_of_nodes()} nodes · {G.number_of_edges()} edges", True),
    ("5 · Analyse", "Spearman ρ", True),
])

tab_ppi, tab_cent, tab_cons, tab_ana, tab_pipe = st.tabs(
    ["📡 PPI data", "🕸️ Centrality", "🧬 Conservation", "🔬 Analysis", "⚙️ Pipeline"])

# ---------------------------------------------------------------- PPI data ---
with tab_ppi:
    ui.stats_row([("Nodes", G.number_of_nodes(), "proteins"), ("Edges", G.number_of_edges(), "score ≥ 0.70"),
                  ("Density", f"{2 * G.number_of_edges() / (G.number_of_nodes() * (G.number_of_nodes() - 1)):.2f}",
                   "edges / possible"), ("Retrieved", dataset["retrieved"], "STRING + UniProt")])
    st.write("")
    left, right = st.columns([1, 1.25])
    with left:
        st.markdown("##### Interaction table")
        cols = [c for c in ["preferredName_A", "preferredName_B", "score", "escore", "dscore", "tscore", "ascore"]
                if c in dataset["network"].columns]
        st.dataframe(dataset["network"][cols].sort_values("score", ascending=False), hide_index=True, height=520,
                     width="stretch",
                     column_config={"score": st.column_config.ProgressColumn("score", min_value=0, max_value=1, format="%.3f")})
    with right:
        st.markdown("##### Network")
        size_by = st.selectbox("Node size shows", CENTRALITIES, index=0)
        st.plotly_chart(plots.network_figure(G, cent[size_by].to_dict(), summary["Conservation"].to_dict(), seed),
                        width="stretch")
        st.caption("Colour = conservation · pink ring = seed · drag to explore")

# --------------------------------------------------------------- centrality ---
with tab_cent:
    view = st.radio("View", ["Table", "Heatmap", "Ranked bars"], horizontal=True)
    if view == "Table":
        st.dataframe(cent.sort_values("PageRank", ascending=False), width="stretch", height=620,
                     column_config={c: st.column_config.ProgressColumn(c, min_value=0, max_value=float(cent[c].max()),
                                                                         format="%.3f") for c in CENTRALITIES})
    elif view == "Heatmap":
        st.plotly_chart(plots.centrality_heatmap(cent), width="stretch")
    else:
        import plotly.graph_objects as go
        which = st.selectbox("Measure", CENTRALITIES)
        d = cent[which].sort_values()
        fig = go.Figure(go.Bar(x=d.values, y=d.index, orientation="h",
                               marker_color=[ui.PINK if p == seed else ui.ACCENT for p in d.index]))
        st.plotly_chart(ui.style_fig(fig, 620), width="stretch")
    with st.expander("What do the five measures mean?"):
        st.markdown("""
- **Degree** – number of partners (normalised); a hub.
- **Betweenness** – share of shortest paths that pass through the protein; a connector.
- **Closeness** – inverse of the mean distance to every other protein; can reach the network quickly.
- **Eigenvector** – high when neighbours are themselves well connected.
- **PageRank** – importance from own links *and* the importance of the neighbours that link to it.
""")

# ------------------------------------------------------------ conservation ---
with tab_cons:
    pick = st.selectbox("Protein", proteins, index=0)
    from src.assignment1.msa import sp_score
    info, row = msas[pick], summary.loc[pick]
    ui.stats_row([("Sequences", int(row["Sequences"]), ", ".join(info["species"][:4]) + ("…" if len(info["species"]) > 4 else "")),
                  ("Alignment length", int(row["Alignment length"]), "columns"),
                  ("Conservation", f"{row['Conservation']:.2f}", "mean bits (max 4.32)"),
                  ("SP score", f"{int(row['SP score']):,}", "+2 / −1 / −2")])
    st.write("")
    labels = [f"{s}" for s in info["species"]]
    st.markdown(plots.msa_html(labels, info["accessions"], info["alignment"]), unsafe_allow_html=True)
    st.caption("Residue shade = column conservation (darker = more conserved) · pink – = gap · bars = bits per column")
    st.plotly_chart(plots.conservation_profile(info["alignment"]), width="stretch")
    st.plotly_chart(plots.conservation_bars(summary, seed), width="stretch")

# ---------------------------------------------------------------- analysis ---
with tab_ana:
    which = st.selectbox("Centrality for the scatter plot", CENTRALITIES, index=0)
    l, r = st.columns([1.5, 1])
    l.plotly_chart(plots.scatter_figure(joined, which, seed), width="stretch")
    with r:
        st.dataframe(corr.style.format({"Spearman ρ": "{:+.3f}", "p-value": "{:.3f}"}), width="stretch")
        st.plotly_chart(plots.rho_bars(corr), width="stretch")

        n = len(joined)
    best = corr["Spearman ρ"].abs().idxmax()
    rho, p = corr.loc[best, "Spearman ρ"], corr.loc[best, "p-value"]
    n_sig = int((corr["p-value"] < 0.05).sum())

    if p < 0.05 and rho > 0:
        verdict = "Yes: in this network, well-connected proteins tend to be more conserved."
        why = (" A likely reason is that proteins with many partners must keep many interaction "
               "surfaces intact, so changes to them are removed by purifying selection.")
    elif p < 0.05:
        verdict = "No: well-connected proteins are actually less conserved in this network."
        why = ""
    else:
        verdict = "No clear relationship: connectivity does not predict conservation here."
        why = ""

    answer = (
        f"{verdict} Across {n} proteins in the {seed} network, conservation is most strongly "
        f"associated with {best} centrality (Spearman ρ = {rho:+.2f}, p = {p:.3f}), and "
        f"{n_sig} of 5 centralities are significant at p < 0.05.{why} "
        f"This may not hold in general for two reasons. First, the sample is small and not random: "
        f"every protein is a direct neighbour of {seed}, so the result describes one local "
        f"neighbourhood, not the whole interactome. Second, STRING scores partly reflect how "
        f"heavily a protein has been studied, and a correlation cannot show that connectivity "
        f"causes conservation, because essentiality or evolutionary age could drive both."
    )
    st.markdown("##### Answer to the biologist's question")
    st.success(answer)
    st.caption(f"{len(answer.split())} / 200 words")

# ---------------------------------------------------------------- pipeline ---
with tab_pipe:
    st.markdown("##### Which proteins were chosen?")
    log = pd.DataFrame(dataset["selection_log"], columns=["Partner", "Decision", "Reason"])
    st.dataframe(log, hide_index=True, width="stretch",
                 column_config={"Decision": st.column_config.TextColumn("Decision")})
    st.markdown("##### Computation per family")
    st.dataframe(summary[["Sequences", "Alignment length", "Align time (s)", "From cache"]]
                 .sort_values("Align time (s)", ascending=False), width="stretch")
    st.caption("Alignments are cached in `data/processed/msa_cache.json`, keyed by a hash of the sequences, "
               "so they are never recomputed.")
    st.download_button("⬇ Download results (CSV)", joined.to_csv(), f"{seed}_centrality_conservation.csv")

ui.footer(f"Data: STRING v12 · UniProt · retrieved {dataset['retrieved']}")
