"""Lab 1 — Retrieval and basic analysis of a protein sequence."""
import plotly.graph_objects as go
import streamlit as st

from src import ui
from src.config import STUDENT_NAME
from src.lab1.protein import get_basic_analysis, retrieve_data

ui.inject_css()
ui.hero(f"Lab 1 · Protein analyzer", "Enter a UniProt ID. The record is fetched from NCBI Entrez and "
        "analysed: length, composition, molecular weight and isoelectric point.", f"Lab 1 · {STUDENT_NAME}")

GROUPS = {"Hydrophobic": "AVILMFWC", "Polar": "STNQYGP", "Positive": "KRH", "Negative": "DE"}
GROUP_COLOR = {"Hydrophobic": "#fbbf24", "Polar": "#60a5fa", "Positive": "#f472b6", "Negative": "#8b5cf6"}
EXAMPLES = {"p53 · P04637": "P04637", "KRAS · P01116": "P01116", "Hemoglobin α · P69905": "P69905"}

if "lab1_id" not in st.session_state:
    st.session_state.lab1_id = "P04637"

st.caption("Quick examples")
cols = st.columns(len(EXAMPLES) + 2)
for col, (label, pid) in zip(cols, EXAMPLES.items()):
    if col.button(label, width="stretch"):
        st.session_state.lab1_id = pid

c1, c2 = st.columns([4, 1], vertical_alignment="bottom")
protein_id = c1.text_input("Enter Uniprot ID", key="lab1_id")
retrieve = c2.button("Retrieve", type="primary", width="stretch")

if retrieve:
    if protein_id.strip() == "":
        st.warning("Please enter Uniprot ID")
    else:
        try:
            with st.spinner("Contacting NCBI Entrez…"):
                record = retrieve_data(protein_id.strip())
                analysis = get_basic_analysis(record.seq)
            st.session_state.lab1_result = (record, analysis)
        except Exception as e:  # network error, bad id, empty reply …
            st.session_state.pop("lab1_result", None)
            st.error(f"Could not retrieve '{protein_id}'. Check the ID and your connection.\n\n{e}")

if "lab1_result" in st.session_state:
    record, a = st.session_state.lab1_result
    st.markdown(ui.pill(record.id, "ok") + ui.pill(f"{a['length']} aa"), unsafe_allow_html=True)
    st.write(record.description)

    ui.stats_row([
        ("Sequence length", f"{a['length']}", "amino acids"),
        ("Molecular weight", f"{a['molecular_weight'] / 1000:.2f} kDa", f"{a['molecular_weight']:,.1f} Da"),
        ("Isoelectric point", f"{a['isoelectric_point']:.2f}", "pH of zero net charge"),
        ("Distinct residues", f"{sum(v > 0 for v in a['composition'].values())}", "of 20"),
    ])
    st.write("")

    tab1, tab2, tab3 = st.tabs(["📊 Composition", "🔤 Sequence", "📋 Record"])
    with tab1:
        comp = a["composition"]
        group_of = {aa: g for g, aas in GROUPS.items() for aa in aas}
        order = sorted(comp, key=lambda k: -comp[k])
        fig = go.Figure()
        for g, color in GROUP_COLOR.items():
            xs = [aa for aa in order if group_of.get(aa) == g]
            fig.add_bar(x=xs, y=[comp[x] for x in xs], name=g, marker_color=color,
                        hovertemplate="%{x}: %{y} (%{customdata:.1f}%)<extra>" + g + "</extra>",
                        customdata=[100 * comp[x] / a["length"] for x in xs])
        fig.update_layout(barmode="stack", xaxis=dict(categoryorder="array", categoryarray=order),
                          yaxis_title="count", title="Amino-acid composition (grouped by chemistry)",
                          legend=dict(orientation="h", y=1.12))
        st.plotly_chart(ui.style_fig(fig, 380), width="stretch")
        st.dataframe({"Residue": order, "Count": [comp[k] for k in order],
                      "Percent": [round(100 * comp[k] / a["length"], 2) for k in order]},
                     hide_index=True, width="stretch", height=250)
    with tab2:
        s = str(record.seq)
        lines = [f"{i + 1:>5}  " + " ".join(s[j:j + 10] for j in range(i, min(i + 60, len(s)), 10))
                 for i in range(0, len(s), 60)]
        st.markdown('<pre class="seq">' + "\n".join(lines) + "</pre>", unsafe_allow_html=True)
        st.download_button("⬇ Download FASTA", f">{record.description}\n{s}\n", f"{record.id}.fasta")
    with tab3:
        st.code(f"ID: {record.id}\nName: {record.name}\nDescription: {record.description}", language="text")
