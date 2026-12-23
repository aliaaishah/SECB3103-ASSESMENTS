"""SECB3103 Bioinformatics Programming — course app (entry point)."""
import streamlit as st

st.set_page_config(page_title="NUR ALIA AISHAH BINTI NAZRI SAKRI · SECB3103", page_icon="🧬", layout="wide")

from src import ui  # noqa: E402
from src.config import MATRIC_NO, STUDENT_NAME  # noqa: E402

ui.inject_css()

lab1 = st.Page("pages/1_Lab_1.py", title="Lab 1", icon="🧪")
lab2 = st.Page("pages/2_Lab_2.py", title="Lab 2", icon="🧬")
lab3 = st.Page("pages/4_Lab_3.py", title="Lab 3", icon="🔎")
asg1 = st.Page("pages/3_Assignment_1.py", title="Assignment 1", icon="🕸️")


def home():
    ui.hero("NUR ALIA AISHAH BINTI NAZRI SAKRI", "A small workbench for biological sequences: retrieve them, align them, "
            "match reads to genomes, and ask whether well-connected proteins are better conserved.",
            "SECB3103 · Bioinformatics II")
    c1, c2, c3, c4 = st.columns(4)
    c1.markdown(ui.card("🧪", "Lab 1 · Protein analyzer", "Fetch a protein by UniProt ID and see its length, "
                        "amino-acid composition, molecular weight and pI."), unsafe_allow_html=True)
    c2.markdown(ui.card("🧬", "Lab 2 · Pairwise alignment", "Needleman-Wunsch and Smith-Waterman written from "
                        "scratch, with an interactive score matrix and trace-back path."), unsafe_allow_html=True)
    c3.markdown(ui.card("🔎", "Lab 3 · Sequence matching", "Match reads to a genome on both strands with the naive "
                        "algorithm and Boyer–Moore."), unsafe_allow_html=True)
    c4.markdown(ui.card("🕸️", "Assignment 1 · Network vs conservation", "STRING + UniProt pipeline, own MSA, five "
                        "centralities and a Spearman test for the KRAS network."), unsafe_allow_html=True)
    st.write("")
    a, b, c, d = st.columns(4)
    a.page_link(lab1, label="Open Lab 1", icon="➡️")
    b.page_link(lab2, label="Open Lab 2", icon="➡️")
    c.page_link(lab3, label="Open Lab 3", icon="➡️")
    d.page_link(asg1, label="Open Assignment 1", icon="➡️")


with st.sidebar:
    st.markdown("### 🧬 SECB3103")


pg = st.navigation([st.Page(home, title="Home", icon="🏠", default=True), lab1, lab2, lab3, asg1])
pg.run()