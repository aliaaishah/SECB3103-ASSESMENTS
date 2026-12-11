"""Shared look & feel: CSS, hero banners, stat cards, Plotly styling."""
import textwrap

import streamlit as st

ACCENT = "#2dd4bf"
VIOLET = "#8b5cf6"
PINK = "#f472b6"
AMBER = "#fbbf24"
INK = "#e6e9f5"
MUTED = "#8b93b5"

CSS = """
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&family=JetBrains+Mono:wght@400;600&display=swap');
html, body, [class*="css"], .stApp { font-family: 'Inter', sans-serif; }
.stApp {
  background:
    radial-gradient(900px 500px at 8% -10%, rgba(45,212,191,.13), transparent 60%),
    radial-gradient(800px 500px at 100% 0%, rgba(139,92,246,.16), transparent 60%),
    #0a0f1f;
}
.block-container { padding-top: 2.2rem; max-width: 1180px; }
header[data-testid="stHeader"] { background: transparent; }
section[data-testid="stSidebar"] { background: #0d1429; border-right: 1px solid rgba(255,255,255,.06); }
h1, h2, h3 { letter-spacing: -.02em; }

.hero {
  position: relative; overflow: hidden; padding: 2.1rem 2.3rem; border-radius: 22px; margin-bottom: 1.4rem;
  background: linear-gradient(135deg, rgba(45,212,191,.16), rgba(139,92,246,.18) 60%, rgba(244,114,182,.12));
  border: 1px solid rgba(255,255,255,.10); box-shadow: 0 20px 60px rgba(0,0,0,.35);
}
.hero:after { content:""; position:absolute; right:-60px; top:-60px; width:260px; height:260px; border-radius:50%;
  background: radial-gradient(circle, rgba(45,212,191,.35), transparent 65%); filter: blur(6px); }
.hero .tag { display:inline-block; font-size:.72rem; font-weight:700; letter-spacing:.14em; text-transform:uppercase;
  padding:.28rem .7rem; border-radius:999px; background:rgba(45,212,191,.14); color:#2dd4bf; border:1px solid rgba(45,212,191,.35); }
.hero h1 { margin:.7rem 0 .35rem; font-size:2.35rem; font-weight:800; line-height:1.1;
  background: linear-gradient(90deg,#fff,#a7f3d0 55%,#c4b5fd); -webkit-background-clip:text; background-clip:text; color:transparent; }
.hero p { margin:0; color:#b8bfdc; font-size:1.02rem; max-width:720px; }

.card { padding:1.25rem 1.35rem; border-radius:18px; background:rgba(255,255,255,.035);
  border:1px solid rgba(255,255,255,.08); height:100%; transition:all .2s ease; }
.card:hover { transform:translateY(-3px); border-color:rgba(45,212,191,.45); background:rgba(255,255,255,.055); }
.card .ico { font-size:1.7rem; }
.card h3 { margin:.45rem 0 .3rem; font-size:1.15rem; }
.card p { margin:0; color:#a5acc9; font-size:.93rem; line-height:1.5; }

.stat { padding:.95rem 1.1rem; border-radius:16px; background:rgba(255,255,255,.04);
  border:1px solid rgba(255,255,255,.08); }
.stat .l { font-size:.7rem; font-weight:600; text-transform:uppercase; letter-spacing:.1em; color:#8b93b5; }
.stat .v { font-size:1.65rem; font-weight:800; margin-top:.15rem;
  background:linear-gradient(90deg,#fff,#99f6e4); -webkit-background-clip:text; background-clip:text; color:transparent; }
.stat .h { font-size:.78rem; color:#7d86ab; margin-top:.1rem; }

.pill { display:inline-block; padding:.2rem .65rem; border-radius:999px; font-size:.78rem; font-weight:600;
  border:1px solid rgba(255,255,255,.14); background:rgba(255,255,255,.05); color:#cfd5ee; margin-right:.4rem; }
.pill.ok { color:#2dd4bf; border-color:rgba(45,212,191,.4); background:rgba(45,212,191,.1); }
.pill.warn { color:#fbbf24; border-color:rgba(251,191,36,.4); background:rgba(251,191,36,.1); }

.steps { display:flex; gap:.5rem; margin:.4rem 0 1.2rem; flex-wrap:wrap; }
.step { flex:1; min-width:130px; padding:.7rem .9rem; border-radius:14px; background:rgba(255,255,255,.035);
  border:1px solid rgba(255,255,255,.08); font-size:.84rem; color:#8b93b5; }
.step b { display:block; color:#cfd5ee; font-size:.92rem; }
.step.done { border-color:rgba(45,212,191,.45); background:rgba(45,212,191,.07); }
.step.done b { color:#2dd4bf; }

pre.seq, pre.aln { font-family:'JetBrains Mono', monospace; font-size:.86rem; line-height:1.55; padding:1rem 1.15rem;
  background:rgba(8,12,28,.7); border:1px solid rgba(255,255,255,.08); border-radius:14px; overflow-x:auto; color:#dfe4f7; margin:0; }
pre.aln .m { color:#2dd4bf; font-weight:600; }
pre.aln .x { color:#fbbf24; }
pre.aln .g { color:#f472b6; }
pre.aln .d { color:#5b6490; }
.msa { font-family:'JetBrains Mono', monospace; font-size:.8rem; line-height:1.45; white-space:pre; overflow-x:auto;
  padding:1rem; background:rgba(8,12,28,.7); border:1px solid rgba(255,255,255,.08); border-radius:14px; }
.msa .lab { color:#8b93b5; display:inline-block; width:11ch; }
.msa .c0 { color:#8b93b5; } .msa .c1 { color:#aab7e8; background:rgba(45,212,191,.08); }
.msa .c2 { background:rgba(45,212,191,.22); color:#e6fffa; } .msa .c3 { background:rgba(45,212,191,.45); color:#fff; }
.msa .c4 { background:rgba(45,212,191,.8); color:#04231f; font-weight:700; } .msa .gp { color:#f472b6; }
.msa .bar { color:#2dd4bf; } .msa .ix { color:#566086; }

.stButton > button, .stDownloadButton > button {
  border-radius:12px; font-weight:600; border:1px solid rgba(45,212,191,.5);
  background:linear-gradient(135deg, rgba(45,212,191,.25), rgba(139,92,246,.25)); color:#fff; transition:all .2s; }
.stButton > button:hover { transform:translateY(-1px); border-color:#2dd4bf; box-shadow:0 8px 24px rgba(45,212,191,.2); }
.stTabs [data-baseweb="tab-list"] { gap:.4rem; border-bottom:1px solid rgba(255,255,255,.08); }
.stTabs [data-baseweb="tab"] { border-radius:10px 10px 0 0; padding:.55rem 1rem; font-weight:600; }
div[data-testid="stDataFrame"] { border-radius:14px; overflow:hidden; border:1px solid rgba(255,255,255,.08); }
.foot { color:#6b7399; font-size:.8rem; text-align:center; margin-top:2.5rem; }
</style>
"""


def _clean(html):
    return "".join(line.strip() for line in textwrap.dedent(html).splitlines())


def inject_css():
    st.markdown(CSS, unsafe_allow_html=True)


def hero(title, subtitle, tag=""):
    st.markdown(_clean(f'<div class="hero"><span class="tag">{tag}</span><h1>{title}</h1><p>{subtitle}</p></div>'),
                unsafe_allow_html=True)


def card(icon, title, body):
    return _clean(f'<div class="card"><div class="ico">{icon}</div><h3>{title}</h3><p>{body}</p></div>')


def stat(label, value, hint=""):
    return _clean(f'<div class="stat"><div class="l">{label}</div><div class="v">{value}</div>'
                  f'<div class="h">{hint}</div></div>')


def stats_row(items):
    """items: list of (label, value, hint)"""
    for col, (l, v, h) in zip(st.columns(len(items)), items):
        col.markdown(stat(l, v, h), unsafe_allow_html=True)


def pill(text, kind=""):
    return f'<span class="pill {kind}">{text}</span>'


def steps(items):
    """items: list of (title, subtitle, done)"""
    html = "".join(f'<div class="step {"done" if d else ""}"><b>{"✓ " if d else ""}{t}</b>{s}</div>'
                   for t, s, d in items)
    st.markdown(f'<div class="steps">{html}</div>', unsafe_allow_html=True)


def style_fig(fig, height=None):
    fig.update_layout(
        template="plotly_dark", paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(10,15,31,.55)",
        font=dict(family="Inter, sans-serif", color=INK), margin=dict(l=10, r=10, t=45, b=10),
        colorway=[ACCENT, VIOLET, PINK, AMBER, "#60a5fa"],
    )
    if height:
        fig.update_layout(height=height)
    return fig


def footer(text):
    st.markdown(f'<div class="foot">{text}</div>', unsafe_allow_html=True)
