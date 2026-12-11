"""Plotly figures + HTML renderers for Assignment 1."""
import math

import networkx as nx
import plotly.graph_objects as go

from src.assignment1.msa import MAX_ENTROPY, column_conservation
from src.ui import ACCENT, AMBER, MUTED, PINK, VIOLET, style_fig


def network_figure(G, size_by, color_by=None, color_label="Conservation", seed_name=None):
    """Spring-layout network: node size = a centrality, colour = conservation."""
    pos = nx.spring_layout(G, seed=42, k=1.4 / math.sqrt(max(len(G), 1)))
    ex, ey = [], []
    for a, b in G.edges():
        ex += [pos[a][0], pos[b][0], None]
        ey += [pos[a][1], pos[b][1], None]
    edges = go.Scatter(x=ex, y=ey, mode="lines", hoverinfo="none",
                       line=dict(width=1, color="rgba(160,170,220,.28)"))
    nodes = list(G.nodes())
    sz = [size_by.get(n, 0) for n in nodes]
    lo, hi = min(sz), max(sz)
    px = [16 + 30 * ((s - lo) / (hi - lo) if hi > lo else .5) for s in sz]
    kw = dict(color=ACCENT)
    if color_by is not None:
        kw = dict(color=[color_by.get(n, 0) for n in nodes], colorscale="Viridis", showscale=True,
                  colorbar=dict(title=color_label, thickness=12, len=.7))
    hover = [f"<b>{n}</b><br>degree {G.degree(n)}" + (f"<br>{color_label} {color_by[n]:.2f}" if color_by else "")
             for n in nodes]
    pts = go.Scatter(
        x=[pos[n][0] for n in nodes], y=[pos[n][1] for n in nodes], mode="markers+text", text=nodes,
        textposition="top center", textfont=dict(size=11, color="#e6e9f5"), hovertext=hover, hoverinfo="text",
        marker=dict(size=px, line=dict(width=[3 if n == seed_name else 1 for n in nodes],
                                       color=[PINK if n == seed_name else "rgba(255,255,255,.5)" for n in nodes]), **kw))
    fig = go.Figure([edges, pts])
    fig.update_layout(showlegend=False, xaxis=dict(visible=False), yaxis=dict(visible=False))
    return style_fig(fig, 560)


def conservation_profile(alignment, gap_limit=0.5):
    cons = column_conservation(alignment)
    x = list(range(1, len(cons) + 1))
    colors = [ACCENT if g <= gap_limit else "rgba(139,147,181,.35)" for _, g in cons]
    fig = go.Figure()
    fig.add_bar(x=x, y=[c for c, _ in cons], marker_color=colors, name="log₂20 − entropy",
                hovertemplate="column %{x}<br>conservation %{y:.2f} bits<extra></extra>")
    fig.add_scatter(x=x, y=[g * MAX_ENTROPY for _, g in cons], mode="lines", name="gap fraction (scaled)",
                    line=dict(color=PINK, width=1.2), hovertemplate="gaps %{customdata:.0%}<extra></extra>",
                    customdata=[g for _, g in cons])
    fig.update_layout(xaxis_title="alignment column", yaxis_title="bits", bargap=0,
                      legend=dict(orientation="h", y=1.15), title="Per-column conservation (grey = excluded, >50 % gaps)")
    return style_fig(fig, 320)


def conservation_bars(df, seed):
    d = df.sort_values("Conservation", ascending=False)
    colors = [PINK if p == seed else ACCENT for p in d.index]
    fig = go.Figure(go.Bar(x=d.index, y=d["Conservation"], marker_color=colors,
                           hovertemplate="%{x}: %{y:.2f} bits<extra></extra>"))
    fig.update_layout(yaxis_title="mean conservation (bits)", title="Conservation of all families")
    return style_fig(fig, 320)


def scatter_figure(joined, centrality, seed):
    fig = go.Figure(go.Scatter(
        x=joined[centrality], y=joined["Conservation"], mode="markers+text", text=joined.index,
        textposition="top center", textfont=dict(size=10),
        marker=dict(size=13, color=[PINK if p == seed else ACCENT for p in joined.index],
                    line=dict(width=1, color="rgba(255,255,255,.6)")),
        hovertemplate="<b>%{text}</b><br>" + centrality + " %{x:.3f}<br>conservation %{y:.2f}<extra></extra>"))
    fig.update_layout(xaxis_title=f"{centrality} centrality", yaxis_title="Conservation (bits)",
                      title=f"Conservation vs {centrality}")
    return style_fig(fig, 460)


def rho_bars(corr):
    fig = go.Figure(go.Bar(
        x=corr.index, y=corr["Spearman ρ"], marker_color=[ACCENT if v >= 0 else PINK for v in corr["Spearman ρ"]],
        text=[f"{v:+.2f}" for v in corr["Spearman ρ"]], textposition="outside"))
    fig.update_layout(yaxis=dict(range=[-1, 1], title="Spearman ρ"), title="Spearman correlation with conservation")
    return style_fig(fig, 320)


def centrality_heatmap(cent):
    norm = (cent - cent.min()) / (cent.max() - cent.min()).replace(0, 1)
    order = norm.mean(axis=1).sort_values(ascending=False).index
    fig = go.Figure(go.Heatmap(z=norm.loc[order].values, x=list(cent.columns), y=list(order),
                               colorscale="Viridis", colorbar=dict(title="scaled", thickness=12)))
    fig.update_yaxes(autorange="reversed")
    fig.update_layout(title="Centralities rescaled to 0–1 (proteins ordered by mean)")
    return style_fig(fig, 640)


def msa_html(species, accessions, alignment, block=60, gap_limit=0.5):
    """Coloured alignment: shade = column conservation; bars underneath."""
    cons = column_conservation(alignment)
    bars = "▁▂▃▄▅▆▇█"
    L = len(alignment[0])
    out = []
    for start in range(0, L, block):
        end = min(start + block, L)
        out.append(f'<span class="ix">{"":<11}{start + 1}</span>')
        for sp, row in zip(species, alignment):
            cells = []
            for ch, (c, _) in zip(row[start:end], cons[start:end]):
                if ch == "-":
                    cells.append('<span class="gp">-</span>')
                else:
                    b = min(4, int(c / MAX_ENTROPY * 5))
                    cells.append(f'<span class="c{b}">{ch}</span>')
            out.append(f'<span class="lab">{sp}</span>{"".join(cells)}')
        bar = "".join(bars[min(7, int(c / MAX_ENTROPY * 8))] if g <= gap_limit else "·" for c, g in cons[start:end])
        out.append(f'<span class="lab ix">conserv.</span><span class="bar">{bar}</span>\n')
    return '<div class="msa">' + "\n".join(out) + "</div>"
