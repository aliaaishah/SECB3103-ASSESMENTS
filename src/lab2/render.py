"""Lab 2 display helpers: coloured alignment text and the DP matrix with its trace-back path."""
import plotly.graph_objects as go

from src.ui import ACCENT, PINK, style_fig


def alignment_html(res, width=60):
    """Three-line alignment blocks. Green = match, amber = mismatch, pink = gap."""
    cls = lambda a, b: "m" if a == b and a != "-" else ("g" if "-" in (a, b) else "x")
    blocks = []
    for s in range(0, res.length, width):
        a, b = res.aligned1[s:s + width], res.aligned2[s:s + width]
        l1 = "".join(f'<span class="{cls(x, y)}">{x}</span>' for x, y in zip(a, b))
        l2 = "".join(f'<span class="{cls(x, y)}">{y}</span>' for x, y in zip(a, b))
        mid = "".join('<span class="m">│</span>' if x == y and x != "-" else '<span class="d">·</span>'
                      if "-" not in (x, y) else '<span class="d"> </span>' for x, y in zip(a, b))
        blocks.append(f'{s + 1:>5}  {l1}\n       {mid}\n{s + 1:>5}  {l2}')
    return '<pre class="aln">' + "\n\n".join(blocks) + "</pre>"


def matrix_figure(res, show_path=True):
    n, m = len(res.seq1), len(res.seq2)
    z = res.matrix
    fig = go.Figure(go.Heatmap(
        z=z, x=list(range(m + 1)), y=list(range(n + 1)),
        colorscale=[[0, "#131a33"], [.5, "#3b2f8f"], [1, "#2dd4bf"]], showscale=True,
        colorbar=dict(title="score", thickness=12),
        text=z if (n + 1) * (m + 1) <= 1600 else None,
        texttemplate="%{text}" if (n + 1) * (m + 1) <= 1600 else None,
        hovertemplate="seq1[%{y}] × seq2[%{x}]<br>score %{z}<extra></extra>", xgap=1, ygap=1))
    if show_path and len(res.path) > 1:
        fig.add_scatter(x=[j for _, j in res.path], y=[i for i, _ in res.path], mode="lines+markers",
                        line=dict(color=PINK, width=3), marker=dict(size=7, color=PINK), name="trace-back path",
                        hoverinfo="skip")
        fig.add_scatter(x=[res.path[0][1]], y=[res.path[0][0]], mode="markers", marker=dict(size=13, symbol="circle-open",
                        color="#fbbf24", line=dict(width=3)), name="start", hoverinfo="skip")
        fig.add_scatter(x=[res.path[-1][1]], y=[res.path[-1][0]], mode="markers", marker=dict(size=13, symbol="diamond",
                        color="#fbbf24"), name="end", hoverinfo="skip")
    fig.update_xaxes(tickvals=list(range(m + 1)), ticktext=["–"] + list(res.seq2), side="top", showgrid=False)
    fig.update_yaxes(tickvals=list(range(n + 1)), ticktext=["–"] + list(res.seq1), autorange="reversed", showgrid=False)
    fig.update_layout(legend=dict(orientation="h", y=-0.04), showlegend=show_path)
    return style_fig(fig, int(min(900, max(420, 34 * (n + 1) + 130))))
