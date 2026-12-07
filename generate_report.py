#!/usr/bin/env python3
"""
Network HTML Report Generator

Reads a SIF network file and a scores file, then produces an interactive
HTML report showing a node of interest and its direct neighbors, colored
by score.

Top-N mode (default when no node/ranks given; N=20 by default):
    python generate_report.py --sif network.sif --scores scores.tsv
    python generate_report.py --sif network.sif --scores scores.tsv --top_n 50

Single-node mode:
    python generate_report.py --sif network.sif --scores scores.tsv --node P45985

Multi-page mode (one page per ranked node):
    python generate_report.py --sif network.sif --scores scores.tsv --ranks ranks.tsv

Add gene-name labels (toggle button in report):
    python generate_report.py --sif network.sif --scores scores.tsv --uniprot uniprot_parsed.tsv
"""

import argparse
import json
import sys
from pathlib import Path


# ---------------------------------------------------------------------------
# Parsers
# ---------------------------------------------------------------------------

def parse_sif(path):
    """Return list of (node1, node2) pairs from a SIF file."""
    edges = []
    with open(path) as fh:
        for i, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t') if '\t' in line else line.split()
            if len(parts) < 3:
                print(f"[warn] SIF line {i}: expected ≥3 columns, got {len(parts)} — skipped",
                      file=sys.stderr)
                continue
            edges.append((parts[0], parts[2]))
    return edges


def parse_scores(path):
    """Return {node: float} from a two-column scores file (header row tolerated)."""
    scores = {}
    with open(path) as fh:
        for i, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t') if '\t' in line else line.split()
            if len(parts) < 2:
                continue
            try:
                scores[parts[0]] = float(parts[1])
            except ValueError:
                if i == 1:
                    continue  # header row
                print(f"[warn] scores line {i}: non-numeric value '{parts[1]}' — skipped",
                      file=sys.stderr)
    return scores


def parse_ranks(path):
    """Return {node: rank} from a two-column ranks file (header row tolerated)."""
    ranks = {}
    with open(path) as fh:
        for i, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t') if '\t' in line else line.split()
            if len(parts) < 2:
                continue
            try:
                ranks[parts[0]] = float(parts[1])
            except ValueError:
                if i == 1:
                    continue  # header row
                print(f"[warn] ranks line {i}: non-numeric rank '{parts[1]}' — skipped",
                      file=sys.stderr)
    return ranks


def parse_uniprot(path):
    """Return {ac: gene_name} from a 5-column UniProt TSV file.

    Columns: Primary AC, Secondary ACs (comma-sep), TaxID, Gene name(s), ENSGs.
    Both primary and secondary ACs are mapped to the first gene name listed.
    Primary ACs take precedence over secondary ACs.
    """
    rows = []
    with open(path) as fh:
        for i, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 4:
                continue
            # Skip header: TaxID column (index 2) should be numeric
            if i == 1:
                try:
                    int(parts[2].strip())
                except ValueError:
                    continue
            rows.append(parts)

    mapping = {}

    def first_gene(raw):
        raw = raw.strip()
        # gene names may be space- or comma-separated; take the first token
        return raw.replace(',', ' ').split()[0] if raw.split() else ''

    # First pass: primary ACs (higher priority)
    for parts in rows:
        ac = parts[0].strip()
        gene = first_gene(parts[3]) if len(parts) > 3 else ''
        if ac and gene:
            mapping[ac] = gene

    # Second pass: secondary ACs (comma-separated; only if not already mapped)
    for parts in rows:
        sec_raw = parts[1].strip() if len(parts) > 1 else ''
        gene = first_gene(parts[3]) if len(parts) > 3 else ''
        if sec_raw and gene:
            for sec in sec_raw.split(','):
                sec = sec.strip()
                if sec and sec not in mapping:
                    mapping[sec] = gene

    return mapping


# ---------------------------------------------------------------------------
# Color mapping
# ---------------------------------------------------------------------------

def _lerp(a, b, t):
    return a + (b - a) * t


def score_to_color(score, vmin, vmax):
    """Blue → white → red diverging scale."""
    if vmax == vmin:
        return '#aaaaaa'
    t = max(0.0, min(1.0, (score - vmin) / (vmax - vmin)))
    if t <= 0.5:
        s = t * 2
        r, g, b = int(_lerp(59, 255, s)), int(_lerp(130, 255, s)), int(_lerp(246, 255, s))
    else:
        s = (t - 0.5) * 2
        r, g, b = int(_lerp(255, 239, s)), int(_lerp(255, 68, s)), int(_lerp(255, 68, s))
    return f'#{r:02x}{g:02x}{b:02x}'


# ---------------------------------------------------------------------------
# Graph building
# ---------------------------------------------------------------------------

def build_adj(edges):
    """Build adjacency dicts for O(degree) subgraph extraction."""
    adj_nodes = {}
    adj_edges = {}
    for n1, n2 in edges:
        adj_nodes.setdefault(n1, set()).add(n2)
        adj_nodes.setdefault(n2, set()).add(n1)
        adj_edges.setdefault(n1, []).append((n1, n2))
        adj_edges.setdefault(n2, []).append((n1, n2))
    return adj_nodes, adj_edges


def build_graph(adj_nodes, adj_edges, center, scores, vmin, vmax):
    """Extract center + 1-hop neighborhood; return vis.js node/edge lists.

    Raises ValueError if center is not present in the network.
    _score is a private field stripped before JSON export.
    Node colors are scaled against the global (vmin, vmax) score range so
    the color scale stays consistent across every page/subgraph in a report.
    """
    if center not in adj_nodes:
        raise ValueError(f"node '{center}' not found in the network")

    neighbors = adj_nodes[center]
    all_nodes = {center} | neighbors

    vis_nodes = []
    for n in sorted(all_nodes):
        score = scores.get(n)
        bg = score_to_color(score, vmin, vmax) if score is not None else '#cccccc'
        is_center = (n == center)
        vis_nodes.append({
            'id': n,
            'label': n,
            'title': f'{n}\nScore: {score:.4f}' if score is not None else f'{n}\nScore: N/A',
            'color': {
                'background': bg,
                'border': '#000000' if is_center else '#666666',
                'highlight': {'background': bg, 'border': '#000000'},
            },
            'shape': 'star' if is_center else 'dot',
            'size': 28 if is_center else 18,
            'borderWidth': 3 if is_center else 1,
            'font': {'size': 14 if is_center else 11, 'bold': is_center},
            '_score': score,
        })

    seen, vis_edges = set(), []
    for n in all_nodes:
        for n1, n2 in adj_edges.get(n, []):
            if n1 in all_nodes and n2 in all_nodes:
                key = (min(n1, n2), max(n1, n2))
                if key not in seen:
                    seen.add(key)
                    vis_edges.append({'from': n1, 'to': n2})

    return vis_nodes, vis_edges


def compute_hop_neighbors(adj_nodes, center, max_depth=3):
    """Return {depth: cumulative set of nodes within *depth* hops of center}.

    Cumulative: depth 2 includes 1-hop neighbors, depth 3 includes 1- and
    2-hop neighbors. The center node itself is never included.
    """
    visited = {center}
    frontier = {center}
    cumulative = set()
    result = {}
    for d in range(1, max_depth + 1):
        next_frontier = set()
        for n in frontier:
            next_frontier.update(adj_nodes.get(n, set()))
        next_frontier -= visited
        visited |= next_frontier
        cumulative |= next_frontier
        result[d] = set(cumulative)
        frontier = next_frontier
    return result


def _causal_summary(adj_nodes, center, scores, uniprot_map, max_depth=3):
    """Return (hop_counts, causal_counts, causal_names_id, causal_names_gene).

    hop_counts[d]: number of nodes within d hops of center (cumulative).
    causal_counts[d]: how many of those nodes have score > 1 ("causal genes").
    causal_names_id / causal_names_gene[d]: comma-separated names of those
    causal genes (descending by score), by node id or by gene name.
    """
    hops = compute_hop_neighbors(adj_nodes, center, max_depth)
    hop_counts, causal_counts = {}, {}
    causal_names_id, causal_names_gene = {}, {}
    for d, node_set in hops.items():
        hop_counts[d] = len(node_set)
        causal = sorted(
            ((n, scores[n]) for n in node_set if scores.get(n, float('-inf')) > 1),
            key=lambda x: -x[1],
        )
        causal_counts[d] = len(causal)
        causal_names_id[d] = ', '.join(n for n, _ in causal) if causal else '—'
        causal_names_gene[d] = (
            ', '.join(uniprot_map.get(n, n) for n, _ in causal) if causal else '—'
        )
    return hop_counts, causal_counts, causal_names_id, causal_names_gene


def enrich_gene_labels(vis_nodes, uniprot_map):
    """Add 'geneLabel' to each node using the UniProt mapping (in place).

    Also updates the hover tooltip to show both gene name and AC when mapped.
    Nodes with no mapping get geneLabel equal to their id.
    """
    for n in vis_nodes:
        gene = uniprot_map.get(n['id'])
        n['geneLabel'] = gene if gene else n['id']
        if gene and gene != n['id']:
            score_str = f"{n['_score']:.4f}" if n['_score'] is not None else 'N/A'
            n['title'] = f"{gene} ({n['id']})\nScore: {score_str}"


# ---------------------------------------------------------------------------
# HTML helpers (shared between single and multi-page)
# ---------------------------------------------------------------------------

_VIS_OPTIONS = """\
{
  physics: false,
  interaction: { hover: true, tooltipDelay: 80, navigationButtons: true },
  edges: { color: { color: '#94a3b8', highlight: '#475569' }, smooth: false, width: 1.5 },
  nodes: { borderWidthSelected: 3 }
}"""

_COMMON_CSS = """\
*, *::before, *::after { box-sizing: border-box; margin: 0; padding: 0; }
body {
  font-family: system-ui, -apple-system, "Segoe UI", sans-serif;
  background: #f0f4f8;
  color: #1e293b;
  display: flex;
  flex-direction: column;
  height: 100vh;
  overflow: hidden;
}
header {
  background: #0f172a;
  color: #f8fafc;
  padding: 0.7rem 1.5rem;
  display: flex;
  align-items: center;
  gap: 1.2rem;
  flex-shrink: 0;
}
header h1 { font-size: 1.05rem; font-weight: 600; }
header h1 em { font-style: normal; color: #7dd3fc; }
header .meta { font-size: 0.76rem; opacity: 0.5; }
.header-actions { margin-left: auto; display: flex; gap: 0.5rem; flex-shrink: 0; }
.action-btn {
  background: transparent;
  color: #7dd3fc;
  border: 1px solid #38bdf8;
  border-radius: 4px;
  padding: 0.22rem 0.7rem;
  font-size: 0.76rem;
  cursor: pointer;
}
.action-btn:hover { background: rgba(125,211,252,0.12); }
.layout { display: flex; flex: 1; min-height: 0; }
#net { flex: 1; background: #ffffff; min-width: 0; }
.panel {
  flex-shrink: 0;
  background: #ffffff;
  overflow-y: auto;
  padding: 1rem;
}
.panel-right { width: 380px; border-left: 1px solid #e2e8f0; }
section { margin-bottom: 1.6rem; }
h2 {
  font-size: 0.68rem;
  font-weight: 700;
  text-transform: uppercase;
  letter-spacing: .09em;
  color: #94a3b8;
  margin-bottom: 0.55rem;
}
.kv { display: flex; justify-content: space-between; font-size: 0.82rem; padding: 0.18rem 0; }
.kv span { color: #64748b; }
.kv strong { color: #1e293b; }
.gradient-bar {
  position: relative;
  height: 14px;
  border-radius: 3px;
  background: linear-gradient(to right, #3b82f6, #ffffff, #ef4444);
  border: 1px solid #d1d5db;
}
.score-marker {
  position: absolute;
  top: -3px;
  bottom: -3px;
  width: 2px;
  background: #0f172a;
  transform: translateX(-50%);
}
.gradient-labels {
  display: flex;
  justify-content: space-between;
  font-size: 0.7rem;
  color: #64748b;
  margin-top: 3px;
}
.legend-row {
  display: flex;
  align-items: center;
  gap: 7px;
  font-size: 0.78rem;
  margin-top: 7px;
  margin-bottom: 0.9rem;
  color: #475569;
}
.causal-names {
  font-size: 0.76rem;
  color: #475569;
  line-height: 1.4;
  word-break: break-word;
  margin: 0.15rem 0 0.6rem;
}
table { width: 100%; border-collapse: collapse; font-size: 0.8rem; }
thead th {
  background: #f8fafc;
  padding: 0.35rem 0.5rem;
  text-align: left;
  font-weight: 600;
  border-bottom: 2px solid #e2e8f0;
  position: sticky;
  top: 0;
}
td { padding: 0.28rem 0.5rem; border-bottom: 1px solid #f1f5f9; }
tr:last-child td { border-bottom: none; }"""


def _score_table_rows(vis_nodes, center, use_gene=False):
    scored = sorted(
        [n for n in vis_nodes if n['_score'] is not None],
        key=lambda x: x['_score'], reverse=True,
    )
    rows = []
    for n in scored:
        bold = 'font-weight:bold;' if n['id'] == center else ''
        bg = n['color']['background']
        label = n.get('geneLabel', n['id']) if use_gene else n['id']
        rows.append(
            f"<tr>"
            f"<td style='{bold}'>{label}</td>"
            f"<td style='background:{bg};text-align:right;{bold}'>{n['_score']:.4f}</td>"
            f"</tr>"
        )
    return '\n'.join(rows)


def _score_marker_style(score, vmin, vmax):
    """Return (left_pct, display) for positioning the node-of-interest marker."""
    if score is None:
        return 0.0, 'none'
    pct = 50.0 if vmax == vmin else max(0.0, min(100.0, (score - vmin) / (vmax - vmin) * 100))
    return pct, 'block'


def _sidebar_html(center, hop_counts, causal_counts, causal_names, vmin, vmax, center_score, rows):
    """Render the summary/scores panel (shared by single- and multi-page reports)."""
    causal_sections = []
    for d in (1, 2, 3):
        causal_sections.append(
            f'      <div class="kv"><span>{d}-hop causal genes (score&gt;1)</span>'
            f'<strong id="causal-count-{d}">{causal_counts[d]}</strong></div>\n'
            f'      <div class="causal-names" id="causal-names-{d}">{causal_names[d]}</div>'
        )
    causal_html = '\n'.join(causal_sections)

    marker_pct, marker_display = _score_marker_style(center_score, vmin, vmax)

    return f"""\
    <section>
      <h2>Summary</h2>
      <div class="kv"><span>Node</span><strong id="info-node">{center}</strong></div>
      <div class="kv"><span>1-hop neighbors</span><strong id="info-hop-1">{hop_counts[1]}</strong></div>
      <div class="kv"><span>2-hop neighbors</span><strong id="info-hop-2">{hop_counts[2]}</strong></div>
      <div class="kv"><span>3-hop neighbors</span><strong id="info-hop-3">{hop_counts[3]}</strong></div>
    </section>
    <section>
      <h2>Causal genes (score &gt; 1)</h2>
{causal_html}
    </section>
    <section>
      <h2>Scores (high &#8594; low)</h2>
      <div class="gradient-bar">
        <div class="score-marker" id="score-marker" style="left:{marker_pct:.2f}%;display:{marker_display}"></div>
      </div>
      <div class="gradient-labels">
        <span>{vmin:.4g}</span>
        <span>{vmax:.4g}</span>
      </div>
      <div class="legend-row">&#9733; Node of interest</div>
      <table>
        <thead><tr><th>Node</th><th>Score</th></tr></thead>
        <tbody id="score-tbody">{rows}</tbody>
      </table>
    </section>"""


# ---------------------------------------------------------------------------
# Single-node HTML
# ---------------------------------------------------------------------------

def generate_html(center, vis_nodes, vis_edges, vmin, vmax, sif_path, scores_path,
                  hop_counts, causal_counts, causal_names_id, causal_names_gene,
                  has_gene_labels=False):
    clean = [{k: v for k, v in n.items() if k != '_score'} for n in vis_nodes]
    nodes_json = json.dumps(clean)
    edges_json = json.dumps(vis_edges)
    rows = _score_table_rows(vis_nodes, center)
    rows_gene = _score_table_rows(vis_nodes, center, use_gene=True)
    center_score = next((n['_score'] for n in vis_nodes if n['id'] == center), None)
    sidebar = _sidebar_html(center, hop_counts, causal_counts, causal_names_id, vmin, vmax,
                            center_score, rows)

    toggle_btn = '<button id="label-toggle" class="action-btn">Gene names</button>' \
                 if has_gene_labels else ''

    rows_json = json.dumps(rows)
    rows_gene_json = json.dumps(rows_gene)
    center_json = json.dumps(center)
    center_node = next((n for n in vis_nodes if n['id'] == center), None)
    center_gene = center_node.get('geneLabel', center) if center_node else center
    center_gene_json = json.dumps(center_gene)
    causal_names_id_json = json.dumps(causal_names_id)
    causal_names_gene_json = json.dumps(causal_names_gene)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Network: {center}</title>
<script src="https://unpkg.com/vis-network/standalone/umd/vis-network.min.js"></script>
<style>
{_COMMON_CSS}
</style>
</head>
<body>
<header>
  <h1><em id="header-node">{center}</em></h1>
  <span class="meta">SIF: {sif_path}&nbsp;&middot;&nbsp;Scores: {scores_path}</span>
  <div class="header-actions">
    {toggle_btn}
  </div>
</header>
<div class="layout">
  <div id="net"></div>
  <aside class="panel panel-right">
{sidebar}
  </aside>
</div>
<script>
(function () {{
  var tableRows        = {rows_json};
  var tableRowsGene    = {rows_gene_json};
  var center           = {center_json};
  var centerGene       = {center_gene_json};
  var causalNamesId    = {causal_names_id_json};
  var causalNamesGene  = {causal_names_gene_json};
  var labelMode        = 'id';
  var originalNodes    = {nodes_json};
  var originalEdges    = {edges_json};

  var headerNode    = document.getElementById('header-node');
  var infoNode      = document.getElementById('info-node');
  var scoreTbody    = document.getElementById('score-tbody');

  var nodesDataset = new vis.DataSet(originalNodes);
  var net = new vis.Network(
    document.getElementById('net'),
    {{ nodes: nodesDataset, edges: new vis.DataSet(originalEdges) }},
    {_VIS_OPTIONS}
  );

  function applyLabelMode() {{
    var useGene = labelMode === 'gene';
    nodesDataset.update(nodesDataset.get(nodesDataset.getIds()).map(function (n) {{
      return {{ id: n.id, label: useGene ? (n.geneLabel || n.id) : n.id }};
    }}));
    scoreTbody.innerHTML = useGene ? tableRowsGene : tableRows;
    var names = useGene ? causalNamesGene : causalNamesId;
    [1, 2, 3].forEach(function (d) {{
      document.getElementById('causal-names-' + d).textContent = names[d];
    }});
    headerNode.textContent = useGene ? centerGene : center;
    infoNode.textContent   = useGene ? centerGene : center;
  }}

  var toggleBtn = document.getElementById('label-toggle');
  if (toggleBtn) {{
    toggleBtn.addEventListener('click', function () {{
      labelMode = (labelMode === 'id') ? 'gene' : 'id';
      toggleBtn.textContent = labelMode === 'id' ? 'Gene names' : 'Node IDs';
      applyLabelMode();
    }});
  }}
}})();
</script>
</body>
</html>"""


# ---------------------------------------------------------------------------
# Multi-page HTML
# ---------------------------------------------------------------------------

def generate_multi_html(pages, sif_path, scores_path, vmin, vmax, ranks_path=None,
                        has_gene_labels=False):
    """
    pages: list of dicts sorted by rank, each containing:
        rank, center, vis_nodes, vis_edges, hop_counts, causal_counts,
        causal_names_id, causal_names_gene
    """
    js_pages = []
    for p in pages:
        clean = [{k: v for k, v in n.items() if k != '_score'} for n in p['vis_nodes']]
        center_score = next(
            (n['_score'] for n in p['vis_nodes'] if n['id'] == p['center']), None
        )
        center_gene = next(
            (n.get('geneLabel', p['center']) for n in p['vis_nodes'] if n['id'] == p['center']),
            p['center'],
        )
        js_pages.append({
            'rank': p['rank'],
            'center': p['center'],
            'centerGene': center_gene,
            'nodes': clean,
            'edges': p['vis_edges'],
            'hopCounts': p['hop_counts'],
            'causalCounts': p['causal_counts'],
            'causalNamesId': p['causal_names_id'],
            'causalNamesGene': p['causal_names_gene'],
            'tableRows': _score_table_rows(p['vis_nodes'], p['center']),
            'tableRowsGene': _score_table_rows(p['vis_nodes'], p['center'], use_gene=True),
            'centerScore': center_score,
        })
    pages_json = json.dumps(js_pages)
    vmin_json = json.dumps(vmin)
    vmax_json = json.dumps(vmax)

    # Nav items
    nav_items = []
    for i, p in enumerate(pages):
        center_score = next(
            (n['_score'] for n in p['vis_nodes'] if n['id'] == p['center']), None
        )
        center_gene = next(
            (n.get('geneLabel', p['center']) for n in p['vis_nodes'] if n['id'] == p['center']),
            p['center'],
        )
        score_str = f'{center_score:.4f}' if center_score is not None else 'N/A'
        active = ' active' if i == 0 else ''
        rank_label = int(p['rank']) if p['rank'] == int(p['rank']) else p['rank']
        nav_items.append(
            f'<li class="nav-item{active}" data-idx="{i}">'
            f'<span class="rank-badge">{rank_label}</span>'
            f'<span class="nav-node" data-id="{p["center"]}" data-gene="{center_gene}">{p["center"]}</span>'
            f'<span class="nav-score">{score_str}</span>'
            f'</li>'
        )
    nav_html = '\n'.join(nav_items)

    first = pages[0]
    first_rows = _score_table_rows(first['vis_nodes'], first['center'])
    first_center_score = next(
        (n['_score'] for n in first['vis_nodes'] if n['id'] == first['center']), None
    )
    sidebar = _sidebar_html(
        first['center'], first['hop_counts'], first['causal_counts'],
        first['causal_names_id'], vmin, vmax, first_center_score, first_rows,
    )
    first_clean = [{k: v for k, v in n.items() if k != '_score'} for n in first['vis_nodes']]
    first_nodes_json = json.dumps(first_clean)
    first_edges_json = json.dumps(first['vis_edges'])

    if ranks_path:
        source_line = f'Ranks: {ranks_path}&nbsp;&middot;&nbsp;{len(pages)} nodes'
    else:
        source_line = f'Top {len(pages)} nodes by score'
    gene_btn_nav = (
        '<div class="nav-gene-toggle">'
        '<button id="label-toggle" class="action-btn">Gene names</button>'
        '</div>'
    ) if has_gene_labels else ''

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Network report ({len(pages)} nodes)</title>
<script src="https://unpkg.com/vis-network/standalone/umd/vis-network.min.js"></script>
<style>
{_COMMON_CSS}
/* Nav panel */
.panel-left {{
  width: 300px;
  border-right: 1px solid #e2e8f0;
  padding: 0;
  display: flex;
  flex-direction: column;
}}
.panel-summary {{
  width: 380px;
  border-right: 1px solid #e2e8f0;
}}
.nav-header {{
  padding: 0.75rem 1rem 0.5rem;
  font-size: 0.68rem;
  font-weight: 700;
  text-transform: uppercase;
  letter-spacing: .09em;
  color: #94a3b8;
  border-bottom: 1px solid #e2e8f0;
  flex-shrink: 0;
}}
.nav-list {{
  list-style: none;
  overflow-y: auto;
  flex: 1;
  padding: 0.3rem 0;
}}
.nav-item {{
  display: flex;
  align-items: baseline;
  gap: 0.45rem;
  padding: 0.4rem 1rem;
  cursor: pointer;
  font-size: 0.82rem;
  color: #334155;
  border-left: 3px solid transparent;
  transition: background 0.1s;
}}
.nav-item:hover {{ background: #f1f5f9; }}
.nav-item.active {{
  background: #eff6ff;
  border-left-color: #3b82f6;
  color: #1d4ed8;
  font-weight: 600;
}}
.rank-badge {{
  font-size: 0.68rem;
  font-weight: 700;
  color: #94a3b8;
  min-width: 1.8rem;
  flex-shrink: 0;
}}
.nav-item.active .rank-badge {{ color: #3b82f6; }}
.nav-node {{ flex: 1; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }}
.nav-score {{ font-size: 0.72rem; color: #94a3b8; flex-shrink: 0; }}
.nav-item.active .nav-score {{ color: #93c5fd; }}
.nav-gene-toggle {{ padding: 0.4rem 1rem; border-bottom: 1px solid #e2e8f0; flex-shrink: 0; }}
.nav-gene-toggle .action-btn {{ width: 100%; }}
</style>
</head>
<body>
<header>
  <h1><em id="header-node">{first['center']}</em></h1>
  <span class="meta">SIF: {sif_path}&nbsp;&middot;&nbsp;Scores: {scores_path}&nbsp;&middot;&nbsp;{source_line}</span>
</header>
<div class="layout">
  <nav class="panel panel-left">
    <div class="nav-header">Ranked nodes</div>
    {gene_btn_nav}
    <ul class="nav-list">
{nav_html}
    </ul>
  </nav>
  <aside class="panel panel-summary">
{sidebar}
  </aside>
  <div id="net"></div>
</div>
<script>
(function () {{
  var pages        = {pages_json};
  var globalVmin   = {vmin_json};
  var globalVmax   = {vmax_json};
  var labelMode    = 'id';
  var currentIdx   = 0;
  var nodesDataset;

  var headerNode    = document.getElementById('header-node');
  var infoNode      = document.getElementById('info-node');
  var scoreTbody    = document.getElementById('score-tbody');
  var scoreMarker   = document.getElementById('score-marker');
  var navItems      = document.querySelectorAll('.nav-item');

  nodesDataset = new vis.DataSet({first_nodes_json});
  var net = new vis.Network(
    document.getElementById('net'),
    {{ nodes: nodesDataset, edges: new vis.DataSet({first_edges_json}) }},
    {_VIS_OPTIONS}
  );

  function updateCounts(counts, causal) {{
    [1, 2, 3].forEach(function (d) {{
      document.getElementById('info-hop-' + d).textContent = counts[d];
      document.getElementById('causal-count-' + d).textContent = causal[d];
    }});
  }}

  function updateMarker(score) {{
    if (score == null) {{
      scoreMarker.style.display = 'none';
      return;
    }}
    var pct = (globalVmax === globalVmin) ? 50
      : Math.max(0, Math.min(100, (score - globalVmin) / (globalVmax - globalVmin) * 100));
    scoreMarker.style.left = pct + '%';
    scoreMarker.style.display = 'block';
  }}

  function applyLabelMode() {{
    var p = pages[currentIdx];
    var useGene = labelMode === 'gene';
    nodesDataset.update(nodesDataset.get(nodesDataset.getIds()).map(function (n) {{
      return {{ id: n.id, label: useGene ? (n.geneLabel || n.id) : n.id }};
    }}));
    scoreTbody.innerHTML = useGene ? p.tableRowsGene : p.tableRows;
    var names = useGene ? p.causalNamesGene : p.causalNamesId;
    [1, 2, 3].forEach(function (d) {{
      document.getElementById('causal-names-' + d).textContent = names[d];
    }});
    headerNode.textContent = useGene ? (p.centerGene || p.center) : p.center;
    infoNode.textContent   = useGene ? (p.centerGene || p.center) : p.center;
  }}

  function switchPage(idx) {{
    currentIdx = idx;
    var p = pages[idx];
    nodesDataset = new vis.DataSet(p.nodes);
    net.setData({{ nodes: nodesDataset, edges: new vis.DataSet(p.edges) }});
    updateCounts(p.hopCounts, p.causalCounts);
    updateMarker(p.centerScore);
    applyLabelMode();
    navItems.forEach(function (el, i) {{ el.classList.toggle('active', i === idx); }});
  }}

  navItems.forEach(function (el) {{
    el.addEventListener('click', function () {{
      switchPage(parseInt(el.dataset.idx, 10));
    }});
  }});

  var toggleBtn = document.getElementById('label-toggle');
  if (toggleBtn) {{
    toggleBtn.addEventListener('click', function () {{
      labelMode = (labelMode === 'id') ? 'gene' : 'id';
      toggleBtn.textContent = labelMode === 'id' ? 'Gene names' : 'Node IDs';
      document.querySelectorAll('.nav-node').forEach(function (el) {{
        el.textContent = labelMode === 'gene' ? el.dataset.gene : el.dataset.id;
      }});
      applyLabelMode();
    }});
  }}
}})();
</script>
</body>
</html>"""


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='Generate an interactive HTML network report.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Top-20 by score (default)
  python generate_report.py --sif network.sif --scores scores.tsv

  # Top-50 by score
  python generate_report.py --sif network.sif --scores scores.tsv --top_n 50

  # With gene-name toggle
  python generate_report.py --sif network.sif --scores scores.tsv --uniprot uniprot_parsed.tsv

  # Single node
  python generate_report.py --sif network.sif --scores scores.tsv --node TP53

  # Multi-page (one page per ranked node)
  python generate_report.py --sif network.sif --scores scores.tsv --ranks ranks.tsv
        """,
    )
    parser.add_argument('--sif',     required=True,  metavar='FILE',
                        help='Network SIF file  (node1  interaction  node2)')
    parser.add_argument('--scores',  required=True,  metavar='FILE',
                        help='Scores file  (node  score) — header row tolerated')
    parser.add_argument('--uniprot', metavar='FILE',
                        help='UniProt TSV file  (Primary AC, Secondary ACs, TaxID, Gene names, ENSGs)'
                             ' — enables gene-name toggle in report')
    parser.add_argument('--output',  metavar='FILE',
                        help='Output HTML file')

    mode = parser.add_mutually_exclusive_group(required=False)
    mode.add_argument('--node',  metavar='NAME',
                      help='Single node of interest')
    mode.add_argument('--ranks', metavar='FILE',
                      help='Ranks file  (node  rank) — generates one page per node, sorted by rank')
    parser.add_argument('--top_n', type=int, default=20, metavar='N',
                        help='Number of top-scored genes shown in the report (default: 20); '
                             'ignored when --node or --ranks is given')
    args = parser.parse_args()

    sif_path    = str(Path(args.sif).resolve())
    scores_path = str(Path(args.scores).resolve())

    print(f"Reading SIF network from {sif_path} …")
    edges = parse_sif(sif_path)
    print(f"  {len(edges):,} interactions loaded.")

    print("Building adjacency index …")
    adj_nodes, adj_edges = build_adj(edges)
    print(f"  {len(adj_nodes):,} nodes indexed.")

    print(f"Reading scores from {scores_path} …")
    scores = parse_scores(scores_path)
    print(f"  {len(scores):,} scored nodes loaded.")

    global_vmin = min(scores.values()) if scores else 0.0
    global_vmax = max(scores.values()) if scores else 1.0

    uniprot_map = {}
    if args.uniprot:
        print(f"Reading UniProt mapping from {args.uniprot} …")
        uniprot_map = parse_uniprot(args.uniprot)
        print(f"  {len(uniprot_map):,} AC → gene mappings loaded.")
    has_gene_labels = bool(uniprot_map)

    def build_page(node, rank):
        vis_nodes, vis_edges = build_graph(adj_nodes, adj_edges, node, scores,
                                           global_vmin, global_vmax)
        if uniprot_map:
            enrich_gene_labels(vis_nodes, uniprot_map)
        hop_counts, causal_counts, causal_names_id, causal_names_gene = _causal_summary(
            adj_nodes, node, scores, uniprot_map)
        return {
            'rank': rank, 'center': node,
            'vis_nodes': vis_nodes, 'vis_edges': vis_edges,
            'hop_counts': hop_counts, 'causal_counts': causal_counts,
            'causal_names_id': causal_names_id, 'causal_names_gene': causal_names_gene,
        }

    # ---- Single-node mode ----
    if args.node:
        out = args.output or f"{args.node}_report.html"
        print(f"Building subnetwork around '{args.node}' …")
        try:
            page = build_page(args.node, 1)
        except ValueError as e:
            sys.exit(f"Error: {e}.")
        vis_nodes, vis_edges = page['vis_nodes'], page['vis_edges']
        n_neighbors = page['hop_counts'][1]
        print(f"  {n_neighbors} neighbors, {len(vis_edges)} edges  "
              f"(score range {global_vmin:.4g} – {global_vmax:.4g}).")
        html = generate_html(args.node, vis_nodes, vis_edges, global_vmin, global_vmax,
                             sif_path, scores_path,
                             page['hop_counts'], page['causal_counts'],
                             page['causal_names_id'], page['causal_names_gene'],
                             has_gene_labels=has_gene_labels)
        Path(out).write_text(html, encoding='utf-8')
        print(f"\nReport written to: {out}")
        return

    # ---- Collect pages (ranks or top-50) ----
    if args.ranks:
        out = args.output or 'ranked_report.html'
        print(f"Reading ranks from {args.ranks} …")
        ranks = parse_ranks(args.ranks)
        print(f"  {len(ranks):,} ranked nodes loaded.")
        candidates = sorted(ranks.items(), key=lambda x: x[1])
        label = f"--ranks ({args.ranks})"
    else:
        out = args.output or f'top{args.top_n}_report.html'
        top_nodes = sorted(scores.items(), key=lambda x: x[1], reverse=True)[:args.top_n]
        candidates = [(node, rank) for rank, (node, _) in enumerate(top_nodes, 1)]
        label = f"top {args.top_n} by score"

    print(f"Building pages for {label} …")
    pages, skipped = [], 0
    for node, rank in candidates:
        try:
            pages.append(build_page(node, rank))
        except ValueError:
            score_hint = f", score={scores.get(node, '?'):.4g}" if node in scores else ''
            print(f"  [warn] '{node}' (rank {rank}{score_hint}) not in network — skipped",
                  file=sys.stderr)
            skipped += 1
            continue
        n_nb = pages[-1]['hop_counts'][1]
        print(f"  rank {rank:>6}  {node}  →  {n_nb} neighbors, {len(pages[-1]['vis_edges'])} edges")

    if not pages:
        sys.exit("Error: no valid nodes found in the network. Cannot generate report.")
    if skipped:
        print(f"  ({skipped} node(s) skipped — not present in network)")

    print(f"\nGenerating report for {len(pages)} node(s) …")
    ranks_path_abs = str(Path(args.ranks).resolve()) if args.ranks else None
    html = generate_multi_html(pages, sif_path, scores_path, global_vmin, global_vmax,
                               ranks_path=ranks_path_abs,
                               has_gene_labels=has_gene_labels)
    Path(out).write_text(html, encoding='utf-8')
    print(f"Report written to: {out}")


if __name__ == '__main__':
    main()
