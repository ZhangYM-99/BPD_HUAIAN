# Analysis: 10_figures
# Purpose: Final panel plotting and portrait assembly; entry point: polish_figure_layout.py.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
# Preserve the full source inventory during selective regeneration.

import revision_figures as r
import json
from matplotlib.lines import Line2D
r.USED.update(json.loads((r.OUT / 'source_manifest.json').read_text('utf-8')))
old_loco = r.old.panel_loco

def loco(ax):
    old_loco(ax)
    ax.set_xlabel('Leave-one-contrast-out AUROC')
r.old.panel_loco = loco
r.old.panel_study_flow = r.workflow

def model_sizes(ax):
    names = ['Whole atlas', 'Epithelial', 'Huaian']
    pos = [6377, 1140, 1059]
    neg = [5588, 922, 1307]
    neutral = [60144, 12690, 15517]
    import numpy as np
    totals = np.array(pos) + np.array(neg) + np.array(neutral)
    left = np.zeros(3)
    for v, label, c in [(pos, 'Scissor+', r.COLORS[1]), (neg, 'Scissor−', r.COLORS[0]), (neutral, 'Neutral', '#D9DDE3')]:
        a = np.array(v) / totals * 100
        ax.barh(names, a, left=left, color=c, label=label)
        left += a
    ax.set_xlabel('Cells within each model (%)')
    ax.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=3)
    for i, n in enumerate(totals):
        ax.text(99, i, f'n = {n:,}', ha='right', va='center')
r.old.panel_scissor_summary_cards = model_sizes

def inputs(ax):
    names = ['Whole atlas', 'Epithelium']
    ax.barh(names, [72109, 14752], color=r.COLORS[:2])
    for i, n in enumerate([72109, 14752]):
        ax.text(n + 900, i, f'{n:,}', va='center')
    ax.set_xlim(0, 88000)
    ax.set_xlabel('Single cells supplied to Scissor')
    ax.text(0.5, 1.06, 'Shared reference: 94 bulk samples / 12,334 genes', transform=ax.transAxes, ha='center')
r.old.panel_scissor_input = inputs
original_map = r.spatial_map

def spatial_map(ax, species, sample):
    original_map(ax, species, sample)
    if species == 'mouse':
        cats = sorted(r.spatial(species).full_coverage_zone.dropna().unique())
        handles = [Line2D([], [], marker='s', ls='', color=r.COLORS[i], label=str(n).split('_')[0], markersize=5) for i, n in enumerate(cats)]
        ax.legend(handles=handles, ncol=5, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.02), columnspacing=0.6, handletextpad=0.2)
r.spatial_map = spatial_map
render_original = r.render_panel

def render_panel(spec, path):
    spec = spec.copy()
    if spec['title'] in ['Whole atlas Scissor fractions', 'Cell type enrichment', 'Myeloid state selection', 'Refined epithelial selection', 'Scissor state fractions', 'Myeloid Scissor fractions', 'Multicohort cell type enrichment', 'Myeloid recovery']:
        spec['size'] = (4.4, 4.8)
        fn = spec['fn']

        def draw(ax):
            fn(ax)
            handles, labels = ax.get_legend_handles_labels()
            if labels:
                ax.legend(handles, labels, frameon=False, ncol=2, loc='upper center', bbox_to_anchor=(0.5, -0.17))
        spec['fn'] = draw
    render_original(spec, path)
r.render_panel = render_panel
r.main()
