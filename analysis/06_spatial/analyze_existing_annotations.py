# Analysis: 06_spatial
# Purpose: analyze existing annotations
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

# Original explanatory comments (retained for scientific provenance):
    # Cross-tabulation of region labels and niches, normalized within each condition.

from pathlib import Path
from itertools import combinations, product
import math
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
ROOT = Path(__file__).resolve().parents[1]
INFILE = ROOT / 'stress_refined' / 'tables' / 'cell_annotations_refined_stress.csv.gz'
OUT = ROOT / 'niche_multizone_local'
TAB = OUT / 'tables'
FIG = OUT / 'figures'
TAB.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
SAMPLE_ORDER = ['kxz1', 'kxz6', 'kxz7', 'kcz2', 'kcz3', 'kcz8', 'gxz10', 'gxz11', 'gxz12', 'gcz13', 'gcz14', 'gcz15']
NICHES = [f'Niche{i:02d}' for i in range(1, 13)]
PALETTE = ['#4E79A7', '#F28E2B', '#E15759', '#76B7B2', '#59A14F', '#EDC948', '#B07AA1', '#FF9DA7', '#9C755F', '#BAB0AC', '#2F4B7C', '#A05195']

def font(size=24, bold=False):
    choices = [Path('C:/Windows/Fonts/arialbd.ttf' if bold else 'C:/Windows/Fonts/arial.ttf'), Path('C:/Windows/Fonts/msyhbd.ttc' if bold else 'C:/Windows/Fonts/msyh.ttc')]
    for p in choices:
        if p.exists():
            return ImageFont.truetype(str(p), size)
    return ImageFont.load_default()

def text(draw, xy, s, size=24, fill='#222222', anchor=None, bold=False):
    draw.text(xy, str(s), font=font(size, bold), fill=fill, anchor=anchor)

def bh_fdr(pvals):
    p = np.asarray(pvals, float)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.minimum(q, 1)
    return out

def exact_sex_permutation(sample_table, value_col):
    observed = sample_table.groupby('condition')[value_col].mean()
    obs = float(observed['Hyperoxia'] - observed['Air'])
    null = []
    selections = list(combinations(range(6), 3))
    arrays = []
    for sx in ['Male', 'Female']:
        arrays.append(sample_table[sample_table.sex == sx].sort_values(['condition', 'sample_id'])[value_col].to_numpy())
    for a, b in product(selections, selections):
        diffs = []
        for values, chosen in [(arrays[0], a), (arrays[1], b)]:
            mask = np.zeros(6, bool)
            mask[list(chosen)] = True
            diffs.append(values[mask].mean() - values[~mask].mean())
        null.append(np.mean(diffs))
    null = np.asarray(null)
    return (obs, float(np.mean(np.abs(null) >= abs(obs) - 1e-12)), len(null))

def heat_color(v, vmin, vmax, diverging=False):
    if vmax <= vmin:
        return '#FFFFFF'
    t = min(1.0, max(0.0, (v - vmin) / (vmax - vmin)))
    if diverging:
        if t < 0.5:
            q = t * 2
            a, b = ((49, 99, 149), (247, 247, 247))
        else:
            q = (t - 0.5) * 2
            a, b = ((247, 247, 247), (178, 24, 43))
    else:
        a, b, q = ((247, 252, 245), (0, 109, 44), t)
    rgb = tuple((round(a[i] + (b[i] - a[i]) * q) for i in range(3)))
    return '#%02x%02x%02x' % rgb

def draw_heatmap(mat, path, title, row_labels=None, col_labels=None, cmap='green', fmt='.2f'):
    mat = np.asarray(mat, float)
    row_labels = list(range(mat.shape[0])) if row_labels is None else list(row_labels)
    col_labels = list(range(mat.shape[1])) if col_labels is None else list(col_labels)
    longest = max((len(str(x)) for x in row_labels)) if row_labels else 10
    cw, ch, left, top, right, bottom = (118, 52, max(360, 14 * longest), 120, 90, 230)
    W, H = (left + cw * mat.shape[1] + right, top + ch * mat.shape[0] + bottom)
    im = Image.new('RGB', (W, H), 'white')
    d = ImageDraw.Draw(im)
    text(d, (W // 2, 42), title, 34, anchor='mm', bold=True)
    diverging = cmap == 'diverging'
    if diverging:
        vmax = max(abs(np.nanmin(mat)), abs(np.nanmax(mat)), 1e-09)
        vmin = -vmax
    else:
        vmin, vmax = (float(np.nanmin(mat)), float(np.nanmax(mat)))
    for i in range(mat.shape[0]):
        text(d, (left - 12, top + i * ch + ch / 2), row_labels[i], 20, anchor='rm')
        for j in range(mat.shape[1]):
            v = mat[i, j]
            x0, y0 = (left + j * cw, top + i * ch)
            d.rectangle([x0, y0, x0 + cw, y0 + ch], fill=heat_color(v, vmin, vmax, diverging), outline='#FFFFFF')
            col = 'white' if not diverging and v > vmin + 0.7 * (vmax - vmin) else '#202020'
            text(d, (x0 + cw / 2, y0 + ch / 2), format(v, fmt), 15, fill=col, anchor='mm')
    for j, lab in enumerate(col_labels):
        x = left + j * cw + cw / 2
        text(d, (x, top + mat.shape[0] * ch + 12), lab, 18, anchor='ma')
    text(d, (left, H - 34), f'Scale: {vmin:.3f} to {vmax:.3f}', 17, fill='#555555')
    im.save(path, dpi=(300, 300))

def draw_stacked(mat, path, title, labels):
    mat = np.asarray(mat, float)
    W, H = (1800, 950)
    left, top, plot_w, plot_h = (150, 115, 1240, 650)
    im = Image.new('RGB', (W, H), 'white')
    d = ImageDraw.Draw(im)
    text(d, (W // 2, 45), title, 34, anchor='mm', bold=True)
    d.line([left, top, left, top + plot_h], fill='#333333', width=3)
    d.line([left, top + plot_h, left + plot_w, top + plot_h], fill='#333333', width=3)
    for yv in np.linspace(0, 1, 6):
        y = top + plot_h * (1 - yv)
        d.line([left, y, left + plot_w, y], fill='#DDDDDD', width=1)
        text(d, (left - 15, y), f'{yv:.1f}', 19, anchor='rm')
    bw = plot_w / (len(labels) + 2)
    for i, lab in enumerate(labels):
        x0 = left + (i + 1) * bw
        base = top + plot_h
        for j in range(mat.shape[1]):
            h = plot_h * mat[i, j]
            d.rectangle([x0, base - h, x0 + bw * 0.72, base], fill=PALETTE[j], outline='white')
            base -= h
        text(d, (x0 + bw * 0.36, top + plot_h + 18), lab, 17, anchor='ma')
    for j, name in enumerate(NICHES):
        x, y = (1435 + j % 2 * 180, 145 + j // 2 * 70)
        d.rectangle([x, y, x + 28, y + 28], fill=PALETTE[j])
        text(d, (x + 40, y + 14), name, 18, anchor='lm')
    text(d, (60, top + plot_h / 2), 'Fraction', 22, anchor='mm')
    im.save(path, dpi=(300, 300))

def draw_effects(stats, path, label_map):
    stats = stats.sort_values('log2FC_Hyperoxia_vs_Air')
    W, H = (1650, 980)
    left, top, plot_w, row_h = (460, 110, 900, 62)
    im = Image.new('RGB', (W, H), 'white')
    d = ImageDraw.Draw(im)
    text(d, (W // 2, 42), 'Niche abundance: Hyperoxia versus Air', 34, anchor='mm', bold=True)
    lim = max(1.0, np.max(np.abs(stats.log2FC_Hyperoxia_vs_Air)) * 1.15)
    xzero = left + plot_w / 2
    d.line([xzero, top - 20, xzero, top + row_h * len(stats)], fill='#222222', width=2)
    for i, r in enumerate(stats.itertuples()):
        y = top + i * row_h + row_h / 2
        lab = f'{r.feature}: {label_map[r.feature]}'
        text(d, (left - 18, y), lab, 18, anchor='rm')
        x = xzero + r.log2FC_Hyperoxia_vs_Air / (2 * lim) * plot_w
        color = '#C44E52' if r.log2FC_Hyperoxia_vs_Air > 0 else '#4C72B0'
        rad = 8 + 20 * max(0, min(1, -math.log10(max(r.permutation_p_two_sided, 0.0001)) / 2))
        d.line([xzero, y, x, y], fill=color, width=6)
        d.ellipse([x - rad, y - rad, x + rad, y + rad], fill=color, outline='white', width=2)
        text(d, (left + plot_w + 26, y), f'FDR {r.BH_FDR:.3f}', 17, anchor='lm')
    for val in np.linspace(-lim, lim, 5):
        x = xzero + val / (2 * lim) * plot_w
        text(d, (x, top + row_h * len(stats) + 30), f'{val:.1f}', 18, anchor='ma')
    text(d, (left + plot_w / 2, H - 40), 'log2 fold change', 22, anchor='mm')
    im.save(path, dpi=(300, 300))

def main():
    use = ['cell_id', 'sample_id', 'condition', 'sex', 'deconv_celltype', 'niche', 'hypoxia_region_refined', 'oxidative_region_refined', 'stress_zone_refined']
    d = pd.read_csv(INFILE, usecols=use)
    d['sample_id'] = pd.Categorical(d.sample_id, SAMPLE_ORDER, ordered=True)
    d['niche'] = pd.Categorical(d.niche, NICHES, ordered=True)
    design = d[['sample_id', 'condition', 'sex']].drop_duplicates().sort_values('sample_id')
    counts = pd.crosstab(d.sample_id, d.niche).reindex(index=SAMPLE_ORDER, columns=NICHES, fill_value=0)
    props = counts.div(counts.sum(axis=1), axis=0)
    counts.to_csv(TAB / 'niche_cell_counts_by_sample.csv')
    props.to_csv(TAB / 'niche_proportions_by_sample.csv')
    ctab = pd.crosstab(d.niche, d.deconv_celltype).reindex(index=NICHES, fill_value=0)
    cprop = ctab.div(ctab.sum(axis=1), axis=0)
    cprop.to_csv(TAB / 'niche_celltype_composition.csv')
    labels = {}
    rows = []
    for n in NICHES:
        top = cprop.loc[n].sort_values(ascending=False).head(3)
        labels[n] = ' + '.join(top.index[:2])
        for rank, (ct, val) in enumerate(top.items(), 1):
            rows.append({'niche': n, 'rank': rank, 'celltype': ct, 'fraction': val})
    pd.DataFrame(rows).to_csv(TAB / 'niche_top_celltypes.csv', index=False)
    stats = []
    design_idx = design.set_index('sample_id')
    for n in NICHES:
        z = props[[n]].rename(columns={n: 'value'}).join(design_idx)
        air = z[z.condition == 'Air'].value
        hyp = z[z.condition == 'Hyperoxia'].value
        diff, p, perms = exact_sex_permutation(z.reset_index(), 'value')
        stats.append({'feature': n, 'label': labels[n], 'Air_mean': air.mean(), 'Hyperoxia_mean': hyp.mean(), 'Hyperoxia_minus_Air': diff, 'log2FC_Hyperoxia_vs_Air': np.log2((hyp.mean() + 1e-05) / (air.mean() + 1e-05)), 'permutation_p_two_sided': p, 'permutations': perms, 'Air_max': air.max(), 'Hyperoxia_min': hyp.min(), 'Air_samples_present_gt0.5pct': int((air > 0.005).sum()), 'Hyperoxia_samples_present_gt0.5pct': int((hyp > 0.005).sum())})
    stats = pd.DataFrame(stats)
    stats['BH_FDR'] = bh_fdr(stats.permutation_p_two_sided)
    stats['BPD_unique_operational'] = (stats.Air_max < 0.001) & (stats.Hyperoxia_mean > 0.01) & (stats['Hyperoxia_samples_present_gt0.5pct'] >= 3)
    stats.to_csv(TAB / 'niche_Hyperoxia_vs_Air_exact_permutation.csv', index=False)
    stress_rows = []
    for sid in SAMPLE_ORDER:
        for n in NICHES:
            x = d[(d.sample_id == sid) & (d.niche == n)]
            stress_rows.append({'sample_id': sid, 'niche': n, 'n_cells': len(x), 'hypoxia_fraction': x.hypoxia_region_refined.mean(), 'oxidative_fraction': x.oxidative_region_refined.mean(), 'both_fraction': (x.hypoxia_region_refined & x.oxidative_region_refined).mean()})
    stress = pd.DataFrame(stress_rows).merge(design.astype({'sample_id': str}), on='sample_id')
    stress.to_csv(TAB / 'stress_region_fraction_within_niche_by_sample.csv', index=False)
    stress_mean = stress.groupby(['condition', 'niche'])[['hypoxia_fraction', 'oxidative_fraction', 'both_fraction']].mean()
    stress_mean.to_csv(TAB / 'stress_region_fraction_within_niche_group_mean.csv')
    stress_stats = []
    for n in NICHES:
        z0 = stress[stress.niche == n].copy()
        for metric in ['hypoxia_fraction', 'oxidative_fraction', 'both_fraction']:
            z = z0[z0.n_cells >= 100].copy()
            if len(z) == 12 and z.groupby('sex').size().eq(6).all():
                diff, p, perms = exact_sex_permutation(z, metric)
                means = z.groupby('condition')[metric].mean()
                stress_stats.append({'niche': n, 'label': labels[n], 'metric': metric, 'Air_mean': means['Air'], 'Hyperoxia_mean': means['Hyperoxia'], 'Hyperoxia_minus_Air': diff, 'permutation_p_two_sided': p, 'permutations': perms, 'all_samples_niche_cells_ge_100': True})
            else:
                stress_stats.append({'niche': n, 'label': labels[n], 'metric': metric, 'Air_mean': z0[z0.condition == 'Air'][metric].mean(), 'Hyperoxia_mean': z0[z0.condition == 'Hyperoxia'][metric].mean(), 'Hyperoxia_minus_Air': z0[z0.condition == 'Hyperoxia'][metric].mean() - z0[z0.condition == 'Air'][metric].mean(), 'permutation_p_two_sided': np.nan, 'permutations': 0, 'all_samples_niche_cells_ge_100': False})
    stress_stats = pd.DataFrame(stress_stats)
    ok = stress_stats.permutation_p_two_sided.notna()
    stress_stats['BH_FDR'] = np.nan
    stress_stats.loc[ok, 'BH_FDR'] = bh_fdr(stress_stats.loc[ok, 'permutation_p_two_sided'])
    stress_stats.to_csv(TAB / 'stress_program_Hyperoxia_vs_Air_within_niche.csv', index=False)
    zn = pd.crosstab([d.condition, d.stress_zone_refined], d.niche, normalize='index').reindex(columns=NICHES, fill_value=0)
    zn.to_csv(TAB / 'stress_zone_niche_composition.csv')
    draw_stacked(props.to_numpy(), FIG / 'niche_proportions_by_sample_stacked.png', 'Spatial niche composition by biological sample', SAMPLE_ORDER)
    draw_heatmap(props.to_numpy(), FIG / 'niche_proportions_by_sample_heatmap.png', 'Spatial niche fractions', SAMPLE_ORDER, NICHES, fmt='.2f')
    top_cts = cprop.mean(axis=0).sort_values(ascending=False).head(16).index
    short_ct = {x: x.replace('Vascular Endothelial', 'Vasc.Endo').replace('Lymphatic Endothelial', 'Lymph.Endo').replace('Alveolar Macrophages', 'Alv.Macro').replace('TransitionalAT2', 'Trans.AT2').replace('Myofibroblast', 'Myofib').replace('Mesothelial', 'Mesoth.') for x in top_cts}
    draw_heatmap(cprop[top_cts].to_numpy(), FIG / 'niche_celltype_composition_heatmap.png', 'Cell-type composition of spatial niches', [f'{n}: {labels[n]}' for n in NICHES], [short_ct[x] for x in top_cts], fmt='.2f')
    draw_effects(stats, FIG / 'niche_Hyperoxia_vs_Air_effects.png', labels)
    smat = []
    srows = []
    for cond in ['Air', 'Hyperoxia']:
        g = stress_mean.loc[cond]
        for metric in ['hypoxia_fraction', 'oxidative_fraction', 'both_fraction']:
            smat.append(g[metric].reindex(NICHES).to_numpy())
            srows.append(f"{cond} | {metric.replace('_fraction', '')}")
    draw_heatmap(np.vstack(smat), FIG / 'stress_programs_by_niche_heatmap.png', 'Stress-program burden within each niche', srows, NICHES, fmt='.2f')
    summary = pd.DataFrame({'item': ['cells', 'samples', 'niches', 'significant_niches_FDR_lt_0.05', 'operational_BPD_unique_niches'], 'value': [len(d), len(SAMPLE_ORDER), len(NICHES), int((stats.BH_FDR < 0.05).sum()), int(stats.BPD_unique_operational.sum())]})
    summary.to_csv(TAB / 'analysis_summary.csv', index=False)
    print(summary.to_string(index=False))
    print(stats.sort_values('BH_FDR').to_string(index=False))
if __name__ == '__main__':
    main()
