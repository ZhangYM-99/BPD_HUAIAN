"""Readable entry point for the outlier-excluded NicheScope analysis.

Provide the installed NicheScope source directory through PYTHONPATH. Its API
must expose niche_detection.nichescope_share, as in the original analysis.
"""
import argparse
import json
from pathlib import Path

from spatial_statistics import summarize_mcn, write_csv

SAMPLES = ['kxz1', 'kxz6', 'kxz7', 'kcz2', 'kcz3', 'kcz8',
           'gxz10', 'gxz11', 'gcz13', 'gcz14', 'gcz15']
TARGETS = ['Fibroblast', 'AT1', 'AT2', 'Alveolar Macrophages', 'Mono/Macro']
PARAMETERS = dict(sigma=20, cutoff=0.05, n_hvg=1500, max_cand_genes=300,
                  cov_thres=0.05, cov_test_null=False, use_cov_test_genes=True,
                  cca_comp=6, px=0.6, pz=0.5, sort_comp_by_corr=True,
                  cell_id_key='cell_id', cell_type_key='cell_type',
                  sub_cell_type_key='sub_cell_type')


def rank_variable_genes(adata):
    """Preserve the original variance/(mean + 0.05) ranking."""
    import numpy as np
    matrix = adata.X.tocsr()
    average = np.asarray(matrix.mean(0)).ravel()
    variance = np.maximum(np.asarray(matrix.power(2).mean(0)).ravel() - average ** 2, 0)
    score = variance / (average + 0.05)
    ranks = np.empty(adata.n_vars, dtype=int)
    ranks[np.argsort(-score)] = np.arange(adata.n_vars)
    adata.var['highly_variable_rank'] = ranks


def prepare_data(path):
    """Retain the 11 study sections; prevent cross-section spatial neighbors."""
    import numpy as np
    import pandas as pd
    import scanpy as sc
    full = sc.read_h5ad(path)
    full = full[full.obs.sample_id.astype(str) != 'gxz12'].copy()
    if set(full.obs.sample_id.astype(str)) != set(SAMPLES):
        raise ValueError('Input sample IDs differ from the archived 11-section design')
    full.obs['cell_id'] = full.obs_names.astype(str)
    for column in ['cell_type', 'sub_cell_type']:
        full.obs[column] = pd.Categorical(full.obs.deconv_celltype.astype(str))
    coordinates = np.asarray(full.obsm['spatial'], dtype=float).copy()
    for index, sample in enumerate(SAMPLES):
        coordinates[full.obs.sample_id.astype(str) == sample, 0] += index * 100000
    full.obs['x'], full.obs['y'] = coordinates[:, 0], coordinates[:, 1]
    full.layers['counts'] = full.X.copy()
    sc.pp.normalize_total(full, target_sum=1e4)
    sc.pp.log1p(full)
    groups = [full[full.obs.condition.astype(str) == condition].copy()
              for condition in ['Air', 'Hyperoxia']]
    for group in groups:
        for column in ['cell_type', 'sub_cell_type']:
            group.obs[column] = group.obs[column].cat.remove_unused_categories()
        rank_variable_genes(group)
    return full, groups[0], groups[1]


def fit_target(air, hyperoxia, target):
    """Use the original single fallback only if the primary model returns None."""
    from niche_detection import nichescope_share
    parameters = PARAMETERS.copy()
    model = nichescope_share(air, hyperoxia, target, **parameters)
    if model is not None:
        return model, parameters, False
    parameters.update(n_hvg=600, use_cov_test_genes=False, max_cand_genes=None)
    model = nichescope_share(air, hyperoxia, target, **parameters)
    if model is None:
        raise RuntimeError(f'NicheScope failed for {target}')
    return model, parameters, True


def collect_scores(model, full):
    """Match scores to sample metadata by cell identity, never row order."""
    import pandas as pd
    scores = pd.concat([model['score_df1'].assign(condition='Air'),
                        model['score_df2'].assign(condition='Hyperoxia')], ignore_index=True)
    metadata = full.obs[['sample_id', 'sex', 'condition']].copy()
    metadata['cell_id'] = full.obs_names.astype(str)
    scores = scores.merge(metadata, on=['cell_id', 'condition'], how='left', validate='one_to_one')
    if scores[['sample_id', 'sex']].isna().any().any():
        raise ValueError('Score cells could not be matched to sample metadata')
    return scores


def summarize_scores(scores, components, target):
    """Air q90 is pooled across target cells; sample fractions use >= including ties."""
    rows = []
    for component in components:
        column = 'S_' + component
        threshold = float(scores.loc[scores.condition == 'Air', column].quantile(0.90))
        for sample in SAMPLES:
            group = scores[scores.sample_id.astype(str) == sample]
            if group.empty:
                raise ValueError(f'No {target} score cells for {sample}')
            rows.append(dict(target_cell=target, sample_id=sample, component=component,
                             threshold_Air_q90=threshold, target_cells=len(group),
                             mean_score=float(group[column].mean()),
                             median_score=float(group[column].median()),
                             high_fraction=float((group[column] >= threshold).mean()),
                             condition=str(group.condition.iloc[0]), sex=str(group.sex.iloc[0])))
    return rows


def export_target(model, scores, rows, target, parameters, fallback, output):
    """Export coefficients and all components; do not force a sixth component."""
    import pandas as pd
    safe = target.replace(' ', '_').replace('/', '_')
    for key, label in [('udf', 'gene'), ('vdf', 'celltype')]:
        model[key].to_csv(output / f'{safe}_MCN_{label}_coefficients.csv')
    pd.DataFrame({'component': list(model['udf'].columns), 'CCA_correlation': model['cors'],
                  'scaling_d': model['ds']}).to_csv(output / f'{safe}_MCN_correlations.csv', index=False)
    pd.DataFrame({'gene': model['cca_genes']}).to_csv(output / f'{safe}_candidate_genes.csv', index=False)
    if model.get('cov_target') is not None:
        model['cov_target'].to_csv(output / f'{safe}_candidate_gene_covariance_test.csv')
    scores.to_csv(output / f'{safe}_cell_MCN_scores.csv.gz', index=False)
    write_csv(output / f'{safe}_MCN_burden_no_gxz12.csv', rows)
    summary = dict(target=target, excluded_sample='gxz12', params=parameters,
                   fallback=fallback, components=list(model['udf'].columns))
    (output / f'{safe}_run_summary.json').write_text(json.dumps(summary, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--targets', nargs='+', choices=TARGETS, default=TARGETS)
    args = parser.parse_args()
    import numpy as np
    np.random.seed(20261011)
    args.output.mkdir(parents=True, exist_ok=True)
    full, air, hyperoxia = prepare_data(args.input)
    all_rows = []
    for target in args.targets:
        model, parameters, fallback = fit_target(air, hyperoxia, target)
        scores = collect_scores(model, full)
        rows = summarize_scores(scores, list(model['udf'].columns), target)
        export_target(model, scores, rows, target, parameters, fallback, args.output)
        all_rows.extend(rows)
    # Global FDR covers only the targets run together; manuscript inference used all five.
    write_csv(args.output / 'all_MCN_statistics.csv', summarize_mcn(all_rows))


if __name__ == '__main__':
    main()
