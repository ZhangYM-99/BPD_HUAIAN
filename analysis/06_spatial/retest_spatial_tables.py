"""Reproduce corrected niche, program and MCN P/FDR tables from sample summaries."""
import argparse
import shutil
from pathlib import Path
from spatial_statistics import read_csv, write_csv, grouped_rows, exact_stratified_test, add_fdr


def retest(template, measurements, key_columns, metric_column=None, fixed_metric=None):
    """Retain original descriptive columns while replacing inferential results."""
    groups = grouped_rows(measurements, key_columns)
    for row in template:
        key = tuple(row[column] for column in key_columns)
        metric = fixed_metric or row[metric_column]
        difference, p_value, permutations = exact_stratified_test(groups[key], metric)
        if abs(difference - float(row['Hyperoxia_minus_Air'])) > 1e-10:
            raise ValueError(f'Observed effect does not match archived summary: {key}')
        row['p_exact'] = p_value
        # The original niche/program schema need not contain a permutation count.
        if 'permutations' in row:
            row['permutations'] = permutations
    return template


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables', required=True, type=Path,
                        help='Original corrected_tables directory (before permutation retesting)')
    parser.add_argument('--program-burden', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if args.tables.resolve() == args.output.resolve():
        parser.error('Output must differ from the original tables directory')
    args.output.mkdir(parents=True, exist_ok=True)
    programs = [r for r in read_csv(args.program_burden) if r['sample_id'] != 'gxz12']
    design = {r['sample_id']: r['sex'] for r in programs}

    niches = read_csv(args.tables / 'niche_sample_proportions_no_gxz12.csv')
    for row in niches:
        row.setdefault('sex', design[row['sample_id']])
    niche_stats = retest(read_csv(args.tables / 'niche_statistics_no_gxz12.csv'),
                         niches, ['niche'], fixed_metric='fraction')
    add_fdr(niche_stats, [], 'BH_FDR')
    write_csv(args.output / 'niche_statistics_no_gxz12.csv', niche_stats)

    program_stats = retest(read_csv(args.tables / 'spatial_program_statistics_no_gxz12.csv'),
                           programs, ['program'], metric_column='metric')
    add_fdr(program_stats, ['metric'], 'BH_FDR')
    write_csv(args.output / 'spatial_program_statistics_no_gxz12.csv', program_stats)

    burden_files = sorted(args.tables.glob('*_MCN_burden_no_gxz12.csv'))
    burden = [row for path in burden_files for row in read_csv(path)]
    mcn_stats = retest(read_csv(args.tables / 'all_MCN_statistics_no_gxz12.csv'),
                      burden, ['target_cell', 'component'], metric_column='metric')
    add_fdr(mcn_stats, ['target_cell', 'metric'], 'BH_FDR_within_target')
    add_fdr(mcn_stats, ['metric'], 'BH_FDR_global')
    write_csv(args.output / 'all_MCN_statistics_no_gxz12.csv', mcn_stats)
    for path in args.tables.glob('*.csv'):
        destination = args.output / path.name
        if not destination.exists():
            shutil.copy2(path, destination)


if __name__ == '__main__':
    main()
