"""Sample-level exact inference used by the revised manuscript.

Only the Python standard library is required. Both the observed and permuted
statistics use pooled group means, even when sex-specific group sizes differ.
"""
import argparse
import csv
import itertools
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean


def bh_adjust(p_values):
    """Benjamini–Hochberg adjusted P values, returned in input order."""
    count = len(p_values)
    adjusted = [0.0] * count
    running_minimum = 1.0
    ranked = sorted(range(count), key=p_values.__getitem__)
    for rank in range(count, 0, -1):
        index = ranked[rank - 1]
        running_minimum = min(running_minimum, p_values[index] * count / rank)
        adjusted[index] = running_minimum
    return adjusted


def exact_stratified_test(rows, metric):
    """Enumerate labels within sex; keep each stratum's original case count.

    Each row must represent one independent sample for one target/component.
    Missing/nonfinite measurements are rejected rather than silently imputed.
    """
    samples = [row['sample_id'] for row in rows]
    if len(samples) != len(set(samples)):
        raise ValueError('Duplicate sample IDs within one statistical comparison')
    values = [float(row[metric]) for row in rows]
    if not all(math.isfinite(value) for value in values):
        raise ValueError('Nonfinite sample measurements')
    conditions = {row['condition'] for row in rows}
    if conditions != {'Air', 'Hyperoxia'}:
        raise ValueError('Expected both Air and Hyperoxia')
    controls = [float(r[metric]) for r in rows if r['condition'] == 'Air']
    cases = [float(r[metric]) for r in rows if r['condition'] == 'Hyperoxia']
    observed = mean(cases) - mean(controls)

    strata = defaultdict(list)
    for row in rows:
        strata[row['sex']].append(row)
    blocks = [sorted(group, key=lambda r: r['sample_id']) for group in strata.values()]
    choices = []
    for block in blocks:
        case_count = sum(row['condition'] == 'Hyperoxia' for row in block)
        choices.append(list(itertools.combinations(range(len(block)), case_count)))

    extreme = total = 0
    for allocation in itertools.product(*choices):
        permuted_cases, permuted_controls = [], []
        for block, selected in zip(blocks, allocation):
            selected = set(selected)
            for index, row in enumerate(block):
                destination = permuted_cases if index in selected else permuted_controls
                destination.append(float(row[metric]))
        difference = mean(permuted_cases) - mean(permuted_controls)
        extreme += abs(difference) >= abs(observed) - 1e-12
        total += 1
    return observed, extreme / total, total


def read_csv(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def grouped_rows(rows, columns):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[column] for column in columns)].append(row)
    return groups


def add_fdr(rows, group_columns, output_column):
    """Adjust within the explicitly specified family; never the displayed subset."""
    for group in grouped_rows(rows, group_columns).values():
        adjusted = bh_adjust([float(row['p_exact']) for row in group])
        for row, value in zip(group, adjusted):
            row[output_column] = value


def summarize_mcn(rows):
    """Return both score-mean and high-fraction inference for every component."""
    result = []
    for (target, component), group in grouped_rows(rows, ['target_cell', 'component']).items():
        for metric in ['mean_score', 'high_fraction']:
            difference, p_value, permutations = exact_stratified_test(group, metric)
            averages = {condition: mean(float(r[metric]) for r in group if r['condition'] == condition)
                        for condition in ['Air', 'Hyperoxia']}
            result.append(dict(target_cell=target, component=component, metric=metric,
                               Air_mean=averages['Air'], Hyperoxia_mean=averages['Hyperoxia'],
                               Hyperoxia_minus_Air=difference, p_exact=p_value,
                               permutations=permutations))
    add_fdr(result, ['target_cell', 'metric'], 'BH_FDR_within_target')
    add_fdr(result, ['metric'], 'BH_FDR_global')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', required=True, type=Path)
    parser.add_argument('--pattern', default='*_MCN_burden_no_gxz12.csv')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    files = sorted(args.input_dir.glob(args.pattern))
    if not files:
        parser.error('No sample-level burden tables matched the pattern')
    rows = [row for path in files for row in read_csv(path)]
    write_csv(args.output, summarize_mcn(rows))


if __name__ == '__main__':
    main()
