#!/usr/bin/env python3
"""Trace selected README numbers to archived summaries without running analyses."""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import re
import sys
from contextlib import redirect_stdout
from pathlib import Path

from verify_release import MANIFEST, ROOT, sha256, verify


def require(condition, message):
    if not condition:
        raise ValueError(message)


def one(rows, **match):
    hits = [r for r in rows if all(r[k] == v for k, v in match.items())]
    require(len(hits) == 1, f'expected one row for {match}, found {len(hits)}')
    return hits[0]


def count(value):
    require(type(value) in (int, str) and re.fullmatch(r'[0-9]+', str(value)), 'invalid count')
    return int(value)


def read_table(text, delimiter):
    reader = csv.DictReader(io.StringIO(text), delimiter=delimiter, strict=True)
    fields = reader.fieldnames
    require(fields and len(set(fields)) == len(fields), 'missing or duplicate header')
    rows = list(reader)
    require(rows and all(None not in r and None not in r.values() for r in rows), 'ragged or empty table')
    return rows


def benchmark(text):
    """Match the published unthresholded row. The two true-positive columns differ."""
    header, rule, *body = text.splitlines()
    keys = header.split()
    require(keys == ['Threshold', 'True-pos-baseline', 'True-pos-call', 'False-pos',
                     'False-neg', 'Precision', 'Sensitivity', 'F-measure'], 'unexpected columns')
    require(set(rule) == {'-'}, 'table separator missing')
    rows = [line.split() for line in body if line.strip()]
    require(all(len(r) == len(keys) for r in rows), 'ragged benchmark')
    row = one([dict(zip(keys, r)) for r in rows], Threshold='None')
    result = {}
    for name, true_key, false_key in [('Precision', 'True-pos-call', 'False-pos'),
                                      ('Sensitivity', 'True-pos-baseline', 'False-neg')]:
        tp, other = count(row[true_key]), count(row[false_key])
        require(tp + other and f'{tp / (tp + other):.4f}' == row[name], f'inconsistent {name}')
        result[name.lower()] = float(row[name])
    return result


def audit(root: Path):
    listed = {line[66:] for line in (root / MANIFEST).read_text('utf-8').splitlines()}
    inputs = {}
    records = []

    def read(path):
        require(path in listed, f'{path} absent from manifest')
        p = root / path
        inputs[path] = sha256(p)
        return p.read_text('utf-8')

    def table(path):
        return read_table(read(path), '\t' if path.endswith('.tsv') else ',')

    summary = read('README.md').splitlines()
    inputs.clear()

    def record(key, marker, fragments, facts, limit):
        lines = [i for i, line in enumerate(summary, 1) if line.startswith(marker)]
        require(len(lines) == 1, f'{key}: summary missing or repeated')
        text = summary[lines[0]-1]
        for fragment in fragments:
            require(fragment in text, f'{key}: README line {lines[0]} must include {fragment!r}')
        records.append(dict(id=key, readme_line=lines[0], files=dict(inputs),
                            reported=facts, scope=limit))
        inputs.clear()

    base = '03-gulf-pgx/'
    readings = table(base + 'emirati_2024_conflicting_readings.csv')
    abstract = one(readings, source_reading='abstract')
    graphic = one(readings, source_reading='figure4_center')
    a = re.fullmatch(r'n=(\d+) of N=(\d+)', abstract['reported_value'])
    b = re.fullmatch(r'PM ([0-9.]+)% \+ IM ([0-9.]+)%', graphic['reported_value'])
    require(a and b, 'source formats changed')
    n, total = map(count, a.groups())
    poor, intermediate = map(float, b.groups())
    require(0 < n <= total and 0 <= poor <= 100 - intermediate <= 100, 'invalid source values')
    rate, shown = 100 * n / total, poor + intermediate
    require(abstract['exact_count_available'] == 'yes' and graphic['exact_count_available'] == 'no'
            and abstract['derived_unit'] == graphic['derived_unit'] == 'percent'
            and round(rate, 4) == float(abstract['derived_value'])
            and round(shown, 1) == float(graphic['derived_value'])
            and round(rate, 1) != round(shown, 1), 'review the two conflicting readings')
    record('emirati_readings', '**How many', [
        f'{total} healthy', f'reports {n} intermediate', f'({rate:.2f}%)',
        f'{intermediate}% intermediate plus {poor}% poor ({shown:.1f}%)'],
        dict(abstract_n=n, denominator=total, abstract_percent=round(rate, 4),
             figure_percent=round(shown, 1), figure_n=None, conflict=True),
        'Discrepancy retained. The figure gives rounded percentages without exact counts.')

    qatar = table(base + 'qatar_2022_table1_focused.csv')
    im, pm = [one(qatar, gene='CYP2C19', phenotype_or_genotype=k + ' metabolizer')
              for k in ('Intermediate', 'Poor')]
    i, p, total = count(im['source_n']), count(pm['source_n']), count(im['denominator_qgp'])
    require(0 < i + p <= total == count(pm['denominator_qgp']), 'inconsistent table denominator')
    per_thousand = round(1000 * (i + p) / total, 1)
    record('qatar_counts', '| [Gulf pharmacogenomics]', [
        f'{i:,} intermediate and {p:,} poor metabolizers among {total:,} participants',
        f'{per_thousand} per 1,000'], dict(intermediate=i, poor=p, denominator=total,
        per_thousand=per_thousand), 'Cohort counts only. No prescription changes were measured.')

    mapping = table('01-rnaseq/results/mapping_validation.tsv')
    selected = one([r for r in mapping if r['decision'].startswith('selected:')])
    run = one(table('01-rnaseq/results/run_summary.tsv'))
    size, used, excluded, left, right, hits, up, down = [count(run[s]) for s in (
        'input_samples', 'analyzed_samples', 'excluded_unlabeled_samples', 'subtype_A',
        'subtype_B', 'significant_padj_lt_005_abs_lfc_ge_1', 'significant_up_in_A',
        'significant_up_in_B')]
    require(count(selected['n']) == size == used + excluded and used == left + right
            and hits == up + down, 'summary subtotals disagree')
    record('sample_accounting', '| [Spinal ependymoma', [
        f'of {size} count columns', f'**{hits} genes** in {used} subtype-labelled tumors',
        f'{up} higher in A and {down} higher in B'], dict(input=size, included=used,
        excluded=excluded, reported_total=hits, higher_A=up, higher_B=down),
        'Checks totals in the archived reports. The sample mapping was not independently verified.')

    for key, path, title, extra in (
        ('chromosome_summary', 'chr21/rtg_summary.txt', 'benchmark', True),
        ('interval_summary', 'native-pilot/benchmark/rtg-vcfeval.summary.txt', 'workflow', False),
    ):
        result = benchmark(read('02-germline/results/' + path))
        precision = f"{result['precision']:.2%} precision"
        phrase = (f"{title}](02-germline/results/{path}) reports **{precision} and "
                  f"{result['sensitivity']:.2%} sensitivity" if extra else
                  f'{title}](02-germline/results/{path}) had **{precision}')
        record(key, '| [GIAB benchmark', [phrase], result,
               'Unthresholded row only. The two benchmarks have different scopes.')

    pca = one(table('02-germline/results/autosomal-pca/summary.tsv'))
    participants, retained, chromosomes = [count(pca[k]) for k in ('samples', 'post_prune', 'autosomes')]
    record('population_summary', '| [GIAB benchmark', [
        f'{participants:,} people and {retained:,} LD-pruned SNPs across {chromosomes} autosomes'],
        dict(samples=participants, retained=retained, autosomes=chromosomes),
        'Descriptive dimensions of a separate archived summary.')

    queue = table('04-ctga/demo_review_queue.tsv')
    require(len(queue) == len({r['variant_id'] for r in queue if r['variant_id'].strip()}) == 2
            and all(r['clinical_classification'] == 'not assigned' and r['acmg_codes_applied'] == 'none'
                    for r in queue), 'demo scope changed')
    record('review_queue', '| [CTGA source audit', ['two independent', 'No clinical classifications'],
           dict(rows=len(queue), assigned=0), 'Queue only. Source provenance needs independent review.')

    primary = json.loads(read('05-onek1k/validation/primary.json'))
    pooled = table('05-onek1k/validation/pooled_metrics.csv')
    raw, scaled = [one(pooled, model=m) for m in ('uncalibrated', 'temperature_scaled')]
    donors, cells = count(primary['n_donors']), count(primary['n_cells'])
    diff = primary['cal_minus_uncal_log_loss']
    low, high = primary['donor_bootstrap_95pct']
    require(all(type(v) in (int, float) and math.isfinite(v) for v in (diff, low, high))
            and 0 < donors <= cells == count(raw['n_cells']) == count(scaled['n_cells'])
            and primary['independent_of_pilot_donors'] is True and low < 0 < high
            and low <= diff <= high and math.isclose(diff, float(scaled['log_loss']) -
            float(raw['log_loss']), rel_tol=0, abs_tol=1e-12), 'follow-up summaries disagree')
    record('follow_up', '| [OneK1K donor-held-out', [
        f'{donors} different donors and {cells:,} cells', f'change of {diff:+.6f}',
        f'interval −{abs(low):.6f} to {high:+.6f}', 'did not confirm'], dict(donors=donors,
        cells=cells, change=diff, interval=[low, high], interval_includes_zero=True),
        'The pooled difference agrees. No resampling or independent donor check was performed.')
    return dict(schema_version=1, manifest_sha256=sha256(root / MANIFEST),
                scope='Internal consistency of selected reported numbers only. AI-assisted draft.',
                records=records)


def main(root=ROOT):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', action='store_true', help='emit a machine-readable report on success')
    args = parser.parse_args()
    with redirect_stdout(io.StringIO()):
        if verify(root):
            return 1
    try:
        result = audit(root)
    except (OSError, ValueError, KeyError, TypeError, csv.Error, OverflowError) as error:
        print(f'Snapshot review failed: {error}', file=sys.stderr)
        return 1
    if args.json:
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    else:
        print(result['scope'])
        for entry in result['records']:
            print(f"README:{entry['readme_line']} {entry['id']}  {entry['scope']}")
            print('  ' + json.dumps(entry['reported'], sort_keys=True))
    return 0


if __name__ == '__main__':
    sys.exit(main())
