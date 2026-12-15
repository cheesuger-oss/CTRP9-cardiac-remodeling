"""Recover two marginal bootstrap intervals from the original analysis and import the archived adult result."""
import csv
import json
import hashlib
from pathlib import Path
from collections import Counter

import numpy as np

out = Path(__file__).resolve().parent
analysis = out.parents[1]
source = analysis / 'ecm_followup'
adult = analysis / 'jmcc_focused_check'
inputs = [source / 'human.py', adult / 'adult.py']


def table(path):
    inputs.append(path)
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def adjusted(data, indices, groups):
    # Fixed scores. Resample paired rows and recenter both quantities within each stratum.
    x, y = (column[indices].copy() for column in data.T)
    for group in np.unique(groups):
        mask = groups == group
        for a in (x, y):
            a[:, mask] -= a[:, mask].mean(1, keepdims=True)
    x -= x.mean(1, keepdims=True)
    y -= y.mean(1, keepdims=True)
    return (x*y).sum(1) / np.sqrt((x*x).sum(1) * (y*y).sum(1))


def original_draws(label, expected, rng):
    rows = table(source / ('1_' + label + '.tsv'))
    g = np.array([row['group'] for row in rows])
    assert Counter(g) == expected
    n = len(g)
    assert len({row['sample'] for row in rows}) == n
    if label == 'RV':
        assert len({row['donor_unit'] for row in rows}) == n
    pair = np.asarray([[row['shared'], row['target']] for row in rows], dtype=float)
    assert np.isfinite(pair).all()
    indices = np.tile(np.arange(n), (5000, 1))
    for group in np.unique(g):
        mask = g == group
        indices[:, mask] = rng.choice(np.where(mask)[0], (len(indices), mask.sum()))
    r = adjusted(pair, np.arange(n)[None, :], g)[0]
    design = (g[:, None] == np.unique(g)).astype(float)
    resid = pair - design @ np.linalg.lstsq(design, pair, rcond=None)[0]
    np.testing.assert_allclose(np.corrcoef(resid.T)[0, 1], r, rtol=0, atol=1e-12)
    draws = adjusted(pair, indices, g)
    assert np.isfinite(draws).all()
    return n, r, draws


def main():
    genes = [item['gene'] for item in table(analysis / 'wgcna_ECM_module_overlap_shared_genes.tsv')]
    assert len(set(genes)) == len(genes) == 11 and 'C1QTNF9' not in genes
    [record] = [row for row in table(source / '1_compare.tsv')
                if row['score'] == 'shared' and row['adjusted'] == 'True']
    rng = np.random.default_rng(914)
    points, draws = [], []
    for display, key, counts in [('TOF', 'RV', {'TOF': 22, 'NH': 4}),
                                 ('LV', 'LV', {'NF': 136, 'ICM': 95, 'DCM': 82})]:
        n, r, sim = original_draws(key, counts, rng)
        np.testing.assert_allclose(r, float(record[key]), rtol=0, atol=1e-12)
        points.append([display, n, r, *np.percentile(sim, [2.5, 97.5]), len(sim), 'diagnosis'])
        draws.append(sim)
    # Validate the archived RV minus LV contrast only. It does not supply the plotted limits.
    contrast = np.percentile(draws[0] - draws[1], [2.5, 97.5])
    np.testing.assert_allclose(contrast, [float(record['lo']), float(record['hi'])], rtol=0, atol=1e-12)
    [a] = [row for row in table(adult / 'primary.tsv') if row['endpoint'] == 'target_slope_per_score']
    inputs.append(adult / 'runtime.json')
    runtime = json.loads(inputs[-1].read_text())
    assert runtime['bootstrap_failed'] == 0 and runtime['bootstrap_valid'] == 10000
    counts = {item['group']: int(item['n']) for item in table(adult / 'raw_direction.tsv')}
    assert counts == {'pRV': 73, 'RVF': 32} and int(a['n']) == sum(counts.values())
    assert float(a['r_lo']) <= float(a['partial_r']) <= float(a['r_hi'])
    points.append(['adult', int(a['n']), float(a['partial_r']), float(a['r_lo']), float(a['r_hi']),
                   runtime['bootstrap_valid'], 'RV status + 21 surrogate variables'])
    with (out / 'plot.tsv').open('w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow('cohort n r lo hi reps adjustment'.split())
        writer.writerows(points)
    (out / 'inputs.sha256').write_text(''.join(
        f'{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.relative_to(analysis.parent)}\n' for path in inputs))
    spec = dict(project='Figure 5d, descriptive marginal intervals only', correction='none',
                comparisons_run=0, comparisons_reported=0,
                claims=[dict(claim_id=cohort, n=n, text='Exploratory partial correlation, uncertain direction',
                             effect_size=float(r), effect_kind='partial Pearson r', ci95=[float(lo), float(hi)],
                             seeds=[20261214 if cohort == 'adult' else 914])
                        for cohort, n, r, lo, hi, reps, adjustment in points])
    (out / 'light_spec.json').write_text(json.dumps(spec, indent=2) + '\n')
    print((out / 'plot.tsv').read_text(), end='')


if __name__ == '__main__':
    main()
