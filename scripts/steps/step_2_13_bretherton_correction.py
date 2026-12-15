"""Bretherton autocorrelation correction audit for the orbital-coupling
evidence (issues.md #20).

The manuscript quotes autocorrelation-corrected significances for the
monthly EW/NS anisotropy ratio vs orbital velocity correlations, but no
pipeline step previously computed them. This step computes the Bretherton
effective sample size for every filter/metric/coherence cell of the
AGGREGATE multi-GNSS coupling analysis (the cells actually quoted in the
manuscript: 3 station filters x 3 metrics x 2 coherence channels = 18
cells, plus the 6 cells of the balanced DYNAMIC_50 north/south discipline
set), using the archived monthly ratio and orbital-velocity series stored
by step_2_5, then reports corrected significances and the conservative
18-cell Bonferroni bound for the primary 18-cell family.

It also copies the locked orbital-replay outcomes from step_2_8 into a
disclosure block so the out-of-sample record is part of the audit surface,
not buried in a metadata string.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import json
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results' / 'outputs'

FILTERS = ['all_stations', 'dynamic_100', 'optimal_100']
METRICS = ['clock_bias', 'pos_jitter', 'clock_drift']
SUBS = ['msc', 'phase_alignment']
N_CELLS_BONFERRONI = 18


def lag1(x):
    x = np.asarray(x, float)
    return float(np.corrcoef(x[:-1], x[1:])[0, 1])


def corrected_sigma(r, n_eff):
    t = abs(r) * np.sqrt(n_eff - 2) / np.sqrt(1 - r ** 2)
    p = 2 * stats.t.sf(t, n_eff - 2)
    return float(p), float(stats.norm.isf(p / 2))


def cell_from_aggregate(path, metric, sub):
    d = json.load(open(path))
    block = d['results'][metric][sub]
    ma = block['monthly_anisotropy']
    keys = sorted(ma)
    ratio = np.array([ma[k]['ratio'] for k in keys], float)
    velocity = np.array([ma[k]['velocity'] for k in keys], float)
    return ratio, velocity, block['correlation']['pearson_r']


def audit(ratio, velocity, r):
    rho_x, rho_y = lag1(ratio), lag1(velocity)
    rho_xy = rho_x * rho_y
    n = len(ratio)
    n_eff = n * (1 - rho_xy) / (1 + rho_xy)
    p, sigma = corrected_sigma(r, n_eff)
    p_b = min(p * N_CELLS_BONFERRONI, 1.0)
    sigma_b = float(stats.norm.isf(p_b / 2)) if p_b > 0 else 0.0
    return {
        'pearson_r': float(r),
        'n_months': n,
        'lag1_autocorr_ratio': rho_x,
        'lag1_autocorr_velocity': rho_y,
        'bretherton_n_eff': float(n_eff),
        'corrected_p': p,
        'corrected_sigma': sigma,
        'bonferroni_18_sigma': sigma_b,
    }


def collect_cells(name, path, cells, family):
    if not path.exists():
        return
    d = json.load(open(path))
    for metric in METRICS:
        for sub in SUBS:
            block = d['results'].get(metric, {}).get(sub)
            if block is None:
                continue
            ratio, velocity, r = cell_from_aggregate(path, metric, sub)
            rec = audit(ratio, velocity, r)
            rec['bonferroni_family'] = family
            cells[f'{name}/{metric}/{sub}'] = rec


def main():
    cells = {}
    for filt in FILTERS:
        collect_cells(
            filt,
            OUT / f'step_2_5_orbital_coupling_{filt}_multi_gnss.json',
            cells, family='primary_18')
    collect_cells(
        'dynamic_50_balanced',
        OUT / 'step_2_5_orbital_coupling_dynamic_50_balanced'
              '_multi_gnss.json',
        cells, family='balanced_6')

    primary = {k: c for k, c in cells.items()
               if c['bonferroni_family'] == 'primary_18'}
    n_effs = [c['bretherton_n_eff'] for c in cells.values()]
    best = max(cells.items(), key=lambda kv: kv[1]['corrected_sigma'])
    n_ge_2p5_primary = sum(1 for c in primary.values()
                           if c['corrected_sigma'] >= 2.5)
    n_ge_2p5_all = sum(1 for c in cells.values()
                       if c['corrected_sigma'] >= 2.5)

    # locked-replay disclosure (issues.md #20): the out-of-sample record
    replay_block = {}
    locked_outcome = None
    p28 = OUT / 'step_2_8_hemisphere_phase_test.json'
    if p28.exists():
        d28 = json.load(open(p28))
        locked_outcome = d28.get('summary', {}).get(
            'locked_primary_2024_outcome')
        outcome_by_record = d28.get('summary', {}).get(
            'locked_2024_outcome_by_record', {})
        lr = d28.get('locked_orbital_replay', {})
        for name, rec in lr.items():
            years = rec.get('years', {})
            y24 = years.get('2024', {})
            replay_block[name] = {
                'status': rec.get('status'),
                'locked_2024_outcome': outcome_by_record.get(name),
                'rmse_velocity_2024': y24.get('rmse_velocity'),
                'rmse_constant_2024': y24.get('rmse_constant'),
                'rmse_calendar_twin_2024': y24.get('rmse_calendar_twin'),
                'correlation_2024': y24.get('correlation'),
                'observed_ew_gt_ns_months_2024':
                    y24.get('observed_ew_gt_ns_months'),
                'predicted_ew_gt_ns_months_2024':
                    y24.get('predicted_ew_gt_ns_months'),
            }
    result = {
        'step': '2_13_bretherton_correction',
        'purpose': 'Reproducible Bretherton autocorrelation correction for '
                   'the aggregate multi-GNSS orbital-coupling evidence, '
                   'plus locked-replay disclosure (issues.md #20)',
        'formula': 'N_eff = N (1 - rho_x rho_y)/(1 + rho_x rho_y), '
                   'rho_x/rho_y lag-1 autocorrelations of the monthly '
                   'anisotropy ratio and the orbital-velocity series '
                   'archived by step_2_5; corrected t on N_eff-2 dof',
        'cells': cells,
        'summary': {
            'n_cells': len(cells),
            'n_primary_cells': len(primary),
            'n_eff_range': [float(min(n_effs)), float(max(n_effs))],
            'n_cells_corrected_sigma_ge_2p5_primary': n_ge_2p5_primary,
            'n_cells_corrected_sigma_ge_2p5_all': n_ge_2p5_all,
            'best_cell': best[0],
            'best_cell_corrected_sigma': best[1]['corrected_sigma'],
            'best_cell_n_eff': best[1]['bretherton_n_eff'],
            'best_cell_bonferroni_18_sigma':
                best[1]['bonferroni_18_sigma'],
        },
        'locked_replay_disclosure': replay_block,
        'locked_primary_2024_outcome': locked_outcome,
    }
    (OUT / 'step_2_13_bretherton_correction.json').write_text(
        json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('wrote step_2_13_bretherton_correction.json', flush=True)
    print(json.dumps(result['summary'], indent=2), flush=True)
    print(json.dumps(result['locked_replay_disclosure'].get(
        'primary_all_multi_clock_phase', {}), indent=2), flush=True)
    print('locked outcome:', locked_outcome, flush=True)


if __name__ == '__main__':
    main()
