#!/usr/bin/env python3
"""
TEP-GNSS-RINEX Analysis - STEP 2.14: Dependence-aware anisotropy significance
=============================================================================

PURPOSE (issues.md #34): the headline EW/NS sector significances quoted for
the short-distance anisotropy (t = 49.6 / 76.6 / 74.7 / 90.5) treat
1,160,688 overlapping station-pair-days as independent samples.  In a
network, pair-days share stations, satellites, and days, so the
independent-sample t statistics are inflated by an unknown effective-sample
factor.  This step recomputes the EW-vs-NS contrast significance with a
day-block bootstrap that preserves the dependence structure: 1,096 unique
observation days are resampled with replacement, and the sector means and
ratios are recomputed from the pair-days of the resampled days in each of
the four archived cells (baseline/ionofree x MSC/phase-alignment).

It also records the ionofree noise-transfer constants: the GPS L1/L2
ionosphere-free coefficients (+2.5457, -1.5457) amplify equal independent
measurement noise in amplitude by sqrt(2.5457^2 + 1.5457^2) = 2.978, so
attenuation of the directional contrast after ionofree processing is not
uniquely attributable to ionosphere removal.  f_iono is therefore reported
as an UPPER BOUND on the first-order ionospheric share (valid only under
zero noise transfer), and the non-ionospheric residual as a LOWER BOUND
under the same assumption; no precise share is identifiable without a
noise-transfer forward model.

DATA: results/outputs/step_2_11_pair_days.npz (archived by step_2_11).
OUTPUT: results/outputs/step_2_14_dependence_aware_anisotropy.json
"""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results' / 'outputs'

N_BOOT = 4000
RNG = np.random.default_rng(20261209)

CELLS = [('baseline', 'msc'), ('baseline', 'phase_alignment'),
         ('ionofree', 'msc'), ('ionofree', 'phase_alignment')]


def main():
    d = np.load(OUT / 'step_2_11_pair_days.npz')
    ew, ns = d['ew'], d['ns']
    yd = d['yd']
    days, inv = np.unique(yd, return_inverse=True)
    n_days = len(days)

    result = {
        'step': '2_14_dependence_aware_anisotropy',
        'purpose': 'Day-block dependence-aware EW/NS significance for the '
                   'short-distance anisotropy, plus ionofree noise-transfer '
                   'identifiability constants (issues.md #34)',
        'n_boot': N_BOOT,
        'n_days': n_days,
        'n_pair_days': int(len(ew)),
        'cells': {},
    }

    for mode, metric in CELLS:
        vals = d[f'{mode}_{metric}']
        finite = np.isfinite(vals)
        # per-day sector sums/counts (NaN pair-days excluded)
        w_ew = np.where(finite & ew, vals, 0.0)
        w_ns = np.where(finite & ns, vals, 0.0)
        c_ew = (finite & ew).astype(float)
        c_ns = (finite & ns).astype(float)
        sums_ew = np.bincount(inv, weights=w_ew, minlength=n_days)
        cnts_ew = np.bincount(inv, weights=c_ew, minlength=n_days)
        sums_ns = np.bincount(inv, weights=w_ns, minlength=n_days)
        cnts_ns = np.bincount(inv, weights=c_ns, minlength=n_days)

        def sector_stats(sel):
            se, ce = sums_ew[sel], cnts_ew[sel]
            ss, cs = sums_ns[sel], cnts_ns[sel]
            mew = se.sum() / ce.sum()
            mns = ss.sum() / cs.sum()
            return mew, mns

        mew, mns = sector_stats(np.arange(n_days))
        obs_diff = mew - mns
        obs_ratio = mew / mns

        boot_diff = np.empty(N_BOOT)
        boot_ratio = np.empty(N_BOOT)
        for b in range(N_BOOT):
            sel = RNG.integers(0, n_days, n_days)
            be, bn = sector_stats(sel)
            boot_diff[b] = be - bn
            boot_ratio[b] = be / bn
        std_diff = float(np.std(boot_diff, ddof=1))
        std_ratio = float(np.std(boot_ratio, ddof=1))
        z_diff = float(obs_diff / std_diff) if std_diff > 0 else None
        # sign-flip probability under the bootstrap (mass at/below zero)
        p_sign = float(np.mean(boot_diff <= 0))
        result['cells'][f'{mode}/{metric}'] = {
            'ew_mean': float(mew),
            'ns_mean': float(mns),
            'ew_minus_ns': float(obs_diff),
            'ratio': float(obs_ratio),
            'dayblock_std_diff': std_diff,
            'dayblock_std_ratio': std_ratio,
            'dayblock_z_diff': z_diff,
            'dayblock_p_signflip': p_sign,
            'independent_sample_t_stat_overstated': True,
        }

    result['noise_transfer'] = {
        'ionofree_coefficients_gps_l1_l2': [2.54572778, -1.54572778],
        'noise_amplitude_amplification': float(
            np.sqrt(2.54572778 ** 2 + 1.54572778 ** 2)),
        'identifiability_note': (
            'Ionofree processing removes first-order ionospheric delay but '
            'amplifies stochastic noise ~2.98x in amplitude; attenuation of '
            'the directional contrast is therefore not uniquely attributable '
            'to ionosphere removal. f_iono is an upper bound on the '
            'first-order ionospheric share under the assumption of zero '
            'noise transfer; the non-ionospheric residual is a lower bound '
            'under the same assumption. A precise share requires a '
            'noise-transfer forward model.'),
    }

    (OUT / 'step_2_14_dependence_aware_anisotropy.json').write_text(
        json.dumps(result, indent=2) + '\n')
    print('wrote step_2_14_dependence_aware_anisotropy.json')
    for k, c in result['cells'].items():
        print(f"{k:25s} diff={c['ew_minus_ns']:+.4f} ratio={c['ratio']:.4f} "
              f"z={c['dayblock_z_diff']:.1f} p_sign={c['dayblock_p_signflip']:.2e}")


if __name__ == '__main__':
    main()
