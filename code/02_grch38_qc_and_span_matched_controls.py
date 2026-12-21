#!/usr/bin/env python3
"""Reproduce Table 1: GRCh38 SegDup & YRI Recombination QC across the
1,560 Gold-pool catalog, 1,488 strict audited subset, and 10,660 span-matched
(>= 0.015 cM) callable controls (from 15,600 length- and chromosome-matched controls).
"""
import csv, json, argparse
from pathlib import Path
import numpy as np
from scipy import stats

# Paths resolved relative to the repository root (parent of code/); override with CLI flags.
ROOT = Path(__file__).resolve().parent.parent
_ap = argparse.ArgumentParser(description='Reproduce Table 1 GRCh38 QC summary.')
_ap.add_argument('--data-dir', default=str(ROOT / 'data'))
_ap.add_argument('--out', default=str(ROOT / 'code' / 'qc_summary_v1.2.json'))
_args = _ap.parse_args()
GOLD_TSV = str(Path(_args.data_dir) / 'gold_pool_1560_full_qc.tsv')
CTRL_TSV = str(Path(_args.data_dir) / 'matched_controls_10x.tsv')
OUT_JSON = _args.out

def summarize(rows, seg_col, rate_col, len_col):
    segs = np.array([float(r[seg_col]) for r in rows])
    rates = np.array([float(r[rate_col]) for r in rows])
    lens = np.array([float(r[len_col]) for r in rows])
    n = len(rows)
    s0 = int((segs == 0).sum())
    s_0_20 = int(((segs > 0) & (segs <= 20)).sum())
    s_20_50 = int(((segs > 20) & (segs <= 50)).sum())
    s_gt50 = int((segs > 50).sum())
    s_gt20 = s_20_50 + s_gt50
    cold = int((rates < 0.1).sum())
    t1 = int(((segs == 0) & (rates >= 0.1)).sum())
    t2 = int(((segs <= 20) & ~((segs == 0) & (rates >= 0.1))).sum())
    bp_seg = float(np.sum(segs / 100.0 * lens) / np.sum(lens) * 100.0)
    return {
        'n': n,
        'seg0': [s0, round(100 * s0 / n, 2)],
        'seg_0_20': [s_0_20, round(100 * s_0_20 / n, 2)],
        'seg_20_50': [s_20_50, round(100 * s_20_50 / n, 2)],
        'seg_gt50': [s_gt50, round(100 * s_gt50 / n, 2)],
        'seg_gt20': [s_gt20, round(100 * s_gt20 / n, 2)],
        'bp_weighted_segdup_pct': round(bp_seg, 2),
        'mean_segdup_pct': round(float(segs.mean()), 2),
        'yri_rate_median': round(float(np.median(rates)), 4),
        'yri_rate_iqr': [round(float(np.percentile(rates, 25)), 4), round(float(np.percentile(rates, 75)), 4)],
        'cold_lt_0p1': [cold, round(100 * cold / n, 2)],
        'tier1_strict_clean': [t1, round(100 * t1 / n, 2)],
        'tier2_clean': [t2, round(100 * t2 / n, 2)],
        'flagged_gt20': [s_gt20, round(100 * s_gt20 / n, 2)],
    }, segs, rates

def main():
    gold = list(csv.DictReader(open(GOLD_TSV), delimiter='\t'))
    aud = [r for r in gold if r['audited_1488_subset'].lower() in ('true', '1', 'yes')]
    ctrls = list(csv.DictReader(open(CTRL_TSV), delimiter='\t'))
    c_sm = [r for r in ctrls if float(r['rate_cM_Mb']) * int(r['length_bp']) / 1e6 >= 0.015]

    g_sum, g_seg, g_rate = summarize(gold, 'grch38_segdup_span_pct', 'local_rate_cM_Mb', 'span_bp')
    a_sum, a_seg, a_rate = summarize(aud, 'grch38_segdup_span_pct', 'local_rate_cM_Mb', 'span_bp')
    c_sum, c_seg, c_rate = summarize(c_sm, 'grch38_segdup_pct', 'rate_cM_Mb', 'length_bp')
    c_all_sum, _, _ = summarize(ctrls, 'grch38_segdup_pct', 'rate_cM_Mb', 'length_bp')

    def fisher(x1, n1, x2, n2):
        or_v, p_v = stats.fisher_exact([[x1, n1 - x1], [x2, n2 - x2]])
        return {'odds_ratio': round(float(or_v), 4), 'p': float(p_v)}

    u_rate, p_rate = stats.mannwhitneyu(g_rate, c_rate, alternative='two-sided')
    out = {
        'gold_1560': g_sum,
        'audited_1488': a_sum,
        'controls_span_matched_10660': c_sum,
        'controls_unfiltered_15600': c_all_sum,
        'tests_gold_vs_span_matched': {
            'segdup_gt0': fisher(g_sum['n'] - g_sum['seg0'][0], g_sum['n'], c_sum['n'] - c_sum['seg0'][0], c_sum['n']),
            'segdup_gt20': fisher(g_sum['seg_gt20'][0], g_sum['n'], c_sum['seg_gt20'][0], c_sum['n']),
            'cold_lt_0p1': fisher(g_sum['cold_lt_0p1'][0], g_sum['n'], c_sum['cold_lt_0p1'][0], c_sum['n']),
            'rate_mwu': {'U': float(u_rate), 'p': float(p_rate)},
        },
        'tests_audited_vs_span_matched': {
            'segdup_gt0': fisher(a_sum['n'] - a_sum['seg0'][0], a_sum['n'], c_sum['n'] - c_sum['seg0'][0], c_sum['n']),
            'segdup_gt20': fisher(a_sum['seg_gt20'][0], a_sum['n'], c_sum['seg_gt20'][0], c_sum['n']),
            'cold_lt_0p1': fisher(a_sum['cold_lt_0p1'][0], a_sum['n'], c_sum['cold_lt_0p1'][0], c_sum['n']),
        },
    }
    json.dump(out, open(OUT_JSON, 'w'), indent=2)
    print('Saved', OUT_JSON)

if __name__ == '__main__':
    main()
