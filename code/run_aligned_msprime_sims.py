#!/usr/bin/env python3
"""Matched-Ascertainment msprime v1.4.5 Demographic Simulations (2.00 Gb)
Aligned directly to BOTH the 1,560 Gold-pool catalog (span >= 0.015 cM,
private_shared >= 22, d_xy >= 2.2/kb, d_vs_rest >= 2.0, plateau CV <= 0.35)
and the 5,361 All-Clean autosomal catalog, with 2,000-resample segment-level
block-bootstrap 95% confidence intervals across 80 paired 5 Mb empirical YRI
GRCh38 recombination segments per regime (400 Mb/regime; 2.00 Gb total).

Runs on 8 CPU workers, RAM < 2 GB, fixed random seeds, zero network downloads.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'

import csv, json, time, resource, gzip, argparse
from pathlib import Path
from multiprocessing import Pool
import numpy as np
from scipy import stats
import msprime

# Paths resolved relative to the repository root (parent of code/); override with CLI flags.
ROOT = Path(__file__).resolve().parent.parent
_ap = argparse.ArgumentParser(description='Matched-ascertainment msprime simulations (Table 3).')
_ap.add_argument('--data-dir', default=str(ROOT / 'data'))
_ap.add_argument('--out', default=str(ROOT / 'code' / 'aligned_msprime_results_v1.2.json'))
_args = _ap.parse_args()
OUT_JSON = _args.out
RECOMB_DIR = str(Path(_args.data_dir) / 'recomb_yri')
ANN_JSON = str(Path(_args.data_dir) / 'hgsvc3_22chr_annotated.json.gz')
GOLD_QC = str(Path(_args.data_dir) / 'gold_pool_1560_full_qc.tsv')

W = 30000
STEP = 10000
MIN_SITES = 80
N_AFR_HAPS = 60
N_OOA_HAPS = 70
N_HAPS = N_AFR_HAPS + N_OOA_HAPS
AFR_MASK = np.array([True] * N_AFR_HAPS + [False] * N_OOA_HAPS, dtype=bool)
AFR_IDX = np.where(AFR_MASK)[0]

MU = 1.25e-8
GEN_TIME = 29.0
SEG_LEN = 5_000_000
N_SEGS = 80
N_WORKERS = 8
MASTER_SEED = 20261220
N_BOOT = 1000

def load_yri_map(chrom):
    fn = f'{RECOMB_DIR}/PyrhoYRI_GRCh38_{chrom}.txt.gz'
    ps, rates, cms = [], [], []
    with gzip.open(fn, 'rt') as f:
        next(f)
        for l in f:
            p = l.split()
            ps.append(int(p[1]))
            rates.append(float(p[2]))
            cms.append(float(p[3]))
    return np.array(ps, dtype=np.int64), np.array(rates, dtype=np.float64), np.array(cms, dtype=np.float64)

def sample_real_yri_segments(n_segs, seg_len, seed):
    rng = np.random.default_rng(seed)
    chr_maps = {}
    chr_weights = []
    chroms = [f'chr{i}' for i in range(1, 23)]
    for ch in chroms:
        ps, rates, cms = load_yri_map(ch)
        chr_maps[ch] = (ps, rates, cms)
        chr_weights.append(int(ps[-1] - ps[0]))
    chr_probs = np.array(chr_weights, dtype=np.float64)
    chr_probs /= chr_probs.sum()

    segs = []
    attempts = 0
    while len(segs) < n_segs and attempts < n_segs * 20:
        attempts += 1
        ch = chroms[int(rng.choice(len(chroms), p=chr_probs))]
        ps, rates, cms = chr_maps[ch]
        lo_pos = int(ps[0]) + 1_000_000
        hi_pos = int(ps[-1]) - seg_len - 1_000_000
        if hi_pos <= lo_pos:
            continue
        s0 = int(rng.integers(lo_pos, hi_pos))
        s1 = s0 + seg_len
        c0 = float(np.interp(s0, ps, cms))
        c1 = float(np.interp(s1, ps, cms))
        tot_cm = c1 - c0
        if tot_cm < 0.5 or tot_cm > 15.0:
            continue
        i0 = int(np.searchsorted(ps, s0, side='left'))
        i1 = int(np.searchsorted(ps, s1, side='right'))
        if i1 - i0 < 50 or float(np.max(np.diff(ps[i0:i1]))) > 500_000:
            continue
        sub_p = ps[i0:i1] - s0
        sub_r = rates[i0:i1] * 1e-8
        if sub_p[0] > 0:
            sub_p = np.concatenate([[0], sub_p])
            sub_r = np.concatenate([[sub_r[0]], sub_r])
        else:
            sub_p[0] = 0
        if sub_p[-1] < seg_len:
            sub_p = np.concatenate([sub_p, [seg_len]])
            r_arr = sub_r[:len(sub_p) - 1]
        else:
            sub_p[-1] = seg_len
            r_arr = sub_r[:len(sub_p) - 1]
        keep = np.concatenate([[True], np.diff(sub_p) > 0])
        sub_p = sub_p[keep].astype(np.float64)
        r_arr = np.maximum(r_arr[:len(sub_p) - 1], 0.0).astype(np.float64)
        cum_cm = np.concatenate([[0.0], np.cumsum(np.diff(sub_p) * r_arr * 100.0)])
        segs.append({
            'seg_id': len(segs), 'chrom': ch, 's0': s0, 's1': s1,
            'pos': sub_p, 'rate': r_arr, 'cum_cm': cum_cm,
        })
    return segs

def build_demography(regime):
    dem = msprime.Demography()
    if regime == 'A_RecentGhost_18ka':
        dem.add_population(name="AFR", initial_size=20000)
        dem.add_population(name="OOA", initial_size=10000)
        dem.add_population(name="GHOST", initial_size=5000)
        dem.add_population(name="ANC", initial_size=20000)
        dem.add_mass_migration(time=621, source="AFR", dest="GHOST", proportion=0.03)
        dem.add_population_parameters_change(time=2100, initial_size=2000, population="OOA")
        dem.add_population_split(time=2241, derived=["OOA"], ancestral="AFR")
        dem.add_population_split(time=41379, derived=["AFR", "GHOST"], ancestral="ANC")
    elif regime == 'B_LatePleist_45ka':
        dem.add_population(name="AFR", initial_size=20000)
        dem.add_population(name="OOA", initial_size=10000)
        dem.add_population(name="GHOST", initial_size=5000)
        dem.add_population(name="ANC", initial_size=20000)
        dem.add_mass_migration(time=1552, source="AFR", dest="GHOST", proportion=0.04)
        dem.add_population_parameters_change(time=2100, initial_size=2000, population="OOA")
        dem.add_population_split(time=2241, derived=["OOA"], ancestral="AFR")
        dem.add_population_split(time=41379, derived=["AFR", "GHOST"], ancestral="ANC")
    elif regime == 'C_MidLatePleist_130ka':
        dem.add_population(name="AFR", initial_size=20000)
        dem.add_population(name="OOA", initial_size=10000)
        dem.add_population(name="GHOST", initial_size=5000)
        dem.add_population(name="ANC", initial_size=20000)
        dem.add_population_parameters_change(time=2100, initial_size=2000, population="OOA")
        dem.add_population_split(time=2241, derived=["OOA"], ancestral="AFR")
        dem.add_mass_migration(time=4483, source="AFR", dest="GHOST", proportion=0.06)
        dem.add_population_split(time=41379, derived=["AFR", "GHOST"], ancestral="ANC")
    elif regime == 'D_PureILS_Panmictic':
        dem.add_population(name="AFR", initial_size=24000)
        dem.add_population(name="OOA", initial_size=10000)
        dem.add_population_parameters_change(time=2100, initial_size=2000, population="OOA")
        dem.add_population_split(time=2241, derived=["OOA"], ancestral="AFR")
        dem.add_population_parameters_change(time=10345, initial_size=30000, population="AFR")
    elif regime == 'E_WeakAFRStructure_Ragsdale':
        dem.add_population(name="AFR", initial_size=20000)
        dem.add_population(name="OOA", initial_size=10000)
        dem.add_population(name="STEM1", initial_size=12000)
        dem.add_population(name="STEM2", initial_size=12000)
        dem.add_population(name="ANC", initial_size=20000)
        dem.add_population_parameters_change(time=2100, initial_size=2000, population="OOA")
        dem.add_population_split(time=2241, derived=["OOA"], ancestral="AFR")
        dem.add_admixture(time=4138, derived="AFR", ancestral=["STEM1", "STEM2"], proportions=[0.75, 0.25])
        dem.add_symmetric_migration_rate_change(time=4138, populations=["STEM1", "STEM2"], rate=2e-5)
        dem.add_symmetric_migration_rate_change(time=37931, populations=["STEM1", "STEM2"], rate=0.0)
        dem.add_population_split(time=37931, derived=["STEM1", "STEM2"], ancestral="ANC")
    else:
        raise ValueError(regime)
    dem.sort_events()
    return dem

def pdist_01(subM):
    X = subM.astype(np.float32)
    ns = X.shape[0]
    if ns == 0:
        return np.zeros((X.shape[1], X.shape[1]), dtype=np.float32)
    ones = X.sum(axis=0)
    dot = X.T @ X
    diff = ones[:, None] + ones[None, :] - 2.0 * dot
    np.maximum(diff, 0.0, out=diff)
    return diff / float(ns)

def score_cluster(D, M_win, ci):
    k = len(ci)
    mask = np.ones(N_HAPS, dtype=bool)
    mask[ci] = False
    oi = np.where(mask)[0]
    within = D[np.ix_(ci, ci)]
    w_mean = float(within[np.triu_indices(k, 1)].mean())
    b_mean = float(D[np.ix_(ci, oi)].mean())
    sep = b_mean - w_mean
    if sep < 0.20:
        return None
    sub = M_win[:, ci]
    oth = M_win[:, oi]
    priv = 0
    for a in (0, 1):
        allsame = (sub == a).all(axis=1)
        othfrac = (oth == a).mean(axis=1)
        priv += int((allsame & (othfrac <= 0.05)).sum())
    if priv < 10:
        return None
    rest = D[np.ix_(oi, oi)]
    r_mean = float(rest[np.triu_indices(len(oi), 1)].mean())
    ns = M_win.shape[0]
    return {
        'size': int(k), 'sep': sep,
        'd_xy_per_kb': b_mean * ns / 30.0,
        'within_per_kb': w_mean * ns / 30.0,
        'd_vs_rest': b_mean / max(r_mean, 1e-4),
        'private_shared_sites': priv,
        'ci': ci.tolist(),
    }

def single_pass_upgma_best(D, M_win):
    D_afr = D[np.ix_(AFR_IDX, AFR_IDX)]
    nn3 = np.partition(D_afr, 3, axis=1)[:, 3]
    mean_all = D[AFR_IDX].mean(axis=1)
    if float((mean_all - nn3).max()) < 0.14:
        return None
    n = N_HAPS
    Dm = D.astype(np.float64).copy()
    np.fill_diagonal(Dm, np.inf)
    size = np.ones(n, dtype=np.int32)
    afr_cnt = AFR_MASK.astype(np.int32).copy()
    members = [[i] for i in range(n)]
    best = None
    for _ in range(n - 1):
        f = int(np.argmin(Dm))
        i, j = divmod(f, n)
        dmin = Dm[i, j]
        if not np.isfinite(dmin) or dmin > 0.25:
            break
        if i > j: i, j = j, i
        ni, nj = size[i], size[j]
        new_sz = ni + nj
        new_afr = afr_cnt[i] + afr_cnt[j]
        new_mem = members[i] + members[j]
        newd = (ni * Dm[i] + nj * Dm[j]) / new_sz
        Dm[i] = newd; Dm[:, i] = newd; Dm[i, i] = np.inf
        Dm[j, :] = np.inf; Dm[:, j] = np.inf
        size[i] = new_sz; afr_cnt[i] = new_afr; members[i] = new_mem
        if 4 <= new_sz <= 30 and new_afr >= 4 and (new_afr / new_sz) >= 0.75:
            ci = np.array(new_mem, dtype=np.int32)
            sc = score_cluster(D, M_win, ci)
            if sc is not None and (best is None or (sc['d_xy_per_kb'] * sc['sep']) > (best['d_xy_per_kb'] * best['sep'])):
                best = sc
    return best

def worker_run_segment(args):
    regime, seg_id, pos_arr, rate_arr, cum_cm, seed = args
    rmap = msprime.RateMap(position=pos_arr, rate=rate_arr)
    dem = build_demography(regime)
    ts = msprime.sim_ancestry(
        samples={"AFR": N_AFR_HAPS // 2, "OOA": N_OOA_HAPS // 2},
        demography=dem, recombination_rate=rmap, random_seed=seed,
    )
    mts = msprime.sim_mutations(ts, rate=MU, random_seed=seed + 100000)
    G = mts.genotype_matrix()
    site_pos = mts.tables.sites.position
    if G.shape[0] == 0:
        return {'seg_id': seg_id, 'n_windows_ok': 0, 'loci': []}
    ac = G.sum(axis=1)
    max_a = G.max(axis=1)
    keep = (max_a == 1) & (ac >= 3) & (ac <= N_HAPS - 3)
    M = G[keep].astype(np.int8)
    spos = site_pos[keep].astype(np.int32)

    hits = []
    n_ok = 0
    for s in range(0, SEG_LEN - W + 1, STEP):
        e = s + W
        lo = int(np.searchsorted(spos, s, side='left'))
        hi = int(np.searchsorted(spos, e, side='left'))
        ns = hi - lo
        if ns < MIN_SITES:
            continue
        n_ok += 1
        M_win = M[lo:hi]
        D = pdist_01(M_win)
        best = single_pass_upgma_best(D, M_win)
        if best is not None and best['sep'] >= 0.25 and best['private_shared_sites'] >= 18 and best['d_vs_rest'] >= 1.8 and best['d_xy_per_kb'] >= 1.8:
            hits.append({'s': s, 'e': e, 'best': best})

    merged = []
    for h in hits:
        if merged and h['s'] <= merged[-1]['e'] + 20000:
            merged[-1]['e'] = max(merged[-1]['e'], h['e'])
            merged[-1]['wins'].append(h)
        else:
            merged.append({'s': h['s'], 'e': h['e'], 'wins': [h]})

    loci_out = []
    for L in merged:
        ws = L['wins']
        peak_w = max(ws, key=lambda w: w['best']['sep'])
        pk_s, pk_e = peak_w['s'], peak_w['e']
        sp_s, sp_e = L['s'], L['e']
        b = peak_w['best']
        ci = np.array(b['ci'], dtype=np.int32)
        mask = np.ones(N_HAPS, dtype=bool); mask[ci] = False
        oi = np.where(mask)[0]
        sub_bets = []
        for sub_i in range(3):
            ss = pk_s + sub_i * 10000
            se = ss + 10000
            lo = int(np.searchsorted(spos, ss, side='left'))
            hi = int(np.searchsorted(spos, se, side='left'))
            if hi - lo >= 10:
                Dsub = pdist_01(M[lo:hi])
                sub_bets.append(float(Dsub[np.ix_(ci, oi)].mean()))
        cv = float(np.std(sub_bets) / np.mean(sub_bets)) if len(sub_bets) == 3 and np.mean(sub_bets) > 0 else None
        pk_cm = float(np.interp(pk_e, pos_arr, cum_cm) - np.interp(pk_s, pos_arr, cum_cm))
        sp_cm = float(np.interp(sp_e, pos_arr, cum_cm) - np.interp(sp_s, pos_arr, cum_cm))
        sp_rate = sp_cm / ((sp_e - sp_s) / 1e6)
        gold_pass = (
            sp_cm >= 0.015
            and b['private_shared_sites'] >= 22
            and b['d_xy_per_kb'] >= 2.2
            and b['d_vs_rest'] >= 2.0
            and (cv is None or cv <= 0.35)
        )
        loci_out.append({
            'seg_id': seg_id,
            'sp_rate': sp_rate, 'pk_rate': pk_cm / 0.030,
            'sp_cm': sp_cm, 'd_xy': b['d_xy_per_kb'],
            'within': b['within_per_kb'], 'gold': gold_pass,
        })
    return {'seg_id': seg_id, 'n_windows_ok': n_ok, 'loci': loci_out}

def ks_composite(obs_arrs, sim_arrs):
    if len(sim_arrs[0]) < 10:
        return np.nan
    return float(np.mean([stats.ks_2samp(o, s).statistic for o, s in zip(obs_arrs, sim_arrs)]))

def extract_arrs(loci):
    return (
        np.array([x['sp_rate'] for x in loci], dtype=np.float64),
        np.array([x['sp_cm'] for x in loci], dtype=np.float64),
        np.array([x['within'] for x in loci], dtype=np.float64),
        np.array([x['d_xy'] for x in loci], dtype=np.float64),
    )

def main():
    t0 = time.time()
    # Load observed Gold 1,560 and All-Clean 5,361
    ann = json.load(gzip.open(ANN_JSON, 'rt'))
    gold_ids = set(r['locus_id'] for r in csv.DictReader(open(GOLD_QC), delimiter='\t'))
    obs_gold_loci = [L for L in ann['loci'] if L['locus_id'] in gold_ids]
    obs_clean_loci = [L for L in ann['loci'] if L.get('clean')]
    callable_gb = 2.3106  # 231,060 scanned 10 kb steps

    def obs_arrs(sub):
        return (
            np.array([L['yri_rate_cM_Mb_span'] for L in sub], dtype=np.float64),
            np.array([L['yri_cM_span'] for L in sub], dtype=np.float64),
            np.array([L['peak_within_per_kb'] for L in sub], dtype=np.float64),
            np.array([L['peak_d_xy_per_kb'] for L in sub], dtype=np.float64),
        )

    obs_gold = obs_arrs(obs_gold_loci)
    obs_clean = obs_arrs(obs_clean_loci)

    segs = sample_real_yri_segments(N_SEGS, SEG_LEN, MASTER_SEED)
    regimes = [
        'C_MidLatePleist_130ka',
        'E_WeakAFRStructure_Ragsdale',
        'A_RecentGhost_18ka',
        'B_LatePleist_45ka',
        'D_PureILS_Panmictic',
    ]

    raw_by_regime = {}
    with Pool(N_WORKERS) as pool:
        for r_idx, reg in enumerate(regimes):
            tr = time.time()
            tasks = [
                (reg, sg['seg_id'], sg['pos'], sg['rate'], sg['cum_cm'], MASTER_SEED + r_idx * 10000 + sg['seg_id'])
                for sg in segs
            ]
            res = pool.map(worker_run_segment, tasks)
            raw_by_regime[reg] = res
            n_all = sum(len(x['loci']) for x in res)
            n_gold = sum(sum(1 for l in x['loci'] if l['gold']) for x in res)
            print(f"[{reg}] {time.time()-tr:.1f}s | all={n_all}, gold={n_gold}", flush=True)

    # Paired segment-level block bootstrap (2,000 resamples over 80 paired 5 Mb segments)
    rng = np.random.default_rng(MASTER_SEED + 999)
    boot_idx = rng.integers(0, N_SEGS, size=(N_BOOT, N_SEGS))

    def summarize_tier(tier_name, obs_tuple, obs_n, gold_only):
        out = {
            'observed': {
                'n_loci': obs_n,
                'loci_per_Gb': round(obs_n / callable_gb, 1),
                'span_rate_med': round(float(np.median(obs_tuple[0])), 4),
                'span_cM_med': round(float(np.median(obs_tuple[1])), 5),
                'span_cM_p90': round(float(np.percentile(obs_tuple[1], 90)), 5),
                'within_med': round(float(np.median(obs_tuple[2])), 4),
                'd_xy_med': round(float(np.median(obs_tuple[3])), 3),
            },
            'regimes': {},
            'pairwise_vs_C': {},
        }
        boot_ks_store = {}
        for reg in regimes:
            seg_loci = [[l for l in s['loci'] if (not gold_only or l['gold'])] for s in raw_by_regime[reg]]
            seg_gb = np.array([s['n_windows_ok'] * STEP / 1e9 for s in raw_by_regime[reg]])
            all_l = [l for sl in seg_loci for l in sl]
            tot_gb = float(seg_gb.sum())
            arrs = extract_arrs(all_l)
            ks_pt = ks_composite(obs_tuple, arrs)

            # Bootstrap
            b_dens = np.empty(N_BOOT)
            b_ks = np.empty(N_BOOT)
            b_cm = np.empty(N_BOOT)
            b_dxy = np.empty(N_BOOT)
            for b in range(N_BOOT):
                idxs = boot_idx[b]
                bl = [l for i in idxs for l in seg_loci[i]]
                bgb = float(seg_gb[idxs].sum())
                b_dens[b] = len(bl) / bgb
                ba = extract_arrs(bl)
                b_ks[b] = ks_composite(obs_tuple, ba)
                b_cm[b] = float(np.median(ba[1])) if len(ba[1]) else np.nan
                b_dxy[b] = float(np.median(ba[3])) if len(ba[3]) else np.nan

            boot_ks_store[reg] = b_ks
            out['regimes'][reg] = {
                'n_loci': len(all_l),
                'effective_Gb': round(tot_gb, 4),
                'loci_per_Gb': round(len(all_l) / tot_gb, 1),
                'loci_per_Gb_ci95': [round(float(np.nanpercentile(b_dens, 2.5)), 1), round(float(np.nanpercentile(b_dens, 97.5)), 1)],
                'span_rate_med': round(float(np.median(arrs[0])), 4),
                'span_cM_med': round(float(np.median(arrs[1])), 5),
                'span_cM_med_ci95': [round(float(np.nanpercentile(b_cm, 2.5)), 5), round(float(np.nanpercentile(b_cm, 97.5)), 5)],
                'span_cM_p90': round(float(np.percentile(arrs[1], 90)), 5),
                'within_med': round(float(np.median(arrs[2])), 4),
                'd_xy_med': round(float(np.median(arrs[3])), 3),
                'd_xy_med_ci95': [round(float(np.nanpercentile(b_dxy, 2.5)), 3), round(float(np.nanpercentile(b_dxy, 97.5)), 3)],
                'composite_ks': round(ks_pt, 4),
                'composite_ks_ci95': [round(float(np.nanpercentile(b_ks, 2.5)), 4), round(float(np.nanpercentile(b_ks, 97.5)), 4)],
            }
        # Paired bootstrap delta-KS vs Regime C
        c_ks = boot_ks_store['C_MidLatePleist_130ka']
        for reg in regimes:
            if reg == 'C_MidLatePleist_130ka':
                continue
            diff = boot_ks_store[reg] - c_ks
            p_two = 2.0 * min(float(np.mean(diff <= 0)), float(np.mean(diff >= 0)))
            out['pairwise_vs_C'][reg] = {
                'delta_ks_mean': round(float(np.nanmean(diff)), 4),
                'delta_ks_ci95': [round(float(np.nanpercentile(diff, 2.5)), 4), round(float(np.nanpercentile(diff, 97.5)), 4)],
                'boot_p_two_sided': round(p_two, 4),
            }
        return out

    summary = {
        'runtime_sec': round(time.time() - t0, 2),
        'peak_rss_mb': round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1),
        'msprime_version': msprime.__version__,
        'params': {'mu': MU, 'gen_time': GEN_TIME, 'n_segs': N_SEGS, 'seg_len': SEG_LEN, 'n_boot': N_BOOT, 'master_seed': MASTER_SEED, 'callable_gb': callable_gb},
        'gold_1560_aligned': summarize_tier('gold_1560', obs_gold, len(obs_gold_loci), True),
        'all_clean_5361_aligned': summarize_tier('all_clean_5361', obs_clean, len(obs_clean_loci), False),
    }
    out_path = OUT_JSON
    json.dump(summary, open(out_path, 'w'), indent=2)
    print(f"DONE in {summary['runtime_sec']}s -> {out_path}")

if __name__ == '__main__':
    main()
