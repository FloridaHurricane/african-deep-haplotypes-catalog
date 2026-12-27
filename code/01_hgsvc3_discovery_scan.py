#!/usr/bin/env python3
"""Full 22-autosome HGSVC3 long-read deep-divergence scan (130 haplotypes).
Self-contained: streams chr1-chr22 from the public HGSVC3 SNV VCF via HTTP Range requests
(zero large scratch files on disk). All inputs are read from ../data relative to this file.
Uses single-pass UPGMA per 30 kb window (10 kb step), max 4 workers, RAM < 2 GB.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import sys, time, json, gzip, zlib, struct, collections, argparse, urllib.request, bisect
from pathlib import Path
from multiprocessing import Pool
import numpy as np

# Paths resolved relative to the repository root (parent of code/); override with CLI flags.
ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'data'
OUT = str(ROOT / 'results' / 'discovery_scan')
HGSVC3_URL = 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/release/Variant_Calls/1.0/GRCh38/variants_GRCh38_snv_snv_alt_HGSVC2024v1.0.vcf.gz'
HGSVC3_TBI = str(DATA / 'annotations' / 'hgsvc3_snv.vcf.gz.tbi')
SAMPLE_POP = str(DATA / 'annotations' / 'hgsvc3_sample_populations.tsv')
ANNOT_DIR = DATA / 'annotations'
RECOMB_DIR = str(DATA / 'recomb_yri')

# ---------------- inlined helpers (tabix index reader, hg38->hg19 liftover, p-distance) ----------------
def load_tbi(cache_path):
    """Parse a tabix (.tbi) index into bin/linear index structures."""
    data = gzip.decompress(open(cache_path, 'rb').read())
    off = 0
    assert data[off:off+4] == b'TBI\x01', 'Bad TBI magic'
    off += 4
    n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack_from('<8i', data, off)
    off += 32
    names = [n.decode('utf-8') for n in data[off:off+l_nm].split(b'\x00') if n]
    off += l_nm
    refs = {}
    for i in range(n_ref):
        n_bin, = struct.unpack_from('<i', data, off); off += 4
        bins = {}
        for _ in range(n_bin):
            b, n_chunk = struct.unpack_from('<Ii', data, off); off += 8
            chunks = []
            for _ in range(n_chunk):
                c_beg, c_end = struct.unpack_from('<QQ', data, off); off += 16
                chunks.append((c_beg, c_end))
            bins[b] = chunks
        n_intv, = struct.unpack_from('<i', data, off); off += 4
        ioff = struct.unpack_from(f'<{n_intv}Q', data, off) if n_intv else ()
        off += 8 * n_intv
        refs[names[i]] = (bins, ioff)
    return {'names': names, 'refs': refs}

def load_chain(path, chroms):
    """Minimal UCSC chain reader (hg38 -> hg19)."""
    blocks = {c: [] for c in chroms}
    cur = None
    with gzip.open(path, 'rt') as f:
        for ln in f:
            ln = ln.strip()
            if not ln:
                cur = None; continue
            if ln.startswith('chain'):
                p = ln.split()
                cur = dict(t=p[2], q=p[7], qstrand=p[9], qsize=int(p[8]), tpos=int(p[5]), qpos=int(p[10]))
                cur['keep'] = p[2] in blocks and p[7] == p[2]
                continue
            if cur is None: continue
            p = ln.split()
            size = int(p[0])
            if cur['keep']:
                blocks[cur['t']].append((cur['tpos'], cur['tpos'] + size, cur['qpos'], cur['qstrand'], cur['qsize']))
            if len(p) == 3:
                cur['tpos'] += size + int(p[1]); cur['qpos'] += size + int(p[2])
    for c in blocks: blocks[c].sort()
    return blocks

def lift(blocks, chrom, pos1):
    """1-based hg38 -> (1-based hg19, strand) or (None, None)."""
    bl = blocks.get(chrom, [])
    starts = [b[0] for b in bl]
    i = bisect.bisect_right(starts, pos1 - 1) - 1
    cands = []
    for j in range(i, max(-1, i - 50), -1):
        s, e, qs, st, qsize = bl[j]
        if s <= pos1 - 1 < e:
            off = (pos1 - 1) - s
            if st == '+':
                cands.append((qs + off + 1, '+', e - s))
            else:
                cands.append((qsize - (qs + off), '-', e - s))
    if not cands: return None, None
    cands.sort(key=lambda x: -x[2])
    return cands[0][0], cands[0][1]

def pdist_blas2(M, idx=None):
    """Pairwise p-distance between haplotypes (columns), ignoring missing (-1) calls."""
    X = (M if idx is None else M[idx])
    A1 = (X == 1).astype(np.float64); A0 = (X == 0).astype(np.float64)
    both0 = np.rint(A0.T @ A0); both1 = np.rint(A1.T @ A1)
    d01 = np.rint(A0.T @ A1); d10 = np.rint(A1.T @ A0)
    comp = both0 + both1 + d01 + d10
    diff = d01 + d10
    with np.errstate(invalid='ignore', divide='ignore'):
        D = np.where(comp > 0, diff / np.where(comp > 0, comp, 1), 1.0)
    np.fill_diagonal(D, 0.0)
    return D

def fetch_vcf_header_samples(url):
    """Stream the first BGZF bytes of the public VCF and return its sample list (in file order)."""
    import io
    req = urllib.request.Request(url, headers={'User-Agent': 'AfricanDeepHaplotypesCatalog/1.2', 'Range': 'bytes=0-524287'})
    with urllib.request.urlopen(req, timeout=300) as resp:
        raw = resp.read()
    txt = bytearray(); pos = 0
    while pos + 18 <= len(raw) and raw[pos] == 31 and raw[pos+1] == 139:
        xlen = struct.unpack_from('<H', raw, pos + 10)[0]
        bsize = None; ep = pos + 12
        while ep + 4 <= pos + 12 + xlen:
            si1, si2, sl = struct.unpack_from('<BBH', raw, ep)
            if si1 == 66 and si2 == 67:
                bsize = struct.unpack_from('<H', raw, ep + 4)[0] + 1
            ep += 4 + sl
        if bsize is None or pos + bsize > len(raw): break
        txt += zlib.decompress(raw[pos + 12 + xlen: pos + bsize - 8], -15)
        pos += bsize
        if b'#CHROM' in txt and b'\n' in txt[txt.index(b'#CHROM'):]: break
    for line in txt.decode('utf-8', 'replace').splitlines():
        if line.startswith('#CHROM'):
            return line.strip().split('\t')[9:]
    raise RuntimeError('Could not read #CHROM header from ' + url)

W = 30000
STEP = 10000
MIN_SITES = 80
MAX_WORKERS = 4

# HGSVC3 sample order & superpopulations (public 1000 Genomes population panel)
SAMPLE_TABLE = {}
for _l in open(SAMPLE_POP).read().splitlines()[1:]:
    _p = _l.split('\t'); SAMPLE_TABLE[_p[0]] = (_p[1], _p[2])
HAP_NAMES = []
HAP_SUP = []
HAP_POP = []
def init_samples(samps):
    global SAMPS, HAP_NAMES, HAP_SUP, HAP_POP, AFR, N_HAPS
    SAMPS = samps
    HAP_NAMES = []
    HAP_SUP = []
    HAP_POP = []
    for s in SAMPS:
        p, sp = SAMPLE_TABLE.get(s, ('UNK', 'UNK'))
        for h in ('h1', 'h2'):
            HAP_NAMES.append(f'G:{s}.{h}')
            HAP_SUP.append(sp)
            HAP_POP.append(p)
    HAP_SUP = np.array(HAP_SUP)
    AFR = (HAP_SUP == 'AFR')
    N_HAPS = len(HAP_NAMES)
    assert (HAP_SUP != 'UNK').all(), 'Unknown sample in HGSVC3 header'

SAMPS = []; HAP_NAMES = []; HAP_POP = []; N_HAPS = 130
HAP_SUP = np.array([]); AFR = np.array([], dtype=bool)

# Global worker state (set before Pool fork)
G_POS = None
G_M = None

def stream_bgzf_lines(url, b_start, b_end, label):
    """Stream BGZF blocks from HTTP Range [b_start, b_end-1] in 4 MB chunks without saving to disk."""
    req = urllib.request.Request(url, headers={
        'User-Agent': 'AfricanDeepHaplotypesCatalog/1.2',
        'Range': f'bytes={b_start}-{b_end - 1}'
    })
    buf = bytearray()
    total_read = 0
    leftover = b''
    with urllib.request.urlopen(req, timeout=300) as resp:
        if resp.status != 206:
            raise RuntimeError(f'Expected 206, got {resp.status}')
        while True:
            chunk = resp.read(2 * 1024 * 1024)
            if not chunk:
                break
            total_read += len(chunk)
            buf += chunk
            # Decompress complete BGZF blocks
            pos = 0; n = len(buf)
            out_txt = bytearray()
            while pos + 18 <= n:
                if buf[pos] != 31 or buf[pos + 1] != 139:
                    break
                xlen = struct.unpack_from('<H', buf, pos + 10)[0]
                if pos + 12 + xlen > n:
                    break
                bsize = None; ep = pos + 12
                while ep + 4 <= pos + 12 + xlen:
                    si1, si2, sl = struct.unpack_from('<BBH', buf, ep)
                    if si1 == 66 and si2 == 67:
                        bsize = struct.unpack_from('<H', buf, ep + 4)[0] + 1
                    ep += 4 + sl
                if bsize is None or pos + bsize > n:
                    break
                out_txt += zlib.decompress(buf[pos + 12 + xlen: pos + bsize - 8], -15)
                pos += bsize
            if pos > 0:
                del buf[:pos]
            if out_txt:
                data = leftover + bytes(out_txt)
                lines = data.split(b'\n')
                leftover = lines.pop()
                for ln in lines:
                    yield ln
    if leftover:
        yield leftover

def parse_gt_bytes(line_bytes, target_chrom_bytes):
    """Fast biallelic SNV genotype parser for HGSVC3 (65 diploid samples -> 130 int8 haps)."""
    if not line_bytes or line_bytes[0] == 35:  # '#'
        return None
    parts = line_bytes.split(b'\t', 9)
    if len(parts) < 10 or parts[0] != target_chrom_bytes:
        return None
    ref = parts[3]; alt = parts[4]
    if len(ref) != 1 or len(alt) != 1:
        return None
    if ref not in (b'A', b'C', b'G', b'T') or alt not in (b'A', b'C', b'G', b'T'):
        return None
    pos = int(parts[1])
    gts = parts[9].split(b'\t')
    if len(gts) < 65:
        return None
    row = np.full(N_HAPS, -1, dtype=np.int8)
    n_alt = 0; n_miss = 0
    for i in range(65):
        g = gts[i]
        # HGSVC3 GT is first 3 bytes like b'0|1' or b'1|0' or b'.|.'
        if len(g) >= 3 and (g[1] == 124 or g[1] == 47):  # '|' or '/'
            a = g[0]; b = g[2]
            if a == 48: row[2*i] = 0
            elif a == 49: row[2*i] = 1; n_alt += 1
            else: n_miss += 1
            if b == 48: row[2*i+1] = 0
            elif b == 49: row[2*i+1] = 1; n_alt += 1
            else: n_miss += 1
        else:
            n_miss += 2
    if n_miss > 13:  # >10% missing
        return None
    if n_alt < 3 or n_alt > (N_HAPS - n_miss - 3):  # MAF filter (need >=3 carriers)
        return None
    return pos, row

def load_chrom(chrom, tbi):
    t0 = time.time()
    cb = chrom.encode()
    positions = []
    rows = []
    if True:
        ref = tbi['refs'][chrom]
        bins, ioff = ref
        b0 = min(v >> 16 for v in ioff if v > 0) if any(v > 0 for v in ioff) else 0
        b1 = max(ce >> 16 for bl in bins.values() for _, ce in bl) + 65536
        for ln in stream_bgzf_lines(HGSVC3_URL, b0, b1, f'HGSVC3_SNV_{chrom}'):
            r = parse_gt_bytes(ln, cb)
            if r is not None:
                positions.append(r[0]); rows.append(r[1])
    pos = np.array(positions, dtype=np.int32)
    M = np.vstack(rows) if rows else np.zeros((0, N_HAPS), dtype=np.int8)
    print(f'[{chrom}] loaded {len(pos):,} polymorphic SNVs in {time.time()-t0:.1f}s (RAM ~{M.nbytes/1e6:.1f} MB)', flush=True)
    return pos, M

def score_cluster(D, ci, idx):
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
    # Private shared sites
    sub = G_M[np.ix_(idx, ci)]
    oth = G_M[np.ix_(idx, oi)]
    called = sub >= 0
    oth_called = np.maximum((oth >= 0).sum(1), 1)
    priv = 0
    for a in (0, 1):
        allsame = ((sub == a) | ~called).all(1) & ((sub == a).sum(1) >= 0.8 * k)
        othfrac = (oth == a).sum(1) / oth_called
        priv += int((allsame & (othfrac <= 0.05)).sum())
    if priv < 10:
        return None
    rest = D[np.ix_(oi, oi)]
    r_mean = float(rest[np.triu_indices(len(oi), 1)].mean())
    ns = len(idx)
    d_xy_kb = b_mean * ns / 30.0
    w_kb = w_mean * ns / 30.0
    r_kb = r_mean * ns / 30.0
    d_vs_rest = b_mean / max(r_mean, 1e-4)
    return {
        'size': int(k), 'n_afr': int(AFR[ci].sum()), 'afr_frac': float(AFR[ci].mean()),
        'within': round(w_mean, 5), 'between': round(b_mean, 5), 'rest': round(r_mean, 5),
        'sep': round(sep, 5), 'ratio': round(b_mean / max(w_mean, 1e-4), 3),
        'd_xy_per_kb': round(d_xy_kb, 3), 'within_per_kb': round(w_kb, 3), 'rest_per_kb': round(r_kb, 3),
        'd_vs_rest': round(d_vs_rest, 3),
        'private_shared_sites': priv, 'private_shared_frac': round(priv / ns, 4),
        'superpops': dict(collections.Counter(HAP_SUP[ci].tolist())),
        'members': [f'{HAP_NAMES[i]}_{HAP_SUP[i]}' for i in ci]
    }

def single_pass_upgma_best(D, idx):
    """Single-pass UPGMA inspecting every merged clade of size 4..30 with >=4 AFR and >=75% AFR."""
    n = N_HAPS
    # Fast pre-filter: check if any AFR hap has high mean distance minus 3rd-nearest-neighbor
    afr_idx = np.where(AFR)[0]
    D_afr = D[np.ix_(afr_idx, afr_idx)]
    nn3 = np.partition(D_afr, 3, axis=1)[:, 3]
    mean_all = D[afr_idx].mean(axis=1)
    if float((mean_all - nn3).max()) < 0.14:
        return None

    Dm = D.astype(np.float64).copy()
    np.fill_diagonal(Dm, np.inf)
    size = np.ones(n, dtype=np.int32)
    afr_cnt = AFR.astype(np.int32).copy()
    active = np.ones(n, dtype=bool)
    members = [[i] for i in range(n)]
    best = None

    for _ in range(n - 1):
        # Find minimum pair among active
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
        # Update UPGMA distances
        newd = (ni * Dm[i] + nj * Dm[j]) / new_sz
        Dm[i] = newd; Dm[:, i] = newd; Dm[i, i] = np.inf
        Dm[j, :] = np.inf; Dm[:, j] = np.inf
        active[j] = False
        size[i] = new_sz; afr_cnt[i] = new_afr; members[i] = new_mem
        if 4 <= new_sz <= 30 and new_afr >= 4 and (new_afr / new_sz) >= 0.75:
            ci = np.array(new_mem, dtype=np.int32)
            sc = score_cluster(D, ci, idx)
            if sc is not None and (best is None or (sc['d_xy_per_kb'] * sc['sep']) > (best['d_xy_per_kb'] * best['sep'])):
                best = sc
    return best

def scan_chunk(rng):
    s0, s1 = rng
    hits = []
    n_ok = 0
    for s in range(s0, s1, STEP):
        e = s + W
        lo = int(np.searchsorted(G_POS, s, side='left'))
        hi = int(np.searchsorted(G_POS, e, side='left'))
        ns = hi - lo
        if ns < MIN_SITES:
            continue
        n_ok += 1
        idx = np.arange(lo, hi, dtype=np.int32)
        D = pdist_blas2(G_M, idx)
        best = single_pass_upgma_best(D, idx)
        if best is not None and best['sep'] >= 0.25 and best['private_shared_sites'] >= 18 and best['d_vs_rest'] >= 1.8 and best['d_xy_per_kb'] >= 1.8:
            hits.append({'s': int(s), 'e': int(e), 'n_sites': int(ns), 'best': best})
    return n_ok, hits

def load_yri_map(chrom):
    fn = f'{RECOMB_DIR}/PyrhoYRI_GRCh38_{chrom}.txt.gz'
    ps = []; cms = []; rates = []
    with gzip.open(fn, 'rt') as f:
        next(f)
        for l in f:
            p = l.split()
            ps.append(int(p[1])); rates.append(float(p[2])); cms.append(float(p[3]))
    return np.array(ps, dtype=np.int64), np.array(cms, dtype=np.float64)

def yri_cm(ps, cms, s, e):
    c0 = float(np.interp(s, ps, cms))
    c1 = float(np.interp(e, ps, cms))
    dcm = max(0.0, c1 - c0)
    rate = dcm / max((e - s) / 1e6, 1e-6)
    return round(dcm, 5), round(rate, 4)

def load_masks():
    # Centromeres & gaps (hg38)
    acen = collections.defaultdict(list)
    for l in gzip.open(ANNOT_DIR / 'cytoBand.txt.gz', 'rt'):
        p = l.strip().split('\t')
        if len(p) >= 5 and p[4] == 'acen':
            acen[p[0]].append((int(p[1]), int(p[2])))
    gaps = collections.defaultdict(list)
    for l in gzip.open(ANNOT_DIR / 'gap.txt.gz', 'rt'):
        p = l.strip().split('\t')
        if len(p) >= 4:
            gaps[p[1]].append((int(p[2]), int(p[3])))
    # Segdups (hg19 -> we check via liftover)
    segdup19 = collections.defaultdict(list)
    for l in gzip.open(ANNOT_DIR / 'genomicSuperDups.txt.gz', 'rt'):
        p = l.strip().split('\t')
        if len(p) >= 4:
            segdup19[p[1]].append((int(p[2]), int(p[3])))
    return acen, gaps, segdup19

def flag_locus(chrom, s, e, acen, gaps, segdup19, chain_blocks):
    flags = []
    if chrom == 'chr6' and s < 33500000 and e > 28500000:
        flags.append('HLA')
    for a0, a1 in acen.get(chrom, []):
        if s < a1 + 2000000 and e > a0 - 2000000:
            flags.append('NEAR_CENTROMERE'); break
    for g0, g1 in gaps.get(chrom, []):
        if s < g1 + 50000 and e > g0 - 50000:
            flags.append('NEAR_GAP'); break
    # Liftover midpoint to hg19 for segdup check
    p19, _ = lift(chain_blocks, chrom, (s + e) // 2)
    if p19 is not None:
        for d0, d1 in segdup19.get(chrom, []):
            if p19 >= d0 - 15000 and p19 <= d1 + 15000:
                flags.append('SEGDUP'); break
    return flags

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--chroms', default=','.join(f'chr{i}' for i in range(1, 23)))
    ap.add_argument('--out-prefix', default='hgsvc3_22chr')
    ap.add_argument('--data-dir', default=None, help='Override the data/ directory (default: <repo>/data)')
    ap.add_argument('--out-dir', default=None, help='Override the output directory (default: <repo>/results/discovery_scan)')
    args = ap.parse_args()
    global DATA, ANNOT_DIR, RECOMB_DIR, HGSVC3_TBI, SAMPLE_POP, OUT, SAMPLE_TABLE
    if args.data_dir:
        DATA = Path(args.data_dir).resolve(); ANNOT_DIR = DATA / 'annotations'
        RECOMB_DIR = str(DATA / 'recomb_yri'); HGSVC3_TBI = str(ANNOT_DIR / 'hgsvc3_snv.vcf.gz.tbi')
        SAMPLE_POP = str(ANNOT_DIR / 'hgsvc3_sample_populations.tsv')
        SAMPLE_TABLE = {}
        for _l in open(SAMPLE_POP).read().splitlines()[1:]:
            _p = _l.split('\t'); SAMPLE_TABLE[_p[0]] = (_p[1], _p[2])
    if args.out_dir:
        OUT = str(Path(args.out_dir).resolve())
    chroms = [c.strip() for c in args.chroms.split(',') if c.strip()]

    init_samples(fetch_vcf_header_samples(HGSVC3_URL))
    tbi = load_tbi(HGSVC3_TBI)
    acen, gaps, segdup19 = load_masks()
    chain_blocks = load_chain(ANNOT_DIR / 'hg38ToHg19.over.chain.gz', set(chroms))
    os.makedirs(f'{OUT}/per_chr', exist_ok=True)

    all_loci = []
    chr_stats = {}
    t_all = time.time()

    for chrom in chroms:
        out_chr = f'{OUT}/per_chr/{chrom}.json'
        if os.path.exists(out_chr):
            d = json.load(open(out_chr))
            chr_stats[chrom] = d['stats']
            all_loci.extend(d['loci'])
            print(f'[{chrom}] CACHED: {len(d["loci"])} loci', flush=True)
            continue

        t0 = time.time()
        pos, M = load_chrom(chrom, tbi)
        global G_POS, G_M
        G_POS = pos; G_M = M

        start = int(pos[0] // STEP * STEP)
        end = int(pos[-1])
        starts = list(range(start, end, STEP))
        chunks = [(starts[i], min(starts[i] + 400 * STEP, end + STEP)) for i in range(0, len(starts), 400)]

        with Pool(MAX_WORKERS) as pool:
            res = pool.map(scan_chunk, chunks)
        n_ok = sum(r[0] for r in res)
        hits = [h for r in res for h in r[1]]
        hits.sort(key=lambda h: h['s'])

        # Merge adjacent windows (gap <= 20 kb) into candidate loci
        merged = []
        for h in hits:
            if merged and h['s'] <= merged[-1]['e'] + 20000:
                L = merged[-1]
                L['e'] = max(L['e'], h['e'])
                L['wins'].append(h)
            else:
                merged.append({'chrom': chrom, 's': h['s'], 'e': h['e'], 'wins': [h]})

        # Annotate merged loci with YRI cM, plateau CV, artifact flags
        ps, cms = load_yri_map(chrom)
        loci = []
        for L in merged:
            ws = L['wins']
            peak_w = max(ws, key=lambda w: w['best']['sep'])
            seps = [w['best']['sep'] for w in ws]
            bets = [w['best']['between'] for w in ws]
            # 3-subwindow plateau CV on the peak 30 kb window
            p_s, p_e = peak_w['s'], peak_w['e']
            sub_bets = []
            ci_names = set(m.rsplit('_', 1)[0] for m in peak_w['best']['members'])
            ci_idx = np.array([i for i, nm in enumerate(HAP_NAMES) if nm in ci_names], dtype=np.int32)
            oi_idx = np.array([i for i, nm in enumerate(HAP_NAMES) if nm not in ci_names], dtype=np.int32)
            for k in range(3):
                ss = p_s + k * 10000; ee = ss + 10000
                lo = int(np.searchsorted(pos, ss, side='left'))
                hi = int(np.searchsorted(pos, ee, side='left'))
                if hi - lo >= 15:
                    Ds = pdist_blas2(M, np.arange(lo, hi, dtype=np.int32))
                    sub_bets.append(float(Ds[np.ix_(ci_idx, oi_idx)].mean()))
            plateau_cv = round(float(np.std(sub_bets) / np.mean(sub_bets)), 4) if len(sub_bets) == 3 and np.mean(sub_bets) > 0 else None

            dcm, rate = yri_cm(ps, cms, L['s'], L['e'])
            dcm_100, rate_100 = yri_cm(ps, cms, max(0, p_s - 35000), p_e + 35000)
            flags = flag_locus(chrom, L['s'], L['e'], acen, gaps, segdup19, chain_blocks)

            loci.append({
                'locus_id': f"{chrom}_{p_s}",
                'chrom': chrom,
                'span_start': int(L['s']),
                'span_end': int(L['e']),
                'span_kb': round((L['e'] - L['s']) / 1000.0, 1),
                'peak_start': int(p_s),
                'peak_end': int(p_e),
                'n_windows': len(ws),
                'n_sites_peak': int(peak_w['n_sites']),
                'peak_sep': peak_w['best']['sep'],
                'mean_sep': round(float(np.mean(seps)), 5),
                'peak_between': peak_w['best']['between'],
                'peak_within': peak_w['best']['within'],
                'peak_rest': peak_w['best']['rest'],
                'peak_ratio': peak_w['best']['ratio'],
                'peak_d_xy_per_kb': peak_w['best']['d_xy_per_kb'],
                'peak_within_per_kb': peak_w['best']['within_per_kb'],
                'peak_rest_per_kb': peak_w['best']['rest_per_kb'],
                'peak_d_vs_rest': peak_w['best']['d_vs_rest'],
                'max_private_shared': max(w['best']['private_shared_sites'] for w in ws),
                'peak_private_shared': peak_w['best']['private_shared_sites'],
                'plateau_cv_3sub': plateau_cv,
                'n_carriers': peak_w['best']['size'],
                'n_afr_carriers': peak_w['best']['n_afr'],
                'afr_frac': peak_w['best']['afr_frac'],
                'carrier_superpops': peak_w['best']['superpops'],
                'carrier_members': peak_w['best']['members'],
                'yri_cM_span': dcm,
                'yri_rate_cM_Mb_span': rate,
                'yri_cM_100kb': dcm_100,
                'yri_rate_cM_Mb_100kb': rate_100,
                'flags': flags,
                'clean': len(flags) == 0,
            })

        dt = round(time.time() - t0, 1)
        st = {'n_snvs': int(len(pos)), 'n_windows_ok': int(n_ok), 'n_hit_windows': len(hits),
              'n_loci': len(loci), 'n_clean_loci': sum(1 for x in loci if x['clean']), 'secs': dt}
        chr_stats[chrom] = st
        all_loci.extend(loci)
        json.dump({'chrom': chrom, 'stats': st, 'loci': loci}, open(out_chr, 'w'), indent=1)
        print(f'[{chrom}] DONE in {dt}s: ok_win={n_ok}, hit_win={len(hits)}, loci={len(loci)} (clean={st["n_clean_loci"]})', flush=True)

        # Release RAM
        G_POS = None; G_M = None
        del pos, M

    all_loci.sort(key=lambda x: (-int(x['clean']), -(x['peak_d_xy_per_kb'] * x['peak_d_vs_rest'] * (1.0 if x['yri_cM_span'] >= 0.015 else 0.5)), -x['peak_private_shared']))
    out_all = f'{OUT}/{args.out_prefix}_candidates.json'
    json.dump({
        'total_secs': round(time.time() - t_all, 1),
        'chr_stats': chr_stats,
        'n_total_loci': len(all_loci),
        'n_clean_loci': sum(1 for x in all_loci if x['clean']),
        'loci': all_loci
    }, open(out_all, 'w'), indent=1)
    print(f'\nALL DONE in {time.time()-t_all:.1f}s! Total loci={len(all_loci)}, clean={sum(1 for x in all_loci if x["clean"])}')
    for x in all_loci[:15]:
        print(f"  {x['locus_id']:18s} clean={str(x['clean']):5s} sep={x['peak_sep']:.3f} priv={x['peak_private_shared']:3d} k={x['n_carriers']:2d}({x['n_afr_carriers']:2d}AFR) span={x['span_kb']:5.1f}kb cM={x['yri_cM_span']:.4f} ({x['yri_rate_cM_Mb_span']:.2f}cM/Mb) cv={x['plateau_cv_3sub']} flags={x['flags']}")

if __name__ == '__main__':
    main()
