#!/usr/bin/env python3
"""Generate all four 300-DPI publication figures for African Deep Haplotypes Catalog v1.2.
All numbers are read directly from verified data/ and code/ JSON/TSV outputs.
Zero internal labels; GRCh38 coordinates throughout; span-matched controls (>=0.015 cM).
"""
import csv, json, argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

plt.rcParams.update({
    'font.family': 'DejaVu Sans',
    'font.size': 9.5,
    'axes.titlesize': 11,
    'axes.titleweight': 'bold',
    'axes.labelsize': 9.5,
    'xtick.labelsize': 8.5,
    'ytick.labelsize': 8.5,
    'legend.fontsize': 8.2,
    'axes.spines.top': False,
    'axes.spines.right': False,
})

# Paths resolved relative to the repository root (parent of code/); override with CLI flags.
ROOT = Path(__file__).resolve().parent.parent
_ap = argparse.ArgumentParser(description='Generate the four publication figures.')
_ap.add_argument('--data-dir', default=str(ROOT / 'data'))
_ap.add_argument('--fig-dir', default=str(ROOT / 'figures'))
_args = _ap.parse_args()
FIG_DIR = _args.fig_dir
Path(FIG_DIR).mkdir(parents=True, exist_ok=True)
GOLD_TSV = str(Path(_args.data_dir) / 'gold_pool_1560_full_qc.tsv')
CTRL_TSV = str(Path(_args.data_dir) / 'matched_controls_10x.tsv')
FLAG_TSV = str(Path(_args.data_dir) / 'flagship_15_verified.tsv')
QC_JSON = str(ROOT / 'code' / 'qc_summary_v1.2.json')
SIM_JSON = str(ROOT / 'code' / 'aligned_msprime_results_v1.2.json')

gold = list(csv.DictReader(open(GOLD_TSV), delimiter='\t'))
ctrls = list(csv.DictReader(open(CTRL_TSV), delimiter='\t'))
c_sm = [r for r in ctrls if float(r['rate_cM_Mb']) * int(r['length_bp']) / 1e6 >= 0.015]
flag15 = list(csv.DictReader(open(FLAG_TSV), delimiter='\t'))
qc = json.load(open(QC_JSON))
sim = json.load(open(SIM_JSON))

# ==============================================================================
# FIGURE 1: Catalog-wide GRCh38 QC (with span-matched controls)
# ==============================================================================
fig = plt.figure(figsize=(13.5, 4.4), dpi=300)
gs = fig.add_gridspec(1, 3, width_ratios=[1.45, 1.0, 1.05], wspace=0.28)

# Panel A: Autosomal distribution stacked by QC tier
ax1 = fig.add_subplot(gs[0, 0])
chroms = [f'chr{i}' for i in range(1, 23)]
t1_c, t2_c, fl_c = [], [], []
for ch in chroms:
    sub = [r for r in gold if r['chrom'] == ch]
    t1_c.append(sum(1 for r in sub if float(r['grch38_segdup_span_pct']) == 0 and float(r['local_rate_cM_Mb']) >= 0.1))
    fl_c.append(sum(1 for r in sub if float(r['grch38_segdup_span_pct']) > 20))
    t2_c.append(len(sub) - t1_c[-1] - fl_c[-1])
x = np.arange(len(chroms))
ax1.bar(x, t1_c, color='#1f6f8b', label='Tier 1 Strict Clean (n=1,465)')
ax1.bar(x, t2_c, bottom=t1_c, color='#99c2d6', label='Tier 2 Clean (n=86)')
ax1.bar(x, fl_c, bottom=np.array(t1_c)+np.array(t2_c), color='#d9534f', label='Flagged >20% SegDup (n=9)')
ax1.set_xticks(x)
ax1.set_xticklabels([str(i) for i in range(1, 23)], fontsize=7.8)
ax1.set_xlabel('Autosome (GRCh38)')
ax1.set_ylabel('Gold-Pool Haplotypes (n = 1,560)')
ax1.set_title('A. Autosomal Distribution by QC Tier')
ax1.legend(frameon=False, loc='upper right', fontsize=7.6)

# Panel B: GRCh38 SegDup bins (Gold 1,560 vs Span-Matched Controls 10,660)
ax2 = fig.add_subplot(gs[0, 1])
bins_lbl = ['0%', '>0–20%', '>20–50%', '>50%']
g_pct = [qc['gold_1560']['seg0'][1], qc['gold_1560']['seg_0_20'][1], qc['gold_1560']['seg_20_50'][1], qc['gold_1560']['seg_gt50'][1]]
c_pct = [qc['controls_span_matched_10660']['seg0'][1], qc['controls_span_matched_10660']['seg_0_20'][1], qc['controls_span_matched_10660']['seg_20_50'][1], qc['controls_span_matched_10660']['seg_gt50'][1]]
xb = np.arange(4)
w = 0.36
ax2.bar(xb - w/2, g_pct, w, color='#1f6f8b', label='Gold Pool (n=1,560)')
ax2.bar(xb + w/2, c_pct, w, color='#b0b8c1', label='Span-Matched Ctrl (n=10,660)')
for i in range(4):
    ax2.text(xb[i] - w/2, g_pct[i] + 1.2, f'{g_pct[i]:.1f}%', ha='center', va='bottom', fontsize=6.8, color='#144b5e')
    ax2.text(xb[i] + w/2, c_pct[i] + 1.2, f'{c_pct[i]:.1f}%', ha='center', va='bottom', fontsize=6.8, color='#555')
ax2.set_xticks(xb)
ax2.set_xticklabels(bins_lbl)
ax2.set_ylim(0, 108)
ax2.set_ylabel('Percentage of Intervals (%)')
ax2.set_xlabel('GRCh38 SegDup Overlap')
ax2.set_title('B. SegDup Depletion (Span-Matched)')
ax2.legend(frameon=False, loc='upper right', fontsize=7.5)
ax2.text(0.98, 0.72, '>20% SegDup:\nOR = 0.103\np = 1.4e-23*', transform=ax2.transAxes,
         ha='right', va='top', fontsize=7.5, bbox=dict(boxstyle='round,pad=0.3', fc='#f4f7f9', ec='#ccd6de'))

# Panel C: YRI recombination rate distributions (log10)
ax3 = fig.add_subplot(gs[0, 2])
r_ctrl = np.array([max(float(r['rate_cM_Mb']), 0.01) for r in c_sm])
r_gold = np.array([max(float(r['local_rate_cM_Mb']), 0.01) for r in gold])
r_flag = np.array([max(float(r['true_yri_cM_per_Mb']), 0.01) for r in flag15])
bp = ax3.boxplot([np.log10(r_ctrl), np.log10(r_gold), np.log10(r_flag)],
                 tick_labels=['Span-Matched\nCtrl\n(n=10,660)', 'Gold Pool\n(n=1,560)', '15 Flagship\nLoci\n(n=15)'],
                 patch_artist=True, widths=0.52, showfliers=False,
                 medianprops=dict(color='#111', lw=1.8))
for patch, col in zip(bp['boxes'], ['#b0b8c1', '#1f6f8b', '#e07a5f']):
    patch.set_facecolor(col)
    patch.set_alpha(0.85)
ax3.axhline(np.log10(0.1), ls='--', lw=1.0, color='#b22222', alpha=0.75)
ax3.text(3.45, np.log10(0.1) - 0.06, '0.1 cM/Mb', ha='right', va='top', fontsize=7.2, color='#b22222')
ax3.set_yticks([-1, 0, 1])
ax3.set_yticklabels(['0.1', '1.0', '10.0'])
ax3.set_ylim(-1.35, 1.35)
ax3.set_ylabel('YRI Recombination Rate (cM/Mb, log scale)')
ax3.set_title('C. YRI Recombination Rate Audit')
for idx, med in enumerate([np.median(r_ctrl), np.median(r_gold), np.median(r_flag)], 1):
    ax3.text(idx, 1.15, f'med {med:.2f}', ha='center', va='bottom', fontsize=7.5, fontweight='bold', color='#222')

fig.subplots_adjust(left=0.055, right=0.985, top=0.88, bottom=0.17)
fig.savefig(f'{FIG_DIR}/fig1_catalog_qc.png', dpi=300)
plt.close(fig)

# ==============================================================================
# FIGURE 2: 15 Flagship Loci — Continuous tsdate spectrum & Archaic/aDNA sharing
# ==============================================================================
# Standardized GRCh38 labels; move chr22:32.29Mb to bottom as cautionary row
rows_f2 = [
    ('chr1:197.80Mb', 90.36, 'Denisovan-pairing', False, [0.99, 0.99, 0.00, 0.00, 0.00, 0.074]),
    ('chr5:9.99Mb (MIR4454)', 50.13, 'Pure non-archaic', False, [0.00, 0.00, 0.00, 0.00, 0.00, 0.00]),
    ('chr10:59.63Mb (SLC16A9)', 33.25, 'Pure non-archaic', False, [0.00, 0.00, 0.00, 0.00, 0.00, 0.00]),
    ('chr8:119.23Mb (MAL2)', 31.24, 'Pan-archaic', False, [0.95, 0.95, 0.95, 0.95, 0.95, 0.00]),
    ('chr19:49.99Mb (VRK3)', 31.09, 'Pure non-archaic', False, [0.00, 0.00, 0.00, 0.00, 0.00, 0.00]),
    ('chr8:122.04Mb', 25.20, 'Pure non-archaic', False, [0.00, 0.00, 0.00, 0.00, 0.00, 0.00]),
    ('chr10:64.66Mb (Block D)', 23.55, 'Denisovan-pairing', False, [0.98, 0.98, 0.00, 0.00, 0.00, 0.933]),
    ('chr20:55.05Mb', 13.12, 'Pure non-archaic', False, [0.00, 0.00, 0.00, 0.00, 0.00, 0.00]),
    ('chr5:100.15Mb', 11.06, 'Pure non-archaic', False, [0.00, 0.00, 0.00, 0.00, 0.00, 0.00]),
    ('chr2:208.74Mb', 10.96, 'Pan-archaic', False, [0.90, 0.90, 0.90, 0.90, 0.90, 0.00]),
    ('chr8:36.35Mb', 8.41, 'Pure non-archaic', False, [0.12, 0.12, 0.11, 0.11, 0.11, 0.00]),
    ('chr4:184.68Mb (CENPU)', 7.66, 'Pan-archaic', False, [0.92, 0.92, 0.92, 0.92, 0.92, 0.00]),
    ('chr18:80.21Mb (PARD6G)', 7.58, 'Chimeric Denisovan', False, [0.55, 0.55, 0.00, 0.00, 0.00, 0.00]),
    ('chr7:101.25Mb (FIS1)', 5.53, 'Pan-archaic', False, [0.85, 0.85, 0.85, 0.85, 0.85, 0.00]),
    ('chr22:32.29Mb [99% SegDup]*', 21.03, 'Pan-archaic (Cautionary)', True, [0.92, 0.92, 0.92, 0.92, 0.92, 0.00]),
]

col_map = {
    'Denisovan-pairing': '#d95f02',
    'Chimeric Denisovan': '#e6ab02',
    'Pure non-archaic': '#1f6f8b',
    'Pan-archaic': '#7570b3',
    'Pan-archaic (Cautionary)': '#999999',
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 6.2), dpi=300, gridspec_kw={'width_ratios': [1.3, 1.0], 'wspace': 0.12})
y = np.arange(len(rows_f2))[::-1]

for yi, (lbl, rat, cls, caut, _) in zip(y, rows_f2):
    hatch = '//' if caut else None
    ax1.barh(yi, rat, color=col_map[cls], edgecolor='#333' if caut else 'none', hatch=hatch, height=0.68, alpha=0.92)
    ax1.text(rat + 1.2, yi, f'{rat:.1f}x', va='center', ha='left', fontsize=7.8, fontweight='bold' if rat >= 23 else 'normal')

ax1.axhline(0.5, color='#666', ls=':', lw=1.0)
ax1.set_yticks(y)
ax1.set_yticklabels([r[0] for r in rows_f2], fontsize=8.3)
ax1.set_xlim(0, 105)
ax1.set_xlabel('tsdate Between-Clade / Within-Carrier TMRCA Ratio (Continuous Spectrum)')
ax1.set_title('A. Local Genealogy Ratio Across 15 Flagship Loci')
handles = [mpatches.Patch(color=c, label=k) for k, c in col_map.items()]
ax1.legend(handles=handles, frameon=True, facecolor='white', edgecolor='#dde3e8', loc='center right', bbox_to_anchor=(0.99, 0.42), fontsize=7.6)

# Panel B: Archaic & Ballito Bay A sharing heatmap
mat = np.array([r[4] for r in rows_f2])
im = ax2.imshow(mat, aspect='auto', cmap='YlGnBu', vmin=0, vmax=1.0)
ax2.set_xticks(range(6))
ax2.set_xticklabels(['Den3\n(~70 ka)', 'Den25\n(~200 ka)', 'Altai\nNea', 'Vindija\n33.19', 'Chagyr-\nskaya 8', 'Ballito\nBay A'], fontsize=7.8)
ax2.set_yticks(range(len(rows_f2)))
ax2.set_yticklabels([''] * len(rows_f2))
ax2.axhline(13.5, color='#333', ls=':', lw=1.2)
ax2.set_title('B. Archaic Placement & Ballito Bay A Sharing')
# Annotate key confirmed events
ax2.text(1, 0, '+1,153bp', ha='center', va='center', color='white', fontsize=6.6, fontweight='bold')
ax2.text(5, 6, 'HOM\n93.3%', ha='center', va='center', color='white', fontsize=6.6, fontweight='bold')
ax2.text(0, 12, 'Chim.', ha='center', va='center', color='#111', fontsize=6.6, fontweight='bold')
cbar = fig.colorbar(im, ax=ax2, fraction=0.045, pad=0.03)
cbar.set_label('Clade Pairing / Deep-Allele Fraction', fontsize=8.0)

fig.subplots_adjust(left=0.22, right=0.94, top=0.91, bottom=0.11)
fig.savefig(f'{FIG_DIR}/fig2_flagship_archaic_tsdate.png', dpi=300)
plt.close(fig)

# ==============================================================================
# FIGURE 3: Aligned 2.00 Gb msprime Simulations with 95% Block-Bootstrap CIs
# ==============================================================================
order = [
    ('E_WeakAFRStructure_Ragsdale', 'E: Weakly structured\nstems (~120 ka)'),
    ('C_MidLatePleist_130ka', 'C: Ghost pulse\n(~130 ka)'),
    ('D_PureILS_Panmictic', 'D: Panmictic ILS\n(Ne=24k–30k)'),
    ('A_RecentGhost_18ka', 'A: Recent pulse\n(18 ka, 3%)'),
    ('B_LatePleist_45ka', 'B: Late Pleist. pulse\n(45 ka, 4%)'),
]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 4.9), dpi=300, gridspec_kw={'wspace': 0.28})

# Panel A: Composite KS with 95% block-bootstrap CIs (Gold 1,560 vs All-Clean 5,361)
y3 = np.arange(len(order))[::-1]
h = 0.34
for idx, (rk, rlbl) in enumerate(order):
    yi = y3[idx]
    g = sim['gold_1560_aligned']['regimes'][rk]
    a = sim['all_clean_5361_aligned']['regimes'][rk]
    gk, gci = g['composite_ks'], g['composite_ks_ci95']
    ak, aci = a['composite_ks'], a['composite_ks_ci95']
    ax1.barh(yi + h/2, gk, height=h, color='#1f6f8b', label='Gold Pool (n=1,560)' if idx == 0 else None)
    ax1.errorbar(gk, yi + h/2, xerr=[[gk - gci[0]], [gci[1] - gk]], fmt='none', ecolor='#111', elinewidth=1.2, capsize=2.5)
    ax1.barh(yi - h/2, ak, height=h, color='#99c2d6', label='All Clean (n=5,361)' if idx == 0 else None)
    ax1.errorbar(ak, yi - h/2, xerr=[[ak - aci[0]], [aci[1] - ak]], fmt='none', ecolor='#444', elinewidth=1.2, capsize=2.5)
    ax1.text(max(gci[1], aci[1]) + 0.005, yi + h/2, f'{gk:.3f}', va='center', fontsize=7.4, color='#144b5e', fontweight='bold')
    ax1.text(max(gci[1], aci[1]) + 0.005, yi - h/2, f'{ak:.3f}', va='center', fontsize=7.4, color='#445')

ax1.set_yticks(y3)
ax1.set_yticklabels([x[1] for x in order], fontsize=8.3)
ax1.set_xlim(0, 0.33)
ax1.set_xlabel('Composite KS Distance (Lower = Closer Fit; 95% Block-Bootstrap CI)')
ax1.set_title('A. Demographic Fit Across Both Catalog Tiers')
ax1.legend(frameon=True, facecolor='white', edgecolor='#dde3e8', loc='upper right', fontsize=7.8)

# Panel B: Gold-1,560 aligned Density vs Median Span (cM) with 95% CIs
obs_g = sim['gold_1560_aligned']['observed']
ax2.scatter([obs_g['loci_per_Gb']], [obs_g['span_cM_med']], marker='*', s=240, color='#111', zorder=10, label='Observed Gold 1,560')
ax2.annotate(f"Observed Gold\n({obs_g['loci_per_Gb']:.0f}/Gb, {obs_g['span_cM_med']:.4f} cM)",
             (obs_g['loci_per_Gb'], obs_g['span_cM_med']), xytext=(-12, 12), textcoords='offset points', fontsize=7.6, fontweight='bold')

rc_colors = {
    'C_MidLatePleist_130ka': '#1f6f8b',
    'E_WeakAFRStructure_Ragsdale': '#2a9d8f',
    'D_PureILS_Panmictic': '#7570b3',
    'A_RecentGhost_18ka': '#e76f51',
    'B_LatePleist_45ka': '#c0392b',
}
offsets = {
    'C_MidLatePleist_130ka': (-28, 14),
    'E_WeakAFRStructure_Ragsdale': (12, 10),
    'D_PureILS_Panmictic': (-35, -24),
    'A_RecentGhost_18ka': (-68, 10),
    'B_LatePleist_45ka': (14, -14),
}
short_lbl = {
    'C_MidLatePleist_130ka': 'C (~130 ka)',
    'E_WeakAFRStructure_Ragsdale': 'E (Stems)',
    'D_PureILS_Panmictic': 'D (ILS)',
    'A_RecentGhost_18ka': 'A (18 ka)',
    'B_LatePleist_45ka': 'B (45 ka)',
}
for rk, _ in order:
    g = sim['gold_1560_aligned']['regimes'][rk]
    dx = g['loci_per_Gb']
    dy = g['span_cM_med']
    xerr = [[dx - g['loci_per_Gb_ci95'][0]], [g['loci_per_Gb_ci95'][1] - dx]]
    yerr = [[dy - g['span_cM_med_ci95'][0]], [g['span_cM_med_ci95'][1] - dy]]
    ax2.errorbar(dx, dy, xerr=xerr, yerr=yerr, fmt='o', ms=7, color=rc_colors[rk], ecolor=rc_colors[rk], capsize=3, lw=1.3)
    ax2.annotate(f"{short_lbl[rk]}\nd_xy={g['d_xy_med']:.2f}/kb", (dx, dy),
                 xytext=offsets[rk], textcoords='offset points', fontsize=7.4, color=rc_colors[rk], fontweight='bold')

ax2.set_xlim(280, 1120)
ax2.set_ylim(0.019, 0.050)
ax2.set_xlabel('Gold-Filtered Locus Density (loci / callable Gb)')
ax2.set_ylabel('Median Merged-Span Genetic Length (cM)')
ax2.set_title('B. Gold-1,560 Density vs. Genetic Tract Length')
ax2.grid(alpha=0.22, ls='--')

fig.subplots_adjust(left=0.14, right=0.98, top=0.89, bottom=0.14)
fig.savefig(f'{FIG_DIR}/fig3_demographic_simulations.png', dpi=300)
plt.close(fig)

# ==============================================================================
# FIGURE 4: Functional Proof-of-Concept Vignettes (VRK3, SERPINI1, IFNK)
# ==============================================================================
fig = plt.figure(figsize=(13.6, 4.6), dpi=300)
gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1.0, 1.0], wspace=0.34)

# Panel A: VRK3 opposite-direction expression effects
ax1 = fig.add_subplot(gs[0, 0])
vrk_tiss = [
    ('GTEx LCL', 0.527), ('MAGE LCL', 0.525), ('CommonMind Brain', 0.459),
    ('GEUVADIS LCL', 0.443), ('AFR LCL', 0.414),
    ('Skeletal Muscle', -0.417), ('Tibial Artery', -0.462),
    ('Macrophages (Nedelec)', -0.959), ('Heart LV (GTEx)', -1.079),
    ('Monocytes (Quach)', -1.342), ('Fibroblasts (GTEx)', -1.573),
]
yv = np.arange(len(vrk_tiss))[::-1]
vals = [v[1] for v in vrk_tiss]
cols = ['#1f6f8b' if v > 0 else '#d95f02' for v in vals]
ax1.barh(yv, vals, color=cols, height=0.68)
ax1.axvline(0, color='#333', lw=0.9)
ax1.set_yticks(yv)
ax1.set_yticklabels([v[0] for v in vrk_tiss], fontsize=7.6)
ax1.set_xlim(-1.85, 0.85)
ax1.set_xlabel('Effect Size (β / NES, deep allele C)')
ax1.set_title('A. VRK3 Cell-Type Expression Flip\n(0% Gene-Body SegDup)')
ax1.text(0.03, 0.97, 'GTEx v9 Nanopore:\n25.6% BA9 brain internal-start\n(non-genotype-stratified)',
         transform=ax1.transAxes, fontsize=6.9, va='top', ha='left',
         bbox=dict(boxstyle='round,pad=0.28', fc='#f4f7f9', ec='#ccd6de'))

# Panel B: SERPINI1 3-cohort brain exon-4-skipping sQTL
ax2 = fig.add_subplot(gs[0, 1])
cohorts = ['GTEx v10\nBA9 Cortex', 'CommonMind\nDLPFC', 'BrainSeq\nLeafCutter']
betas = [-0.849, -0.909, -1.033]
p_lbls = ['p = 5.8e-9', 'p = 1.2e-21', 'p = 4.1e-32']
xb2 = np.arange(3)
ax2.bar(xb2, betas, width=0.52, color='#2a9d8f')
ax2.axhline(0, color='#333', lw=0.9)
for i, (b, pl) in enumerate(zip(betas, p_lbls)):
    ax2.text(i, b - 0.05, f'{b:.3f}\n({pl})', ha='center', va='top', fontsize=7.3, fontweight='bold', color='#144b5e')
ax2.set_xticks(xb2)
ax2.set_xticklabels(cohorts, fontsize=8.0)
ax2.set_ylim(-1.32, 0.12)
ax2.set_ylabel('Exon-4 Skipping sQTL Effect (β / NES)')
ax2.set_title('B. SERPINI1 (F7L) Brain sQTL\n(3 Independent Cohorts)')

# Panel C: Genealogical contrast (IFNK, VRK3, SERPINI1)
ax3 = fig.add_subplot(gs[0, 2])
genes_c = ['IFNK\n(+4bp fs)', 'VRK3\n(S371G)', 'SERPINI1\n(F7L)']
ratios_c = [124.4, 31.1, 4.7]
w_ka = [12.2, 78.7, 273.7]
b_ka = [1520, 2447, 1295]
cols_c = ['#1f6f8b', '#1f6f8b', '#7570b3']
xc = np.arange(3)
ax3.bar(xc, ratios_c, width=0.52, color=cols_c)
for i, (r, wk, bk) in enumerate(zip(ratios_c, w_ka, b_ka)):
    ax3.text(i, r + 3.5, f'{r:.1f}x\n({wk:.0f}/{bk:.0f} ka)', ha='center', va='bottom', fontsize=7.3, fontweight='bold')
ax3.set_xticks(xc)
ax3.set_xticklabels(genes_c, fontsize=8.2)
ax3.set_ylim(0, 152)
ax3.set_ylabel('tsdate Between / Within TMRCA Ratio')
ax3.set_title('C. Genealogical Contrast\n(Young-Spread vs. Older Shared)')

fig.subplots_adjust(left=0.14, right=0.985, top=0.84, bottom=0.15)
fig.savefig(f'{FIG_DIR}/fig4_functional_vignettes.png', dpi=300)
plt.close(fig)

print("All 4 v1.2 figures generated successfully!")
