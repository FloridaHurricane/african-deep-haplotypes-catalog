# Reproducible Analysis Code — African Deep Haplotypes Catalog (v1.2)

This directory contains the Python scripts used to discover, quality-audit, simulate, plot, and compile the v1.2 manuscript (*A Genome-Wide Long-Read Catalog of 1,560 Deeply Diverged African Haplotypes*).

The package is standalone: every script resolves its inputs and outputs relative to the repository root (`Path(__file__).resolve().parent.parent`), so it runs from any working directory after cloning or unpacking. Each script also accepts optional CLI overrides (`--help` lists them). No script reads files outside this package, except `01_hgsvc3_discovery_scan.py`, which streams the publicly released HGSVC3 SNV VCF over HTTPS.

## Software Environment
- Python: `3.12` or `3.13` (tested on 3.12.16 and 3.13.5)
- Pinned Python packages: see `requirements.txt` (`numpy 2.5.5`, `scipy 1.18.1`, `msprime 1.4.5`, `matplotlib 3.11.2`, `markdown 3.11.4`)
- PDF compilation additionally needs headless `google-chrome` (or `chromium`) on `PATH`

```bash
python -m pip install -r code/requirements.txt
# or, without installing globally:
uv run --with-requirements code/requirements.txt python code/02_grch38_qc_and_span_matched_controls.py
```

## Data files (`../data/`)
- `gold_pool_1560_grch38.bed`, `audited_1488_grch38.bed` — GRCh38 coordinates of the 1,560 Gold-pool stretches and the 1,488-locus audited subset.
- `gold_pool_1560_full_qc.tsv` — 1,560-row GRCh38 SegDup / YRI recombination / QC-tier table (column `overlapping_genes` lists genes overlapping each stretch in the discovery annotation).
- `flagship_15_verified.tsv` — verification table for the 15 flagship loci. Column `cohort_subset` distinguishes the 6 `prior_longread_reference` loci (characterized in earlier long-read work) from the 9 `novel_gold_pool` loci.
- `matched_controls_10x.tsv` — 15,600 length- and chromosome-matched random callable control windows (10 per locus) with YRI rate and GRCh38 SegDup overlap.
- `hgsvc3_22chr_annotated.json.gz` — all 6,277 raw merged candidate loci from the 22-autosome discovery scan, with artifact flags, `clean` status, novelty flags, and gene/SV annotations (input to the simulation comparison).
- `recomb_yri/PyrhoYRI_GRCh38_chr{1..22}.txt.gz` — empirical YRI GRCh38 `pyrho` recombination maps (Spence & Song 2019).
- `annotations/` — UCSC GRCh38 `cytoBand.txt.gz` and `gap.txt.gz`, UCSC hg19 `genomicSuperDups.txt.gz` (used by the upstream hg19-lifted SegDup proximity screen), the UCSC `hg38ToHg19.over.chain.gz` liftover chain, the public HGSVC3 tabix index `hgsvc3_snv.vcf.gz.tbi`, and `hgsvc3_sample_populations.tsv` (65 HGSVC3 samples with 1000 Genomes population / superpopulation labels).

### Note on the *VRK3* row in `flagship_15_verified.tsv`
The *VRK3* row (`prior_ref_chr19`, label `chr19:49.99Mb (VRK3)`) stores the downstream *VRK3* window `chr19:50,058,167–50,098,022` (39.9 kb), which overlaps UCSC GRCh38 SegDups across 58.56% of its span and is therefore marked `Flagged_High_SegDup`. Table 2 of the manuscript instead reports the 34.0 kb *VRK3* deep-haplotype core `chr19:49,986,743–50,020,743`, which has 0.0% SegDup overlap (Tier 1). The two intervals describe the same locus at different window definitions; the manuscript footnote discloses this.

## Scripts & Reproduction Order
1. `01_hgsvc3_discovery_scan.py` — 22-autosome HGSVC3 sliding-window (30 kb / 10 kb step) single-pass UPGMA deep-clade discovery scan and locus merging. Self-contained (tabix reader, hg38→hg19 liftover, and p-distance helpers are inlined). Streams the public HGSVC3 VCF; writes `results/discovery_scan/`.
   ```bash
   python code/01_hgsvc3_discovery_scan.py                       # all 22 autosomes
   python code/01_hgsvc3_discovery_scan.py --chroms chr22        # quick single-chromosome test
   ```
   The scan output is the raw candidate list; downstream masking/annotation produced `data/hgsvc3_22chr_annotated.json.gz`.
2. `02_grch38_qc_and_span_matched_controls.py` — Reproduces Table 1 GRCh38 SegDup and YRI recombination-rate audit across the 1,560 Gold-pool catalog, 1,488 audited subset, and 10,660 identically span-filtered (≥0.015 cM) callable controls (`code/qc_summary_v1.2.json`).
   ```bash
   python code/02_grch38_qc_and_span_matched_controls.py
   ```
3. `run_aligned_msprime_sims.py` — Runs 2.00 Gb (80 paired 5 Mb empirical YRI GRCh38 recombination segments × 5 demographic regimes) of matched-ascertainment `msprime` v1.4.5 simulations aligned to both the 1,560 Gold-pool and 5,361 All-Clean catalogs with 1,000-resample paired segment-level block-bootstrap 95% CIs (`code/aligned_msprime_results_v1.2.json`). Uses 8 worker processes.
   ```bash
   python code/run_aligned_msprime_sims.py
   ```
4. `04_make_figures_v1.2.py` — Generates all four 300-DPI publication figures (`../figures/fig1_catalog_qc.png` through `fig4_functional_vignettes.png`).
   ```bash
   python code/04_make_figures_v1.2.py
   ```
5. `05_build_pdf_v1.2.py` — Compiles `../African_Deep_Haplotypes_Catalog_v1.2.md` to `../African_Deep_Haplotypes_Catalog_v1.2.pdf` with clean academic typography and neutral running headers.
   ```bash
   python code/05_build_pdf_v1.2.py
   ```
