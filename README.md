# A Long-Read Catalog of Deeply Diverged African Haplotypes Constrains Pleistocene Human Demographic Models

**Author:** Ryan Taylor (Independent Researcher)  
**Date:** December 20, 2026  
**Version:** v1.2  
**Repository:** https://github.com/FloridaHurricane/african-deep-haplotypes-catalog  
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25470161.svg)](https://doi.org/10.5281/zenodo.25470161)  
**Archived DOI:** https://doi.org/10.5281/zenodo.25470161

Manuscript, figures, open-data catalog files, and reproducible analysis code for a genome-wide long-read catalog of deeply diverged African haplotypes.

## Abstract

Deeply diverged autosomal haplotypes enriched in sub-Saharan African populations have been attributed to Middle-to-Late Pleistocene admixture from unsampled ("ghost") archaic groups, weakly structured ancestral African stem populations, or long-persisting ancestral polymorphism. However, short-read phasing errors, segmental duplication (SegDup) mismapping, and recombination coldspot ascertainment have complicated physical validation and demographic inference. Here we present a genome-wide long-read catalog of deeply diverged African haplotypes built by scanning 231,060 sliding 30 kb windows (12,024,549 SNVs) across 130 haplotype-resolved HGSVC3 assemblies (60 African, 70 non-African). Masking structural-artifact regions and requiring YRI genetic span ≥ 0.015 cM yields **1,560 Gold-pool haplotypes** (and a stricter **1,488-locus audited subset**). Against 10,660 identically span-filtered (≥ 0.015 cM) callable controls, the catalog is strongly depleted for GRCh38 SegDups (**9/1,560 [0.58%]** vs. 567/10,660 [5.32%] with >20% SegDup; OR = 0.103, *p* = 1.4 × 10⁻²³; partially reflecting upstream hg19 SegDup screening) and is not enriched in coldspots (<0.1 cM/Mb: 0.06% vs. 0.11%, *p* = 1.0). Replication in HPRC Release 2, five-archaic phylogenetics including the ~200 ka Denisova 25 genome, ancient DNA checks in ~2 ka Ballito Bay A, and `tsdate` local dating across 15 flagship loci reveal a continuous spectrum of genealogies spanning deep-split/young-spread lineages and older shared variation. Matched-ascertainment `msprime` simulations (2.00 Gb; 1,000-resample block-bootstrap CIs) show that both a ~130 ka ghost pulse and ~120 ka weakly structured African stems fit the catalog comparably, while disfavoring tested recent (<45 ka) pulse models. Three functional vignettes (*VRK3*, *IFNK*, *SERPINI1*) confirm verifiable coding and regulatory variation in unique sequence.

## Contents
- `African_Deep_Haplotypes_Catalog_v1.2.pdf` — compiled manuscript, 16 pages, with four embedded 300-DPI figures.
- `African_Deep_Haplotypes_Catalog_v1.2.md` — manuscript source in Markdown.
- `figures/` — four 300-DPI figures (`fig1_catalog_qc`, `fig2_flagship_archaic_tsdate`, `fig3_demographic_simulations`, `fig4_functional_vignettes`).
- `data/` — GRCh38 BED files, QC and flagship tables, span-matched controls, annotated discovery-scan loci, YRI recombination maps, and annotation tracks (described in `code/README.md`).
- `code/` — standalone Python scripts that resolve paths relative to the repository root, plus `requirements.txt`, `qc_summary_v1.2.json`, and `aligned_msprime_results_v1.2.json`.

## Reproducing the analyses
```bash
python -m pip install -r code/requirements.txt
python code/01_hgsvc3_discovery_scan.py          # streams the public HGSVC3 SNV VCF over HTTPS
python code/02_grch38_qc_and_span_matched_controls.py   # reproduces Table 1 -> code/qc_summary_v1.2.json
python code/run_aligned_msprime_sims.py          # reproduces Table 3 -> code/aligned_msprime_results_v1.2.json
python code/04_make_figures_v1.2.py              # regenerates the four figures
python code/05_build_pdf_v1.2.py                 # rebuilds the PDF (needs headless Chrome/Chromium)
```
Tested with Python 3.12 and 3.13. See `code/README.md` for details and CLI options.

## Related preprints
- Taylor, R. (2026a). *Deeply Diverged African Haplotypes Challenge Models of Ancestral Structure and Ghost Admixture* (v4.3). Zenodo. https://doi.org/10.5281/zenodo.25414502
- Taylor, R. (2026b). *Archaic Demography and Pan-African Structure Shape Deeply Diverged African Haplotypes*. Zenodo. https://doi.org/10.5281/zenodo.25437678
- Taylor, R. (2026c). *Testing African Ghost-Population Introgression Against Weakly Structured Stems and Deep Mergers*. Zenodo. https://doi.org/10.5281/zenodo.25440377
- Taylor, R. (2026d). *Intra-Haplotype Diversity, Sub-Structure, and Ancient Sub-Saharan African Persistence of Deeply Diverged Pan-African Haplotypes*. Zenodo. https://doi.org/10.5281/zenodo.25443955
- Taylor, R. (2026e). *Long-Read Phylogenomics Resolves Heterogeneous Deeply Diverged African Haplotypes, Including a Denisovan-Pairing Structural Variant and a Functional VRK3 Lineage*. Zenodo. https://doi.org/10.5281/zenodo.25461278

## License
Code is released under the MIT License. The manuscript, figures, and data tables are licensed under Creative Commons Attribution 4.0 International (CC BY 4.0). See `LICENSE`.
