# Lung Adenocarcinoma RNA-seq: From Raw Reads to Candidate Biomarkers

An end-to-end, reproducible RNA-seq analysis of lung adenocarcinoma (LUAD), in two parts:

1. **Sequencing pipeline (Linux / Snakemake):** raw paired-end FASTQ → QC (FastQC, fastp, MultiQC) → transcript quantification (Salmon) → gene-level counts (tximport), run on tumor/normal pairs from a public LUAD cohort (GSE40419). Runs locally or on an HPC cluster via a SLURM profile.
2. **Cancer genomics analysis (R / Python / SQL):** TCGA-LUAD tumor vs. matched normal differential expression (DESeq2, paired design), pathway enrichment (fgsea, MSigDB Hallmarks), overall-survival association (Cox, Kaplan–Meier), results stored in a SQLite database and served through an interactive R Shiny explorer.

> **Question:** Which genes and pathways most consistently distinguish LUAD tumors from adjacent normal lung tissue in the same patient, and are any of them associated with overall survival?

---

## Key results

**1. Tumor vs. matched normal (TCGA-LUAD, 58 patients, 116 samples).**
Tissue type is the dominant source of variation: tumors and normals separate on PC1 (48% of variance), with tumors far more heterogeneous than normal lung. Paired DESeq2 found **3,414 genes** at FDR < 0.05 and |log2FC| > 1 (**1,218 up, 2,196 down** in tumor) out of 15,227 tested protein-coding genes. The most strongly lost genes mark normal alveolar and capillary tissue (*SFTPC*, *AGER*, *CA4*, *CLDN18*, *PECAM1*, *TEK*); gained genes include matrix remodeling (*MMP11*, *MMP13*, *COL11A1*), hypoxia (*CA9*) and *FAM83A*.

| PCA | Volcano |
|---|---|
| ![PCA](results/figures/pca.png) | ![Volcano](results/figures/volcano.png) |

**2. Pathways.** 27 of 50 MSigDB Hallmark gene sets changed at FDR < 0.05. Tumors gained proliferation programs (E2F targets, MYC targets, G2M checkpoint, mitotic spindle, DNA repair) and glycolysis/mTORC1 signaling, and lost inflammatory (TNFα/NF-κB, IL-6/JAK/STAT3), TGF-β, coagulation and myogenesis programs — consistent with the hallmarks of sustained proliferation and reprogrammed energy metabolism.

![GSEA](results/figures/gsea_hallmarks.png)

**3. Survival (504 primary tumors, 182 deaths).** Of the top 25 DE genes, 3 were associated with overall survival at FDR < 0.05, and 2 remained so after adjusting for age and stage:

| Gene | Tumor vs. normal | HR per SD (FDR) | HR adjusted for age + stage (FDR) |
|---|---|---|---|
| *FAM83A* | ~82× higher | 1.53 (1e-5) | 1.40 (4e-4) |
| *CLEC3B* | ~19× lower | 0.74 (0.002) | 0.78 (0.02) |
| *SFTPC* | ~140× lower | 0.82 (0.048) | 0.84 (0.11, n.s.) |

The pattern is coherent: tumors that look *less* like normal lung (high *FAM83A*, low *CLEC3B*) have worse outcomes. *SFTPC* loses significance after adjustment and may partly reflect tumor differentiation or normal-tissue content (purity).

<img src="results/figures/km_FAM83A.png" width="420" alt="FAM83A Kaplan-Meier">

**4. Raw-read pipeline (GSE40419, 2 tumor/normal pairs, 2M read pairs each).** Salmon mapped **87–89%** of reads in all four samples; fastp retained 77–81% of reads after quality and adapter trimming; duplication < 1%; GC ~48%. FastQC's per-base sequence content flag reflects the expected random-hexamer priming bias in the first ~12 bases of RNA-seq reads; the real quality issue was 3′-end decay, mainly in Read 2, which fastp trimmed. Full report: [`results/qc/multiqc_report.html`](results/qc/multiqc_report.html).

### Exploratory side analysis: antiviral RNA-binding proteins

From my undergraduate wet-lab research on antiviral innate immunity, I checked three genes I had studied — *IGF2BP3*, *TRIM25* and *ZAP* (*ZC3HAV1*):

- ***IGF2BP3*** was 6.8× higher in tumors (FDR 2e-24), switched on in most but not all patients, and higher expression was associated with worse survival (HR 1.28 per SD, p = 0.0005; adjusted for age + stage HR 1.20, p = 0.013).
- ***TRIM25*** was consistently lower in tumors (0.56×) with no survival association; ***ZAP*** changed only slightly and inconsistently.

Three genes chosen in advance, one cohort, correlational only — a hypothesis, not a finding.

![Yang Lab genes](results/figures/yanglab_genes_paired.png)

---

## Repository layout

```
├── config/                   # Snakemake config, sample sheet, ENA run list
├── workflow/Snakefile        # FASTQ → FastQC → fastp → Salmon → MultiQC
├── profiles/slurm/           # Run the pipeline on an HPC cluster
├── scripts/
│   ├── 00_fetch_fastq.sh     # Stream the first N read pairs of each run from SRA/ENA
│   ├── 01_tximport.R         # Salmon transcripts → gene counts
│   ├── 05_get_clinical.R     # TCGA-LUAD survival data from the GDC API
│   ├── 10_download_tcga.R    # TCGA-LUAD STAR counts via TCGAbiolinks
│   ├── 11_deseq2_paired.R    # Paired tumor vs. normal DE, PCA, heatmap
│   ├── 12_enrichment.R       # Hallmark GSEA (fgsea)
│   ├── 13_survival.R         # Cox / KM for the top 25 DE genes
│   ├── 14_yanglab_genes.R    # Exploratory: IGF2BP3, TRIM25, ZAP
│   ├── 15_volcano.R          # Volcano plot from the saved DE table
│   └── 20_build_db.py        # Load results into SQLite
├── app/app.R                 # Shiny explorer backed by SQLite
├── environment.yml           # Conda environment
└── results/                  # Figures, tables, QC report
```

## How to run

```bash
# 1. Environment
conda env create -f environment.yml
conda activate luad-rnaseq

# 2. Sequencing pipeline (edit config/samples.tsv to choose runs)
bash scripts/00_fetch_fastq.sh
snakemake --cores 6                      # local
snakemake --profile profiles/slurm       # HPC cluster
Rscript scripts/01_tximport.R

# 3. TCGA analysis
Rscript scripts/10_download_tcga.R
Rscript scripts/05_get_clinical.R
Rscript scripts/11_deseq2_paired.R
Rscript scripts/12_enrichment.R
Rscript scripts/13_survival.R
Rscript scripts/14_yanglab_genes.R
Rscript scripts/15_volcano.R
python scripts/20_build_db.py

# 4. Explorer (then open http://localhost:3838)
Rscript -e 'shiny::runApp("app", port = 3838, launch.browser = FALSE)'
```

## Methods notes and limitations

- **Paired design** (`~ patient + condition`) compares each tumor with the same patient's adjacent normal lung, removing between-patient variation. Only patients with both a primary tumor and a solid-tissue-normal sample are included. Fold changes are shrunken with apeglm.
- **Survival data** come from the GDC clinical API rather than the clinical columns attached to the expression object, which lack follow-up time for most living patients. Using the latter gave only 197 patients, 92% deceased — a biased cohort; the GDC table gives 509 patients, 36% deceased.
- **Survival analysis** tests continuous, standardized expression in Cox models (univariate and adjusted for age and stage), with Benjamini–Hochberg correction across genes. Kaplan–Meier median splits are for visualization only; curve tails with few patients at risk are unreliable. All survival results are exploratory, correlational and not validated in an independent cohort.
- **Raw-read pipeline** uses the first 2 million read pairs of each run to keep compute small; this demonstrates the workflow and QC, and the same workflow scales to full runs on a cluster. FastQC v0.13 uses `--outdir` instead of `-o`; the Snakefile reflects this.

## Data

- TCGA-LUAD RNA-seq (STAR counts) and clinical data: NCI Genomic Data Commons.
- GSE40419 / ENA ERP001058: Seo et al., *Genome Research* (2012), lung adenocarcinoma tumor and adjacent normal RNA-seq. Runs used: ERR164550, ERR164473 (patient LC_C1); ERR164551, ERR164474 (patient LC_C2).

## Skills demonstrated

Linux/Bash · Snakemake · SLURM · Conda · Git/GitHub · FastQC/fastp/MultiQC · Salmon · R (DESeq2, tximport, fgsea, survival, ggplot2, Shiny) · Python (pandas, sqlite3) · SQL · REST APIs (GDC, ENA)
