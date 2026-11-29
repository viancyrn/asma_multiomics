# Multi-Omics Analysis of Asthma
**Integrative analysis of RNA sequencing, DNA methylation, and clinical characteristics to investigate epithelial barrier-associated molecular changes in asthma.**

## Project overview
The airway epithelium provides a physical and immunological barrier against inhaled allergens, pathogens, and environmental pollutants. Its function depends on intercellular junctions, cell adhesion, mucociliary clearance, mucus production, and coordinated immune responses. Alterations in these processes may contribute to airway inflammation and epithelial dysfunction in asthma (Loxham & Davies, 2017; Hellings & Steelant, 2020).
DNA methylation is an epigenetic mechanism associated with transcriptional regulation. Integrating DNA methylation and gene expression measurements from the same participants allows potential relationships between epigenetic variation and asthma-associated transcriptional changes to be investigated.
This project combines publicly available RNA-seq, DNA methylation, and clinical data, focusing on epithelial barrier-associated genes and inflammatory signaling pathways. Analyses were performed using R and Linux-based command-line tools, with emphasis on reproducibility, transparent sample selection, and biological interpretation.

### Research question
**Are DNA methylation changes associated with altered expression of epithelial barrier-related genes in asthma compared with healthy controls?**

### Research objectives
1. Characterize the clinical and molecular differences between participants with asthma and healthy controls.
2. Identify differentially expressed genes and enriched biological pathways associated with asthma.
3. Investigate differential DNA methylation, particularly in epithelial barrier-related genes.
4. Explore associations between DNA methylation and gene expression using matched multi-omics samples.

The study is observational and exploratory. Associations between molecular measurements are not interpreted as evidence of causality or directly measured epithelial permeability.

## 1. Datasets and study design
### Data sources
Publicly available datasets were retrieved from the NCBI Gene Expression Omnibus (GEO) using GEOquery (Davis & Meltzer, 2007). The original dataset study was published by Magnaye et al. (2022).

| Accession | Data type |
|---|---|
| [GSE201872](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201872) | DNA methylation and clinical metadata |
| [GSE201955](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201955) | RNA-seq and associated metadata |
| [GSE210843](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210843) | GEO SuperSeries linking the molecular datasets |

### Metadata exploration and eligibility
The methylation dataset contained 142 samples measured using two Illumina platforms.

| Platform | Asthma | Control | Total |
|---|---:|---:|---:|
| GPL13534 (450K) | 71 | 41 | 112 |
| GPL21145 (EPIC) | 25 | 5 | 30 |
| **Total** | **96** | **46** | **142** |

Only GPL13534 samples were considered for the primary analysis to avoid combining different methylation platforms. Eligible participants were required to have BMI < 30 kg/m² and to be current non-smokers. These criteria resulted in 41 eligible methylation candidates: 23 asthma and 18 controls.
Participant identifiers were matched between methylation and RNA-seq metadata. Recruitment source, asthma status, demographic variables, and sample correspondence were examined before cohort selection.
The initial matched cohort contained 20 participants, selected using a fixed random seed to balance asthma and control groups within ABRIDGE and CABFIR. The analysis was subsequently expanded to 31 matched participants to improve statistical power. The expanded cohort is the primary study population for the molecular analyses.

### Final study cohort

| Recruitment cohort | Asthma | Control | Total |
|---|---:|---:|---:|
| ABRIDGE | 8 | 6 | 14 |
| CABFIR | 7 | 10 | 17 |
| **Total** | **15** | **16** | **31** |

ROLD was excluded because it lacked eligible controls. Recruitment source and methylation batch were confounded and therefore could not be estimated independently.
The sample mapping is stored in [`data/metadata/multiomics_canonical_sample_mapping_n31.csv`](data/metadata/multiomics_canonical_sample_mapping_n31.csv).

### Study design workflow
The diagram uses conventional flowchart notation: rounded terminal nodes for the start and end, cylinders for data repositories, parallelograms for data inputs and outputs, rectangles for analyses, and diamonds for eligibility decisions.

```mermaid
flowchart TD
    A([Start: multi-omics study])
    B[(GEO datasets)]
    C["Extract and harmonize clinical metadata"]
    D{"GPL13534, BMI < 30, non-smoker?"}
    E[/"41 eligible methylation candidates"/]
    F["Exclude ineligible samples"]
    G["Match methylation and RNA-seq participant IDs"]
    X[/"37 matched participants: 21 asthma, 16 controls"/]
    H{"ABRIDGE or CABFIR?"}
    I["Exclude ROLD participants"]
    J[/"Final cohort: n = 31 — 15 asthma, 16 controls"/]
    K["RNA-seq analysis"]
    L["DNA methylation analysis"]
    M["Exploratory multi-omics integration"]
    N([Biological interpretation])

    A --> B --> C --> D
    D -->|Yes| E --> G --> X --> H
    D -->|No| F
    H -->|Yes| J
    H -->|No| I
    J --> K
    J --> L
    K --> M
    L --> M
    M --> N

    classDef data fill:#DFEAF7,stroke:#4675B2,color:#163B58
    classDef process fill:#E6F2EA,stroke:#47855B,color:#20482C
    classDef decision fill:#FFF1D6,stroke:#C68A24,color:#694A11

    class B,E,X,J data
    class C,F,G,I,K,L,M process
    class D,H decision
```

## 2. Clinical exploratory data analysis
### Objective and statistical methods
Clinical exploratory data analysis (EDA) characterized demographic variables, airway inflammation, and pulmonary function. Variables included age, sex, BMI, fractional exhaled nitric oxide (FeNO), total serum IgE, blood eosinophils, bronchoalveolar lavage (BAL) eosinophils and neutrophils, FEV1, FVC, and FEV1/FVC.
Continuous variables were summarized using descriptive statistics and visualized using boxplots with individual observations. Group differences were assessed using two-sided Wilcoxon rank-sum tests, with Benjamini–Hochberg (BH) adjustment for multiple testing. Selected inflammatory biomarkers were evaluated in relation to pulmonary function using Spearman correlations.

### Clinical distributions
![Clinical biomarker and lung-function distributions](results/figures/08_clinical_distributions_n31.png)
*Figure 1. Clinical biomarker and pulmonary function distributions in the expanded cohort (n = 31).*

![Airway inflammation and pulmonary function](results/figures/09_inflammation_lung_function_n31.png)
*Figure 2. Exploratory associations between inflammatory biomarkers and pulmonary function.*

The original n = 20 clinical analyses represented an earlier stage of the project. In that cohort, FeNO and BAL eosinophils were higher in asthma after multiple-testing correction. Those initial p-values are not extrapolated to the expanded cohort.
In the expanded cohort (n = 31), fractional exhaled nitric oxide (FeNO) was significantly higher in participants with asthma (median 38 ppb, IQR 17.5–72.5; n = 15) than in controls (median 12 ppb, IQR 9.5–14.25; n = 16). The difference was significant after Benjamini–Hochberg correction (adjusted p = 0.000970; two-sided Wilcoxon rank-sum test), consistent with greater airway inflammatory activity in the asthma group.
Clinical differences provide context for interpreting transcriptomic and methylation findings but cannot independently establish epithelial barrier dysfunction.

## 3. RNA sequencing analysis
### Processing and quantification
RNA-seq data were processed using Bash scripts. Initial quality was evaluated using FastQC (Andrews, 2010), and reports were summarized using MultiQC (Ewels et al., 2016). Reads were processed using fastp (Chen et al., 2018) and Cutadapt (Martin, 2011), followed by post-trimming quality assessment.
Transcript abundance was quantified using Salmon (Patro et al., 2017) with a decoy-aware reference index based on Ensembl GRCh38 release 115. Transcript-level estimates were imported and summarized at gene level using tximport (Soneson et al., 2015).

### RNA-seq workflow and file formats
The flowchart distinguishes the files required by each method from the analytical operations. The Salmon index and transcript-to-gene mapping are reference inputs, while sample metadata are required to construct the DESeq2 model.

```mermaid
flowchart TD
    A([Start: RNA-seq analysis])
    B[/"Raw reads: FASTQ.gz"/]
    C["FastQC: initial read quality"]
    D["fastp and Cutadapt: read preprocessing"]
    E[/"Processed reads: FASTQ.gz"/]
    F["FastQC / MultiQC: post-trimming QC"]
    G[/"QC reports: HTML, ZIP, TSV"/]
    H["Salmon: transcript quantification"]
    R[/"Decoy-aware Salmon index"/]
    I[/"Transcript estimates: quant.sf"/]
    T[/"Transcript-to-gene mapping"/]
    J["tximport: gene-level summarization"]
    K[/"Gene-level counts: RDS"/]
    L["Sample QC and PCA"]
    U[/"Matched sample metadata: CSV"/]
    M["DESeq2: differential expression"]
    N[/"DE results: CSV and RDS"/]
    O["Epithelial gene analysis"]
    P["GSEA: ranked pathway analysis"]
    Q([Transcriptomic interpretation])

    A --> B --> C --> D --> E --> F
    F --> G
    F --> H
    R --> H
    H --> I --> J
    T --> J
    J --> K --> L --> M --> N
    U --> M
    N --> O --> Q
    N --> P --> Q

    classDef file fill:#DFEAF7,stroke:#4675B2,color:#163B58
    classDef process fill:#E6F2EA,stroke:#47855B,color:#20482C
    class B,E,G,R,I,T,K,U,N file
    class C,D,F,H,J,L,M,O,P process
```

### RNA-seq quality control
Salmon quantification was completed for all 31 samples. Exploratory quality control examined mapped fragment counts, sample-level expression distributions, PCA, and potential influences of sequencing depth.
Two samples required particular attention: SRR19020907 showed substantial read loss during preprocessing and comparatively low sequencing depth, while SRR19020966 displayed an atypical hemoglobin/erythroid expression signature. Both samples were retained in the primary model and evaluated through sensitivity analyses.

![RNA-seq outlier quality control](results/gene_expression/figures/52_rnaseq_outlier_qc_final_n31.png)
*Figure 3. RNA-seq quality-control assessment of sample structure, sequencing depth, and atypical expression signatures.*

### Differential expression analysis
Differential expression was assessed using DESeq2 (Love et al., 2014). The primary design accounted for recruitment source, while a secondary model additionally adjusted for age and sex.

| Analysis | Statistical design |
|---|---|
| Primary model | `~ recruitment_source + rnaseq_group` |
| Secondary model | `~ recruitment_source + age + sex + rnaseq_group` |
| Sensitivity analyses | Alternative sample inclusion and model comparisons |

The primary model tested 17,103 genes and identified **99 differentially expressed genes (FDR < 0.05)**. Of these, 83 showed higher expression in asthma and 16 showed higher expression in controls. The secondary age- and sex-adjusted model identified 63 significant genes.

![Differential expression MA plot](results/gene_expression/figures/01_deseq2_ma_plot_n31.png)
*Figure 4. MA plot for the primary DESeq2 comparison.*

![Differential expression volcano plot](results/gene_expression/figures/02_deseq2_volcano_n31.png)
*Figure 5. Differentially expressed genes in asthma versus controls.*

The most prominent asthma-associated expression signals included CLCA1 and CST1. Other significant genes included ZNF467, ANO7, PHACTR3, FLNC, FA2H, TCIM, and B3GNT6. These findings indicate substantial transcriptomic differences but do not independently establish changes in protein abundance, epithelial permeability, or causal regulation.

### Gene annotation considerations
Differential expression was tested at the Ensembl gene-identifier level. Subsequent annotation revealed that distinct Ensembl IDs can map to the same gene symbol, including CEACAM21, OCLN, and TJP1. These mappings require verification against the reference annotation (Ensembl GRCh38 release 115) before selecting representative gene-level estimates.
Consequently, the reported numbers of differentially expressed features refer to tested Ensembl identifiers rather than necessarily unique gene symbols. Ambiguous mappings were not resolved by selecting the lowest adjusted p-value.

## 4. Epithelial barrier-associated genes
### Biological rationale
The airway epithelial barrier depends on structural junctions, cellular adhesion, epithelial differentiation, and mucus-related functions. A literature-informed panel of 28 epithelial-associated genes was examined, with a narrower 17-gene structural barrier panel used to distinguish structural effects from broader inflammatory and secretory responses.
The initial candidate panels were distinguished from exploratory genes prioritized after differential-expression analysis. Subsequent examination of CDH26, CLCA1, and CST1 was treated transparently rather than presented as independent prespecified discovery.

### Analysis hierarchy and candidate selection
The analyses were organized into primary, secondary, sensitivity, and exploratory components to distinguish the principal asthma–control comparisons from subsequent data-informed investigations.

| Analysis level | Approach | Interpretation |
|---|---|---|
| Primary | DESeq2 and limma models adjusted for recruitment source | Principal differential-expression and differential-methylation comparisons |
| Secondary | Additional adjustment for age and sex | Assessment of demographic confounding |
| Sensitivity | Alternative sample inclusion, outlier handling, and model specifications | Evaluation of result robustness |
| Exploratory | Epithelial gene prioritization, panel reclassification, equivalence testing, and CpG–expression associations | Hypothesis generation rather than independent confirmation |

The epithelial investigation began with a literature-informed 28-gene panel and a narrower 17-gene structural analysis. The biological classification of CDH26 was subsequently reconsidered, while further prioritization of CLCA1 and CST1 was informed by exploratory RNA-seq findings. These modifications are distinguished from the original candidate selection to avoid retrospectively presenting them as prespecified hypotheses.

### Gene expression results
The broader epithelial analysis included significant genes associated with epithelial differentiation, inflammatory signaling, and secretory processes, including CLCA1, CST1, B3GNT6, SCEL, CDH26, NOS2, and KRT18.

![Epithelial gene differential expression](results/epithelial_barrier/figures/01_exploratory_epithelial_de_n31.png)
*Figure 6. Differential expression of selected epithelial barrier-associated genes.*

![Epithelial gene-expression heatmap](results/epithelial_barrier/figures/02_epithelial_gene_expression_heatmap_n31.png)
*Figure 7. Expression patterns of selected epithelial-associated genes across participants.*

Within the narrower structural barrier panel, CDH26, SCEL, and KRT18 were significant in genome-wide differential-expression testing. KRT19 was significant only under exploratory within-panel correction, which is not equivalent to genome-wide significance.

### Sensitivity to age and sex adjustment
The primary DESeq2 analysis identified 99 differentially expressed Ensembl gene features (FDR < 0.05), compared with 63 after additional adjustment for age and sex. All seven highlighted epithelial-associated genes—CLCA1, CST1, B3GNT6, SCEL, CDH26, NOS2, and KRT18—remained significant in the adjusted model, with positive log2 fold changes in asthma.
These findings indicate that the seven transcriptional associations are maintained after demographic adjustment. However, their differential expression does not independently demonstrate impaired epithelial barrier integrity or altered permeability.

![Structural barrier gene expression](results/dna_methylation/figures/05_structural_barrier_de_forest_n31.png)
*Figure 8. Differential expression estimates for the structural epithelial barrier panel.*

These findings suggest heterogeneous changes in epithelial-associated transcription rather than uniform differential expression across canonical junction genes. The absence of direct functional assays limits conclusions about epithelial barrier integrity.

## 5. Gene-set enrichment analysis
### Methods
Gene-set enrichment analysis (GSEA; Subramanian et al., 2005) was performed using DESeq2 Wald statistics and the fgsea package (Korotkevich et al., 2021). Gene sets included MSigDB Hallmark (Liberzon et al., 2015), Gene Ontology Biological Process (GO-BP), and Reactome pathways.
A positive normalized enrichment score (NES) indicates enrichment toward the asthma-associated end of the ranking, while a negative NES indicates enrichment toward controls. Multiple-testing correction was applied to the evaluated gene sets.

### Hallmark pathway enrichment
Significant asthma-associated pathways included interferon-gamma response, interferon-alpha response, TNFA signaling via NF-κB, and IL6/JAK/STAT3 signaling.

![Hallmark pathway enrichment](results/gsea/figures/01_hallmark_significant_pathways.png)
*Figure 9. Significantly enriched Hallmark pathways in asthma and controls.*

Representative enrichment plots show the distribution of pathway-associated genes across the ranked transcriptome.

![Interferon-gamma response enrichment](results/gsea/figures/03_hallmark_interferon_gamma_response.png)
*Figure 10. Running enrichment score for the interferon-gamma response.*

### GO and Reactome enrichment
GO-BP and Reactome results identified immune-related responses and translation-associated pathways. Several immune processes were enriched toward asthma, whereas multiple translation-related processes showed enrichment toward controls.

![GO and Reactome pathway enrichment](results/gsea/figures/02_go_reactome_enriched_pathways.png)
*Figure 11. GO Biological Process and Reactome enrichment patterns.*

### Sensitivity and cell-associated expression signatures
Interferon-gamma response remained significantly enriched toward asthma after adjustment for age and sex and after excluding both atypical RNA-seq samples (SRR19020907 and SRR19020966; n = 29). Intraciliary transport and cilium assembly also remained significantly enriched toward controls in these analyses.
TNFA signaling via NF-κB and cytoplasmic translation remained significant in the n = 29 sensitivity analysis, although their enrichment estimates changed. Hallmark apical junction, which was not significant in the primary n = 31 analysis (FDR = 0.251), became significant after excluding both atypical samples (n = 29; FDR = 0.0155).
These findings indicate that some pathway-level signals are sensitive to sample composition. In particular, the apical-junction result should be interpreted as exploratory rather than as evidence of altered epithelial barrier permeability.

![GSEA robustness](results/gsea/figures/04_pathway_enrichment_robustness.png)
*Figure 12. Sensitivity of selected pathway NES values to analytical adjustments.*

Because bulk expression profiles can reflect both cell-intrinsic regulation and differences in cell composition, exploratory cell-associated expression signatures were also investigated.

![Cell-associated expression signatures](results/gsea/figures/05_cell_type_expression_signatures.png)
*Figure 13. Exploratory basal, ciliated, immune, and secretory gene-expression signature scores.*

![Cell-signature pathway correlations](results/gsea/figures/06_cell_signature_pathway_correlations.png)
*Figure 14. Exploratory correlations between cell-associated expression signatures and selected biological pathway scores.*

These signature scores describe relative marker expression, not estimated cell proportions. Consequently, the results cannot independently establish changes in cell abundance or identify the cellular origin of individual pathway signals.

## 6. DNA methylation analysis
### Data preparation and quality control
DNA methylation was evaluated in the same 31 matched participants using GPL13534 data. The analysis used methylation measurements obtained through GEO, with M-values retained for statistical modeling and beta values derived for interpretation and visualization.
Quality control included sample matching, missing-value checks, beta-value distributions, and PCA.

![Methylation beta-value distributions](results/dna_methylation/figures/01_beta_distributions_n31.png)
*Figure 15. DNA methylation beta-value distributions across the matched participants.*

![Methylation PCA](results/dna_methylation/figures/02_methylation_pca_n31.png)
*Figure 16. Principal component analysis of DNA methylation M-values.*

### Differential methylation
Differentially methylated positions were assessed using limma (Ritchie et al., 2015), adjusting for recruitment cohort in the primary model. A secondary model also considered age and sex. Multiple-testing correction followed Benjamini and Hochberg (1995).
The primary analysis tested **61,161 CpG sites**. No CpGs reached FDR < 0.05, while seven reached FDR < 0.10.

![Differential methylation volcano plot](results/dna_methylation/figures/03_differential_methylation_volcano_n31.png)
*Figure 17. Differential methylation in asthma versus controls, with exploratory CpGs highlighted at FDR < 0.10.*

The absence of statistically significant CpGs at FDR < 0.05 does not establish the absence of methylation differences. Limited sample size, incomplete CpG coverage, potential cell-composition differences, and technical variability constrain statistical power and interpretation.

## 7. Exploratory multi-omics integration
### Rationale and methods
Integration was performed using matched RNA-seq and DNA methylation samples. Methylation M-values were compared with variance-stabilized gene-expression measurements to explore whether CpG methylation was associated with transcriptional variation.
Candidate CpG–gene pairs were selected using available methylation annotation and gene-expression results. Models accounted for recruitment source and asthma status; additional sensitivity analyses considered age, sex, and influential observations.

### DNA methylation and integration workflow
The workflow shows the actual data representations required by the methylation and integration analyses. It begins with GEO methylation measurements rather than IDAT files, because raw IDAT processing was not part of the reported workflow.

```mermaid
flowchart TD
    A([Start: DNA methylation analysis])
    B[/"GEO CpG methylation data"/]
    C[/"Matched sample metadata: CSV"/]
    D["Match participants and perform QC"]
    E["M-value matrix: RDS"]
    F["Derive beta values for visualization"]
    G["Methylation PCA and distributions"]
    H["limma: differential methylation"]
    I[/"CpG statistics: CSV"/]
    J["CpG annotation and gene matching"]
    K[/"Candidate CpG-gene table: CSV"/]
    L[/"RNA-seq expression: VST matrix"/]
    M["Matched methylation-expression modeling"]
    N["BH multiple-testing correction"]
    O["Age/sex and sample sensitivity analyses"]
    P[/"Association results: CSV and figures"/]
    Q([Integrated biological interpretation])

    A --> B --> D
    C --> D
    D --> E
    E --> F --> G
    E --> H
    C --> H
    H --> I --> J --> K --> M
    L --> M
    C --> M
    M --> N --> O --> P --> Q

    classDef file fill:#DFEAF7,stroke:#4675B2,color:#163B58
    classDef process fill:#E6F2EA,stroke:#47855B,color:#20482C
    class B,C,E,I,K,L,P file
    class D,F,G,H,J,M,N,O process
```
### Methylation–expression associations

The exploratory analysis evaluated **29 candidate CpG–gene pairs across eight genes**, using paired methylation and RNA-seq measurements from the n = 31 cohort. Methylation M-values were associated with variance-stabilized gene-expression measurements, accounting for recruitment source and asthma status.

Candidate selection was partly informed by differential-methylation results, including CpGs meeting an exploratory FDR threshold of 0.10. Consequently, Benjamini–Hochberg correction across the 29 selected pairs does not account for the preceding data-driven selection process. The resulting adjusted p-values should therefore be interpreted as exploratory rather than confirmatory.

In the primary candidate-level analysis, **two CpG–expression associations involving GJB2 reached FDR < 0.05**. However, neither remained significant after additional adjustment for age and sex. An association involving CHI3L1 was nominally significant but did not survive multiple-testing correction.

Importantly, neither GJB2 nor CHI3L1 was differentially expressed between asthma and control participants in the primary RNA-seq analysis (GJB2: FDR = 0.645; CHI3L1: FDR = 0.636). This distinction is relevant because within-cohort methylation–expression associations and between-group differential expression address different statistical questions.

![Exploratory CpG methylation by cohort](results/dna_methylation/figures/04_exploratory_cpgs_by_cohort_n31.png)
*Figure 18. Exploratory CpG methylation patterns by recruitment cohort.*

### Sensitivity analyses and biological interpretation

Sensitivity analyses additionally considered age, sex, and the exclusion of two atypical RNA-seq samples (SRR19020907 and SRR19020966). No candidate CpG–expression association remained significant at FDR < 0.05 after demographic adjustment.

![Adjusted methylation-expression associations](results/dna_methylation/figures/06_adjusted_exploratory_multiomics_n31.png)
*Figure 19. Exploratory CpG–expression relationships and demographic sensitivity.*

A separate targeted structural-barrier analysis examined gene-level methylation–expression relationships using available annotated CpGs. Ten of the 17 structural panel genes had both RNA-seq expression and at least one eligible CpG. No structural-barrier association remained significant at FDR < 0.05 after the applied adjustments.

Overall, the methylation–expression analyses identified nominal associations at selected loci, but these findings were not robust to age and sex adjustment. They do not establish methylation-dependent transcriptional regulation or a causal mechanism underlying epithelial barrier dysfunction in asthma.

## 8. Discussion
### Transcriptomic changes in asthma
The primary RNA-seq analysis identified 99 significant genes and multiple enriched inflammatory pathways. Strong signals involving CLCA1, CST1, and related epithelial-associated genes suggest that asthma is accompanied by changes in epithelial secretory activity, differentiation, and immune signaling.
The enrichment of interferon responses and TNFA/NF-κB-related pathways indicates coordinated inflammatory transcriptional activity. However, these observations may reflect both cellular responses and differences in cell-type-associated expression patterns.

### Epithelial barrier interpretation
The epithelial barrier analysis identified differential expression of selected adhesion- and differentiation-associated genes but did not demonstrate a uniform change across canonical junctional components.
Importantly, RNA abundance does not directly quantify protein localization, junction organization, epithelial permeability, or barrier function. The transcriptomic findings therefore support hypotheses about altered epithelial regulation but do not establish structural barrier disruption.

### Epigenetic interpretation
Genome-wide methylation analysis did not identify significant CpGs at FDR < 0.05. Although exploratory methylation–expression associations were observed for GJB2, they did not remain significant after additional demographic adjustment.
The available results therefore do not provide robust evidence that methylation alterations explain the observed epithelial-associated transcriptional differences in this cohort.

### Limitations
- The expanded cohort remained relatively small (n = 31), limiting statistical power.
- Recruitment source and methylation batch were confounded.
- Sequencing depth and atypical expression signatures may influence transcriptomic analyses.
- Bulk molecular profiles cannot distinguish cell-intrinsic regulation from cell-composition effects.
- Methylation array coverage and filtering restricted the CpG sites available for integration.
- Several candidate-gene and CpG analyses were exploratory or post-selection.
- Molecular associations cannot establish causality or directly measured epithelial barrier dysfunction.

## 9. Conclusions
This exploratory multi-omics analysis identified asthma-associated differences in gene expression and enrichment of inflammatory and epithelial-associated pathways. The strongest transcriptomic signals involved immune responses, epithelial secretory processes, and cellular differentiation.
In contrast, differential DNA methylation analysis identified no CpGs at FDR < 0.05. Exploratory methylation–expression associations were sensitive to additional adjustment and did not establish a robust epigenetic mechanism.
**Overall, the findings support altered epithelial-associated transcriptional activity in asthma, but do not demonstrate DNA methylation-mediated epithelial barrier dysfunction.**
Larger cohorts, cell-type-resolved molecular profiling, independent replication, and functional epithelial barrier measurements would be necessary to evaluate these mechanisms further.

## 10. Reproducibility and project organization
### Analysis scripts
All analytical scripts are maintained in the `code/` directory.

| Analysis stage | Script |
|---|---|
| GEO methylation metadata | [`01_download_metadata.R`](code/R/01_download_metadata.R) |
| RNA-seq metadata and matching | [`02_rnaseq_metadata.R`](code/R/02_rnaseq_metadata.R) |
| Clinical exploratory analysis | [`03_clinical_eda.R`](code/R/03_clinical_eda.R) |
| Salmon transcript import | [`04_salmon_tx_import.R`](code/R/04_salmon_tx_import.R) |
| Differential expression | [`05_deseq2.R`](code/R/05_deseq2.R) |
| Epithelial barrier genes | [`06_epithelial_barrier_genes.R`](code/R/06_epithelial_barrier_genes.R) |
| GSEA and pathway analysis | [`07_gsea.R`](code/R/07_gsea.R) |
| DNA methylation and integration | [`08_dna_methylation.R`](code/R/08_dna_methylation.R) |

RNA-seq preprocessing scripts are stored in [`code/bash/`](code/bash/). Main outputs are organized under [`results/`](results/), with separate directories for gene expression, epithelial barrier analyses, GSEA, and DNA methylation.

### Computational environment
The software environment is documented in [`data/metadata/software_environment.md`](data/metadata/software_environment.md), including the R version, operating system, package versions, and session information.
Technical decisions, troubleshooting, processing parameters, storage organization, and methodological changes are recorded in the [`Dry Lab Journal`](DRY_LAB_JOURNAL.md).

### Input and output file formats

| Method | Required input | Main output |
|---|---|---|
| FastQC | FASTQ / FASTQ.gz | HTML and ZIP QC reports |
| fastp / Cutadapt | FASTQ / FASTQ.gz | Processed FASTQ files |
| MultiQC | Tool-generated QC reports | HTML report and summary tables |
| Salmon | Processed FASTQ and decoy-aware reference index | `quant.sf` and auxiliary metadata |
| tximport | `quant.sf`, transcript-to-gene mapping | Gene-level counts and abundances as R objects |
| DESeq2 | Gene-level counts and matched metadata | Differential-expression CSV and RDS |
| GSEA | Ranked gene statistics and gene-set definitions | Enrichment tables and figures |
| Methylation QC | GEO CpG measurements and matched metadata | M-value and beta-value matrices, QC figures |
| limma | M-value matrix and model metadata | Differential-methylation CSV |
| Multi-omics integration | M-values, VST expression, CpG annotation, metadata | CpG–gene association tables and figures |

Raw and processed FASTQ files, together with large reference files, are retained separately on external storage. The active analysis project contains the scripts, metadata, available intermediate results, and figures required for downstream interpretation. Full reproduction of raw-read processing requires access to the external data.

## 11. Data availability
Original molecular data are publicly accessible through GEO:
- [GSE201872 — DNA methylation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201872)
- [GSE201955 — RNA sequencing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201955)
- [GSE210843 — GEO SuperSeries](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210843)

The repository documents the analysis and derived results. Original dataset publications and primary literature supporting the epithelial gene-panel selection should be cited in the final scientific report.

## 12. References
### Original dataset publication
1. Magnaye KM, et al. (2022). DNA methylation signatures in airway cells from adult children of asthmatic mothers reflect subtypes of severe asthma. *Proceedings of the National Academy of Sciences*, 119(24), e2116467119. https://doi.org/10.1073/pnas.2116467119

### Biological background and epithelial barrier function
1. Loxham M, Davies DE. (2017). Phenotypic and genetic aspects of epithelial barrier function in asthmatic patients. *Journal of Allergy and Clinical Immunology*, 139(6), 1733–1751. https://doi.org/10.1016/j.jaci.2017.04.005
2. Hellings PW, Steelant B. (2020). Epithelial barriers in allergy and asthma. *Journal of Allergy and Clinical Immunology*, 145(6), 1499–1509. https://doi.org/10.1016/j.jaci.2020.04.010

### Bioinformatics methods and software
1. Davis S, Meltzer PS. (2007). GEOquery: a bridge between the Gene Expression Omnibus (GEO) and BioConductor. *Bioinformatics*, 23(14), 1846–1847. https://doi.org/10.1093/bioinformatics/btm254
2. Andrews S. (2010). FastQC: A Quality Control Tool for High Throughput Sequence Data. *Babraham Bioinformatics*. https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
3. Chen S, Zhou Y, Chen Y, Gu J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*, 34(17), i884–i890. https://doi.org/10.1093/bioinformatics/bty560
4. Martin M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal*, 17(1), 10–12. https://doi.org/10.14806/ej.17.1.200
5. Ewels P, Magnusson M, Lundin S, Käller M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics*, 32(19), 3047–3048. https://doi.org/10.1093/bioinformatics/btw354
6. Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. (2017). Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods*, 14, 417–419. https://doi.org/10.1038/nmeth.4197
7. Soneson C, Love MI, Robinson MD. (2015). Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research*, 4, 1521. https://doi.org/10.12688/f1000research.7563.2
8. Love MI, Huber W, Anders S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550. https://doi.org/10.1186/s13059-014-0550-8
9. Subramanian A, et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *Proceedings of the National Academy of Sciences*, 102(43), 15545–15550. https://doi.org/10.1073/pnas.0506580102
10. Korotkevich G, Sukhov V, Budin N, Shpak B, Artyomov MN, Sergushichev A. (2021). Fast gene set enrichment analysis. *bioRxiv*, preprint. https://doi.org/10.1101/060012
11. Korotkevich G, Sukhov V, Golikov N, Sergushichev A. fgsea: Fast Gene Set Enrichment Analysis. *Bioconductor*. https://doi.org/10.18129/B9.bioc.fgsea
12. Liberzon A, et al. (2015). The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Systems*, 1(6), 417–425. https://doi.org/10.1016/j.cels.2015.12.004
13. Ritchie ME, et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*, 43(7), e47. https://doi.org/10.1093/nar/gkv007
14. Benjamini Y, Hochberg Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B*, 57(1), 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
