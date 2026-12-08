# Transcriptional and epigenetic alterations in asthma

**Exploratory multi-omics analysis of paired RNA sequencing, DNA methylation, and clinical data from the bronchial epithelium of participants with asthma and healthy controls.**

## Project overview

Asthma is a chronic inflammatory disease of the airways in which the bronchial epithelium plays an important role. In addition to providing a physical barrier against environmental exposures, epithelial cells contribute to mucociliary clearance, immune signaling, and airway homeostasis (Loxham & Davies, 2017; Hellings & Steelant, 2020).

As these changes in epithelial function and cellular differentiation may be reflected in gene expression, I investigated trranscriptional differences between participants with asthma and healthy controls. I also explored whether these transccriptional differences came with changes in DNA methylation, an epigenetic mechanism of transcriptional regulation.

So for this project, I used publicly available RNA sequencing, DNA methylation, and clinical data from the same study participants. I combined genome-wide analyses together with a more focused investigation of epithelial barrier-related genes and biological processes involved.

This Git repository documents the computational workflows, analytical methods and main findings. All analyses were conducted using Bash and R, and are meant to be reproducible.

### Research question

Which transcriptional changes are associated with the asthmatic bronchial epithelium and how are these changes related to DNA methylation?

**Research objectives**

1.  Characterize the clinical and demographic characteristics of participants with asthma and healthy controls.
2.  Identify deferentially expressed genes and enriched biological pathways associated with asthma.
3.  Investigate DNA methylation differences between asthma and control samples.
4.  Explore epithelial barrier-related genes and associations between DNA methylation and gene expression.

This is an exploratory and observational study and its findings should not be seen as proof of causality neither as direct measurements of epithelial barrier dysfunction.

## **Academic reason**

The project is part of an individual research assignment that was conducted as part of the MSc Medical Epigenomics programme at Radboud University Nijmegen, during a research stay at the Institute of Human Genetics, Pontificia Universidad Javeriana in Bogotá, Colombia.

-   **Research group:** EpiLab — Epigenética y Regulación Transcripcional
-   **Research supervisor:** Dr. Daniel Mauricio González Cubides
-   **Radboud University supervisor and examiner:** Dr. Klaas Mulder
-   **Researcher:** Viancy Verhoeven
-   **Project period:** October–December 2026

## 1. Data sets and study design

### Data sources

The original investigation was conducted by Magnaye et al. (2022) and investigated airway epithelial DNA methylation in relation to asthma and maternal asthma. The Gene Expression Omnibus database (GEO) was used to extract their publicly available RNA sequencing and DNA methylation data sets using GEOquery (Davis & Meltzer, 2007). Clinical and associated metadata were also accessed, while at the same time the sequencing reads were retrieved for further processing using the same method.

| Accession | Data type |
|------------------------------------|------------------------------------|
| [GSE201872](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201872) | DNA methylation and clinical metadata |
| [GSE201955](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201955) | RNA-seq and associated metadata |
| [GSE210843](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210843) | GEO SuperSeries linking the molecular datasets |

The key advantage of the data published by the original investigators was the availability of matched molecular measurements from bronchial epithelial brushing samples in combination with the clinical information from the same participants.

### Metadata exploration and eligibility

The methylation dataset contained 142 samples measured using two Illumina platforms.

| Platform        | Asthma | Control |   Total |
|-----------------|-------:|--------:|--------:|
| GPL13534 (450K) |     71 |      41 |     112 |
| GPL21145 (EPIC) |     25 |       5 |      30 |
| **Total**       | **96** |  **46** | **142** |

Only GPL13534 samples were considered for the primary analysis to avoid combining different methylation platforms. Eligible participants were required to:

-   Have a DNA methylation sample measured using GPL13534.
-   Have a BMI below 30 kg/m².
-   Be current non-smokers.
-   Have corresponding RNA-seq data available for the paired molecular analyses.

The first three criteria resulted in **41 eligible methylation candidates**, comprising 23 participants with asthma and 18 controls.

Participant identifiers were subsequently matched between the methylation and RNA-seq metadata. Recruitment source, asthma status, demographic variables, and sample correspondence were examined before cohort selection.

Of the 41 eligible methylation candidates, 37 could be matched to corresponding RNA-seq data.

ROLD was excluded as it lacked eligible controls, which would make it difficult to distinguish recruitment-associated effects from asthma-associated effects.

### Initial cohort selection and subsequent expansion

Initially, I selected a cohort of 20 participants using a fixed random seed (`set.seed(2026)`) to obtain an equal representation of participants with asthma and healthy controls within both ABRIDGE and CABFIR.

However, as I became more familiar with the available data and the computational workflow, I realized that I could include all 31 eligible matched participants from these two recruitment cohorts while maintaining the original eligibility criteria.

The cohort was therefore expanded to improve the statistical power of the downstream analyses.

| Recruitment cohort | Asthma | Control |  Total |
|--------------------|-------:|--------:|-------:|
| ABRIDGE            |      8 |       6 |     14 |
| CABFIR             |      7 |      10 |     17 |
| **Total**          | **15** |  **16** | **31** |

As recruitment source and methylation batch were directly linked, it was not possible to distinguish their individual effects in the statistical analysis.

### Final study cohort

During RNA-seq quality control, two samples showed characteristics that made me question their suitability for the downstream analyses.

These were:

-   **SRR19020907:** substantial read loss during preprocessing, relatively low sequencing depth, and reduced sample-to-sample correlation.
-   **SRR19020966:** an atypical hemoglobin-associated expression profile and reduced sample-to-sample correlation.

Following further quality assessment and discussion with my supervisor, both samples were excluded from the final molecular analyses.

As I wanted to maintain the correspondence between the RNA-seq and DNA methylation data, the methylation samples of these same two participants were also excluded.

| Cohort                        | Asthma | Control | Total |
|-------------------------------|-------:|--------:|------:|
| Initially selected cohort     |     10 |      10 |    20 |
| Expanded cohort               |     15 |      16 |    31 |
| Final cohort after RNA-seq QC |     14 |      15 |    29 |

The **final study population consisted of 29 matched participants**, including 14 participants with asthma and 15 healthy controls.

The original n = 31 analyses were used to investigate the influence of the two atypical samples and to document the development of the analysis.

The sample-exclusion decision was made following exploratory quality control and was therefore not based on a previously established exclusion criterion.

### Corresponding scripts

-   [`01_download_metadata.R`](code/R/01_download_metadata.R)
-   [`02_rnaseq_metadata.R`](code/R/02_rnaseq_metadata.R)
-   [`05_rnaseq_sample_qc.R`](code/R/05_rnaseq_sample_qc.R)

The participant-level sample manifests and corresponding clinical information are retained locally.

## 2. Clinical exploratory data analysis

Before continuing with the molecular analyses, I wanted to get a better understanding of the clinical characteristics of the selected participants and the differences between the asthma and control groups.

The clinical exploratory data analysis included demographic characteristics, inflammatory biomarkers, and pulmonary-function measurements.

### Demographic and clinical characteristics

The variables investigated included:

| Category | Measurements |
|------------------------------------|------------------------------------|
| Demographic characteristics | Age, sex, BMI |
| Clinical background | Asthma status, maternal asthma, recruitment source |
| Inflammatory biomarkers | FeNO, total IgE, BAL eosinophils, BAL neutrophils, blood eosinophils |
| Pulmonary function | FVC, FEV1, FEV1 (% predicted), FEV1/FVC |

Continuous variables were summarized using the median and interquartile range, while categorical variables were summarized using frequencies and percentages.

The demographic and clinical characteristics were first evaluated for the expanded cohort of 31 participants and subsequently updated to represent the final cohort of 29 participants.

-   [Demographic and clinical characteristics of the final cohort](results/clinical_eda/tables/14_table1_demographic_clinical_characteristics_n29.csv)
-   [Comparison of the initial and final cohorts](results/clinical_eda/tables/16_table1_cohort_comparison_n31_n29.csv)

### Statistical comparisons

The differences in clinical measurements between participants with asthma and healthy controls were investigated using two-sided Wilcoxon rank-sum tests.

Benjamini-Hochberg correction was applied to account for multiple clinical comparisons.

In addition to comparing the two clinical groups, I also investigated whether inflammatory biomarkers were associated with pulmonary function within the participants with asthma.

For this, Spearman correlations were calculated between FeNO or BAL eosinophils and FEV1/FVC.

### Clinical observations

The clinical analyses indicated differences in inflammatory characteristics between participants with asthma and healthy controls, particularly in FeNO and BAL eosinophils.

![Clinical characteristics](results/clinical_eda/figures/08_clinical_distributions_n31.png)

*Clinical and inflammatory characteristics of the expanded cohort before RNA-seq sample-level quality control (n = 31).*

As BAL eosinophils are related to airway inflammation and could also contribute to the observed differences in the molecular data, I decided to investigate their influence on the downstream differential gene expression and DNA methylation analyses.

An additional statistical model accounting for BAL eosinophil percentages was therefore included alongside the primary recruitment-adjusted model.

However, as eosinophilic inflammation is also part of asthma biology, I did not consider the BAL-adjusted model a replacement for the primary model. Instead, it was used to investigate how the estimated asthma-associated molecular differences changed after accounting for this clinical characteristic.

### Corresponding script and outputs

-   [`03_clinical_eda.R`](code/R/03_clinical_eda.R)
-   [Clinical exploratory data analysis](results/clinical_eda/)
-   [Clinical statistical comparisons](results/clinical_eda/tables/10_clinical_biomarker_statistics_n31.csv)
-   [Inflammatory biomarkers and pulmonary function](results/clinical_eda/tables/11_clinical_inflammation_correlations_n31.csv)

## 3. RNA sequencing data analysis

### RNA-seq preprocessing workflow

The raw sequencing reads were obtained from the Sequence Read Archive using the SRA Toolkit.

As I had previously performed a smaller pilot RNA-seq analysis, I was able to reuse several of the scripts that I had developed during this pilot. However, some adjustments were necessary to accommodate the characteristics of the selected sequencing libraries and the computational resources available to me.

The RNA-seq workflow consisted of:

1.  Downloading the selected SRA files using `prefetch`.
2.  Converting the SRA files to FASTQ using `fasterq-dump`.
3.  Performing initial quality control using FastQC.
4.  Processing and trimming the reads using fastp and Cutadapt.
5.  Repeating quality control after trimming.
6.  Quantifying transcript abundances using Salmon.
7.  Importing transcript-level abundance estimates into R using tximport.
8.  Performing sample-level RNA-seq quality control.
9.  Assessing differential gene expression using DESeq2.

``` mermaid
flowchart TD
    A([Start: RNA-seq analysis])
    B[/"SRA sequencing data"/]
    C["prefetch and fasterq-dump"]
    D[/"Raw FASTQ files"/]
    E["FastQC and MultiQC"]
    F["fastp and Cutadapt"]
    G[/"Processed FASTQ files"/]
    H["Post-trimming quality control"]
    I["Salmon transcript quantification"]
    J[/"Transcript abundance estimates"/]
    K["tximport: gene-level summarization"]
    L["Sample-level RNA-seq QC"]
    M[/"Final RNA-seq cohort: n = 29"/]
    N["DESeq2 differential expression"]
    O[/"Differential expression results"/]
    P([Functional and multi-omics analyses])
    A --> B --> C --> D --> E --> F --> G
    G --> H --> I --> J --> K --> L --> M --> N --> O --> P
```

### Read preprocessing and quality control

The selected RNA-seq libraries consisted of relatively short single-end sequencing reads.

During initial quality control, adapter and primer sequences were identified in several of the libraries. I therefore evaluated different trimming approaches to remove these sequences without unnecessarily discarding large numbers of reads.

The maximum retained read length was standardized to 50 bp using fastp. Cutadapt was subsequently used to target the remaining P5, P7, and TruSeq reverse-complement sequences.

| Tool     | Parameter                    | Selected value |
|----------|------------------------------|----------------|
| fastp    | Maximum retained read length | 50 bp          |
| fastp    | Worker threads               | 2              |
| Cutadapt | Minimum adapter overlap      | 18 bp          |
| Cutadapt | Maximum error rate           | 0.10           |
| Cutadapt | Minimum retained read length | 31 bp          |
| Cutadapt | Worker threads               | 2              |

The final trimming strategy allowed reads containing adapter sequences to be retained as long as their remaining length was at least 31 bp.

FastQC and MultiQC were used before and after preprocessing to evaluate the changes in read quality, adapter content, sequence composition, and read-length distributions.

Although the adapter-related quality-control failures were addressed, some differences in read retention remained between the samples.

In particular, SRR19020907 showed considerable read loss, which was taken into consideration during the subsequent sample-level quality assessment.

### Transcript quantification using Salmon

Transcript abundances were estimated using Salmon version 2.8.0 (Patro et al., 2017).

I decided to use a full decoy-aware reference index to reduce potentially incorrect assignments of reads originating from genomic regions with sequence similarities to annotated transcripts.

The reference was constructed using the Ensembl release 115 human reference transcriptome and primary genome assembly (GRCh38).

| Reference index parameter |   Value |
|---------------------------|--------:|
| Ensembl release           |     115 |
| Reference genome          |  GRCh38 |
| K-mer length              |      21 |
| Minimizer length          |      15 |
| Decoy sequences           |     194 |
| Total indexed sequences   | 315,988 |

As the sequencing reads were relatively short, a k-mer length of 21 was selected.

Due to the size of the reference index and the limited RAM available on my personal laptop, transcript quantification was performed on my supervisor's computer through a remote SSH connection.

The samples were processed sequentially using four threads per sample.

As the libraries consisted of single-end reads, the following fragment-length parameters were included:

-   Mean fragment length: `--fldMean 250`
-   Standard deviation: `--fldSD 25`

These fragment-length assumptions were not independently validated for the selected libraries.

Transcript quantification was successfully completed for all 31 samples, with Salmon-reported mapping percentages ranging from **78.26% to 86.12%**.

### Gene-level summarization using tximport

The transcript-level abundance estimates generated by Salmon were imported into R using tximport (Soneson et al., 2015).

A transcript-to-gene mapping was constructed using the corresponding Ensembl reference annotation.

The transcript abundance estimates were subsequently summarized at gene level while retaining estimated counts, abundances, and effective transcript lengths.

``` r
txi <- tximport::tximport(
  files = archivos,
  type = "salmon",
  tx2gene = tx2gene,
  countsFromAbundance = "no"
)
```

The initial gene-level matrix contained 38,678 gene features across the 31 participants.

### RNA-seq quality control

Before continuing with differential gene expression analysis, I wanted to investigate the overall structure of the transcriptomic data and whether individual samples showed expression patterns that differed considerably from the other samples.

Sample-level quality control included:

-   Salmon mapping percentages and library characteristics.
-   Normalized gene expression distributions.
-   Principal component analysis using variance-stabilized expression values.
-   Associations between sequencing depth and principal components.
-   Pairwise Spearman correlations between samples.
-   Median sample-to-sample Spearman correlations.

During the initial exploratory analysis, an association was observed between sequencing depth and PC3, suggesting that part of the variation could be related to technical characteristics rather than asthma status alone.

Two samples required particular attention:

| Sample | Median Spearman correlation | Additional observations |
|------------------------|-----------------------:|------------------------|
| SRR19020907 | 0.887 | Substantial read loss and relatively low sequencing depth |
| SRR19020966 | 0.848 | Atypical hemoglobin-associated expression signature |

For SRR19020966, approximately 4.589% of the estimated counts were associated with hemoglobin-related genes, compared with a median of approximately 0.00115% across the remaining samples.

I initially retained both samples and investigated their influence through sensitivity analyses rather than immediately excluding them.

Following further sample-level quality assessment, I applied an exploratory median Spearman correlation cutoff of 0.90.

Both samples fell below this cutoff and were subsequently excluded after considering the additional quality-control observations. This decision was also discussed with my supervisor.

The final RNA-seq analysis was therefore performed using the remaining 29 participants.

The quality-control cutoff was selected during the exploratory analysis and should not be considered a pre-registered exclusion criterion.

### Differential expression analysis

Differential gene expression was assessed using DESeq2 (Love et al., 2014).

The primary model accounted for recruitment source, as the participants originated from two different recruitment cohorts.

In addition to the primary model, I wanted to investigate whether the observed transcriptional differences were maintained after accounting for BAL eosinophils or demographic characteristics.

For this, three statistical models were evaluated.

| Analysis | Statistical design |
|------------------------------------|------------------------------------|
| Primary model | `~ recruitment_source + rnaseq_group` |
| BAL-adjusted model | `~ recruitment_source + bal_eos_pct + rnaseq_group` |
| Age/sex-adjusted model | `~ recruitment_source + age + sex + rnaseq_group` |

Before model fitting, genes were retained if they had at least 10 counts in at least as many samples as the size of the smallest clinical group (n = 14). Control was used as the reference group, and statistical significance was evaluated using Benjamini-Hochberg-adjusted p-values.

### Differential expression results

The final analysis evaluated 17,183 gene features across the 29 included participants.

| Statistical model      | Significant gene features (FDR \< 0.05) |
|------------------------|----------------------------------------:|
| Primary model          |                                     781 |
| BAL-adjustFed model    |                                       8 |
| Age/sex-adjusted model |                                     834 |

What I found particularly interesting was the considerable reduction in the number of statistically significant genes after accounting for BAL eosinophil percentages.

This suggests that the estimated asthma-associated transcriptional differences are sensitive to adjustment for this inflammatory characteristic.

However, this reduction does not establish that BAL eosinophils are responsible for all of these transcriptional differences. Adjustment can influence both the estimated effects and their statistical uncertainty.

![Primary differential gene expression](results/gene_expression/figures/04_deseq2_volcano_primary_n29.png)

*Differential gene expression between participants with asthma and healthy controls in the primary recruitment-adjusted model.*

![BAL-adjusted differential gene expression](results/gene_expression/figures/05_deseq2_volcano_bal_adjusted_n29.png)

*Differential gene expression after additional adjustment for BAL eosinophil percentages.*

![Age and sex-adjusted differential gene expression](results/gene_expression/figures/06_deseq2_volcano_age_sex_adjusted_n29.png)

*Differential gene expression after additional adjustment for age and sex.*

The volcano plots were generated separately for each statistical model and label the most significantly upregulated and downregulated genes.

### Genes significant across all three statistical models

To further investigate the influence of covariate adjustment, I compared the differential gene expression results across the three models.

Three genes remained significantly upregulated in asthma across all three models:

| Gene | Protein | Biological context |
|------------------------|------------------------|------------------------|
| **CLCA1** | Chloride channel accessory 1 | Mucus production and secretory epithelial responses |
| **CST1** | Cystatin SN | Protease inhibition and airway epithelial inflammatory responses |
| **CEACAM21** | CEA cell adhesion molecule 21 | Cell-surface-associated protein with less well-characterized relevance to asthma |

![Persistent differentially expressed genes](results/epithelial_barrier/figures/05_persistent_genes_effect_comparison_n29.png)

*Comparison of differential expression estimates for CLCA1, CST1, and CEACAM21 across the three statistical models.*

CLCA1 was particularly interesting because of its established association with asthma and mucus-related epithelial responses.

The persistent upregulation of these three genes provided a reason to investigate their biological context and whether sufficient DNA methylation measurements were available to explore possible epigenetic associations.

### Gene annotation considerations

Differential expression was tested at the Ensembl gene-identifier level.

As distinct Ensembl identifiers can map to the same gene symbol, the number of significant gene features does not necessarily correspond to the number of unique gene symbols.

Ambiguous mappings were not resolved by automatically selecting the feature with the lowest adjusted p-value.

For analyses requiring unique gene symbols, ambiguous mappings were evaluated separately or excluded according to the requirements of the corresponding analysis.

### Corresponding scripts and outputs

-   [RNA-seq preprocessing scripts](code/bash/)
-   [`04_salmon_tx_import.R`](code/R/04_salmon_tx_import.R)
-   [`05_rnaseq_sample_qc.R`](code/R/05_rnaseq_sample_qc.R)
-   [`06_deseq2.R`](code/R/06_deseq2.R)
-   [RNA-seq quality-control results](results/quality_control/)
-   [Gene expression results](results/gene_expression/)
-   [DESeq2 model summary](results/gene_expression/12_deseq2_model_summary_n29.csv)
-   [Primary differential expression results](results/gene_expression/06_deseq2_primary_n29.csv)
-   [BAL-adjusted differential expression results](results/gene_expression/07_deseq2_bal_adjusted_n29.csv)
-   [Age/sex-adjusted differential expression results](results/gene_expression/08_deseq2_age_sex_adjusted_n29.csv)
-   [Genes significant across all three models](results/gene_expression/26_significant_genes_all_models_n29.csv)

## 4. Gene-set enrichment analysis

### Methods

Although the differential gene expression analysis provided information about individual genes, I also wanted to get a better understanding of the biological processes that could be associated with the observed transcriptional differences.

Gene-set enrichment analysis (GSEA; Subramanian et al., 2005) was performed using ranked DESeq2 Wald statistics and the fgsea package (Korotkevich et al., 2021).

Instead of only considering statistically significant differentially expressed genes, this approach uses the ranked gene list to investigate whether genes belonging to a particular biological process are preferentially distributed towards one end of the list.

To investigate different aspects of the molecular changes, I included five gene-set collections from MSigDB.

| Collection | Purpose |
|------------------------------------|------------------------------------|
| H — Hallmark | Identify coordinated changes in major biological processes and signaling pathways |
| C5 — GO Biological Process | Explore more specific biological and cellular processes |
| C2 — Reactome | Investigate molecular mechanisms and biological pathways |
| C7 — ImmuneSigDB | Characterize immune and inflammatory responses |
| C8 — Cell Type Signatures | Explore cell type-associated transcriptional patterns |

GSEA was performed for all three DESeq2 models to investigate which biological processes remained enriched after additional covariate adjustment.

A positive normalized enrichment score (NES) indicates enrichment towards asthma, whereas a negative NES indicates enrichment towards controls.

Multiple-testing correction was applied to the evaluated gene sets within the corresponding analyses.

### Hallmark pathway enrichment

The Hallmark collection was used to investigate broader biological processes associated with the observed gene expression differences.

The analyses highlighted inflammatory signaling, immune responses, and epithelial-associated processes.

Six Hallmark gene sets remained significantly enriched in the same direction across all three statistical models, including:

-   Apical junction.
-   TNFA signaling via NF-κB.

![Hallmark enrichment across the three models](results/gsea/figures/05_hallmark_three_model_heatmap_n29.png)

*Comparison of Hallmark gene-set enrichment across the primary, BAL-adjusted, and age/sex-adjusted models.*

The persistent enrichment of inflammatory and epithelial-associated gene sets was particularly interesting considering the considerable reduction in the number of individually significant genes after BAL adjustment.

This illustrates how coordinated transcriptional changes across groups of genes may still be detected even when fewer individual genes reach statistical significance.

### GO Biological Process and Reactome enrichment

The GO Biological Process and Reactome collections were included to further investigate the more specific biological processes and molecular mechanisms associated with the transcriptional differences.

These analyses provided additional information about immune responses, cellular organization, epithelial differentiation, and processes related to mucociliary function.

As I was particularly interested in the bronchial epithelium, I also explored pathways associated with:

-   Keratinization and epithelial differentiation.
-   Ciliary organization and movement.
-   Intracellular and microtubule-based transport.
-   Cell adhesion and epithelial junction organization.
-   Secretory and mucus-related epithelial processes.

The results were evaluated across the three statistical models rather than only considering the primary analysis.

The enrichment of related biological pathways should not be interpreted as independent evidence for multiple distinct mechanisms, as different gene sets may contain overlapping genes.

Furthermore, enrichment of cilia-associated pathways does not directly establish altered ciliary movement, just as enrichment of junction-associated pathways does not independently establish altered epithelial permeability.

### Immune-associated expression signatures

The ImmuneSigDB collection was included to investigate transcriptional patterns associated with immune cell activity and inflammatory responses.

As the original samples consisted of bulk bronchial epithelial brushing measurements, immune-associated transcriptional patterns could reflect both inflammatory activation and differences in the cellular characteristics of the samples.

The immune-associated enrichment results were therefore considered together with the other pathway results and the available clinical information.

### Cell type-associated gene-set enrichment

The C8 gene-set collection was used to investigate transcriptional patterns associated with different cell types and cellular states.

I was particularly interested in signatures related to the lung and airway epithelium, including those associated with secretory, basal, ciliated, and goblet cells.

![Adult lung epithelial cell signatures](results/gsea/figures/21_c8_adult_lung_epithelial_signatures_n29.png)

*Enrichment of selected adult lung and epithelial cell-associated gene sets.*

Goblet cell-associated enrichment was particularly interesting when considered alongside the persistent upregulation of CLCA1 and CST1.

However, these observations reflect transcriptional patterns and do not independently establish that the number of goblet cells was increased in the samples.

### Exploratory marker-based cell signature analysis

In addition to the gene-set enrichment analysis, I wanted to investigate the potential contribution of cellular composition and cellular transcriptional states to the observed differences in gene expression.

For this, marker-based expression signatures were calculated using variance-stabilized RNA-seq expression measurements.

![Cell-associated expression signatures](results/gsea/figures/09_cell_type_expression_signatures_n29.png)

*Exploratory marker-based expression signatures associated with epithelial and immune cell characteristics.*

The associations between these signatures, asthma status, clinical characteristics, and selected gene expression measurements were evaluated using additional statistical analyses.

These expression scores are not estimates of cell-type proportions. They provide an exploratory indication of the relative expression of genes associated with particular cellular characteristics.

Consequently, they cannot distinguish between changes in the number of cells of a particular type and changes in the expression of marker genes within those cells.

### Corresponding script and outputs

-   [`08_gsea.R`](code/R/08_gsea.R)
-   [GSEA results](results/gsea/)
-   [Three-model GSEA comparison](results/gsea/tables/11_gsea_three_model_comparison_n29.csv)
-   [Persistent gene sets](results/gsea/tables/13_gsea_persistent_gene_sets_n29.csv)
-   [GSEA robustness summary](results/gsea/tables/14_gsea_robustness_summary_n29.csv)
-   [Cell signature marker coverage](results/gsea/tables/23_cell_signature_marker_coverage_n29.csv)
-   [Cell signature model associations](results/gsea/tables/26_cell_signature_model_associations_n29.csv)
-   [Adult lung epithelial signatures](results/gsea/tables/34_c8_adult_lung_epithelial_signatures_n29.csv)

## 5. Epithelial barrier-associated genes

### Biological rationale

As my research question specifically focused on the bronchial epithelium, I wanted to investigate the transcriptional differences associated with epithelial structure and differentiation in more detail.

The airway epithelial barrier depends on several mechanisms, including the organization of cell junctions, cell adhesion, cytoskeletal organization, epithelial differentiation, and mucus-related functions.

For the structural epithelial-barrier analysis, I selected 17 genes based on their reported biological functions and divided them into three categories.

| Functional category                         | Number of genes |
|---------------------------------------------|----------------:|
| Tight-junction-associated genes             |               6 |
| Cell-adhesion-associated genes              |               6 |
| Epithelial differentiation-associated genes |               5 |
| **Total**                                   |          **17** |

Not all of these genes directly regulate epithelial permeability, as several are also associated with epithelial cell identity, differentiation, and tissue organization.

The selected genes were therefore considered a literature-informed exploratory panel rather than a previously validated signature of epithelial barrier dysfunction.

### Literature-informed selection of structural epithelial genes

The following tables describe the selected genes, their corresponding proteins, their main biological functions, and some of the literature I used to support their selection.

#### Tight-junction-associated genes

Tight junctions contribute to the regulation of paracellular permeability and the organization of epithelial cell contacts.

| Gene | Protein name | Main biological function | Relevant literature |
|------------------|------------------|------------------|------------------|
| **CLDN1** | Claudin-1 | Transmembrane tight-junction protein involved in paracellular permeability and epithelial barrier organization. | [Airway-related study](https://www.sciencedirect.com/science/article/abs/pii/S0091674911005690) |
| **CLDN18** | Claudin-18 | Tight-junction protein expressed in epithelial tissues, including the lung, contributing to epithelial barrier integrity. | [Claudin-18 and asthma](https://pmc.ncbi.nlm.nih.gov/articles/PMC5073041/) |
| **CLDN4** | Claudin-4 | Tight-junction protein involved in epithelial permeability regulation and junction organization. | [Claudin-4 and airway disease](https://pmc.ncbi.nlm.nih.gov/articles/PMC5705480/) |
| **OCLN** | Occludin | Integral membrane protein involved in tight-junction organization and regulation of epithelial permeability. | [Airway-related study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9087992/) |
| **TJP1** | Tight junction protein 1 (ZO-1) | Scaffolding protein connecting transmembrane tight-junction proteins to the actin cytoskeleton. | [Airway epithelial study](https://publications.ersnet.org/content/erjor/8/1/00625-2021) |
| **TJP2** | Tight junction protein 2 (ZO-2) | Scaffolding protein involved in the organization and regulation of tight-junction complexes. | [Airway transcriptomic study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7395676/) |

#### Cell-adhesion-associated genes

Cell-adhesion proteins contribute to intercellular contacts and the maintenance of epithelial tissue organization.

| Gene | Protein name | Main biological function | Relevant literature |
|------------------|------------------|------------------|------------------|
| **CDH1** | Cadherin-1 (E-cadherin) | Calcium-dependent adhesion protein involved in adherens junctions and epithelial cell-cell contacts. | [E-cadherin and asthma](https://publications.ersnet.org/content/erj/38/5/1044) |
| **CDH26** | Cadherin-26 | Cadherin-family protein associated with epithelial organization and cell adhesion. | [CDH26 and airway remodeling](https://pmc.ncbi.nlm.nih.gov/articles/PMC13655397/) |
| **DSC2** | Desmocollin-2 | Desmosomal cadherin involved in intercellular adhesion and epithelial tissue stability. | [Airway epithelial differentiation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10257070/) |
| **DSG2** | Desmoglein-2 | Desmosomal adhesion protein involved in epithelial cohesion and tissue integrity. | [DSG2 in eosinophilic asthma](https://pmc.ncbi.nlm.nih.gov/articles/PMC12908299/) |
| **EPCAM** | Epithelial cell adhesion molecule | Epithelial surface protein associated with epithelial cell identity, organization, adhesion, and signaling. | [Epithelial-related study](https://www.science.org/doi/10.1126/sciimmunol.abq6352) |
| **JUP** | Junction plakoglobin | Junction-associated protein connecting adhesion complexes with the cytoskeleton. | [Pulmonary desmosome study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10163267/) |

#### Epithelial differentiation-associated genes

Keratin proteins form intermediate filaments and contribute to epithelial cytoskeletal organization. Their expression may also reflect epithelial cell identity and differentiation.

| Gene | Protein name | Main biological function | Relevant literature |
|------------------|------------------|------------------|------------------|
| **KRT5** | Keratin-5 | Type II intermediate filament protein associated with basal epithelial cells and epithelial cytoskeletal structure. | [Pulmonary epithelial study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10163267/) |
| **KRT8** | Keratin-8 | Type II intermediate filament protein expressed in simple epithelial cells, contributing to cytoskeletal organization. | [Airway epithelial cell profiling](https://www.nature.com/articles/s41467-025-60441-w) |
| **KRT18** | Keratin-18 | Type I intermediate filament protein commonly forming networks with KRT8 and contributing to epithelial structural stability. | [Airway epithelial cell profiling](https://www.nature.com/articles/s41467-025-60441-w) |
| **KRT19** | Keratin-19 | Type I intermediate filament protein associated with epithelial identity and differentiation. | [Airway epithelial study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12336829/) |
| **SCEL** | Sciellin | Protein associated with epithelial differentiation and cornified-envelope-related structures. | [Sciellin and asthma](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798785/) |

The strength and type of biological evidence differ between the selected genes. Some of the publications directly investigate asthma-associated epithelial mechanisms, while others provide more general information about epithelial organization and differentiation.

For this reason, I distinguished the reported biological function of each gene from direct evidence of its involvement in asthma.

### Gene annotation and selection of representative features

As several Ensembl gene identifiers could correspond to the same gene symbol, I wanted to avoid selecting a representative gene feature solely based on its statistical significance.

For the targeted epithelial gene analysis, representative Ensembl features were selected based on their mean variance-stabilized expression across the participants.

For TJP1, the Ensembl identifier `ENSG00000104067` was used to maintain consistent gene annotation throughout the structural epithelial analysis.

The representative features were subsequently compared across the three DESeq2 models.

### Structural epithelial gene-expression analysis

The expression of the 17 structural epithelial-associated genes was evaluated using the differential expression results from the primary, BAL-adjusted, and age/sex-adjusted models.

In addition to the genome-wide adjusted p-values, I also investigated statistical significance within the selected gene panel.

These two levels of multiple-testing correction address different questions and were therefore kept separate.

![Structural epithelial gene expression](results/epithelial_barrier/figures/01_structural_barrier_forest_n29.png)

*Comparison of differential expression estimates for the selected structural epithelial-associated genes across the three statistical models.*

What I wanted to investigate with this analysis was whether the transcriptional differences associated with asthma were distributed throughout the structural epithelial-barrier components or were more apparent within certain functional categories.

This was particularly interesting in relation to the pathway enrichment results associated with epithelial differentiation, apical junction organization, and mucociliary processes.

However, differences in gene expression alone do not establish changes in protein abundance, cellular localization, junction assembly, or epithelial permeability.

### Additional epithelial-associated genes

In addition to the structural panel of 17 genes, I also explored several genes associated with other aspects of airway epithelial biology.

These included genes involved in mucus regulation, innate defense, epithelial secretion, and inflammatory responses.

The additional genes were investigated separately from the 17 structural epithelial-barrier genes, as their biological functions are not necessarily directly related to structural barrier integrity.

![Additional epithelial-associated genes](results/epithelial_barrier/figures/02_exploratory_epithelial_forest_n29.png)

*Exploratory differential expression results for genes associated with mucus regulation, epithelial secretion, innate defense, and inflammation.*

This analysis provided additional biological context for the observed RNA-seq results, particularly in relation to the expression of CLCA1 and CST1.

### Exploratory equivalence assessment

During the earlier structural epithelial gene analysis, I noticed that several genes did not show statistically significant differences in expression between participants with asthma and healthy controls.

However, I also wanted to distinguish between genes for which the estimated expression differences were relatively small and genes for which the absence of statistical significance could be related to considerable uncertainty.

For this, an exploratory confidence interval-based equivalence assessment was performed.

The following parameters were used:

| Parameter           | Selected value                            |
|---------------------|-------------------------------------------|
| Confidence interval | 90%                                       |
| Equivalence margin  | ±0.5 log2 fold change                     |
| Genes investigated  | 17 structural epithelial-associated genes |

Equivalence was evaluated using two one-sided Wald tests (TOST). The resulting equivalence p-values were additionally adjusted using the Benjamini-Hochberg procedure across the 17 structural epithelial genes within each statistical model. Nominal and multiple-testing-adjusted evidence of equivalence were reported separately.

A gene was considered to meet the exploratory equivalence criterion when its entire 90% confidence interval fell within the selected margin.

This assessment was performed for the three statistical models.

![Structural epithelial gene equivalence assessment](results/epithelial_barrier/figures/03_structural_barrier_equivalence_n29.png)

*Exploratory assessment of whether the estimated expression differences and their confidence intervals fall within the selected equivalence margin.*
Equivalence was evaluated using two one-sided Wald tests (TOST). The resulting equivalence p-values were additionally adjusted using the Benjamini-Hochberg procedure across the 17 structural epithelial genes within each statistical model.
Nominal and multiple-testing-adjusted evidence of equivalence were reported separately.
As the equivalence margin was selected after examining the earlier analytical results, this analysis was considered exploratory.

In addition, transcript-level equivalence within the selected margin does not establish that epithelial barrier function is equivalent between participants with asthma and healthy controls.
#### Equivalence analysis results

All 17 structural epithelial-associated genes could be evaluated across the three statistical models.

| Statistical model | Genes tested | Nominal equivalence (p < 0.05) | FDR-adjusted equivalence (FDR < 0.05) |
|---|---:|---:|---:|
| Primary model | 17 | 9 | 8 |
| BAL-adjusted model | 17 | 8 | 7 |
| Age/sex-adjusted model | 17 | 9 | 9 |

In the primary model, nine of the 17 structural epithelial-associated genes met the exploratory equivalence criterion, of which eight remained significant after panel-level multiple-testing correction.

What I found particularly interesting was the distribution of these results across the three functional categories.

| Functional category | Genes evaluated | Primary model | BAL-adjusted model | Age/sex-adjusted model |
|---|---:|---:|---:|---:|
| Tight junction | 6 | 3 | 4 | 4 |
| Cell adhesion | 6 | 4 | 2 | 4 |
| Epithelial differentiation | 5 | 1 | 1 | 1 |
| **Total** | **17** | **8** | **7** | **9** |

*Number of genes meeting the equivalence criterion after panel-level multiple-testing correction (FDR < 0.05).*

Across all three statistical models, a larger proportion of tight-junction-associated and cell-adhesion-associated genes met the equivalence criterion compared with epithelial differentiation-associated genes.

These observations suggest that the transcriptional differences were not equally distributed across the three functional categories. However, failure to establish equivalence does not necessarily indicate differential expression, as it may also reflect uncertainty in the estimated expression differences.

### Corresponding script and outputs
-   [`07_epithelial_barrier_genes.R`](code/R/07_epithelial_barrier_genes.R)
-   [Epithelial gene panel coverage](results/epithelial_barrier/tables/01_epithelial_gene_panel_coverage_n29.csv)
-   [Epithelial gene expression results](results/epithelial_barrier/tables/02_epithelial_gene_expression_n29.csv)
-   [Epithelial analysis summary](results/epithelial_barrier/tables/03_epithelial_analysis_summary_n29.csv)
-   [Three-model comparison](results/epithelial_barrier/tables/05_epithelial_three_model_comparison_n29.csv)
-   [Structural epithelial gene equivalence assessment](results/epithelial_barrier/tables/06_structural_barrier_equivalence_n29.csv)
-   [Equivalence summary by functional category](results/epithelial_barrier/tables/08_structural_equivalence_category_summary_n29.csv)
-   [Persistent RNA-seq candidate characterization](results/epithelial_barrier/tables/10_persistent_gene_characterization_n29.csv)
-   [Equivalence summary across statistical models](results/epithelial_barrier/tables/07_structural_equivalence_model_summary_n29.csv)

## 6. DNA methylation analysis

### Data preparation

After investigating the transcriptional differences between participants with asthma and healthy controls, I wanted to investigate whether these differences also came with changes in DNA methylation.

For this analysis, I used the processed DNA methylation measurements published through GSE201872.

To maintain the correspondence between the two molecular layers, the DNA methylation analysis was performed using the same 29 participants included in the final RNA-seq analysis.

The methylation measurements were available as M-values, which were retained for statistical modeling. Beta values were derived from these measurements for visualization and biological interpretation.

``` r
beta_values <- plogis(m_values * log(2))
```

Unlike beta values, which are restricted to values between zero and one, M-values are expressed on a logarithmic scale and were used for the differential methylation models.

### Investigation of methylation probe availability

During the initial methylation analysis, I noticed that relatively few CpG probes were available for several of the genes I was particularly interested in.

I therefore wanted to investigate whether this limited coverage came from my own filtering procedures, the preprocessing performed by the original investigators, or the availability of the publicly deposited data.

For this, I compared the probe identifiers represented by the two original Illumina methylation platforms with those available in the processed GEO sample tables.

I also reviewed the original preprocessing descriptions and compared the publicly available measurements with the locally constructed methylation matrix.

| Probe availability and filtering stage | Number of CpG probes |
|------------------------------------|-----------------------------------:|
| CpG probes shared between GPL13534 and GPL21145 | 451,190 |
| CpG probes reported after preprocessing by Magnaye et al. (2022) | 398,186 |
| CpG probes available in the public GEO processed dataset | 61,162 |
| CpG probes in the initial local analysis matrix | 61,161 |
| CpG probes retained after additional project-specific QC | 61,080 |

Approximately 13.6% of the CpG probes shared between the two platforms were available in the publicly deposited processed dataset.

This means that approximately 86.4% of the shared platform probes were already unavailable before I performed the additional quality-control procedures.

Although the original study describes several preprocessing and filtering procedures, I could not fully reconstruct the reasons for the substantial reduction in probe availability between the reported processed dataset and the measurements available through GEO.

This was an important limitation for the subsequent analyses, particularly when investigating DNA methylation in relation to the genes identified through RNA-seq.

![Genomic context of available methylation probes](results/dna_methylation/qc/figures/00_provenance_cpg_island_distribution_n29.png)

*Comparison of the genomic context of CpG probes represented on the original methylation platform and those available in the processed methylation dataset.*

### Additional DNA methylation quality control

Although the original investigators had already processed the methylation data, I also wanted to verify the quality of the measurements that were available for my selected participants.

For this, the corresponding raw IDAT files were retrieved and assessed using the minfi package.

The raw data were used for additional technical quality control rather than repeating the original methylation preprocessing and normalization workflow.

The additional quality assessment included:

-   Verification of sample and CpG identifiers.
-   Detection p-values.
-   Raw methylated and unmethylated signal intensities.
-   Non-finite methylation values.
-   Probe variance.
-   Sample-level methylation distributions.
-   Principal component analysis.

Detection p-values were used to investigate whether the measured methylation signal could reliably be distinguished from background signal.

The following quality-control parameters were defined:

| QC parameter | Selected criterion |
|----|----|
| Detection p-value | ≤ 0.01 |
| Maximum failed detection fraction per sample | 5% |
| Maximum failed detection fraction per retained probe | 0% |
| Raw total intensity | Finite and greater than zero |
| Processed M-values | Finite |
| Probe variance | Finite and greater than zero |

For a CpG probe to be retained, reliable detection was required across all 29 participants.

I also examined the signal intensities and evaluated whether any probes showed zero variance or non-finite methylation values.

Low beta values were not considered a reason for excluding a probe, as they may represent genuinely low levels of methylation rather than poor technical quality.

![Methylation sample detection quality](results/dna_methylation/qc/figures/01_sample_detection_quality_n29.png)

*Sample-level assessment of methylation detection quality.*

### Probe filtering results

Following the additional quality-control procedures, 81 of the 61,161 initially available CpG probes were removed.

| Parameter                           | Result |
|-------------------------------------|-------:|
| Participants                        |     29 |
| Initial CpG probes                  | 61,161 |
| Excluded CpG probes                 |     81 |
| Retained CpG probes                 | 61,080 |
| Proportion of input probes retained | 99.87% |

The final methylation matrix contained no probes with non-finite M-values or zero variance.

![DNA methylation probe filtering](results/dna_methylation/qc/figures/03_probe_filtering_summary_n29.png)

*Summary of the additional probe-filtering procedures applied to the processed methylation dataset.*

![Methylation beta-value distributions](results/dna_methylation/qc/figures/06_beta_distributions_before_after_n29.png)

*Comparison of the methylation beta-value distributions before and after additional probe filtering.*

### Principal component analysis

To get a better understanding of the overall structure of the methylation data, PCA was performed using the 2,000 most variable retained CpG probes.

The distribution of the participants was examined in relation to asthma status, recruitment source, methylation batch, and available clinical and demographic characteristics.

![DNA methylation PCA](results/dna_methylation/qc/figures/08_methylation_pca_group_n29.png)

*Principal component analysis of the filtered DNA methylation M-value matrix.*

As recruitment source and methylation batch were confounded in the selected cohort, their independent contributions to methylation variation could not be estimated within the same statistical model.

### Differential DNA methylation

Differential DNA methylation was assessed using limma (Ritchie et al., 2015).

To maintain consistency between the RNA-seq and DNA methylation analyses, I used the same three statistical models.

| Analysis | Statistical design |
|------------------------------------|------------------------------------|
| Primary model | `~ recruitment_source + rnaseq_group` |
| BAL-adjusted model | `~ recruitment_source + bal_eos_pct + rnaseq_group` |
| Age/sex-adjusted model | `~ recruitment_source + age + sex + rnaseq_group` |

Before fitting the models, I evaluated the statistical designs to verify whether the asthma-associated coefficient and the corresponding covariates could be estimated.

An additional model accounting for both methylation batch and recruitment source was considered. However, as these variables were confounded, their independent effects could not be estimated.

The differential methylation models were fitted using the filtered M-value matrix.

``` r
modelo <- limma::lmFit(matriz_m, diseno)
modelo <- limma::eBayes(modelo, robust = TRUE, trend = FALSE)
```

Benjamini-Hochberg correction was applied within each model.

In addition to the statistically modeled M-value differences, descriptive differences in mean beta values between participants with asthma and controls were calculated.

These descriptive beta-value differences were not adjusted for recruitment source or the other clinical covariates.

### Differential methylation results

None of the three statistical models identified individual CpG probes that reached statistical significance after multiple-testing correction.

| Statistical model      | Tested CpGs | FDR \< 0.05 | FDR \< 0.10 |
|------------------------|------------:|------------:|------------:|
| Primary model          |      61,080 |           0 |           0 |
| BAL-adjusted model     |      61,080 |           0 |           0 |
| Age/sex-adjusted model |      61,080 |           0 |           0 |

![Primary differential DNA methylation](results/dna_methylation/differential_methylation/figures/12_methylation_volcano_primary_model_n29.png)

*Differential DNA methylation between participants with asthma and controls using the primary recruitment-adjusted model.*

![BAL-adjusted differential DNA methylation](results/dna_methylation/differential_methylation/figures/12_methylation_volcano_bal_adjusted_model_n29.png)

*Differential DNA methylation after adjustment for BAL eosinophil percentages.*

![Age/sex-adjusted differential DNA methylation](results/dna_methylation/differential_methylation/figures/12_methylation_volcano_age_sex_adjusted_model_n29.png)

*Differential DNA methylation after adjustment for age and sex.*

The volcano plots show the adjusted M-value differences obtained from the corresponding statistical models on the horizontal axis and the negative log10 of the unadjusted p-values on the vertical axis.

Statistical significance was evaluated using Benjamini-Hochberg-adjusted p-values.

Although no individual CpG probes reached statistical significance, I did not want to conclude from this alone that DNA methylation was unrelated to the observed transcriptional changes.

The relatively small cohort, the limited availability of CpG probes, and the large number of statistical tests could all have influenced the ability to detect differential methylation.

I therefore continued with a more gene-centered investigation of the relationship between the two molecular layers.

### Corresponding scripts and outputs

**DNA methylation quality control**

-   [`09_dna_methylation_qc.R`](code/R/09_dna_methylation_qc.R)
-   [Probe provenance summary](results/dna_methylation/qc/tables/provenance_probe_counts_n29.csv)
-   [Original and additional filtering criteria](results/dna_methylation/qc/tables/provenance_filtering_history.csv)
-   [Probe filtering summary](results/dna_methylation/qc/tables/08_probe_filtering_summary_n29.csv)
-   [Final methylation QC summary](results/dna_methylation/qc/tables/10_final_methylation_qc_n29.csv)
-   [DNA methylation QC figures](results/dna_methylation/qc/figures/)

**Differential methylation**

-   [`10_differential_methylation.R`](code/R/10_differential_methylation.R)
-   [Statistical model diagnostics](results/dna_methylation/differential_methylation/tables/15_methylation_model_diagnostics_n29.csv)
-   [Differential methylation results](results/dna_methylation/differential_methylation/tables/17_differential_methylation_all_models_n29.csv)
-   [Differential methylation summary](results/dna_methylation/differential_methylation/tables/18_differential_methylation_summary_n29.csv)
-   [Comparison between statistical models](results/dna_methylation/differential_methylation/tables/22_methylation_model_robustness_n29.csv)
-   [CpG platform annotation](results/dna_methylation/differential_methylation/tables/24_cpg_platform_annotation_n29.csv)

## 7. Exploratory multi-omics integration

### Rationale and selection of integration methods

The main aim of integrating the two molecular datasets was to investigate whether the transcriptional differences associated with asthma were accompanied by differences in DNA methylation.

Before deciding on an integration strategy, I looked into several available approaches for analyzing matched multi-omics data.

| Method | Main application |
|------------------------------------|------------------------------------|
| MultiAssayExperiment | Organization of matched molecular datasets |
| MOFA2 | Identification of latent factors across molecular layers |
| MethylMix | Identification of methylation-associated gene expression patterns |
| mixOmics | Multivariate integration and molecular feature selection |
| ELMER | Investigation of DNA methylation and gene-regulatory relationships |

Considering the relatively small cohort, limited CpG coverage, and the time available for this project, I decided to use a more gene-centered approach rather than implementing a more complex integration method.

This allowed me to investigate the relationship between the two molecular layers while accounting for recruitment source and the additional clinical and demographic variables.

The integration was divided into two main analyses:

-   **Analysis A:** comparison of differential promoter methylation and differential gene expression across the available genes.
-   **Analysis B:** a more focused investigation of individual candidate genes.

### Multi-omics data organization

The MultiAssayExperiment package was used to organize the RNA-seq and DNA methylation datasets and maintain participant-level correspondence (Ramos et al., 2017).

The molecular datasets consisted of:

-   Variance-stabilized RNA-seq expression measurements.
-   Filtered DNA methylation M-values.
-   Derived DNA methylation beta values.
-   Shared clinical and demographic metadata.

Participant identifiers were used to construct a sample map linking the RNA-seq and DNA methylation measurements.

This allowed the two molecular datasets to be organized and subsequently extracted in the same participant order.

MultiAssayExperiment was used for data organization rather than as a statistical integration method itself.

### DNA methylation and multi-omics workflow

``` mermaid
flowchart TD
    A([Start: DNA methylation and integration])
    B[/"Processed GEO M-values"/]
    C[/"Raw IDAT files"/]
    D[/"Final matched cohort: n = 29"/]
    E["Additional methylation QC"]
    F[/"Filtered CpG matrix"/]
    G["limma: CpG differential methylation"]
    H["Promoter CpG annotation"]
    I["Aggregate beta values per gene"]
    J["Convert mean beta values to M-values"]
    K["limma: promoter differential methylation"]
    L[/"DESeq2 expression results"/]
    M["Gene-level effect integration"]
    N["Quadrant plots and GO analysis"]
    O["Candidate-gene selection and coverage"]
    P[/"VST expression measurements"/]
    Q["Within-participant association analysis"]
    R([Integrated biological interpretation])

    A --> B --> E
    C --> E
    D --> E
    E --> F
    F --> G
    F --> H --> I --> J --> K
    K --> M
    L --> M
    M --> N --> R
    M --> O
    O --> Q
    P --> Q
    Q --> R
```

### Analysis A — Gene-level promoter methylation and gene expression

#### Promoter CpG annotation and aggregation

For the first integration approach, I wanted to investigate whether the genes showing differences in expression between participants with asthma and controls also showed differences in promoter methylation.

The retained CpG probes were annotated using the GPL13534 platform annotation.

I focused on CpG probes annotated to the following genomic regions:

-   **TSS200:** within approximately 200 bp upstream of the annotated transcription start site.
-   **TSS1500:** approximately 200–1,500 bp upstream of the annotated transcription start site.

These regions were selected because of their potential relevance to transcriptional regulation.

The gene and genomic-region annotations were separated while maintaining the correspondence between the two. Ambiguous annotations and duplicate CpG-gene associations were excluded.

For each gene and participant, the mean beta value was calculated across the unique available promoter-associated CpG probes.

``` r
sondas_por_gen <- split(
  mapeo_promotores$cpg_id,
  mapeo_promotores$gene_symbol
)

beta_promotores <- t(vapply(
  sondas_por_gen,
  function(ids) colMeans(matriz_beta[unique(ids), , drop = FALSE]),
  numeric(ncol(matriz_beta))
))
```

The mean promoter beta values were subsequently converted to M-values for statistical modeling.

``` r
epsilon <- 1e-6

m_promotores <- beta_promotores
m_promotores[] <- qlogis(
  pmin(pmax(beta_promotores, epsilon), 1 - epsilon)
) / log(2)
```

A small epsilon value was included to prevent infinite values during the transformation.

Promoters with zero or invalid variance were removed before statistical modeling.

![Promoter CpG coverage](results/multiomics_integration/figures/03_promoter_cpg_coverage_n29.png)

*Number of retained promoter-associated CpG probes available per gene.*

As the number of available CpGs differed considerably between genes, the promoter methylation measurements do not necessarily provide equally detailed information about the methylation state of every promoter.

#### Differential promoter methylation

Differential promoter methylation was assessed using limma with the derived promoter M-values.

The same three statistical models were used as for the individual-CpG and differential gene expression analyses.

The resulting promoter methylation effects were subsequently matched to the DESeq2 gene expression effects using gene symbols.

Ambiguous RNA-seq gene mappings were excluded rather than selecting the feature with the lowest adjusted p-value.

#### Integration of differential molecular effects

To visualize the relationship between differential promoter methylation and differential gene expression, I generated quadrant plots using ggplot2.

The integrated effects were divided into four main categories.

| Promoter methylation | Gene expression  | Direction of effects |
|----------------------|------------------|----------------------|
| Higher in asthma     | Lower in asthma  | Opposite             |
| Lower in asthma      | Higher in asthma | Opposite             |
| Higher in asthma     | Higher in asthma | Same                 |
| Lower in asthma      | Lower in asthma  | Same                 |

Although promoter methylation is often associated with transcriptional repression, this relationship can depend on the specific genomic region and biological context.

I therefore considered both opposite and same-direction molecular effects.

A total of **7,684 genes** could be integrated for each of the three statistical models.

| Statistical model | Integrated genes | Genes significant at both molecular levels |
|------------------------|-----------------------:|-----------------------:|
| Primary model | 7,684 | 0 |
| BAL-adjusted model | 7,684 | 0 |
| Age/sex-adjusted model | 7,684 | 0 |

![Primary model multi-omics quadrant plot](results/multiomics_integration/figures/05_quadrant_primary_model_n29.png)

*Comparison of differential promoter methylation and differential gene expression for the primary model.*

![BAL-adjusted multi-omics quadrant plot](results/multiomics_integration/figures/05_quadrant_bal_adjusted_model_n29.png)

*Comparison of the molecular effects after adjustment for BAL eosinophil percentages.*

![Age/sex-adjusted multi-omics quadrant plot](results/multiomics_integration/figures/05_quadrant_age_sex_adjusted_model_n29.png)

*Comparison of the molecular effects after adjustment for age and sex.*

Although several genes showed differences in either gene expression or promoter methylation, none reached statistical significance at both molecular levels.

The quadrant plots were therefore used to investigate the overall distribution and direction of the estimated molecular effects rather than to establish statistically supported joint molecular changes.

#### Functional annotation

I also wanted to investigate whether the genes showing opposite directions of promoter methylation and gene expression were associated with particular biological processes.

For this, GO Biological Process over-representation analysis was performed using a hypergeometric test followed by Benjamini-Hochberg correction.

The background consisted of the corresponding integrated genes with available RNA-seq statistical information and GO Biological Process annotation.

None of the evaluated biological processes remained significant after multiple-testing correction.

As the genes were selected based on their observed molecular effects, this analysis was considered exploratory.

### Analysis B — Individual candidate-gene investigation

#### Candidate selection based on RNA-seq results

For the second integration approach, I wanted to investigate the genes that remained significantly upregulated across all three differential gene expression models.

These were CLCA1, CST1, and CEACAM21.

However, before investigating their methylation levels, I first assessed whether promoter-associated CpG probes were available for these genes in the filtered methylation dataset.

| Gene | Significant across all three RNA-seq models | Retained promoter CpGs |
|------------------------|------------------------|-----------------------:|
| CLCA1 | Yes | 0 |
| CST1 | Yes | 0 |
| CEACAM21 | Yes | 0 |

Unfortunately, no retained promoter-associated CpG probes were available for any of the three genes.

This meant that I could not directly investigate whether the consistent transcriptional differences observed for these genes were associated with differences in their promoter methylation.

However, the absence of available CpG measurements should not be interpreted as evidence that these genes are not regulated through DNA methylation.

#### Candidate selection based on promoter methylation

As the RNA-seq candidate genes could not be investigated at the promoter methylation level, I also examined the results obtained from the differential promoter methylation analysis.

One gene that caught my attention was **SYNM**, which encodes synemin, an intermediate filament-associated protein.

SYNM showed a significant promoter methylation difference in the primary recruitment-adjusted model.

Two retained promoter-associated CpG probes were available for this gene.

The additional investigation of SYNM was therefore based on the promoter methylation results rather than its selection as an RNA-seq candidate.

### Exploratory characterization of SYNM

To get a better understanding of the observed promoter methylation difference, I investigated the individual CpG methylation values, the aggregated promoter methylation measurements, and the corresponding gene expression values.

| Statistical model      | SYNM promoter methylation FDR |
|------------------------|------------------------------:|
| Primary model          |                         0.041 |
| BAL-adjusted model     |               Not significant |
| Age/sex-adjusted model |               Not significant |

Although the aggregated promoter methylation was significant in the primary model, neither of the individual CpG probes reached statistical significance after multiple-testing correction.

![SYNM promoter methylation](results/multiomics_integration/figures/23_SYNM_promoter_methylation_n29.png)

*Aggregated SYNM promoter methylation levels in participants with asthma and controls.*

![Individual SYNM promoter CpGs](results/multiomics_integration/figures/26_SYNM_individual_promoter_cpgs_n29.png)

*Methylation levels of the two retained promoter-associated CpG probes for SYNM.*

As the promoter methylation result was no longer statistically significant after additional covariate adjustment, I wanted to investigate its relationship with BAL eosinophil percentages in more detail.

### Association between SYNM methylation and BAL eosinophils

The relationship between SYNM promoter methylation and BAL eosinophil percentages was evaluated using linear regression while accounting for asthma status and recruitment source.

An association between promoter methylation and BAL eosinophil percentages was observed, with a nominal p-value of 0.0016.

![SYNM methylation and BAL eosinophils](results/multiomics_integration/figures/24_SYNM_methylation_bal_eosinophils_n29.png)

*Exploratory relationship between SYNM promoter methylation and BAL eosinophil percentages.*

Although this association was interesting in relation to the changes observed after BAL adjustment, it does not establish that eosinophilic inflammation mediates the observed promoter methylation difference.

As SYNM was selected after examining the differential promoter methylation results, this additional association was considered exploratory.

### Association between SYNM methylation and gene expression

In addition to investigating the relationship with BAL eosinophils, I also wanted to determine whether the SYNM promoter methylation measurements were associated with its corresponding gene expression measurements within the same participants.

Spearman correlation was used to investigate the relationship between promoter beta values and variance-stabilized gene expression.

| Parameter                        | Result |
|----------------------------------|-------:|
| Spearman correlation coefficient |  -0.14 |
| Nominal p-value                  |  0.468 |

![SYNM methylation and gene expression](results/multiomics_integration/figures/25_SYNM_methylation_expression_n29.png)

*Exploratory within-participant association between SYNM promoter methylation and variance-stabilized gene expression.*

The observed correlation was weak and did not reach statistical significance.

Additional covariate-adjusted regression models were also evaluated to further explore this relationship.

Overall, the available results did not establish a statistically supported association between SYNM promoter methylation and its gene expression.

Although SYNM showed an interesting promoter methylation difference in the primary model, I considered it a candidate for future investigation rather than evidence of methylation-mediated transcriptional regulation in asthma.

### Interpretation of the integrated results

The two integration approaches allowed me to investigate the relationship between DNA methylation and gene expression from different perspectives.

However, neither approach provided strong statistical evidence that the observed transcriptional differences were accompanied by corresponding changes in DNA methylation within the investigated promoter regions.

One of the main difficulties I encountered was the limited availability of CpG probes associated with the genes that showed the most interesting RNA-seq results.

The candidate-gene analysis of SYNM provided an additional observation concerning promoter methylation and BAL eosinophil percentages, but its relationship with gene expression could not be established.

These findings do not exclude a possible contribution of DNA methylation or other epigenetic mechanisms to asthma-associated transcriptional regulation.

### Corresponding script and outputs

-   [`11_multiomics_integration.R`](code/R/11_multiomics_integration.R)

**Multi-omics data organization and promoter coverage**

-   [MultiAssayExperiment summary](results/multiomics_integration/tables/02_multiassay_experiment_summary_n29.csv)
-   [Promoter CpG-gene mapping](results/multiomics_integration/tables/05_unique_promoter_cpg_gene_mapping_n29.csv)
-   [Promoter gene coverage](results/multiomics_integration/tables/06_promoter_gene_coverage_n29.csv)
-   [Promoter annotation summary](results/multiomics_integration/tables/07_promoter_annotation_summary_n29.csv)

**Analysis A — Gene-level integration**

-   [Differential promoter methylation](results/multiomics_integration/tables/11_differential_promoter_methylation_n29.csv)
-   [Integrated methylation and gene expression results](results/multiomics_integration/tables/13_integrated_methylation_expression_n29.csv)
-   [Multi-omics integration summary](results/multiomics_integration/tables/14_multiomics_integration_summary_n29.csv)
-   [Quadrant gene counts](results/multiomics_integration/tables/15_quadrant_gene_counts_n29.csv)
-   [Promoter coverage sensitivity analysis](results/multiomics_integration/tables/18_promoter_coverage_sensitivity_n29.csv)
-   [GO Biological Process over-representation analysis](results/multiomics_integration/tables/21_inverse_candidates_go_enrichment_n29.csv)

**Analysis B — Candidate-gene investigation**

-   [RNA-seq candidate promoter coverage](results/multiomics_integration/tables/23_candidate_gene_promoter_coverage_n29.csv)
-   [RNA-seq candidate selection evidence](results/multiomics_integration/tables/44_rnaseq_candidate_selection_evidence_n29.csv)
-   [SYNM methylation model comparison](results/multiomics_integration/tables/42_SYNM_methylation_model_comparison_n29.csv)
-   [SYNM individual CpG results](results/multiomics_integration/tables/43_SYNM_individual_cpg_results_n29.csv)
-   [SYNM integrated results](results/multiomics_integration/tables/49_SYNM_integrated_results_n29.csv)
-   [SYNM adjusted BAL association](results/multiomics_integration/tables/53_SYNM_adjusted_BAL_association_n29.csv)
-   [SYNM Spearman correlation](results/multiomics_integration/tables/55_SYNM_spearman_correlation_n29.csv)
-   [SYNM final summary](results/multiomics_integration/tables/57_SYNM_final_summary_n29.csv)

## 8. Discussion

### Transcriptional differences in the asthmatic bronchial epithelium

The RNA-seq analysis identified considerable differences in gene expression between participants with asthma and healthy controls.

However, what I found particularly interesting was how much the differential expression results changed after accounting for BAL eosinophil percentages.

While the primary model identified 781 significantly differentially expressed gene features, only eight remained significant in the BAL-adjusted model.

This suggests that the observed asthma-associated transcriptional differences are closely related to the inflammatory characteristics of the selected participants, although the reduction in statistical significance does not establish a causal relationship.

Three genes, CLCA1, CST1, and CEACAM21, remained significantly upregulated across all three statistical models.

The persistent upregulation of CLCA1 and CST1 was particularly interesting when considered together with the enrichment of epithelial-associated and goblet cell-associated transcriptional programs.

### Epithelial differentiation and barrier-related processes

As my original interest was the bronchial epithelial barrier, I wanted to distinguish between transcriptional differences associated with structural epithelial components and those associated with other epithelial functions.

The combination of gene-set enrichment and targeted epithelial gene analysis provided information about several aspects of airway epithelial biology, including epithelial differentiation, mucociliary processes, cell junctions, and inflammatory responses.

However, I also became aware during this project that investigating epithelial barrier-associated genes is not the same as directly investigating epithelial barrier function.

For example, changes in the expression of genes associated with tight junctions do not necessarily reflect changes in protein localization or junction organization.

Similarly, enrichment of goblet cell-associated transcriptional signatures could reflect differences in cellular composition, changes in cellular transcriptional states, or a combination of both.

The RNA-seq findings should therefore be interpreted as differences in transcriptional programs associated with asthma rather than direct evidence of altered epithelial barrier permeability.

### DNA methylation and its relationship with gene expression

Unlike the RNA-seq analysis, the individual-CpG differential methylation analysis did not identify statistically significant differences after multiple-testing correction.

I also investigated the relationship between the two molecular layers at gene level and through a more focused candidate-gene approach.

Although 7,684 genes could be integrated in the promoter-level analysis, none showed significant differences at both molecular levels.

One of the main limitations I encountered was the limited CpG coverage of the publicly available processed dataset.

This became particularly apparent when I wanted to investigate CLCA1, CST1, and CEACAM21, as none of these genes had retained promoter-associated CpG measurements.

The additional investigation of SYNM provided an interesting observation concerning promoter methylation and BAL eosinophils. However, a statistically significant relationship between its promoter methylation and gene expression could not be established.

So although the molecular integration did not provide strong evidence that DNA methylation explains the observed transcriptional differences, I also could not exclude the potential contribution of DNA methylation in regions that were not represented in the available dataset.

### Limitations

Several limitations should be taken into consideration when interpreting the findings of this project.

**Study population and statistical power**

-   The final cohort consisted of only 29 participants, which limits the statistical power of the molecular analyses.
-   The participants were selected using specific eligibility criteria, limiting the generalizability of the results to other asthma populations.
-   Recruitment source and methylation batch were confounded and could not be estimated independently.
-   Maternal asthma history represents an additional clinical characteristic that could contribute to the observed molecular differences.

**RNA-seq analysis**

-   The sample-exclusion criterion was selected during exploratory quality control rather than being independently prespecified.
-   Sequencing depth and read retention differed between the samples.
-   The fragment-length parameters used during single-end Salmon quantification were not independently validated.
-   Bulk RNA-seq measurements cannot distinguish cell-intrinsic gene regulation from differences in cellular composition.
-   The RNA-seq-derived cellular signatures do not directly estimate cell-type proportions.
-   BAL eosinophil adjustment does not establish whether eosinophilic inflammation causes or mediates the observed transcriptional differences.

**DNA methylation analysis**

-   Only a restricted subset of the original platform CpG probes was available in the processed GEO dataset.
-   The complete original probe-filtering history could not be reconstructed.
-   Several RNA-seq candidate genes lacked available promoter-associated CpG probes.
-   The additional raw-data quality control did not reconstruct the complete methylation dataset from the original IDAT files.
-   Promoter aggregation may obscure differences between individual CpG sites.

**Multi-omics integration and targeted analyses**

-   The promoter-level integration compared separately estimated molecular effects rather than performing a formal joint statistical test.
-   Several candidate-gene and pathway analyses were informed by the previously obtained results.
-   The equivalence margin was selected retrospectively.
-   SYNM was selected after examining the differential promoter methylation results.
-   The candidate-level association results should therefore be considered exploratory.
-   The observational nature of the study does not allow causal epigenetic regulation to be established.

### Future directions

If I were to continue this project, one of the first things I would want to investigate further is the availability of the original methylation measurements.

Repeating the methylation preprocessing directly from the raw IDAT files could potentially provide more extensive CpG coverage and allow some of the genes identified through RNA-seq to be investigated in more detail.

I would also be interested in further investigating the contribution of cellular composition and epithelial differentiation to the observed transcriptional differences, ideally using cell-type-resolved molecular data.

In addition, independent validation of the observed expression differences and direct measurements of epithelial barrier function would be necessary to determine their functional relevance.

## 9. Conclusions

For this project, I investigated transcriptional differences between participants with asthma and healthy controls and explored whether these differences came with changes in DNA methylation.

The final RNA-seq analysis identified 781 significantly differentially expressed gene features in the primary model. The results were considerably influenced by adjustment for BAL eosinophil percentages, although CLCA1, CST1, and CEACAM21 remained significantly upregulated across all three statistical models.

The gene-set enrichment and targeted epithelial analyses suggested alterations in inflammatory responses and epithelial-associated transcriptional programs, including epithelial differentiation and mucociliary processes.

In contrast, none of the 61,080 retained individual CpG probes reached statistical significance after multiple-testing correction.

The gene-level promoter integration also did not identify genes with statistically significant differences at both molecular levels.

Although the additional investigation of SYNM identified an interesting promoter methylation result and an association with BAL eosinophil percentages, a statistically significant relationship with its gene expression could not be established.

**Overall, the findings suggest asthma-associated alterations in inflammatory and epithelial-related transcriptional programs, but do not establish that these changes are mediated by DNA methylation or reflect direct alterations in epithelial barrier function.**

Considering the observational and exploratory nature of this project, the obtained results provide a starting point for further investigation rather than confirmation of specific regulatory mechanisms.

------------------------------------------------------------------------

## 10. Reproducibility and project organization

### Analysis scripts

The final analytical scripts are organized according to the different stages of the computational workflow.

Although several of the scripts were modified and expanded throughout the project, the repository contains the final versions of the scripts rather than all of the intermediate versions.

#### Bash scripts

| Analysis stage | Script |
|------------------------------------|------------------------------------|
| Download SRA sequencing data | [`01_download.sh`](code/bash/01_download.sh) |
| Convert SRA files to FASTQ | [`02_fastq.sh`](code/bash/02_fastq.sh) |
| Initial FastQC and MultiQC | [`03_fastqc_pretrim.sh`](code/bash/03_fastqc_pretrim.sh) |
| Read preprocessing and adapter trimming | [`04_fastp.sh`](code/bash/04_fastp.sh) |
| Post-trimming quality control | [`05_fastqc_posttrim.sh`](code/bash/05_fastqc_posttrim.sh) |
| Salmon indexing and transcript quantification | [`06_salmon.sh`](code/bash/06_salmon.sh) |
| Salmon MultiQC report | [`07_multiqc_salmon.sh`](code/bash/07_multiqc_salmon.sh) |

#### R scripts

| Analysis stage | Script |
|------------------------------------|------------------------------------|
| GEO methylation metadata | [`01_download_metadata.R`](code/R/01_download_metadata.R) |
| RNA-seq metadata and participant matching | [`02_rnaseq_metadata.R`](code/R/02_rnaseq_metadata.R) |
| Clinical exploratory data analysis | [`03_clinical_eda.R`](code/R/03_clinical_eda.R) |
| Salmon transcript import and gene-level summarization | [`04_salmon_tx_import.R`](code/R/04_salmon_tx_import.R) |
| RNA-seq sample-level quality control | [`05_rnaseq_sample_qc.R`](code/R/05_rnaseq_sample_qc.R) |
| Differential gene expression | [`06_deseq2.R`](code/R/06_deseq2.R) |
| Epithelial barrier-associated gene analysis | [`07_epithelial_barrier_genes.R`](code/R/07_epithelial_barrier_genes.R) |
| Gene-set enrichment and cell-associated signatures | [`08_gsea.R`](code/R/08_gsea.R) |
| DNA methylation quality control and probe provenance | [`09_dna_methylation_qc.R`](code/R/09_dna_methylation_qc.R) |
| Differential DNA methylation | [`10_differential_methylation.R`](code/R/10_differential_methylation.R) |
| Multi-omics integration | [`11_multiomics_integration.R`](code/R/11_multiomics_integration.R) |

### Repository structure

The main analytical scripts are stored in `code/`, while the corresponding analytical outputs are organized in `results/`.

``` text
asma_multiomics/
├── code/
│   ├── bash/
│   └── R/
│       └── utils/
├── data/
│   └── metadata/
├── results/
│   ├── clinical_eda/
│   ├── quality_control/
│   ├── gene_expression/
│   ├── epithelial_barrier/
│   ├── gsea/
│   ├── dna_methylation/
│   │   ├── qc/
│   │   └── differential_methylation/
│   └── multiomics_integration/
└── README.md
```

This structure represents the main analytical components of the project rather than a complete overview of all files retained locally.

### Computational environment

Throughout the project, I worked with Bash and R on my personal laptop, using an external drive for the storage of larger files.

Due to the size of the decoy-aware Salmon index and the available memory on my laptop, part of the computational workflow was performed remotely on my supervisor's computer.

The remote computational environment was accessed through SSH using Tailscale.

Some of the main software versions used throughout the project are listed below.

| Software                     | Version     |
|------------------------------|-------------|
| R                            | 4.5.3       |
| Salmon                       | 2.8.0       |
| fastp                        | 1.4.0       |
| MultiQC                      | 1.35        |
| fasterq-dump                 | 3.4.1       |
| Ensembl reference annotation | Release 115 |

Additional R package versions, statistical parameters, model formulas, and session information are documented in the corresponding analytical outputs.

### Input and output file formats

| Method | Required input | Main output |
|------------------------|------------------------|------------------------|
| SRA Toolkit | SRA accession identifiers | SRA and FASTQ files |
| FastQC | FASTQ files | HTML and ZIP QC reports |
| fastp / Cutadapt | FASTQ files | Processed FASTQ files and trimming reports |
| MultiQC | Tool-generated QC reports | Combined quality-control reports |
| Salmon | Processed FASTQ files and decoy-aware index | `quant.sf` and auxiliary metadata |
| tximport | Salmon quantification outputs and transcript-to-gene mapping | Gene-level abundance estimates |
| RNA-seq sample QC | Gene-level abundance estimates and metadata | QC tables, figures, and refined cohort |
| DESeq2 | Gene-level counts and matched metadata | Differential expression results and fitted models |
| Epithelial gene analysis | DESeq2 results and gene annotation | Targeted gene-level tables and figures |
| GSEA | Ranked gene statistics and gene-set definitions | Enrichment results and figures |
| Methylation QC | Processed GEO measurements, raw IDAT files, and metadata | Filtered methylation matrices and QC reports |
| limma | Filtered M-values and matched metadata | Differential methylation results |
| MultiAssayExperiment | Matched molecular matrices and participant metadata | Organized multi-omics data object |
| Multi-omics integration | RNA-seq results, methylation measurements, and CpG annotation | Integrated effect estimates and exploratory association results |

### Reproducing the computational workflow

The Bash and R scripts were developed to be executed from the root directory of the project.

The raw sequencing files and reference files need to be available in their corresponding local project directories before running the RNA-seq preprocessing and quantification scripts.

Following the generation of the Salmon quantification outputs, the R scripts can be executed according to their analytical dependencies.

The final RNA-seq sample manifest generated during sample-level quality control is required for the subsequent molecular analyses involving the final cohort of 29 participants.

The clinical exploratory data analysis includes both the expanded cohort and the final cohort and therefore requires the corresponding sample manifests.

The initial clinical analysis in `03_clinical_eda.R` can be performed using the expanded cohort of 31 participants. However, the final cohort comparison and updated clinical Table 1 require the n = 29 sample manifest generated by `05_rnaseq_sample_qc.R`.

This final part of the clinical analysis should therefore be executed after RNA-seq sample-level quality control.The DNA methylation QC script requires the original processed n = 31 methylation M-value matrix as an input, in addition to the final n = 29 sample manifest and the corresponding raw IDAT files.

During the initial DNA methylation analysis, this matrix was constructed by matching CpG identifiers across the processed GEO sample tables and removing probes with non-finite measurements in any of the 31 participants.

The resulting matrix contained 61,161 CpG probes and 31 participants and was stored locally at:

`results/dna_methylation/methylation_mvalues_n31.rds`

As the construction of this initial matrix is no longer included in the final analytical scripts, the matrix must be available locally or reconstructed from the processed GEO measurements before executing `09_dna_methylation_qc.R`.The multi-omics integration script requires the completed differential gene expression analysis, the filtered methylation matrices, and the corresponding CpG annotation and differential methylation results.

### Statistical analysis hierarchy

The analyses were divided into different levels to distinguish the main statistical comparisons from subsequent exploratory investigations.

| Analysis level | Approach |
|------------------------------------|------------------------------------|
| Primary | Recruitment-adjusted differential gene expression and differential methylation |
| Secondary | Additional adjustment for BAL eosinophil percentages or age and sex |
| Sensitivity | Alternative sample inclusion, promoter coverage, and statistical model comparisons |
| Exploratory | Targeted epithelial gene analysis, equivalence assessment, cellular signatures, promoter-level integration, and individual candidate-gene investigations |

The primary and secondary models address different aspects of the relationship between asthma status and the molecular measurements.

The exploratory analyses were used to further investigate observations made throughout the project and should not be considered independent confirmatory analyses.

### Methodological documentation

Additional methodological information is provided alongside the analytical results.

This includes the statistical models, selected analysis parameters, software versions, and some of the methodological literature used to develop the computational workflow.

-   [Epithelial analysis package versions](results/epithelial_barrier/tables/14_epithelial_package_versions_n29.csv)
-   [GSEA analysis parameters](results/gsea/tables/32_gsea_analysis_parameters_n29.csv)
-   [GSEA package versions](results/gsea/tables/33_gsea_package_versions_n29.csv)
-   [DNA methylation analysis parameters](results/dna_methylation/differential_methylation/tables/31_methylation_analysis_parameters_n29.csv)
-   [DNA methylation statistical formulas](results/dna_methylation/differential_methylation/tables/32_methylation_model_formulas_n29.csv)
-   [DNA methylation package versions](results/dna_methylation/differential_methylation/tables/33_methylation_package_versions_n29.csv)
-   [Multi-omics method selection](results/multiomics_integration/tables/32_multiomics_method_selection_n29.csv)
-   [Alternative integration methods](results/multiomics_integration/tables/33_alternative_integration_methods_n29.csv)
-   [Multi-omics analysis parameters](results/multiomics_integration/tables/34_multiomics_analysis_parameters_n29.csv)
-   [Multi-omics statistical formulas](results/multiomics_integration/tables/35_multiomics_model_formulas_n29.csv)
-   [Multi-omics package versions](results/multiomics_integration/tables/36_multiomics_package_versions_n29.csv)
-   [Methodological sources](results/multiomics_integration/tables/37_multiomics_methodological_sources_n29.csv)

### Data availability

The original sequencing and DNA methylation data are publicly available through the Gene Expression Omnibus and Sequence Read Archive.

However, due to the size of the raw sequencing files, reference indexes, and molecular data objects, not all files generated throughout the project are included in this repository.

The following files are retained separately on external storage:

-   Raw SRA and FASTQ files.
-   Processed FASTQ files.
-   Reference genome and transcriptome files.
-   Salmon reference indexes.
-   Individual Salmon quantification outputs.
-   Raw DNA methylation IDAT files.
-   Large intermediate R objects and molecular matrices.

Participant-level sample manifests and clinical information are also retained locally and are not intended for public redistribution through this repository.

The repository mainly contains the final computational scripts, analytical summaries, and figures used to interpret the findings.

### Dry Lab Journal

In addition to this GitHub repository, I maintained a separate Dry Lab Journal throughout the project.

While this repository mainly documents the final computational workflow and its corresponding analytical results, the purpose of the journal was to document how the project developed throughout my research stay.

This includes the initial cohort selection, intermediate analyses, methodological changes, troubleshooting, discussions with my supervisor, and personal reflections on the research process.

Intermediate script versions and outputs were not systematically archived throughout the project. Therefore, some of the earlier analytical results described in the journal are no longer directly represented by the final scripts and outputs included in this repository.

## 11. References

### Original dataset publication

1.  Magnaye KM, et al. (2022). DNA methylation signatures in airway cells from adult children of asthmatic mothers reflect subtypes of severe asthma. *Proceedings of the National Academy of Sciences*, 119(24), e2116467119. <https://doi.org/10.1073/pnas.2116467119>

### Biological background and epithelial barrier function

1.  Loxham M, Davies DE. (2017). Phenotypic and genetic aspects of epithelial barrier function in asthmatic patients. *Journal of Allergy and Clinical Immunology*, 139(6), 1733–1751. <https://doi.org/10.1016/j.jaci.2017.04.005>

2.  Hellings PW, Steelant B. (2020). Epithelial barriers in allergy and asthma. *Journal of Allergy and Clinical Immunology*, 145(6), 1499–1509. <https://doi.org/10.1016/j.jaci.2020.04.010>

3.  Clifford RL, Patel JK, MacIsaac JL, McEwen LM, Johnson SR, Shaw DE, Knox AJ, Hackett TL, Kobor MS. (2019). Airway epithelial cell isolation techniques affect DNA methylation profiles with consequences for analysis of asthma related perturbations to DNA methylation. *Scientific Reports*, 9, 14409. <https://doi.org/10.1038/s41598-019-50873-y>

### Literature supporting the epithelial gene panel

The gene-specific literature used to support the biological classification and interpretation of the selected structural epithelial genes is provided in [Section 5 — Epithelial barrier-associated genes](#5-epithelial-barrier-associated-genes).

Not all of these publications directly investigate asthma or measure epithelial barrier permeability. The reported biological functions were therefore distinguished from direct evidence of asthma-associated epithelial alterations.

### Bioinformatics methods and software

1.  Davis S, Meltzer PS. (2007). GEOquery: a bridge between the Gene Expression Omnibus (GEO) and BioConductor. *Bioinformatics*, 23(14), 1846–1847. <https://doi.org/10.1093/bioinformatics/btm254>

2.  Andrews S. (2010). FastQC: A Quality Control Tool for High Throughput Sequence Data. *Babraham Bioinformatics*. <https://www.bioinformatics.babraham.ac.uk/projects/fastqc/>

3.  Chen S, Zhou Y, Chen Y, Gu J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*, 34(17), i884–i890. <https://doi.org/10.1093/bioinformatics/bty560>

4.  Martin M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal*, 17(1), 10–12. <https://doi.org/10.14806/ej.17.1.200>

5.  Ewels P, Magnusson M, Lundin S, Käller M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics*, 32(19), 3047–3048. <https://doi.org/10.1093/bioinformatics/btw354>

6.  Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. (2017). Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods*, 14, 417–419. <https://doi.org/10.1038/nmeth.4197>

7.  Soneson C, Love MI, Robinson MD. (2015). Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research*, 4, 1521. <https://doi.org/10.12688/f1000research.7563.2>

8.  Love MI, Huber W, Anders S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550. <https://doi.org/10.1186/s13059-014-0550-8>

9.  Subramanian A, et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *Proceedings of the National Academy of Sciences*, 102(43), 15545–15550. <https://doi.org/10.1073/pnas.0506580102>

10. Korotkevich G, Sukhov V, Budin N, Shpak B, Artyomov MN, Sergushichev A. (2021). Fast gene set enrichment analysis. *bioRxiv*, preprint. <https://doi.org/10.1101/060012>

11. Liberzon A, et al. (2015). The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Systems*, 1(6), 417–425. <https://doi.org/10.1016/j.cels.2015.12.004>

12. Ritchie ME, et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*, 43(7), e47. <https://doi.org/10.1093/nar/gkv007>

13. Benjamini Y, Hochberg Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B*, 57(1), 289–300. <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>

14. Ramos M, et al. (2017). Software for the integration of multiomics experiments in Bioconductor. *Cancer Research*, 77(21), e39–e42. <https://doi.org/10.1158/0008-5472.CAN-17-0344>

### Additional computational resources

-   [Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/)

-   [Sequence Read Archive](https://www.ncbi.nlm.nih.gov/sra)

-   [Ensembl](https://www.ensembl.org/)

-   [Bioconductor](https://www.bioconductor.org/)

-   [Molecular Signatures Database (MSigDB)](https://www.gsea-msigdb.org/gsea/msigdb/)

-   [Gene Ontology](https://geneontology.org/)

-   [Reactome Pathway Database](https://reactome.org/)

-   [fgsea Bioconductor package](https://bioconductor.org/packages/fgsea/)

-   [minfi Bioconductor package](https://bioconductor.org/packages/minfi/)

-   [MultiAssayExperiment Bioconductor package](https://bioconductor.org/packages/MultiAssayExperiment/)
