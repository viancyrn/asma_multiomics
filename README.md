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

## Research rationale and development of the analysis
### Initial hypothesis
Based on the reported involvement of epithelial barrier dysfunction in asthma, I hypothesized that DNA methylation variation might be associated with altered expression of epithelial barrier-related genes in participants with asthma compared with healthy controls.

### Development of the research questions
The analysis was organized around a series of questions that developed during the project.
**1. Are participants with asthma and healthy controls clinically and technically comparable?**
Before examining molecular differences, I first explored the available metadata to identify participants with matching RNA-seq and DNA methylation samples. This included checking clinical characteristics, methylation platforms, smoking status, BMI, and recruitment source.
The initial selection contained 20 participants. However, because the relatively small sample size could limit the statistical power of the molecular analyses, the cohort was later expanded to 31 matched participants. The expanded cohort was used for the primary molecular analyses.
**2. Which genes show differential expression in asthma?**
The RNA-seq analysis was initially performed at the genome-wide level rather than restricting the analysis to selected epithelial genes.
This was important because I wanted to understand the overall transcriptional differences between asthma and control samples before interpreting individual barrier-related genes.
Differential expression analysis was therefore performed using DESeq2, adjusting for recruitment source and subsequently for age and sex.
**3. Are the expression differences associated with specific biological pathways?**
After identifying differentially expressed genes, I wanted to investigate whether the observed differences represented coordinated biological processes rather than changes in isolated genes.
GSEA was used to examine inflammatory responses, cellular organization, protein synthesis, and epithelial-associated processes.
The initial enrichment results highlighted strong immune-related transcriptional patterns. This led to a more targeted examination of epithelial differentiation, ciliary organization, and junction-associated pathways.
**4. Do structural epithelial genes show a consistent expression pattern?**
A broader literature-informed epithelial gene panel was initially examined to identify genes potentially related to epithelial organization, inflammation, and secretory activity.
However, these genes represented different biological functions. To distinguish structural epithelial components from broader inflammatory and secretory responses, I subsequently focused on a narrower panel of 17 genes.
The structural panel included six tight-junction-associated genes, six cell-adhesion-associated genes, and five epithelial differentiation-associated genes.
This analysis was exploratory, and the development and classification of the panel were documented to distinguish literature-based selection from subsequent data-informed decisions.
**5. Are the transcriptional changes associated with DNA methylation differences?**
The next question was whether the observed expression differences could be related to DNA methylation.
Differential methylation analysis was first performed across the available CpG sites. Subsequently, methylation-expression associations were examined using matched measurements from the same participants.
A targeted analysis focused on structural epithelial genes with eligible CpG measurements, while a separate exploratory analysis investigated selected CpG-gene associations.
The aim was to identify statistical associations consistent with possible epigenetic regulation, rather than to demonstrate causality.
**6. How robust are the findings to potential confounding and technical variation?**
Throughout the analysis, I considered factors that could influence the results, including recruitment source, age, sex, sequencing depth, and atypical RNA-seq expression signatures.
For this reason, primary analyses were compared with additional models and sample-exclusion sensitivity analyses.
These comparisons were used to distinguish findings that remained relatively consistent across analytical choices from associations that depended on model specification or sample inclusion.

### Overall analytical approach
The analyses were interpreted in a hierarchical manner, beginning with the primary genome-wide comparisons and moving toward more targeted exploratory investigations.
The primary analyses established the main asthma-associated transcriptional and methylation patterns. Secondary models evaluated demographic adjustment, while sensitivity analyses investigated technical and sample-related influences.
The epithelial gene-panel analysis, targeted pathway selection, equivalence assessment, and CpG-expression integration were considered exploratory components intended to investigate the original biological hypothesis in greater detail.
This structure is important because the statistical significance of a selected gene or pathway does not necessarily establish its biological function, and associations between DNA methylation and RNA expression do not directly demonstrate epigenetic regulation.

### Summary of the findings in relation to the initial hypothesis
The RNA-seq analysis identified asthma-associated transcriptional differences, including genes involved in inflammatory responses and epithelial-associated processes.
GSEA revealed positive enrichment of immune-related and keratinization-associated pathways, alongside negative enrichment of several ciliary and microtubule-related processes.
Within the structural epithelial panel, CDH26, SCEL, and KRT18 were significantly differentially expressed, while the selected canonical tight-junction genes did not show significant genome-wide differential expression.
The DNA methylation analysis did not identify CpGs significant at FDR < 0.05. Furthermore, the targeted methylation-expression analysis did not identify significant associations after multiple-testing correction.
Together, these findings provide evidence for asthma-associated differences in epithelial-related transcriptional programs, but they do not provide robust evidence that DNA methylation differences explain the observed expression changes in the selected structural genes.
The original hypothesis therefore remains unresolved rather than confirmed. The results suggest that epithelial differentiation, cellular organization, and inflammatory signaling may be more informative transcriptional features of this cohort than a uniform change in canonical tight-junction gene expression.
Further investigation would require improved methylation coverage, larger study populations, cell-type-resolved molecular data, and direct functional measurements of the epithelial barrier.

## 1. Datasets and study design
### Data sources
Publicly available datasets were retrieved from the NCBI Gene Expression Omnibus (GEO) using GEOquery (Davis & Meltzer, 2007). The original dataset study was published by Magnaye et al. (2022).

| Accession | Data type |
|---|---|
| [GSE201872](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201872) | DNA methylation and clinical metadata |
| [GSE201955](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201955) | RNA-seq and associated metadata |
| [GSE210843](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210843) | GEO SuperSeries linking the molecular datasets |

The repository documents the analysis and derived results.
The original datasets remain available through GEO, while larger sequencing files and reference resources are maintained separately from the main repository.

### Metadata exploration and eligibility
The methylation dataset contained 142 samples measured using two Illumina platforms.

| Platform | Asthma | Control | Total |
|---|---:|---:|---:|
| GPL13534 (450K) | 71 | 41 | 112 |
| GPL21145 (EPIC) | 25 | 5 | 30 |
| **Total** | **96** | **46** | **142** |

Only GPL13534 samples were considered for the primary analysis to avoid combining different methylation platforms. Eligible participants were required to have BMI < 30 kg/m² and to be current non-smokers.
These criteria resulted in **41 eligible methylation candidates**, comprising 23 participants with asthma and 18 controls.
Participant identifiers were matched between methylation and RNA-seq metadata. Recruitment source, asthma status, demographic variables, and sample correspondence were examined before cohort selection.
The initial matched cohort contained 20 participants, selected using a fixed random seed to balance asthma and control groups within ABRIDGE and CABFIR. The analysis was subsequently expanded to 31 matched participants to improve statistical power.
The expanded cohort was used as the primary study population for the molecular analyses.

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
Clinical exploratory data analysis (EDA) was performed to characterize demographic variables, airway inflammation, and pulmonary function.
The available variables included age, sex, BMI, fractional exhaled nitric oxide (FeNO), total serum IgE, blood eosinophils, bronchoalveolar lavage (BAL) eosinophils and neutrophils, FEV1, FVC, and FEV1/FVC.
Continuous variables were summarized using descriptive statistics and visualized using boxplots with individual observations. Group differences were assessed using two-sided Wilcoxon rank-sum tests, with Benjamini–Hochberg (BH) adjustment for multiple testing.
Selected inflammatory biomarkers were also evaluated in relation to pulmonary function using Spearman correlations.

### Clinical distributions
![Clinical biomarker and lung-function distributions](results/figures/08_clinical_distributions_n31.png)
*Figure 1. Clinical biomarker and pulmonary function distributions in the expanded cohort (n = 31). Individual observations are displayed alongside group distributions.*
![Airway inflammation and pulmonary function](results/figures/09_inflammation_lung_function_n31.png)
*Figure 2. Exploratory associations between inflammatory biomarkers and pulmonary function.*

### Clinical findings
The original n = 20 clinical analyses represented an earlier stage of the project. In that cohort, FeNO and BAL eosinophils were higher in asthma after multiple-testing correction. Those initial p-values were not extrapolated to the expanded cohort.
In the expanded cohort (n = 31), FeNO was significantly higher in participants with asthma (median 38 ppb, IQR 17.5–72.5; n = 15) than in controls (median 12 ppb, IQR 9.5–14.25; n = 16).
The difference remained significant after Benjamini–Hochberg correction (adjusted p = 0.000970; two-sided Wilcoxon rank-sum test).
These findings are consistent with greater airway inflammatory activity in the asthma group.
Clinical differences provide important context for interpreting transcriptomic and methylation findings. However, they cannot independently establish epithelial barrier dysfunction.

## 3. RNA sequencing analysis
### Processing and quantification
RNA-seq data were processed using a reproducible workflow implemented in Bash.
Initial sequencing quality was evaluated using FastQC (Andrews, 2010), and reports were summarized using MultiQC (Ewels et al., 2016).
Reads were processed using fastp (Chen et al., 2018) and Cutadapt (Martin, 2011), followed by post-trimming quality assessment.
Transcript abundance was quantified using Salmon (Patro et al., 2017) with a decoy-aware reference index based on Ensembl GRCh38 release 115.
Transcript-level estimates were imported and summarized at gene level using tximport (Soneson et al., 2015).

### RNA-seq workflow
The workflow illustrates the main processing and analysis steps, including the input and output files required at each stage.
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
    O["GSEA: pathway analysis"]
    P["Targeted epithelial gene analysis"]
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
```
### RNA-seq quality control
Salmon quantification was completed for all 31 samples.
Quality control examined mapped fragment counts, sample-level expression distributions, principal component analysis (PCA), and possible influences of sequencing depth.
Two samples required particular attention:
- **SRR19020907:** substantial read loss during preprocessing and comparatively low sequencing depth.
- **SRR19020966:** atypical hemoglobin/erythroid expression signature.
Both samples were retained in the primary model and evaluated through sensitivity analyses.
![RNA-seq outlier quality control](results/gene_expression/figures/52_rnaseq_outlier_qc_final_n31.png)
*Figure 3. RNA-seq quality-control assessment. PCA was performed using variance-stabilized expression values, while additional analyses examined sequencing depth and atypical expression signatures.*
The analyses suggested an association between sequencing depth and PC3. This indicates that part of the observed variation may be related to technical characteristics rather than asthma status alone.
The two atypical samples were therefore examined in sensitivity analyses instead of being automatically excluded from the primary dataset.

### Differential expression analysis
Differential expression was assessed using DESeq2 (Love et al., 2014).
The primary design accounted for recruitment source, while a secondary model additionally adjusted for age and sex.
| Analysis | Statistical design |
|---|---|
| Primary model | `~ recruitment_source + rnaseq_group` |
| Secondary model | `~ recruitment_source + age + sex + rnaseq_group` |
| Sensitivity analyses | Alternative sample inclusion and model comparisons |
The primary model tested **17,103 Ensembl gene features** and identified **99 differentially expressed features at FDR < 0.05**.
Of these, 83 showed higher expression in asthma and 16 showed higher expression in controls.
The secondary age- and sex-adjusted model identified 63 significant features.
![Differential expression MA plot](results/gene_expression/figures/01_deseq2_ma_plot_n31.png)
*Figure 4. MA plot showing log2 fold changes in relation to average normalized gene expression for the primary asthma-versus-control comparison.*
![Differential expression volcano plot](results/gene_expression/figures/02_deseq2_volcano_n31.png)
*Figure 5. Differential expression in asthma versus controls. Each point represents an Ensembl gene feature. Statistical significance was evaluated using Benjamini–Hochberg-adjusted p-values.*

### Differentially expressed genes
The strongest asthma-associated expression signals included **CLCA1** and **CST1**, with large positive log2 fold changes.
Other significant features included ZNF467, ANO7, PHACTR3, FLNC, FA2H, TCIM, and B3GNT6.
Several genes potentially relevant to airway epithelial biology were also identified, including CDH26, SCEL, KRT18, NOS2, and B3GNT6.
These findings indicate substantial transcriptomic differences between participants with asthma and healthy controls.
However, changes in RNA abundance do not independently establish altered protein abundance, cellular localization, epithelial permeability, or causal regulation.

### Gene annotation considerations
Differential expression was tested at the Ensembl gene-identifier level.
Subsequent annotation revealed that distinct Ensembl identifiers can map to the same gene symbol, including CEACAM21, OCLN, and TJP1.
Consequently, the number of significantly differentially expressed features does not necessarily equal the number of unique gene symbols.
Ambiguous mappings were not resolved by automatically selecting the feature with the lowest adjusted p-value.
These mappings require verification against the corresponding Ensembl reference annotation when interpreting individual genes.

## 4. Gene-set enrichment analysis
### Methods
Gene-set enrichment analysis (GSEA; Subramanian et al., 2005) was performed using ranked DESeq2 Wald statistics and the fgsea package (Korotkevich et al., 2021).
The analysis included gene sets from MSigDB Hallmark, Gene Ontology Biological Process (GO-BP), and Reactome.
GSEA evaluates whether genes belonging to a defined biological pathway are preferentially distributed toward one end of a ranked gene list.
A positive normalized enrichment score (NES) indicates enrichment toward asthma, while a negative NES indicates enrichment toward controls.
Multiple-testing correction was applied to the evaluated gene sets.

### Hallmark pathway enrichment
The Hallmark analysis identified several significant inflammatory pathways positively enriched in asthma.
These included interferon-gamma response, interferon-alpha response, TNFA signaling via NF-κB, and IL6/JAK/STAT3 signaling.
![Hallmark pathway enrichment](results/gsea/figures/01_hallmark_significant_pathways.png)
*Figure 6. Significant Hallmark pathways identified through ranked gene-set enrichment analysis. Positive NES values indicate enrichment toward asthma, whereas negative values indicate enrichment toward controls.*
Among the strongest findings were interferon-gamma response (NES = 2.04; FDR = 5.02 × 10⁻⁸) and TNFA signaling via NF-κB (NES = 2.00; FDR = 2.26 × 10⁻⁷).
These findings indicate coordinated enrichment of inflammatory gene-expression programs among participants with asthma.
![Interferon-gamma response enrichment](results/gsea/figures/03_hallmark_interferon_gamma_response.png)
*Figure 7. Running enrichment score for the interferon-gamma response pathway, illustrating the distribution of pathway-associated genes across the ranked transcriptome.*

### GO Biological Process and Reactome enrichment
GO-BP and Reactome analyses were performed to further examine biological processes associated with asthma.
GO Biological Process identified positive enrichment of immune-related processes, including leukocyte-mediated immunity, adaptive immune response, and cell killing.
In contrast, processes related to cytoplasmic translation, ribosome biogenesis, and microtubule-based transport showed negative enrichment.
Reactome also identified strong negative enrichment of translation-associated pathways, including eukaryotic translation initiation, elongation, and ribosome-associated quality control.
![GO and Reactome pathway enrichment](results/gsea/figures/02_go_reactome_enriched_pathways.png)
*Figure 8. GO Biological Process and Reactome enrichment patterns. Selected significant pathways illustrate immune-related processes enriched toward asthma and translation-associated processes enriched toward controls.*
These results suggest that asthma-associated transcriptomic differences extend beyond individual genes and involve broader immune and cellular processes.
However, related pathways may share many genes. Enrichment of several similar pathways should therefore not be interpreted as independent evidence for distinct biological mechanisms.
Furthermore, the negative enrichment of translation-associated pathways does not directly demonstrate reduced protein synthesis.
### Epithelial-related pathway enrichment
To further investigate transcriptional changes relevant to airway epithelial biology, a targeted exploratory analysis was performed using the complete GO Biological Process and Reactome GSEA results.
Pathways were selected using terms related to epithelial organization, differentiation, cell junctions, cilia, and microtubules: `KERATIN`, `CILI`, `MICROTUBULE`, `JUNCTION`, and `EPITHELIAL`.
This identified **129 matching gene sets**, of which **seven were significant at FDR < 0.05** in the original GSEA analyses.
The pathway selection was performed after the genome-wide enrichment analysis. Therefore, it was considered exploratory rather than an independent confirmatory analysis.

#### Significant epithelial-related pathways
| Database | Pathway | NES | FDR | Enrichment |
|---|---|---:|---:|---|
| Reactome | BBSome-mediated cargo targeting to cilium | -2.29 | 0.000900 | Control |
| GO-BP | Microtubule-based transport | -1.68 | 0.00370 | Control |
| GO-BP | Microtubule-based movement | -1.48 | 0.0107 | Control |
| GO-BP | Intraciliary transport | -2.06 | 0.0117 | Control |
| Reactome | Cilium assembly | -1.56 | 0.0250 | Control |
| GO-BP | Keratinization | +1.96 | 0.0314 | Asthma |
| Reactome | Keratinization | +1.77 | 0.0392 | Asthma |
![Epithelial-related pathway enrichment](results/gsea/figures/07_epithelial_related_pathway_enrichment_n31.png)
*Figure 9. Epithelial-related pathways identified through exploratory selection from the complete GO-BP and Reactome results. Positive NES indicates enrichment toward asthma and negative NES indicates enrichment toward controls. All displayed pathways reached FDR < 0.05 in their original GSEA analyses.*
Five pathways showed negative enrichment in asthma, mainly involving ciliary organization and microtubule-based transport.
BBSome-mediated cargo targeting to cilium showed the strongest statistical evidence among the selected pathways (NES = -2.29; FDR = 0.000900).
In contrast, keratinization was positively enriched in both GO Biological Process (NES = 1.96; FDR = 0.0314) and Reactome (NES = 1.77; FDR = 0.0392).
These findings suggest possible differences in epithelial differentiation- and cilia-associated transcriptional programs in asthma.
However, the pathways are not necessarily independent, as related gene sets may share genes and biological functions.
Additionally, pathway enrichment does not directly measure ciliary movement, keratin protein expression, or epithelial barrier integrity.

#### Tight-junction-associated pathways
Several pathways directly related to epithelial junction organization were also examined, but did not reach statistical significance in the primary analysis.
| Pathway | NES | FDR |
|---|---:|---:|
| Tight junction interactions | +1.19 | 0.718 |
| Apical junction assembly | +0.976 | 0.769 |
| Tight junction organization | +0.928 | 0.819 |
| Bicellular tight junction assembly | +0.907 | 0.830 |
The absence of significant enrichment does not demonstrate preserved epithelial barrier function.
Rather, the primary transcriptomic analysis did not provide strong evidence for a coordinated expression shift among these canonical junction-associated gene sets.
The results are available in:
- [Complete GSEA results](results/gsea/tables/01_gsea_all_collections_n31.csv)
- [Epithelial-related pathway results](results/gsea/tables/14_epithelial_related_pathway_enrichment_n31.csv)
The corresponding analysis is included in [`code/R/07_gsea.R`](code/R/07_gsea.R).

### Sensitivity analyses
Additional GSEA analyses evaluated the effects of demographic adjustment and exclusion of the two atypical RNA-seq samples.
Interferon-gamma response remained significantly enriched toward asthma after adjustment for age and sex and after excluding SRR19020907 and SRR19020966 (n = 29).
Intraciliary transport and cilium assembly also remained significantly enriched toward controls in these analyses.
TNFA signaling via NF-κB and cytoplasmic translation remained significant in the n = 29 sensitivity analysis, although their enrichment estimates changed.
Hallmark apical junction, which was not significant in the primary n = 31 analysis (FDR = 0.251), became significant after excluding both atypical samples (FDR = 0.0155).
This finding suggests sensitivity to sample composition and should be interpreted as exploratory rather than as evidence of altered epithelial barrier permeability.
![GSEA robustness](results/gsea/figures/04_pathway_enrichment_robustness.png)
*Figure 10. Comparison of selected pathway enrichment scores across the primary, adjusted, and sample-exclusion sensitivity analyses.*

### Cell-associated expression signatures
Because bulk expression profiles can reflect both cell-intrinsic regulation and differences in cell composition, exploratory cell-associated expression signatures were also examined.
The analysis included marker-based signatures related to basal epithelial cells, ciliated epithelial cells, immune cells, and secretory epithelial cells.
![Cell-associated expression signatures](results/gsea/figures/05_cell_type_expression_signatures.png)
*Figure 11. Exploratory expression signatures associated with epithelial and immune cell populations.*
![Cell-signature pathway correlations](results/gsea/figures/06_cell_signature_pathway_correlations.png)
*Figure 12. Exploratory correlations between cell-associated expression signatures and selected biological pathway scores.*
These scores describe relative marker-gene expression rather than estimated cell proportions.
Consequently, they cannot independently establish changes in cell abundance or determine whether pathway enrichment reflects altered cellular composition or changes within specific cell populations.

## 5. Epithelial barrier-associated genes
### Biological rationale
The airway epithelial barrier depends on structural junctions, cell adhesion, cytoskeletal organization, epithelial differentiation, and mucus-related functions.
An exploratory literature-informed panel of 28 epithelial-associated genes was examined, with a narrower **17-gene structural epithelial panel** used to distinguish structural effects from broader inflammatory and secretory responses.
The 17 genes were divided into three categories: tight-junction-associated genes, cell-adhesion-associated genes, and epithelial differentiation-associated genes.
These categories represent complementary aspects of epithelial biology. Not all selected genes directly regulate epithelial permeability, and several are better understood as markers of epithelial identity or differentiation.
The panel was therefore treated as a literature-informed exploratory selection rather than a previously validated epithelial barrier gene signature.

### Literature-informed selection of structural epithelial genes
The following tables summarize the gene symbols, corresponding protein names, main biological functions, and relevant literature.
The selection was based on the reported roles of these genes in epithelial cell junctions, cell adhesion, cytoskeletal organization, and differentiation. The degree of direct evidence for a role in asthma differs between individual genes.

#### Tight-junction-associated genes
Tight junctions contribute to the regulation of paracellular permeability and the organization of epithelial cell contacts.
| Gene | Protein name | Main biological function | Relevant literature |
|---|---|---|---|
| **CLDN1** | Claudin-1 | Transmembrane tight-junction protein involved in regulating paracellular permeability and epithelial barrier organization. | [Airway-related study](https://www.sciencedirect.com/science/article/abs/pii/S0091674911005690) |
| **CLDN18** | Claudin-18 | Tight-junction protein expressed in epithelial tissues, including the lung. Contributes to epithelial barrier integrity. | [Claudin-18 and asthma](https://pmc.ncbi.nlm.nih.gov/articles/PMC5073041/) |
| **CLDN4** | Claudin-4 | Tight-junction protein involved in epithelial permeability regulation and junction organization. | [Claudin-4 and airway disease](https://pmc.ncbi.nlm.nih.gov/articles/PMC5705480/) |
| **OCLN** | Occludin | Integral membrane protein involved in tight-junction organization and regulation of epithelial permeability. | [Airway-related study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9087992/) |
| **TJP1** | Tight junction protein 1 (ZO-1) | Scaffolding protein connecting transmembrane tight-junction proteins to the actin cytoskeleton. | [Airway epithelial study](https://publications.ersnet.org/content/erjor/8/1/00625-2021) |
| **TJP2** | Tight junction protein 2 (ZO-2) | Scaffolding protein involved in the organization and regulation of tight-junction complexes. | [Airway transcriptomic study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7395676/) |

#### Cell-adhesion-associated genes
Cell-adhesion proteins contribute to intercellular contacts and the maintenance of epithelial tissue organization.
| Gene | Protein name | Main biological function | Relevant literature |
|---|---|---|---|
| **CDH1** | Cadherin-1 (E-cadherin) | Calcium-dependent adhesion protein involved in adherens junctions and maintenance of epithelial cell-cell contacts. | [E-cadherin and asthma](https://publications.ersnet.org/content/erj/38/5/1044) |
| **CDH26** | Cadherin-26 | Cadherin-family protein associated with epithelial organization and cell adhesion. Research has also linked CDH26 to EGFR-related airway remodeling in asthma. | [CDH26 and airway remodeling](https://pmc.ncbi.nlm.nih.gov/articles/PMC13655397/) |
| **DSC2** | Desmocollin-2 | Desmosomal cadherin involved in strong intercellular adhesion and epithelial tissue stability. | [Airway epithelial differentiation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10257070/) |
| **DSG2** | Desmoglein-2 | Desmosomal adhesion protein involved in epithelial cohesion and tissue integrity. | [DSG2 in eosinophilic asthma](https://pmc.ncbi.nlm.nih.gov/articles/PMC12908299/) |
| **EPCAM** | Epithelial cell adhesion molecule | Epithelial surface protein associated with epithelial cell identity, organization, adhesion, and signaling. | [Epithelial-related study](https://www.science.org/doi/10.1126/sciimmunol.abq6352) |
| **JUP** | Junction plakoglobin | Junction-associated protein involved in desmosomes and adherens junctions, connecting adhesion complexes with the cytoskeleton. | [Pulmonary desmosome study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10163267/) |

#### Epithelial differentiation-associated genes
Keratin proteins form intermediate filaments and contribute to epithelial cytoskeletal organization. Their expression may also reflect epithelial cell identity and differentiation.
| Gene | Protein name | Main biological function | Relevant literature |
|---|---|---|---|
| **KRT5** | Keratin-5 | Type II intermediate filament protein associated with basal epithelial cells and maintenance of epithelial cytoskeletal structure. | [Pulmonary epithelial study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10163267/) |
| **KRT8** | Keratin-8 | Type II intermediate filament protein expressed in simple epithelial cells. Contributes to cytoskeletal organization and epithelial identity. | [Airway epithelial cell profiling](https://www.nature.com/articles/s41467-025-60441-w) |
| **KRT18** | Keratin-18 | Type I intermediate filament protein that commonly forms networks with KRT8 and contributes to epithelial structural stability. | [Airway epithelial cell profiling](https://www.nature.com/articles/s41467-025-60441-w) |
| **KRT19** | Keratin-19 | Type I intermediate filament protein associated with epithelial cell identity and differentiation. | [Airway epithelial study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12336829/) |
| **SCEL** | Sciellin | Protein associated with epithelial differentiation and cornified-envelope-related structures. Investigated as an asthma-associated candidate in transcriptomic research. | [Sciellin and asthma](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798785/) |
The strength and type of evidence differ between genes. Some publications directly investigate asthma-related epithelial mechanisms, while others describe epithelial biology, transcriptomic changes, or related respiratory conditions.
The references for KRT5 and TJP2, in particular, provide broader context rather than direct validation of these genes as asthma-specific barrier markers.
Therefore, gene-specific functional descriptions were distinguished from direct evidence of an association with asthma.

### Analysis hierarchy and candidate selection
The analyses were organized into primary, secondary, sensitivity, and exploratory components to distinguish the principal asthma-control comparisons from subsequent investigations.
| Analysis level | Approach | Interpretation |
|---|---|---|
| Primary | DESeq2 and limma models adjusted for recruitment source | Main differential-expression and differential-methylation comparisons |
| Secondary | Additional adjustment for age and sex | Assessment of demographic confounding |
| Sensitivity | Alternative sample inclusion and model specifications | Evaluation of robustness |
| Exploratory | Epithelial gene prioritization, panel reclassification, equivalence testing, and CpG-expression associations | Hypothesis generation rather than independent confirmation |
The epithelial investigation began with a broader 28-gene panel and a narrower structural analysis.
The biological classification of CDH26 was subsequently reconsidered, while additional prioritization of CLCA1 and CST1 was informed by the RNA-seq findings.
These changes were documented to avoid retrospectively presenting data-informed analyses as independently prespecified hypotheses.

### Exploratory epithelial gene-expression analysis
The broader epithelial-associated analysis identified significant genes related to inflammatory signaling, epithelial differentiation, and secretory processes.
These included CLCA1, CST1, B3GNT6, SCEL, CDH26, NOS2, and KRT18.
![Epithelial gene differential expression](results/epithelial_barrier/figures/01_exploratory_epithelial_de_n31.png)
*Figure 13. Differential expression estimates for selected epithelial-associated genes.*
![Epithelial gene-expression heatmap](results/epithelial_barrier/figures/02_epithelial_gene_expression_heatmap_n31.png)
*Figure 14. Expression patterns of selected epithelial-associated genes across participants.*
All seven highlighted genes remained significant after additional adjustment for age and sex, with positive log2 fold changes in asthma.
These results indicate that their transcriptional associations were maintained in the adjusted model. However, they do not directly demonstrate impaired epithelial barrier integrity.

### Structural epithelial gene-expression results
The narrower structural analysis examined 17 genes grouped into tight-junction organization, cell adhesion, and epithelial differentiation.
The primary DESeq2 results identified three genes within this panel that were significant after genome-wide multiple-testing correction: **CDH26**, **SCEL**, and **KRT18**.
| Gene | Category | log2FC | Genome-wide FDR | Direction |
|---|---|---:|---:|---|
| CDH26 | Cell adhesion | +0.77 | 0.00765 | Higher in asthma |
| SCEL | Epithelial differentiation | +2.17 | 0.00646 | Higher in asthma |
| KRT18 | Epithelial differentiation | +0.47 | 0.0278 | Higher in asthma |
CDH26 is a cadherin-family protein associated with epithelial organization. Previous research has investigated its potential involvement in airway remodeling and EGFR-related signaling in asthma.
SCEL encodes sciellin, a protein associated with epithelial differentiation. Its increased expression may be biologically relevant to the positive enrichment of keratinization-related pathways. However, a direct connection would require examination of the pathway leading-edge genes.
KRT18 encodes an intermediate filament protein commonly associated with epithelial identity and cytoskeletal organization. Its higher expression could reflect changes in epithelial differentiation or cellular composition.
The remaining structural genes showed heterogeneous expression estimates.
None of the six selected tight-junction-associated genes reached genome-wide FDR < 0.05 in the primary analysis.
![Structural epithelial barrier gene expression](results/dna_methylation/figures/05_structural_barrier_de_forest_n31.png)
*Figure 15. Differential expression estimates for the 17 structural epithelial-associated genes. Points represent DESeq2 log2 fold changes for asthma versus controls, with approximate 95% Wald confidence intervals. Genome-wide significance is distinguished from exploratory significance calculated within the selected panel.*
The forest plot shows that transcriptional differences are not uniform across the three structural categories.
This is consistent with the pathway results, where keratinization-related gene sets were positively enriched toward asthma, while canonical tight-junction-associated pathways were not significantly enriched.
The absence of significant differential expression across the selected tight-junction genes does not establish preserved epithelial barrier function.

### Exploratory equivalence assessment
An exploratory post hoc equivalence analysis examined whether the 90% confidence intervals of asthma-associated log2 fold changes fell entirely within a margin of ±0.5.
Following correction of the TJP1 Ensembl identifier used in the structural analysis, **9 of the 17 genes** met this criterion.
| Functional category | Genes meeting the criterion |
|---|---:|
| Tight junction | 5 / 6 |
| Cell adhesion | 4 / 6 |
| Epithelial differentiation | 0 / 5 |
| **Total** | **9 / 17** |
The original analysis had identified 8 of 17 genes within the selected margin.
The result changed to 9 of 17 after correcting the TJP1 Ensembl feature from `ENSG00000277401` to `ENSG00000104067`, consistent with the identifier used in the methylation-expression integration.
The 90% confidence interval for the corrected TJP1 expression effect fell within the selected ±0.5 log2 fold-change margin.
Because the margin was selected retrospectively, these findings were interpreted as exploratory rather than confirmatory equivalence testing.
Furthermore, statistical equivalence of transcript-level effect estimates within this margin does not establish preserved epithelial barrier permeability or protein function.
Supporting tables:
- [Structural gene differential expression](results/dna_methylation/tables/07_structural_barrier_de_comparison.csv)
- [Corrected equivalence results](results/dna_methylation/tables/51_structural_barrier_equivalence_corrected.csv)
- [Corrected equivalence summary](results/dna_methylation/tables/52_structural_barrier_equivalence_summary_corrected.csv)

## 6. DNA methylation analysis
### Data preparation and quality control
DNA methylation was evaluated in the same 31 matched participants using GPL13534 data.
The analysis used methylation measurements obtained through GEO. M-values were retained for statistical modeling, while beta values were derived for interpretation and visualization.
Quality-control analyses included sample matching, missing-value checks, beta-value distributions, and principal component analysis.
![Methylation beta-value distributions](results/dna_methylation/figures/01_beta_distributions_n31.png)
*Figure 16. DNA methylation beta-value distributions across the matched participants.*
![Methylation PCA](results/dna_methylation/figures/02_methylation_pca_n31.png)
*Figure 17. Principal component analysis of DNA methylation M-values.*

### Differential methylation
Differential DNA methylation was assessed using limma (Ritchie et al., 2015), with methylation M-values as the response variable.
The primary model adjusted for recruitment source and asthma status. A secondary model additionally included age and sex to evaluate possible demographic confounding.
| Analysis | Statistical design |
|---|---|
| Primary model | `~ recruitment_source + rnaseq_group` |
| Secondary model | `~ recruitment_source + age + sex + rnaseq_group` |
The analysis included **61,161 CpG sites** with available measurements in the matched cohort of 31 participants.
No CpGs were significant at FDR < 0.05 in the primary analysis.
Seven CpGs reached the exploratory threshold of FDR < 0.10, but none remained below this threshold after additional adjustment for age and sex.
![Differential DNA methylation](results/dna_methylation/figures/03_differential_methylation_volcano_n31.png)
*Figure 18. Differential DNA methylation in asthma versus controls. The horizontal axis shows the between-group difference in methylation beta values, whereas the vertical axis represents the negative log10 of the unadjusted p-value. CpGs meeting the exploratory FDR < 0.10 threshold are highlighted.*
The volcano plot displays unadjusted p-values on the vertical axis, while statistical significance was evaluated using Benjamini–Hochberg-adjusted p-values.
The absence of significant CpGs at FDR < 0.05 does not establish the absence of methylation differences.
Statistical power may be limited by sample size, technical variability, differences in cellular composition, and the available CpG coverage.
Although the GPL13534 platform contains substantially more probes than were retained in this analysis, the processed dataset used here contained 61,161 CpGs.
The origin and filtering history of this reduced feature set require verification before the loss of coverage can be attributed to a specific preprocessing step.

## 7. Exploratory multi-omics integration
### Rationale and methods
The main objective of the multi-omics integration was to investigate whether DNA methylation differences were associated with altered expression of epithelial barrier-related genes.
Integration was performed using matched RNA-seq and DNA methylation samples from the 31 participants.
Methylation M-values were compared with variance-stabilized gene-expression measurements.
Regression models accounted for recruitment source and asthma status, while additional analyses included age, sex, and sensitivity to atypical RNA-seq samples.
Because DNA methylation and RNA expression were measured observationally, the analysis investigated associations rather than causal effects.

### DNA methylation and integration workflow
The workflow illustrates the molecular measurements and statistical steps used for differential methylation and methylation-expression integration.
The analysis started from processed GEO methylation measurements rather than raw IDAT files.
```mermaid
flowchart TD
    A([Start: DNA methylation analysis])
    B[/"GEO CpG methylation data"/]
    C[/"Matched sample metadata: CSV"/]
    D["Match participants and perform QC"]
    E[/"M-value matrix: RDS"/]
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
```

### Exploratory CpG-gene associations
The initial exploratory integration evaluated **29 candidate CpG-gene pairs across eight genes**.
Candidate selection was partly informed by differential methylation results, including CpGs meeting the exploratory FDR < 0.10 threshold.
Therefore, multiple-testing adjustment across the 29 selected associations does not account for the preceding data-informed selection process.
The resulting adjusted p-values were interpreted as exploratory rather than confirmatory.
In the primary analysis, **two CpG-expression associations involving GJB2 reached FDR < 0.05**.
However, neither remained significant after additional adjustment for age and sex.
An association involving CHI3L1 was nominally significant but did not survive multiple-testing correction.
Neither GJB2 nor CHI3L1 was differentially expressed between asthma and control participants in the primary RNA-seq analysis:
- GJB2: RNA-seq FDR = 0.645.
- CHI3L1: RNA-seq FDR = 0.636.
This distinction is important because within-cohort methylation-expression associations and between-group differential expression address different statistical questions.
![Exploratory CpG methylation by cohort](results/dna_methylation/figures/04_exploratory_cpgs_by_cohort_n31.png)
*Figure 19. Exploratory CpG methylation patterns across recruitment cohorts and asthma groups.*

### Sensitivity analyses
The methylation-expression analyses were additionally evaluated using age- and sex-adjusted models and by excluding SRR19020907 and SRR19020966.
No candidate CpG-expression association remained significant at FDR < 0.05 after demographic adjustment.
![Adjusted methylation-expression associations](results/dna_methylation/figures/06_adjusted_exploratory_multiomics_n31.png)
*Figure 20. Exploratory methylation-expression associations and sensitivity to additional demographic adjustment.*
These results suggest that the initial associations were sensitive to model specification and should not be interpreted as evidence of a robust regulatory relationship.

### Targeted structural-gene integration
A separate targeted analysis was performed to investigate possible associations between DNA methylation and expression of the 17 structural epithelial-associated genes.
CpG probes were selected based on available gene annotation and their location in regions associated with transcriptional regulation, including TSS200, TSS1500, 5' UTR, and first-exon regions.
Within the retained methylation dataset, **10 of the 17 structural genes** had at least one eligible CpG probe.
A total of 24 eligible CpGs were available across these ten genes.
For each gene, mean methylation M-values were calculated across the eligible probes and standardized.
Gene-expression measurements were obtained from variance-stabilized RNA-seq data.
Linear regression models evaluated the relationship between methylation and expression while accounting for recruitment source, age, sex, and asthma status.
The targeted analysis identified **no significant methylation-expression associations after Benjamini–Hochberg correction** across the ten gene-level models.
The strongest nominal association involved EPCAM, with a negative methylation-expression coefficient (beta = -0.0793; p = 0.0388).
However, this association did not survive multiple-testing correction (FDR = 0.388).
The regression coefficients represent associations between standardized methylation values and variance-stabilized gene expression. They should not be interpreted as direct changes in methylation percentage or causal effects on transcription.

### Integrated structural epithelial gene summary
The following table combines differential-expression results, CpG coverage, and exploratory methylation-expression associations for the 17 structural genes.
Expression effects are shown as log2 fold changes with approximate 95% confidence intervals. Association coefficients represent methylation-expression relationships within the cohort.
| Gene | Category | log2FC (95% CI) | RNA-seq FDR | CpGs | Methylation β | Association p | Association FDR |
|---|---|---|---:|---:|---:|---:|---:|
| CLDN1 | Tight junction | -0.22 [-0.52, 0.09] | 0.561 | 1 | -0.122 | 0.129 | 0.618 |
| CLDN18 | Tight junction | -0.22 [-0.74, 0.30] | 0.771 | 2 | -0.00463 | 0.940 | 0.944 |
| CLDN4 | Tight junction | 0.22 [0.01, 0.43] | 0.339 | 0 | — | — | — |
| OCLN | Tight junction | -0.20 [-0.49, 0.08] | 0.567 | 1 | 0.00478 | 0.944 | 0.944 |
| TJP1 | Tight junction | -0.10 [-0.36, 0.16] | 0.809 | 2 | -0.0161 | 0.780 | 0.944 |
| TJP2 | Tight junction | -0.09 [-0.24, 0.05] | 0.623 | 2 | 0.0434 | 0.230 | 0.618 |
| CDH1 | Cell adhesion | -0.07 [-0.33, 0.19] | 0.868 | 2 | 0.0210 | 0.782 | 0.944 |
| CDH26 | Cell adhesion | 0.77 [0.43, 1.11] | 0.00765 | 0 | — | — | — |
| DSC2 | Cell adhesion | 0.18 [-0.47, 0.84] | 0.862 | 0 | — | — | — |
| DSG2 | Cell adhesion | -0.10 [-0.35, 0.14] | 0.770 | 0 | — | — | — |
| EPCAM | Cell adhesion | -0.01 [-0.16, 0.15] | 0.988 | 3 | -0.0793 | 0.0388 | 0.388 |
| JUP | Cell adhesion | 0.14 [-0.07, 0.35] | 0.593 | 5 | 0.0198 | 0.723 | 0.944 |
| KRT5 | Epithelial differentiation | -0.24 [-0.68, 0.21] | 0.690 | 0 | — | — | — |
| KRT8 | Epithelial differentiation | 0.34 [0.06, 0.62] | 0.244 | 0 | — | — | — |
| KRT18 | Epithelial differentiation | 0.47 [0.24, 0.70] | 0.0278 | 5 | -0.0728 | 0.247 | 0.618 |
| KRT19 | Epithelial differentiation | 0.41 [0.16, 0.65] | 0.0771 | 1 | 0.0198 | 0.761 | 0.944 |
| SCEL | Epithelial differentiation | 2.17 [1.23, 3.10] | 0.00646 | 0 | — | — | — |
*Note:* RNA-seq FDR values are from genome-wide differential-expression testing. Methylation-expression FDR values were adjusted within the exploratory structural-gene analysis. Missing association estimates (—) indicate no eligible CpG data in the retained methylation dataset, not evidence of an absent biological relationship.

### Interpretation of the integrated results
The integrated analysis revealed a contrast between gene-expression and DNA methylation findings.
Several epithelial-associated genes, particularly CDH26, SCEL, and KRT18, showed significant expression differences between participants with asthma and controls.
However, the targeted methylation-expression analysis did not identify significant associations after multiple-testing correction.
Importantly, only ten structural genes had eligible CpG measurements, and some significantly differentially expressed genes, including CDH26 and SCEL, lacked CpG coverage within the selected annotated regions.
The absence of available CpGs does not indicate the absence of epigenetic regulation.
Overall, these results do not provide robust evidence that methylation variation within the retained CpG regions explains the observed expression differences in the selected structural epithelial genes.
Supporting tables:
- [Structural-gene methylation coverage](results/dna_methylation/tables/08_structural_barrier_multiomics_coverage.csv)
- [Structural methylation-expression models](results/dna_methylation/tables/09_barrier_methylation_expression_sensitivity.csv)
- [Exploratory CpG-gene associations](results/dna_methylation/tables/10_exploratory_methylation_expression_pairs.csv)
- [Multi-omics sensitivity analysis](results/dna_methylation/tables/11_exploratory_multiomics_sensitivity.csv)
- [Summary by analysis level](results/dna_methylation/tables/12_summary_by_analysis_level.csv)

## 8. Discussion
### Transcriptomic changes in asthma
The primary RNA-seq analysis identified 99 differentially expressed Ensembl gene features at FDR < 0.05.
Several of the strongest expression signals involved genes associated with airway inflammation, epithelial differentiation, and secretory processes, including CLCA1 and CST1.
Hallmark GSEA identified positive enrichment of inflammatory signaling pathways, including interferon responses and TNFA signaling via NF-κB.
GO Biological Process analysis further revealed positive enrichment of immune-related processes and negative enrichment of several translation-associated pathways.
These findings indicate broad transcriptional differences between participants with asthma and healthy controls.
However, because the analysis was performed on bulk molecular data, some differences may reflect variation in cell composition rather than changes occurring within individual epithelial cell populations.

### Epithelial differentiation and ciliary processes
Exploratory examination of epithelial-related GSEA results identified significant negative enrichment of pathways associated with ciliary organization and microtubule-based transport.
In contrast, keratinization was positively enriched in both GO and Reactome.
These findings suggest that asthma-associated transcriptional differences extend beyond inflammatory signaling and include epithelial differentiation- and cilia-associated biological programs.
The targeted structural-gene analysis provided complementary findings.
CDH26, SCEL, and KRT18 were significantly differentially expressed, whereas the selected canonical tight-junction-associated genes were not.
Together, these findings are consistent with heterogeneous epithelial-associated transcriptional changes rather than a uniform alteration of all structural barrier components.
However, pathway enrichment does not demonstrate impaired ciliary activity, altered junction protein localization, or increased epithelial permeability.

### Epithelial barrier interpretation
The epithelial barrier is regulated through several mechanisms, including cell-cell adhesion, cytoskeletal organization, epithelial differentiation, mucus production, and immune signaling.
The selected 17-gene panel investigated only part of this biological system.
Although some structural and differentiation-associated genes were differentially expressed, the analysis did not reveal a consistent significant change across canonical tight-junction components.
This distinction is important because epithelial barrier function depends on protein abundance, localization, junction assembly, and cellular organization, which cannot be measured directly using bulk RNA-seq.
The results therefore support hypotheses about altered epithelial regulation, but do not establish structural barrier disruption.

### DNA methylation and gene expression
The primary DNA methylation analysis identified no significant CpGs at FDR < 0.05 among the 61,161 evaluated sites.
The targeted structural-gene integration included ten genes with eligible CpG measurements. None of the corresponding methylation-expression associations was significant after multiple-testing correction.
A separate exploratory analysis of 29 candidate CpG-gene pairs identified two associations involving GJB2 in the primary model, but these did not remain significant after additional adjustment for age and sex.
Consequently, the available results do not provide robust evidence that DNA methylation variation explains the observed epithelial-associated transcriptional differences.
This conclusion is restricted to the available CpG measurements, selected regions, statistical models, and sample population.
It does not exclude possible epigenetic regulation through unmeasured CpG sites or other molecular mechanisms.

### Limitations
Several limitations should be considered when interpreting the results.
- The expanded cohort remained relatively small (n = 31), limiting statistical power.
- Recruitment source and methylation batch were confounded.
- Sequencing depth and atypical expression signatures may influence transcriptomic analyses.
- Bulk molecular measurements cannot distinguish cell-intrinsic regulation from differences in cellular composition.
- The methylation dataset contained a restricted subset of CpG probes, limiting the available coverage for gene-level integration.
- Several candidate-gene, pathway, and CpG analyses were exploratory or informed by previous results.
- The epithelial-related pathway analysis used a post hoc keyword-based selection, and related gene sets may share substantial gene overlap.
- The equivalence margin used in the structural-gene analysis was selected retrospectively.
- Gene expression and DNA methylation measurements do not directly establish epithelial permeability or causal regulation.
Maternal asthma history was strongly imbalanced between groups. Nine of the fourteen participants with asthma and available maternal-history information (64.3%) reported maternal asthma, compared with one of sixteen controls (6.3%).
One participant with asthma had missing maternal-history information.
Because maternal asthma was closely associated with asthma status in this cohort, their independent contributions could not be reliably distinguished using the available sample size.
Consequently, some asthma-associated molecular patterns may also reflect familial background.

## 9. Conclusions
This exploratory multi-omics study identified significant asthma-associated differences in gene expression and enrichment of biological pathways related to immune responses, protein synthesis, and epithelial-associated processes.
Targeted pathway analysis revealed negative enrichment of cilia- and microtubule-associated gene sets and positive enrichment of keratinization-related gene sets.
Within the structural epithelial gene panel, CDH26, SCEL, and KRT18 were significantly differentially expressed.
In contrast, canonical tight-junction-related pathways were not significantly enriched in the primary analysis, and none of the selected tight-junction genes reached genome-wide significance.
DNA methylation analysis identified no CpGs at FDR < 0.05. Exploratory methylation-expression associations were not robust after demographic adjustment and multiple-testing correction.
**Overall, the findings support asthma-associated changes in inflammatory and epithelial-related transcriptional programs, but do not establish DNA methylation-mediated epithelial barrier dysfunction.**
The results should be considered hypothesis-generating.
Larger cohorts, more complete CpG coverage, cell-type-resolved molecular profiling, independent replication, and functional epithelial barrier measurements would be necessary to investigate these mechanisms further.
---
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
RNA-seq preprocessing scripts are stored in [`code/bash/`](code/bash/).
Main outputs are organized under [`results/`](results/), with separate directories for gene expression, epithelial barrier analyses, GSEA, and DNA methylation.

### Computational environment
The software environment is documented in [`data/metadata/software_environment.md`](data/metadata/software_environment.md), including the R version, operating system, package versions, and session information.
Technical decisions, troubleshooting, processing parameters, storage organization, and methodological changes are recorded in the [`Dry Lab Journal`](DRY_LAB_JOURNAL.md).

### Input and output file formats
| Method | Required input | Main output |
|---|---|---|
| FastQC | FASTQ / FASTQ.gz | HTML and ZIP QC reports |
| fastp / Cutadapt | FASTQ / FASTQ.gz | Processed FASTQ files |
| MultiQC | Tool-generated QC reports | HTML reports and summary tables |
| Salmon | Processed FASTQ and decoy-aware reference index | `quant.sf` and auxiliary metadata |
| tximport | `quant.sf` and transcript-to-gene mapping | Gene-level counts and abundances as R objects |
| DESeq2 | Gene-level counts and matched metadata | Differential-expression CSV and RDS |
| GSEA | Ranked gene statistics and gene-set definitions | Enrichment tables and figures |
| Methylation QC | GEO CpG measurements and matched metadata | M-value and beta-value matrices and QC figures |
| limma | M-value matrix and model metadata | Differential-methylation CSV |
| Multi-omics integration | M-values, VST expression, CpG annotation, and metadata | CpG-gene association tables and figures |
Raw and processed FASTQ files, together with large reference files, are retained separately on external storage.
The active project contains scripts, metadata, available intermediate results, and figures required for downstream interpretation.
Full reproduction of raw-read processing requires access to the original sequencing files and reference data.

## 11. References
### Original dataset publication
1. Magnaye KM, et al. (2022). DNA methylation signatures in airway cells from adult children of asthmatic mothers reflect subtypes of severe asthma. *Proceedings of the National Academy of Sciences*, 119(24), e2116467119. https://doi.org/10.1073/pnas.2116467119

### Biological background and epithelial barrier function
1. Loxham M, Davies DE. (2017). Phenotypic and genetic aspects of epithelial barrier function in asthmatic patients. *Journal of Allergy and Clinical Immunology*, 139(6), 1733–1751. https://doi.org/10.1016/j.jaci.2017.04.005
2. Hellings PW, Steelant B. (2020). Epithelial barriers in allergy and asthma. *Journal of Allergy and Clinical Immunology*, 145(6), 1499–1509. https://doi.org/10.1016/j.jaci.2020.04.010

### Literature supporting the epithelial gene panel
The following publications were consulted to support the biological classification and interpretation of the selected epithelial-associated genes.
The available evidence differs between direct investigations of asthma-associated epithelial mechanisms and studies describing broader epithelial structure, differentiation, or transcriptomic changes.

#### Tight-junction-associated genes
1. **CLDN1:** [Airway-related claudin-1 research](https://www.sciencedirect.com/science/article/abs/pii/S0091674911005690).
2. **CLDN18:** [Claudin-18 and epithelial barrier dysfunction in asthma](https://pmc.ncbi.nlm.nih.gov/articles/PMC5073041/).
3. **CLDN4:** [Claudin-4 and airway disease](https://pmc.ncbi.nlm.nih.gov/articles/PMC5705480/).
4. **OCLN:** [Occludin and airway-related epithelial changes](https://pmc.ncbi.nlm.nih.gov/articles/PMC9087992/).
5. **TJP1:** [Tight-junction-associated research in airway epithelium](https://publications.ersnet.org/content/erjor/8/1/00625-2021).
6. **TJP2:** [Airway epithelial transcriptomic research](https://pmc.ncbi.nlm.nih.gov/articles/PMC7395676/).

#### Cell-adhesion-associated genes
7. **CDH1:** [E-cadherin and asthma](https://publications.ersnet.org/content/erj/38/5/1044).
8. **CDH26:** [Cadherin-26 and EGFR-related airway remodeling](https://pmc.ncbi.nlm.nih.gov/articles/PMC13655397/).
9. **DSC2:** [Desmocollin-2 and airway epithelial differentiation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10257070/).
10. **DSG2:** [Desmoglein-2 and epithelial barrier integrity in eosinophilic asthma](https://pmc.ncbi.nlm.nih.gov/articles/PMC12908299/).
11. **EPCAM:** [Epithelial-associated experimental research](https://www.science.org/doi/10.1126/sciimmunol.abq6352).
12. **JUP:** [Pulmonary desmosomes and epithelial organization](https://pmc.ncbi.nlm.nih.gov/articles/PMC10163267/).

#### Epithelial differentiation-associated genes
13. **KRT5:** [Pulmonary epithelial organization](https://pmc.ncbi.nlm.nih.gov/articles/PMC10163267/).
14. **KRT8:** [Airway epithelial cell identity and molecular characterization](https://www.nature.com/articles/s41467-025-60441-w).
15. **KRT18:** [Airway epithelial cell identity and molecular characterization](https://www.nature.com/articles/s41467-025-60441-w).
16. **KRT19:** [Airway epithelial research](https://pmc.ncbi.nlm.nih.gov/articles/PMC12336829/).
17. **SCEL:** [Sciellin and asthma-associated transcriptomic findings](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798785/).
Not all publications directly evaluate the individual gene in asthma or measure epithelial barrier permeability. The strength of the evidence supporting each gene should therefore be considered when interpreting the targeted analysis.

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

### Gene-set resources
- [Molecular Signatures Database (MSigDB)](https://www.gsea-msigdb.org/gsea/msigdb/)
- [Gene Ontology](https://geneontology.org/)
- [Reactome Pathway Database](https://reactome.org/)
- [fgsea Bioconductor package](https://bioconductor.org/packages/fgsea/)