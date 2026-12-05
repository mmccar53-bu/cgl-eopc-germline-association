# Germline variants and early-onset pancreatic cancer (chromosome 18)

## Run
    conda env create -f environment.yml
    conda activate eopc
    ./run_all.sh data/candidate_EOPC_variants.vcf.gz data/phenotypes.tsv.gz

## Deliverables
| Task | Code | Output |
|---|---|---|
| 1. QC and preprocessing | `scripts/01_quality_control.R` | `results/qc_summary.tsv` |
| 2. Association analysis | `scripts/02_association.R` | modeling choices below |
| 3. Top 100 variants | `scripts/02_association.R` | `results/top100_variants.tsv` |
| 4. Figure and abstract | `scripts/03_figure.R` | `results/figure.png`, `ABSTRACT.md` |

## 1. Data inspection and preprocessing
- VCF: 1,364 samples and 3,364 chromosome 18 variants (GRCh38), with no per-genotype
  depth or quality fields. No multiallelic records needed splitting.
- Phenotypes: 473 cases and 891 controls. Missing: age 28, smoking history 219, BMI 69.
- Ancestry differs between groups (AFR: 41% of cases, 22% of controls; EUR: 25% and 40%).
- Sample IDs were matched between the two files and each variant was given a readable ID.

## 2. Sample quality control
These checks ask whether each participant's data are usable and fit the study question.

| Check | Rule | Reason | Result |
|---|---|---|---|
| Sample call rate | at least 95% | identify poorly genotyped samples | 0 removed |
| Early-onset eligibility | no case with a recorded age of 50 or older | match the definition of early onset | 0 removed |
| Possible duplicates | flag pairs above 98% concordance at common variants | each sample should be a different person | 0 pairs flagged |

All 1,364 samples were kept.

## 3. Variant filtering
These filters decide which variants are measured well enough and common enough to test.
They are applied in order.

| Filter | Reason | Removed | Remaining |
|---|---|---|---|
| Input | | | 3,364 |
| Variant call rate of at least 95% | remove poorly measured positions | 186 | 3,178 |
| Minor allele count of at least 20 | require enough copies to test a variant individually | 1,244 | 1,934 |

## 4. Modeling choices
- Additive Firth logistic regression, which handles sparse alleles better than ordinary logistic regression.
- Main model covariates: sex and PC1-5, to account for ancestry.
- Age is excluded from the main model because case status is partly defined by age.
- As a sensitivity check, age, smoking and BMI are added for the top 100 variants
  (`or_adjusted`, `p_adjusted`). This uses only samples with complete data.
- Multiple testing: Bonferroni correction, with false discovery rate also reported.
