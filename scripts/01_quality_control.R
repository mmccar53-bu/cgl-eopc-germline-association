# 1. Prepare the VCF (one ALT allele per row, readable IDs) and load both input files
source("scripts/helpers.R")
args <- commandArgs(trailingOnly = TRUE)

status <- system(paste("bcftools norm -m -any", shQuote(args[1]), "-Ou |",
  "bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Oz -o work/genotypes.vcf.gz"))
stopifnot(status == 0)
x <- read_genotypes()
G <- x$G
ph <- read_phenotypes(args[2])

# 2. Sample QC: match IDs, drop poorly genotyped samples or cases aged 50+, and screen for duplicates
stopifnot(!anyDuplicated(ph$sample_id))
ids <- intersect(colnames(G), ph$sample_id)
G <- G[, ids]
ph <- ph[match(ids, sample_id)]

low_call <- colMeans(!is.na(G)) < 0.95
too_old <- ph$pancreas_cancer == 1 & !is.na(ph$age) & ph$age >= 50
keep <- !low_call & !too_old

freq <- rowMeans(G, na.rm = TRUE) / 2
common <- G[freq > 0.05 & freq < 0.95, ]
matches <- Reduce(`+`, lapply(0:2, function(k) {
  x <- (common == k) * 1; x[is.na(x)] <- 0; crossprod(x)
}))
compared <- crossprod((!is.na(common)) * 1)
duplicate_pairs <- sum(matches / compared > 0.98 & upper.tri(matches), na.rm = TRUE)

G <- G[, keep]
ph <- ph[keep]
save_table(ph, "work/phenotypes_qc.tsv")

v <- x$variants
case <- ph$pancreas_cancer == 1
alt_count <- rowSums(G, na.rm = TRUE)
called <- rowSums(!is.na(G))
v[, call_rate := called / ncol(G)]
v[, minor_allele_count := pmin(alt_count, 2 * called - alt_count)]

# 3. Variant QC: require enough measured samples, then enough copies of the rarer allele
step1 <- v$call_rate >= 0.95
step2 <- step1 & v$minor_allele_count >= 20
save_table(v[step2], "work/variants_qc.tsv")

# 4. Record what was kept and removed so every filter can be reported
summary <- data.table(
  step = c("samples in both files", "samples removed: low call rate", "samples removed: case aged 50 or older",
           "possible duplicate pairs", "cases kept", "controls kept",
           "samples missing age", "samples missing smoking history", "samples missing BMI",
           "input variants", "variants after call rate filter", "variants after minor allele count filter"),
  count = c(length(ids), sum(low_call), sum(too_old), duplicate_pairs, sum(case), sum(!case),
            sum(is.na(ph$age)), sum(is.na(ph$smoking_history)), sum(is.na(ph$bmi)),
            nrow(v), sum(step1), sum(step2)))
save_table(summary, "results/qc_summary.tsv")
print(summary)
