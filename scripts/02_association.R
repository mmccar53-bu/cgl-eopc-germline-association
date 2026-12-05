# 1. Load the samples and variants that passed QC
source("scripts/helpers.R")
v <- fread("work/variants_qc.tsv")
ph <- read_phenotypes("work/phenotypes_qc.tsv")
G <- read_genotypes()$G[v$variant_id, ph$sample_id]
ph[, smoking := factor(smoking_history)]

test_variants <- function(ids, rows, covariates)
  rbindlist(lapply(ids, function(id) c(list(variant_id = id), firth(G[id, rows], ph[rows], covariates))))

# 2. Test each variant, adjusting for sex and ancestry (PC1-5); age is left out because it helps define case status
everyone <- seq_len(nrow(ph))
res <- merge(v[, .(variant_id, chrom, pos, ref, alt)],
             test_variants(v$variant_id, everyone, main_covariates), by = "variant_id", sort = FALSE)
res[, alt_freq_cases := rowMeans(G[variant_id, ph$pancreas_cancer == 1], na.rm = TRUE) / 2]
res[, alt_freq_controls := rowMeans(G[variant_id, ph$pancreas_cancer == 0], na.rm = TRUE) / 2]
# 3. Correct for testing many variants, then rank from strongest to weakest evidence
res <- res[!is.na(p)]
res[, p_bonferroni := p.adjust(p, "bonferroni")]
res[, q_fdr := p.adjust(p, "BH")]
setorder(res, p)
save_table(res, "work/all_variants.tsv")

# 4. Check whether the top 100 effects hold after also adding age, smoking and BMI
top <- head(res, 100)
adjusted <- test_variants(top$variant_id, everyone, c(main_covariates, "age", "smoking", "bmi"))
top[, `:=`(or_adjusted = adjusted$odds_ratio, p_adjusted = adjusted$p)]
top <- cbind(rank = seq_len(nrow(top)), top[, !c("variant_id", "n")])
save_table(top, "results/top100_variants.tsv")

lambda <- median(qchisq(res$p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
cat("Variants tested:", nrow(res), "\nBonferroni-significant:", sum(res$p_bonferroni < 0.05),
    "\nGenomic inflation (lambda):", round(lambda, 3), "\n")
