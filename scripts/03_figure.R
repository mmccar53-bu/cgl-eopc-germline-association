# 1. Load the results for every tested variant
source("scripts/helpers.R")
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
res <- fread("work/all_variants.tsv")
setorder(res, p)
threshold <- 0.05 / nrow(res)
# 2. Highlight variants that pass Bonferroni, the stricter multiple-testing correction
res[, significant := p < threshold]
res[, label := paste0(format(pos, big.mark = ",", trim = TRUE), " ",
                      ifelse(nchar(ref) > 6, paste0(substr(ref, 1, 6), "..."), ref), ">", alt)]
colours <- scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = "#c0392b"), guide = "none")

# 3. Combine position (where), QQ (overall inflation) and odds ratios (effect size and uncertainty)
manhattan <- ggplot(res, aes(pos / 1e6, -log10(p), colour = significant)) +
  geom_point(size = 1.2) + colours +
  geom_hline(yintercept = -log10(threshold), linetype = "dashed") +
  geom_text(data = res[significant == TRUE], aes(label = label),
            colour = "black", size = 3, vjust = -0.8) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
  labs(title = "A. Chromosome 18 candidate variants", x = "Position (Mb, GRCh38)", y = "-log10(p)")

expected <- data.table(x = -log10(ppoints(nrow(res))), y = -log10(res$p))
qq <- ggplot(expected, aes(x, y)) + geom_abline(linetype = "dashed") + geom_point(size = 1.2) +
  labs(title = "B. Observed vs expected p-values", x = "Expected -log10(p)", y = "Observed -log10(p)")

top <- head(res, 10)
top[, label := factor(label, levels = rev(label))]
forest <- ggplot(top, aes(odds_ratio, label, colour = significant)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_segment(aes(x = ci_low, xend = ci_high, yend = label)) + geom_point(size = 2) +
  colours + scale_x_log10() +
  labs(title = "C. Top 10 variants", x = "Odds ratio (95% CI, log scale)", y = NULL)

figure <- manhattan / (qq | forest) +
  plot_annotation(title = "Candidate germline associations with early-onset pancreatic cancer",
    caption = paste0("A: Firth regression adjusted for sex and PC1-5; dashed line = Bonferroni threshold; red = passes it.\n",
                     "B: observed vs expected p-values. C: odds ratio per ALT allele with 95% CI for the top 10 variants.")) &
  theme_bw(base_size = 11)
ggsave("results/figure.png", figure, width = 12, height = 9, dpi = 300)
