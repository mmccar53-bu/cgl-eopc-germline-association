suppressPackageStartupMessages({library(data.table); library(logistf)})

# Code each genotype as the number of ALT alleles (0, 1, 2) for an additive model
read_genotypes <- function() {
  vcf <- "work/genotypes.vcf.gz"
  samples <- system2("bcftools", c("query", "-l", vcf), stdout = TRUE)
  d <- fread(cmd = paste("bcftools query -f '%ID\\t%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n'", vcf),
             header = FALSE, sep = "\t", colClasses = "character")
  variants <- d[, .(variant_id = V1, chrom = V2, pos = as.integer(V3), ref = V4, alt = V5)]
  gt <- gsub("|", "/", as.matrix(d[, -(1:5)]), fixed = TRUE)
  G <- matrix(c(0, 1, 1, 2)[match(gt, c("0/0", "0/1", "1/0", "1/1"))],
              nrow = nrow(d), dimnames = list(variants$variant_id, samples))
  list(variants = variants, G = G)
}

# The ID column arrives as "#sample_id", so rename it to match the VCF samples
read_phenotypes <- function(path) {
  ph <- fread(path, colClasses = list(character = 1))
  setnames(ph, 1, "sample_id")
  ph
}

# Firth regression is used because some alleles are rare, which biases ordinary logistic regression
firth <- function(genotype, data, covariates) {
  d <- as.data.frame(data)
  d$g <- genotype
  d <- d[complete.cases(d[, c("pancreas_cancer", "g", covariates)]), ]
  result <- list(n = nrow(d), odds_ratio = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p = NA_real_)
  if (length(unique(d$g)) < 2 || length(unique(d$pancreas_cancer)) < 2) return(result)
  covariates <- covariates[sapply(d[covariates], function(x) length(unique(x)) > 1)]
  m <- logistf(reformulate(c("g", covariates), "pancreas_cancer"), data = d, plconf = 2,
               control = logistf.control(maxit = 200), plcontrol = logistpl.control(maxit = 1000))
  p <- unname(m$prob[2])
  if (p < 1e-10) {
    ll <- unname(logistftest(m, test = 2)$loglik)
    p <- pchisq(2 * abs(diff(ll)), df = 1, lower.tail = FALSE)
  }
  list(n = nrow(d), odds_ratio = unname(exp(m$coefficients["g"])),
       ci_low = unname(exp(m$ci.lower[2])), ci_high = unname(exp(m$ci.upper[2])), p = p)
}

main_covariates <- c("sex", "PC1", "PC2", "PC3", "PC4", "PC5")
save_table <- function(x, path) fwrite(x, path, sep = "\t", na = "NA", quote = FALSE)
