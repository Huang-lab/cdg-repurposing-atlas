# One GLM101 contrast with limma (PROTOCOL_PASS3.md section 6; addendum A for the unpaired treatment-split contrast).
# Usage: Rscript code/contrast.R <prepared.csv.gz> <design.csv> <out.csv.gz>
# design.csv: channel, treatment (treated/untreated), line ("" for the unpaired design).
# Gate functions (GATE_Q, LFC1, LFC2, tier_reached, classify) are sourced unchanged from proteomics/code/gate_lib.R.
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(limma))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
G <- normalizePath(file.path(dirname(script), ".."))
source(file.path(G, "..", "proteomics", "code", "gate_lib.R"))
prep <- read.csv(gzfile(args[1]), check.names = FALSE, stringsAsFactors = FALSE)
des <- read.csv(args[2], colClasses = "character")
L <- log2(as.matrix(prep[, des$channel]))
ok <- rowSums(!is.finite(L)) == 0
L <- L[ok, , drop = FALSE]; feat <- prep[ok, c("accession", "symbol", "n_peptides", "n_psms")]
L <- sweep(L, 2, apply(L, 2, median) - median(apply(L, 2, median)))
trt <- factor(des$treatment, levels = c("untreated", "treated"))
paired <- any(des$line != "")
if (paired) {
  line <- factor(des$line)
  design <- model.matrix(~ 0 + line + trt)
  coef <- "trttreated"
} else {
  # equivalent to 0 + treatment with the treated-minus-untreated contrast; residual df = channels - 2
  design <- model.matrix(~ trt); coef <- "trttreated"
}
fit <- lmFit(L, design)
fit$Amean <- log2(pmax(feat$n_psms, 1))
eb <- tryCatch(eBayes(fit, trend = TRUE), error = function(e) eBayes(fit, trend = FALSE))
tt <- topTable(eb, coef = coef, number = Inf, sort.by = "none", adjust.method = "BH")
tt <- cbind(feat, tt[, c("logFC", "t", "P.Value", "adj.P.Val")])
tt$signature_tier1 <- classify(tt, LFC1); tt$signature_tier2 <- classify(tt, LFC2)
tr <- tier_reached(tt)
gz <- gzfile(args[3], "w"); write.csv(tt, gz, row.names = FALSE); close(gz)
cat(sprintf("SUMMARY\tunits=%d\tproteins=%d\tresidual_df=%d\tq005=%d\tt1_up=%d\tt1_down=%d\tt2_up=%d\tt2_down=%d\ttier=%d\tmin_q=%.4g\n",
            ncol(L), nrow(tt), as.integer(median(fit$df.residual)), sum(tt$adj.P.Val < GATE_Q), tr$c1["up"], tr$c1["down"], tr$c2["up"], tr$c2["down"], tr$tier, min(tt$adj.P.Val)))
