suppressPackageStartupMessages(library(limma))
C <- Sys.getenv("CDG_CACHE", unset="/workspace/cdg_cache")
R <- Sys.getenv("CDG_OMICS_OUTPUT", unset="/mnt/results/omics")
dir.create(R,showWarnings=FALSE)
summary_rows <- list()
for (g in c("GSE145082","GSE8440")) {
  e <- as.matrix(read.csv(file.path(C,paste0(g,"_gene_log2.csv")),row.names=1,check.names=FALSE))
  m <- read.csv(file.path(C,paste0(g,"_donors.csv")),stringsAsFactors=FALSE)
  stopifnot(identical(colnames(e),m$unit))
  eligible <- if(g=="GSE145082") c("PMM2") else c("ALG6","DPM1")
  keep <- m$group %in% c("control",eligible)
  e <- e[,keep];m <- m[keep,]
  m$group <- factor(m$group,levels=c("control",eligible))
  design <- model.matrix(~0+group,data=m)
  colnames(design) <- levels(m$group)
  fit <- lmFit(e,design)
  for (gene in eligible) {
    ct <- makeContrasts(contrasts=paste0(gene,"-control"),levels=design)
    f <- eBayes(contrasts.fit(fit,ct),trend=TRUE)
    d <- topTable(f,number=Inf,sort.by="P",adjust.method="BH")
    d$gene <- rownames(d)
    d$signature <- ifelse(d$adj.P.Val<0.05 & d$logFC>=1,"up",
                          ifelse(d$adj.P.Val<0.05 & d$logFC<=-1,"down","not_selected"))
    d$contrast <- paste0(gene,"-control")
    d$study <- g
    write.csv(d,file.path(R,paste0(g,"_",gene,"_limma.csv")),row.names=FALSE)
    summary_rows[[length(summary_rows)+1]] <- data.frame(study=g,subtype=gene,
      case_donors=sum(m$group==gene),control_donors=sum(m$group=="control"),
      genes_tested=nrow(d),BH_q_lt_005=sum(d$adj.P.Val<.05),
      up=sum(d$signature=="up"),down=sum(d$signature=="down"),
      reversal_eligible=sum(d$signature=="up")>=10 & sum(d$signature=="down")>=10,
      normalization="No additional normalization; documented input scale transformed once",
      model="limma empirical Bayes, mean-variance trend; group-only design")
  }
  p <- prcomp(t(e),center=TRUE,scale.=FALSE)
  pc <- data.frame(unit=rownames(p$x),group=m$group,p$x[,1:3])
  write.csv(pc,file.path(R,paste0(g,"_PCA.csv")),row.names=FALSE)
}
z <- do.call(rbind,summary_rows)
write.csv(z,file.path(R,"expression_signature_gates.csv"),row.names=FALSE)
print(z)
writeLines(capture.output(sessionInfo()),file.path(R,"R_sessionInfo.txt"))
