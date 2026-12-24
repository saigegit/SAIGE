#!/usr/bin/env Rscript
# Set-based tests (--groupFile) are not supported for survival traits: step 2 must stop with a clear message
# before it creates or overwrites an output file. Single-variant survival tests must still run.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))

# simulated survival phenotype for the bundled samples
d <- read.table(pheno_file, header = TRUE, stringsAsFactors = FALSE)
set.seed(20261223); tm <- rexp(nrow(d), 0.02 * exp(0.3 * d$x1))
pheno <- file.path(tmpdir, "pheno_surv.txt")
write.table(data.frame(IID = d$IID, x1 = d$x1, x2 = d$x2, y_survival = as.integer(tm <= 10), time = pmin(tm, 10)),
            pheno, sep = "\t", quote = FALSE, row.names = FALSE)
p <- file.path(tmpdir, "surv")
sh(sprintf(paste("Rscript '%s/extdata/step1_fitNULLGLMM.R' --plinkFile='%s' --phenoFile='%s' --phenoCol=y_survival",
  "--eventTimeCol=time --eventTimeBinSize=0.5 --covarColList=x1,x2 --qCovarColList=x2 --sampleIDColinphenoFile=IID",
  "--traitType=survival --outputPrefix='%s' --nThreads=1 --LOCO=FALSE --isCateVarianceRatio=FALSE",
  "--IsOverwriteVarianceRatioFile=TRUE > '%s.log' 2>&1"), repo, plink_prefix, pheno, p, p))

msg <- "Set-based tests (--groupFile) are not supported for survival traits. Please use single-variant tests."
for (rc in 0:1) {
  dir <- file.path(tmpdir, paste0("set", rc)); dir.create(dir); o <- file.path(dir, "out.txt"); log <- paste0(dir, ".log")
  writeLines("existing results", o)
  status <- system(sprintf(paste("Rscript '%s/extdata/step2_SPAtests.R' --vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT",
    "--chrom=1 --minMAF=0 --minMAC=0.5 --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt' --LOCO=FALSE",
    "--groupFile='%s/group_new_chrposa1a2.txt' --annotation_in_groupTest='lof,missense;lof' --maxMAF_in_groupTest=0.01",
    "--r.corr=%d --SAIGEOutputFile='%s' > '%s' 2>&1"), repo, vcf_file, vcf_file, p, p, inp, rc, o, log))
  tag <- sprintf("--groupFile, --r.corr=%d:", rc)
  expect(paste(tag, "non-zero exit status"), status != 0, paste("status", status))
  # R may wrap the error message over two lines
  expect(paste(tag, "clear message"), grepl(msg, gsub("\\s+", " ", paste(readLines(log), collapse = " ")), fixed = TRUE))
  expect(paste(tag, "existing output untouched, no other output file"),
         identical(readLines(o), "existing results") && identical(list.files(dir), "out.txt"), paste(list.files(dir), collapse = ", "))
}

r <- step2(p, file.path(tmpdir, "single.txt"))
expect("single-variant survival test runs", nrow(r) > 0 && all(is.finite(r$p.value)), paste(nrow(r), "variants"))
finish()
