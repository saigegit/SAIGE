#!/usr/bin/env Rscript
# Step 2 with --nThreads > 1 writes the same output as one thread (up to 1.5.5, rows were lost and the exit code was 0).
#   (a) PLINK input, 1,000 IDs, 3 threads; (b) short lists: a thread count that does not divide the list, more threads than
#   IDs, no newline at the end, a repeated ID, a part without any known variant, files left by an earlier run; (c) BGEN input;
#   (d) a failing or killed worker gives its message, a non-zero exit code and no output file, and the run can be restarted; (e) without
#   --idstoIncludeFile, or with --groupFile, one thread is used; (f) a second SPAGMMATtest() call in the same R session, and a run that was
#   killed after a chunk and restarted with --is_overwrite_output=FALSE, give the complete output; (g) a restart does not mix parts made with
#   different options and does not change a complete output; (h) a wrong --nThreads stops; (i) binary trait.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
p <- file.path(tmpdir, "q"); step1("quantitative", p)
bim <- read.table(paste0(plink_prefix, ".bim"), stringsAsFactors = FALSE)
plink <- sprintf("--bedFile='%s.bed' --bimFile='%s.bim' --famFile='%s.fam' --AlleleOrder=alt-first", plink_prefix, plink_prefix, plink_prefix)
bg <- file.path(inp, "genotype_100markers_2chr.bgen")
bgen <- sprintf("--bgenFile='%s' --bgenFileIndex='%s.bgi' --sampleFile='%s/samplefileforbgen_10000samples.txt' --AlleleOrder=ref-first", bg, bg, inp)
out <- file.path(tmpdir, "threads.txt"); ids_file <- file.path(tmpdir, "ids.txt")
run <- function(ids, k, input = plink, f = out, env = "") {   # exit code; `ids` is the text of the ID list, NULL for no list
  if (!is.null(ids)) cat(ids, file = ids_file)
  system(sprintf("%s Rscript '%s/extdata/step2_SPAtests.R' --GMMATmodelFile='%s.rda' --varianceRatioFile='%s.varianceRatio.txt' --SAIGEOutputFile='%s' --LOCO=FALSE --minMAF=0 --minMAC=0.5 %s %s --nThreads=%d > '%s.log' 2>&1",
                 env, repo, p, p, f, input, if (is.null(ids)) "" else sprintf("--idstoIncludeFile='%s'", ids_file), k, f))
}
lines <- function(f) if (file.exists(f)) suppressWarnings(readLines(f)) else character(0)
same <- function(name, ids, k, input = plink) {
  one <- file.path(tmpdir, "one.txt"); rc1 <- run(ids, 1, input, one); rc <- run(ids, k, input); a <- lines(one); b <- lines(out)
  expect(name, rc1 == 0 && rc == 0 && length(a) > 1 && identical(a, b), sprintf("exit codes %d and %d; lines %d and %d; same rows: %s", rc1, rc, length(a), length(b), identical(sort(a), sort(b))))
}
text <- function(x) paste0(x, "\n", collapse = "")
b1 <- bim$V2[bim$V1 == bim$V1[1]]                       # one chromosome

same("(a) PLINK, 1,000 IDs, 3 threads", text(bim$V2), 3)
writeLines("CHR\nold", paste0(out, "9")); writeLines(bim$V2[900], paste0(ids_file, "_9"))   # names used up to 1.5.5
same("(b) 11 IDs, 10 threads, old files in the folder", text(b1[1:11]), 10)
same("(b) 3 IDs, 5 threads, no newline at the end", sub("\n$", "", text(b1[1:3])), 5)
same("(b) repeated ID and a part without known variants", text(c(b1[1:4], b1[1], "no1", "no2", "no3")), 3)
dup <- bim; dup[2, ] <- dup[1, ]; write.table(dup, dupbim <- file.path(tmpdir, "dup.bim"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
same("(b) an ID that is twice in the PLINK file keeps both rows", text(b1[c(1, 3:5)]), 2, sub("--bimFile='[^']*'", sprintf("--bimFile='%s'", dupbim), plink))
same("(c) BGEN, 5 IDs, 2 threads", text(paste0("rs", c(12, 30, 64, 70, 80))), 2, bgen)
same("(c) BGEN, variants listed in two forms, in different parts", text(c("rs12", "rs30 ", "rs64", "1:12:A:C", "1:30:C:A")), 2, bgen)
rg <- file.path(tmpdir, "range.txt"); writeLines("1 1 50", rg); rg <- sprintf(" --rangestoIncludeFile='%s'", rg)
same("(c) range and ID list, PLINK", text(b1[1:6]), 2, paste0(plink, rg)); same("(c) range and ID list, BGEN", text(paste0("rs", c(12, 30, 64, 70))), 2, paste0(bgen, rg))
v <- read_vcf_dosage()[c(20, 30, 60), ]
same("(c) VCF, 3 IDs, 5 threads: a part with one ID is tested", text(paste(v[, 1], v$POS, v$REF, v$ALT, sep = ":")), 5, sprintf("--vcfFile='%s' --vcfFileIndex='%s.csi' --vcfField=GT --chrom=1", vcf_file, vcf_file))

writeLines("old", out); rc <- run(text(c(b1[1:4], paste(b1[5:8], "x"))), 2)
expect("(d) failing worker: exit code, message, no output", rc != 0 && any(grepl("part_2: .*should only include one column", lines(paste0(out, ".log")))) && !file.exists(out), paste("exit code", rc))
# R profile that kills the process before the .index file of the second part is written (KILL=part), or after that of chunk 5
prof <- file.path(tmpdir, "kill.R"); writeLines(c("setHook(packageEvent('SAIGE', 'onLoad'), function(...) suppressMessages(trace('writeOutputFileIndex',",
  "  tracer = quote(if (Sys.getenv('KILL') == 'part' && grepl('part_2', OutputFileIndex)) tools::pskill(Sys.getpid(), 9)),",
  "  exit = quote(if (Sys.getenv('KILL') == 'chunk' && indexChunk == 5) tools::pskill(Sys.getpid(), 9)), print = FALSE, where = asNamespace('SAIGE'))))"), prof)
rc <- run(text(b1[1:8]), 2, env = sprintf("KILL=part R_PROFILE_USER='%s'", prof))
expect("(d) killed worker: exit code, message, no output", rc != 0 && any(grepl("part_2: .*ended without a result", lines(paste0(out, ".log")))) && !file.exists(out), paste("exit code", rc))
rc <- run(NULL, 2, paste0(plink, sprintf(" --idstoIncludeFile='%s' --is_overwrite_output=FALSE", ids_file))); b <- lines(out); rc1 <- run(text(b1[1:8]), 1, f = one <- file.path(tmpdir, "one.txt"))
expect("(d) then restarted: only the unfinished part is run again", rc == 0 && identical(b, lines(one)) && any(grepl("; 1 of them are kept", lines(paste0(out, ".log")))), paste("exit code", rc))

again <- function(k, x = "") run(NULL, k, paste0(plink, sprintf(" --idstoIncludeFile='%s' --is_overwrite_output=FALSE %s", ids_file, x))); log_has <- function(x) any(grepl(x, lines(paste0(out, ".log"))))
rc <- again(2); expect("(g) complete run repeated: all parts kept, same output", rc == 0 && identical(lines(out), b) && log_has("; 2 of them are kept"), paste("exit code", rc))
rc <- again(2, "--minMAC=20"); expect("(g) complete output is not replaced by a run with another option", rc != 0 && identical(lines(out), b) && log_has("already exists"), paste("exit code", rc))
unlink(out); rc <- again(2, "--minMAC=20"); rc1 <- run(text(b1[1:8]), 1, paste(plink, "--minMAC=20"), one); b2 <- lines(out)
expect("(g) unfinished run with another option: no part is kept", rc == 0 && rc1 == 0 && identical(b2, lines(one)) && !identical(b2, b) && log_has("; 0 of them are kept"), sprintf("exit code %d; lines %d and %d", rc, length(b2), length(b)))
part2 <- paste0(out, ".part_2"); writeLines(sub("^CHR", "CHROM", lines(part2)), part2); unlink(out)
rc <- again(2, "--minMAC=20"); expect("(g) parts with different columns are not joined", rc != 0 && !file.exists(out) && log_has("different columns"), paste("exit code", rc))
run(NULL, 1, paste0(plink, sprintf(" --idstoIncludeFile='%s'", ids_file))); run(text(b1[1:8]), 2); rc <- again(1)   # leaves .index, joins the parts, continues with one thread
expect("(g) one-thread restart does not append to the joined file", rc != 0 && identical(lines(out), b), sprintf("exit code %d; lines %d and %d", rc, length(lines(out)), length(b)))
rc <- sapply(c(0L, -1L, NA), function(k) { rc <- run(NULL, k); rc != 0 && log_has("--nThreads must be a whole number") }); expect("(h) --nThreads of 0, -1 and NA stop with a message", all(rc))

same("(e) --condition with an ID list: one thread", text(b1[1:8]), 2, paste0(plink, " --condition=", b1[3]))
l <- lines(paste0(out, ".log")); expect("(e) --condition: conditional columns, note at the start and the end of the log", grepl("p.value_c", lines(out)[1]) && sum(grepl("run with one thread", l)) == 2 && any(grepl("run with one thread", tail(l, 3))))
one <- file.path(tmpdir, "all.txt"); run(NULL, 1, f = one); rc <- run(NULL, 2)
expect("(e) no ID list: complete output and a note", rc == 0 && length(lines(one)) > 900 && identical(lines(one), lines(out)) && any(grepl("run with one thread", lines(paste0(out, ".log")))), paste("exit code", rc))

g <- file.path(tmpdir, "set.grp"); writeLines(c(paste(c("SET1 var", b1[1:20]), collapse = " "), paste(c("SET1 anno", rep("lof", 20)), collapse = " ")), g)
same("(e) set-based test with an ID list: the set is not divided", text(b1[1:20]), 2, paste0(plink, sprintf(" --chrom=1 --groupFile='%s' --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.5", g)))

f <- file.path(tmpdir, "two.R"); two <- file.path(tmpdir, c("s1.txt", "s2.txt"))
writeLines(c("library(SAIGE)", sprintf("for (o in c('%s', '%s')) SPAGMMATtest(bedFile='%s.bed', bimFile='%s.bim', famFile='%s.fam', AlleleOrder='alt-first', min_MAF=0, min_MAC=0.5, LOCO=FALSE, GMMATmodelFile='%s.rda', varianceRatioFile='%s.varianceRatio.txt', SAIGEOutputFile=o, is_noadjCov=TRUE)",
  two[1], two[2], plink_prefix, plink_prefix, plink_prefix, p, p), "file.copy(o, paste0(o, '.copy'))"), f)
sh(sprintf("Rscript '%s' > '%s.log' 2>&1", f, f))
expect("(f) second call in one R session, read before R ends", identical(lines(two[1]), lines(one)) && identical(lines(paste0(two[2], ".copy")), lines(one)), paste("lines", length(lines(two[1])), "and", length(lines(paste0(two[2], ".copy")))))
unlink(paste0(out, c("", ".index"))); rc <- run(NULL, 1, env = sprintf("KILL=chunk R_PROFILE_USER='%s'", prof)); n <- length(lines(out)); rc2 <- run(NULL, 1, paste(plink, "--is_overwrite_output=FALSE"))
# a restarted run repeats the last finished chunk, so its rows are there twice
expect("(f) killed after chunk 5 and restarted, no row lost or cut off", rc != 0 && rc2 == 0 && identical(unique(lines(out)), lines(one)), sprintf("exit codes %d and %d; lines %d, then %d of %d", rc, rc2, n, length(lines(out)), length(lines(one))))
p <- file.path(tmpdir, "b"); step1("binary", p); same("(i) binary trait, 20 IDs, 3 threads", text(b1[1:20]), 3)
finish()
