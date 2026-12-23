#!/usr/bin/env Rscript
# BGEN input with --idstoIncludeFile and --chrom (#216).
# The query for one chunk had no LIMIT/OFFSET, so a list longer than --markers_per_chunk was tested once per chunk, and
# its OR conditions were not in parentheses, so IDs matching by rsID or swapped alleles bypassed the chromosome filter.
#   (a) bundled two-chromosome BGEN, rsIDs of both chromosomes, --chrom=1: only chromosome 1 is tested;
#   (b) simulated BGEN (2,500 variants on chromosome 1, 100 on chromosome 2), list of 2,200 variants of chromosome 1 in the
#       three accepted ID forms plus rsIDs of chromosome 2, --markers_per_chunk=1000 (the minimum), so three chunks:
#       every selected variant once, with the same results as a run without the list; also without --chrom;
#   (c) the run of (b), and one without a list, restarted after chunk 2 (--is_overwrite_output=FALSE) test all remaining
#       variants; the number of chunks with --chrom is that of the chromosome;
#   (d) the query function itself on a small SQLite table, with chunks of 2 variants, and with a quote in an ID;
#   (e) step 2 stops with a clear message if no selected variant is on --chrom (for example "01" when the file has "1").
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
suppressMessages(library(RSQLite))
p <- file.path(tmpdir, "q"); step1("quantitative", p)
ids <- as.character(load_null(p)$sampleID)
bgen_args <- function(bgen, sample = "", list = "", chrom = "1", extra = "")
  sprintf("--bgenFile='%s' --bgenFileIndex='%s.bgi' --AlleleOrder=ref-first --minMAF=0 --minMAC=0.5 --is_noadjCov=FALSE %s %s %s %s", bgen, bgen,
          if (nzchar(sample)) sprintf("--sampleFile='%s'", sample) else "", if (nzchar(list)) sprintf("--idstoIncludeFile='%s'", list) else "",
          if (nzchar(chrom)) paste0("--chrom=", chrom) else "", extra)

# (a) bundled BGEN: rs1-rs90 on chromosome 1, rs91-rs100 on chromosome 2
bg2 <- file.path(inp, "genotype_100markers_2chr.bgen"); l2 <- file.path(tmpdir, "rsids.txt"); writeLines(c("rs12", "rs30", "rs64", "rs92", "rs97"), l2)
samp <- file.path(inp, "samplefileforbgen_10000samples.txt")
ra <- step2_args(p, file.path(tmpdir, "chr.txt"), bgen_args(bg2, samp, l2))
expect("(a) --chrom=1 with rsIDs tests only chromosome 1", all(ra$CHR == 1), paste("tested:", paste0(ra$MarkerID, " (chr", ra$CHR, ")", collapse = ", ")))
expect("(a) the listed variants of chromosome 1 are tested", identical(ra$MarkerID[ra$CHR == 1], c("rs12", "rs30", "rs64")))

# (b) simulated BGEN v1.2 (8 bits, zlib) with a bgenix index
write_bgen <- function(f, G, v, sample_ids) {
  n <- nrow(G); u4 <- function(x) writeBin(as.integer(x), raw(), size = 4, endian = "little"); u2 <- function(x) writeBin(as.integer(x), raw(), size = 2, endian = "little")
  s2 <- function(x) c(u2(nchar(x)), charToRaw(x)); s4 <- function(x) c(u4(nchar(x)), charToRaw(x))
  sb <- unlist(lapply(sample_ids, s2)); sb <- c(u4(length(sb) + 8), u4(n), sb)
  con <- file(f, "wb"); on.exit(close(con))
  writeBin(c(u4(20 + length(sb)), u4(20), u4(ncol(G)), u4(n), charToRaw("bgen"), as.raw(c(9, 0, 0, 128)), sb), con)   # zlib, layout 2, sample IDs
  at <- 4 + 20 + length(sb); start <- size <- numeric(ncol(G))
  for (j in seq_len(ncol(G))) {
    prob <- as.raw(rbind(255 * (G[, j] == 0), 255 * (G[, j] == 1)))              # P(allele1 homozygote), P(heterozygote); G counts allele2
    d <- c(u4(n), u2(2), as.raw(c(2, 2)), rep(as.raw(2), n), as.raw(c(0, 8)), prob); z <- memCompress(d, "gzip")
    b <- c(s2(v$rsid[j]), s2(v$rsid[j]), s2(v$chr[j]), u4(v$pos[j]), u2(2), s4(v$a1[j]), s4(v$a2[j]), u4(length(z) + 4), u4(length(d)), z)
    writeBin(b, con); start[j] <- at; size[j] <- length(b); at <- at + length(b)
  }
  db <- dbConnect(SQLite(), paste0(f, ".bgi")); on.exit(dbDisconnect(db), add = TRUE); make_index(db, v, start, size)
}
make_index <- function(db, v, start, size) {
  dbExecute(db, paste("CREATE TABLE Variant (chromosome TEXT NOT NULL, position INT NOT NULL, rsid TEXT NOT NULL, number_of_alleles INT NOT NULL,",
    "allele1 TEXT NOT NULL, allele2 TEXT NULL, file_start_position INT NOT NULL, size_in_bytes INT NOT NULL,",
    "PRIMARY KEY (chromosome, position, rsid, allele1, allele2, file_start_position)) WITHOUT ROWID"))
  dbAppendTable(db, "Variant", data.frame(chromosome = v$chr, position = v$pos, rsid = v$rsid, number_of_alleles = 2L, allele1 = v$a1, allele2 = v$a2,
                                          file_start_position = start, size_in_bytes = size))
}
set.seed(20261222); M1 <- 2500; M2 <- 100; M <- M1 + M2
v <- data.frame(chr = rep(c("1", "2"), c(M1, M2)), pos = c(10 * seq_len(M1), 10 * seq_len(M2)), rsid = paste0("sim", seq_len(M)), a1 = "A", a2 = "C", stringsAsFactors = FALSE)
G <- sapply(runif(M, 0.05, 0.5), function(f) rbinom(length(ids), 2, f)); bg <- file.path(tmpdir, "sim.bgen"); write_bgen(bg, G, v, ids)
sel <- sort(sample(M1, 2200)); form <- rep_len(1:3, length(sel))
l <- file.path(tmpdir, "ids.txt")
writeLines(c(ifelse(form == 1, v$rsid[sel], ifelse(form == 2, paste(v$chr, v$pos, v$a1, v$a2, sep = ":")[sel], paste(v$chr, v$pos, v$a2, v$a1, sep = ":")[sel])),
             v$rsid[M1 + 1:50]), l)
full <- step2_args(p, file.path(tmpdir, "full.txt"), bgen_args(bg))
expect("(b) simulated BGEN is read correctly (allele counts)", nrow(full) == M1 && max(abs(full$AC_Allele2 - colSums(G)[match(full$MarkerID, v$rsid)])) < 0.01)
o <- file.path(tmpdir, "list.txt"); rl <- step2_args(p, o, bgen_args(bg, list = l, extra = "--markers_per_chunk=1000"))
expect("(b) no variant is tested twice", !anyDuplicated(rl$MarkerID), sprintf("%d rows, %d different variants", nrow(rl), length(unique(rl$MarkerID))))
expect("(b) exactly the selected variants of chromosome 1 are tested", setequal(rl$MarkerID, v$rsid[sel]) && all(rl$CHR == 1),
       sprintf("%d selected, %d rows on chromosome 2", length(sel), sum(rl$CHR == 2)))
expect("(b) same rows, in the same order, as the run without the list", identical(unname(as.list(rl)), unname(as.list(full[full$MarkerID %in% v$rsid[sel], ]))))
rn <- step2_args(p, file.path(tmpdir, "nochrom.txt"), bgen_args(bg, list = l, chrom = "", extra = "--markers_per_chunk=1000"))
expect("(b) without --chrom, the listed variants of both chromosomes are tested once", !anyDuplicated(rn$MarkerID) && setequal(rn$MarkerID, v$rsid[c(sel, M1 + 1:50)]))

# (c) restart after chunk 2 of 3: keep the output of the first 2,000 variants and the index file up to chunk 2.
# A restarted run repeats the last finished chunk (as for PLINK input), so chunk 2 is there twice; no variant may be lost.
interrupt <- function(o) { idx <- readLines(paste0(o, ".index")); writeLines(idx[seq_len(grep("chunk 2", idx))], paste0(o, ".index"))
  x <- readLines(o); writeLines(head(x, 2001), o) }
interrupt(o)
rr <- step2_args(p, o, bgen_args(bg, list = l, extra = "--markers_per_chunk=1000 --is_overwrite_output=FALSE"))
expect("(c) a restarted run loses no variant", setequal(rr$MarkerID, v$rsid[sel]), sprintf("%d of %d variants in the output", length(unique(rr$MarkerID)), length(sel)))
o2 <- file.path(tmpdir, "nolist.txt"); invisible(step2_args(p, o2, bgen_args(bg, extra = "--markers_per_chunk=1000"))); interrupt(o2)
rr2 <- step2_args(p, o2, bgen_args(bg, extra = "--markers_per_chunk=1000 --is_overwrite_output=FALSE"))
expect("(c) the same without an ID list", setequal(rr2$MarkerID, v$rsid[1:M1]), sprintf("%d of %d variants in the output", length(unique(rr2$MarkerID)), M1))
r2 <- step2_args(p, file.path(tmpdir, "chr2.txt"), bgen_args(bg, chrom = "2", extra = "--markers_per_chunk=1000"))
expect("(c) --chrom=2 without a list: 100 variants, one chunk", identical(r2$MarkerID, v$rsid[M1 + 1:M2]) &&
       any(grepl("Number of chunks for all markers:\t 1 ", readLines(file.path(tmpdir, "chr2.txt.log")))))

# (d) the query function
q <- tryCatch(getFromNamespace("bgenIDQuery", "SAIGE"), error = function(e) NULL)
expect("(d) bgenIDQuery() exists", !is.null(q))
if (!is.null(q)) {
  db <- dbConnect(SQLite(), ":memory:")
  t <- data.frame(chr = c("1", "1", "1", "1", "1", "2", "2"), pos = c(10, 20, 30, 40, 50, 10, 20), rsid = paste0("rs", 1:7), a1 = "A", a2 = "C", stringsAsFactors = FALSE)
  make_index(db, t, 100 * (1:7), rep(100, 7))
  want <- c("rs1", "1:20:A:C", "1:30:C:A", "rs3", "rs5", "rs6", "2:20:C:A")        # rs3 listed twice, rs4 not listed
  chunks <- function(byChrom, params) unlist(lapply(c(0, 2, 4, 6), function(off) dbGetQuery(db, q(want, byChrom, limit = 2, offset = off), params = params)$rsid))
  expect("(d) count with the chromosome filter", dbGetQuery(db, q(want, TRUE), params = list("1"))$total_variants == 4)
  expect("(d) chunks with the chromosome filter", identical(chunks(TRUE, list("1")), c("rs1", "rs2", "rs3", "rs5")))
  expect("(d) count without the filter", dbGetQuery(db, q(want, FALSE))$total_variants == 6)
  expect("(d) chunks without the filter", identical(chunks(FALSE, NULL), c("rs1", "rs2", "rs3", "rs5", "rs6", "rs7")))
  dbExecute(db, "UPDATE Variant SET rsid = 'rs''4' WHERE rsid = 'rs4'")
  expect("(d) an ID with a quote", identical(tryCatch(dbGetQuery(db, q(c("rs1", "rs'4"), FALSE, limit = 5))$rsid, error = conditionMessage), c("rs1", "rs'4")))
  dbDisconnect(db)
}

# (e) nothing to test
stops <- function(name, args, msg) {
  o <- file.path(tmpdir, "stop.txt"); r <- tryCatch(step2_args(p, o, args), error = function(e) NULL)
  got <- grep("^ *(Error.*: *)?No .*markers are found", readLines(paste0(o, ".log")), value = TRUE)
  expect(name, is.null(r) && any(grepl(msg, got, fixed = TRUE)), if (is.null(r)) paste(trimws(got), collapse = " ") else sprintf("no error, %d rows", nrow(r)))
}
m01 <- "are found on chrom '01' in the BGEN file. --chrom must match the chromosome name in the file exactly"
stops("(e) --chrom=01 with an ID list", bgen_args(bg, list = l, chrom = "01"), paste("No selected markers", m01))
stops("(e) --chrom=01 without a list", bgen_args(bg, chrom = "01"), paste("No markers", m01))
l0 <- file.path(tmpdir, "absent.txt"); writeLines("absent", l0)
stops("(e) no listed ID in the file, without --chrom", bgen_args(bg, list = l0, chrom = ""), "No selected markers are found in the BGEN file")
finish()
