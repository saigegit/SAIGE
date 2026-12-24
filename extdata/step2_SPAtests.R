#!/usr/bin/env -S pixi run --manifest-path /app/pixi.toml Rscript

#options(stringsAsFactors=F, scipen = 999)
options(stringsAsFactors=F)
library(SAIGE)
BLASctl_installed <- require(RhpcBLASctl)
library(optparse)
library(data.table)
library(methods)
library(parallel)
print(sessionInfo())

option_list <- list(
  make_option("--vcfFile", type="character",default="",
    help="Path to vcf file."),
  make_option("--vcfFileIndex", type="character",default="",
    help="Path to vcf index file. Indexed by tabix. Path to index for vcf file by tabix, .csi file by tabix -p vcf csi file.vcf.gz"),
  make_option("--vcfField", type="character",default="DS",
    help="DS or GT, [default=DS]"),
  make_option("--vcfFilters", type="character",default="",
    help="Comma-separated list of filters to be applied to the vcf file. e.g. 'DS<10' or 'DS>10,GQ>=30,DS<15'. (default = empty string)"),
  make_option("--savFile", type="character",default="",
    help="Path to the sav file."),
  make_option("--savFileIndex", type="character",default="",
    help="Path to the .s1r file (index of the sav file)."),
  make_option("--bgenFile", type="character",default="",
    help="Path to bgen file. Path to bgen file. Currently version 1.2 with 8 bit compression is supported"),
  make_option("--bgenFileIndex", type="character",default="",
    help="Path to the .bgi file (index of the bgen file)"),
  make_option("--sampleFile", type="character",default="",
    help="Path to the file that contains one column for IDs of samples in the dosage file. For version >= 0.38, this file is only needed for bgen files. "),
  make_option("--bedFile", type="character",default="",
    help="Path to bed file (PLINK)"),
  make_option("--bimFile", type="character",default="",
    help="Path to bim file (PLINK)"),
  make_option("--famFile", type="character",default="",
    help="Path to fam file (PLINK)"),
  make_option("--pgenPrefix", type="character",default="",
    help="Path to the pgen file minus its file extension."),
  make_option("--AlleleOrder", type="character",default="alt-first",
    help="alt-first or ref-first for bgen or PLINK files"),
  make_option("--idstoIncludeFile", type="character",default="",
    help="Path to a file containing variant ids to be included from the dosage file. The file does not have a header and each line is for a marker ID. Format of the marker ids: for PLINK input (--bedFile), the ID in the second column of the bim file; for BGEN input, chr:pos:ref:alt or rsID; for VCF/BCF/SAV input, chr:pos:ref:alt. Not supported for --pgenPrefix. For VCF/BCF/SAV input, the list must be sorted by position as in the genotype file (otherwise variants can be left out without a message) and should only contain variants on the chromosome given by --chrom (known issue: variants on other chromosomes can be tested as well)."),
  make_option("--rangestoIncludeFile", type="character",default="",
    help="Path to a file containing genome regions to be included from the dosage file. The file contains three columns for chromosome, start, and end respectively with no header. Note for vcf and sav files, only the first line in the file will be used."),
  make_option("--chrom", type="character",default="",
    help="If LOCO is specified, chrom is required. chrom is also required for VCF/BCF/SAV input. Note: the string needs to exactly match the chromosome string in the vcf/sav file. For example, 1 does not match chr1."),
  make_option("--is_imputed_data", type="logical",default=FALSE,
    help="Whether the dosages/genotypes imputed are imputed. If TRUE, the program will output the imputed info score [default=FALSE]."),
  make_option("--minMAF", type="numeric", default=0,
    help="Minimum minor allele frequency for markers to be tested. The higher threshold between minMAC and minMAF will be used [default=0]."),
  make_option("--minMAC", type="numeric", default=0.5,
    help="Minimum minor allele count for markers to be tested. The higher threshold between minMAC and minMAF will be used [default=0.5]."),
 make_option("--minGroupMAC_in_BurdenTest", type="numeric", default=5,
    help="Only applied when only Burden tests are performed (r.corr=1). Minimum minor allele count in the Burden test for the psueodo marker. [default=5]."),
  make_option("--minInfo", type="numeric", default=0,
    help="Minimum Info for markers to be tested if is_imputed_data=TRUE [default=0]"),
  make_option("--maxMissing", type="numeric", default=0.15,
    help="Maximum missing rate for markers to be tested [default=0.15]"),
  make_option("--impute_method", type="character",default="best_guess",
    help="Imputation method for missing dosages. best_guess, mean or minor. best_guess: missing dosages imputed as best guessed genotyes round(2*allele frequency). mean: missing dosages are imputed as mean (2*allele frequency). minor: missing dosages are imputed as minor allele homozygotes [default=minor]"),
  make_option("--LOCO", type="logical", default=TRUE,
    help="Whether to apply the leave-one-chromosome-out option. If TRUE, --chrom is required [default=FALSE] "),


  make_option("--GMMATmodelFile", type="character",default="",
    help="Path to the input file containing the glmm model, which is output from previous step. Will be used by load()"),
  make_option("--varianceRatioFile", type="character",default="",
    help="Path to the input file containing the variance ratio, which is output from the previous step. Required for set-based tests (--groupFile) with a sparse GRM (--sparseGRMFile): step 2 stops with an error if it is missing."),
  make_option("--SAIGEOutputFile", type="character", default="",
    help="Path to the output file containing assoc test results"),
  make_option("--markers_per_chunk", type="numeric",default=10000,
    help="Number of markers to be tested and output in each chunk in the single-variant assoc tests [default=10000]"),
  make_option("--groups_per_chunk", type="numeric",default=100,
    help="Number of groups/sets to be read in and tested in each chunk in the set-based assoc tests [default=100]"),
  make_option("--is_output_moreDetails", type="logical",default=FALSE,
    help="Whether to output heterozygous and homozygous counts in cases and controls. By default, FALSE. If True, the columns homN_Allele2_cases, hetN_Allelelogical2_cases, homN_Allele2_ctrls, hetN_Allele2_ctrls will be output [default=FALSE]"),
  make_option("--is_overwrite_output", type="logical",default=TRUE,
    help="Whether to overwrite the output file if it exists. If FALSE, the program will continue the unfinished analysis instead of starting over from the beginining [default=TRUE]"),
  make_option("--maxMAF_in_groupTest", type="character",default="0.0001,0.001,0.01",
    help="Max MAF for markers tested in group test seperated by comma. e.g. 0.0001,0.001,0.01, [default=0.0001,0.001,0.01]"),
  make_option("--maxMAC_in_groupTest", type="character",default="0",
    help="Max MAC for markers tested in group test seperated by comma.The list will be combined with maxMAF_in_groupTest. e.g. 1,2 . By default, 0 and no maxMAC cutoff are applied. [default=0]"),
  make_option("--annotation_in_groupTest", type="character",default="lof,missense;lof,missense;lof;synonymous",
    help="annotations of markers to be tested in the set-based tests seperated by comma. using ; to combine multiple annotations in the same test, e.g. lof,missense;lof,missense;lof;synonymous will test lof variants only, missense+lof variants, and missense+lof+synonymous variants. default: lof,missense;lof,missense;lof;synonymous"),
  make_option("--groupFile", type="character", default="",
    help="Path to the file containing the group information for gene-based tests. Each gene/set has 2 or 3 lines in the group file. The first element is the gene/set name. The second element in the first line is to indicate whether this line contains variant IDs (var), annotations (anno), or weights (weight). The line for weights is optional. If not specified, the default weights will be generated based on beta(MAF, 1, 25). Use --weights.beta to change the parameters for the Beta distribution. The variant ids must be in the format chr:pos_ref/alt. Elements are seperated by tab or space. Set-based tests are supported for binary and quantitative traits, not for survival traits."),
  make_option("--sparseGRMFile", type="character", default="",
   help="Path to the pre-calculated sparse GRM file that was used in Step 1"),
  make_option("--sparseGRMSampleIDFile", type="character", default="",
   help="Path to the sample ID file for the pre-calculated sparse GRM. No header is included. The order of sample IDs is corresponding to sample IDs in the sparse GRM"),
  make_option("--relatednessCutoff", type="numeric", default=0,
   help="Optional. Threshold (minimum realtedness coefficient) to treat two samples as unrelated when the sparse GRM is used [default=0]"),
  make_option("--sampleFile_male", type="character",default="",
    help="Path to the file containing one column for IDs of MALE samples in the bgen or vcf file with NO header.Order does not matter"),
  make_option("--X_PARregion", type="character",default="",
    help="ranges of (pseudoautosomal) PAR region on chromosome X, which are seperated by comma and in the format start:end. By default: '60001-2699520,154931044-155260560' in the UCSC build hg19. For males, there are two X alleles in the PAR region, so PAR regions are treated the same as autosomes. In the NON-PAR regions (outside the specified PAR regions on chromosome X), for males, there is only one X allele. If is_rewrite_XnonPAR_forMales=TRUE, genotypes/dosages of all variants in the NON-PAR regions on chromosome X will be mutliplied by 2."),
  make_option("--is_rewrite_XnonPAR_forMales", type="logical",default=FALSE,
    help="Whether to rewrite gentoypes or dosages of variants in the NON-PAR regions on chromosome X for males (multiply by 2). By default, FALSE. Note, only use is_rewrite_XnonPAR_forMales=TRUE when the specified VCF or Bgen file only has variants on chromosome X. When is_rewrite_XnonPAR_forMales=TRUE, the program does not check the chromosome value by assuming all variants are on chromosome X"),
  make_option("--MACCutoff_to_CollapseUltraRare", type="numeric", default=10,
    help="MAC cutoff to collpase the ultra rare variants (<= MACCutoff_to_CollapseUltraRare) in the set-based association tests. By default, 10."),
  make_option("--cateVarRatioMinMACVecExclude",type="character", default="10,20.5",
    help="Optional. vector of float. Lower bound for MAC categories. The length equals to the number of MAC categories for variance ratio estimation. [default='10,20.5']"),
  make_option("--cateVarRatioMaxMACVecInclude",type="character", default="20.5",
    help="Optional. vector of float. Higher bound for MAC categories. The length equals to the number of MAC categories for variance ratio estimation minus 1. [default='20.5']"),
  make_option("--weights.beta", type="character", default="1,25",
    help="parameters for the beta distribution to weight genetic markers in gene-based tests."),
  make_option("--r.corr", type="numeric", default=0,
    help="If r.corr = 1, only Burden tests will be performed. If r.corr = 0, SKAT-O tests will be performed and results for Burden tests and SKAT tests will be output too. [default = 0]"),
  make_option("--markers_per_chunk_in_groupTest", type="numeric", default=100,
    help="Number of markers in each chunk when calculating the variance covariance matrix in the set/group-based tests  [default=100]."),
  make_option("--condition", type="character",default="",
    help="For conditional analysis. Variant ids are in the format chr:pos_ref/alt and seperated by by comma. e.g.chr3:101651171_C/T,chr3:101651186_G/A"),
  make_option("--weights_for_condition",type="character", default=NULL,
    help="vector of float. weights for conditioning markers for gene- or region-based tests. The length equals to the number of conditioning markers, delimited by comma. e.g. '1,2,3. If not specified, the default weights will be generated based on beta(MAF, 1, 25). Use --weights.beta to change the parameters for the Beta distribution."),
  make_option("--SPAcutoff", type="numeric", default=2,
    help=" If the test statistic lies within the standard deviation cutoff of the
mean, p-value based on traditional score test is returned. Default value is 2."),
  make_option("--dosage_zerod_cutoff",type="numeric", default=0.2,
    help="If is_imputed_data = TRUE, For variants with MAC <= dosage_zerod_MAC_cutoff, dosages <= dosageZerodCutoff with be set to 0. [default=0.2]"),
  make_option("--dosage_zerod_MAC_cutoff", type="numeric", default=10,
   help="If is_imputed_data = TRUE, For variants with MAC <= dosage_zerod_MAC_cutoff, dosages <= dosageZerodCutoff with be set to 0. [default=10]"),

  make_option("--is_single_in_groupTest", type="logical", default=FALSE,
    help="Whether to output single-variant assoc test results when perform group tests. Note, single-variant assoc test results will always be output when SKAT and SKAT-O tests are conducted with --r.corr=0. This parameter should only be used when only Burden tests are conducted with --r.corr=1, [default=TRUE]"),
  make_option("--is_no_weight_in_groupTest", type="logical", default=FALSE,
    help="Whether no weights are used in group Test. If FALSE, weights will be calcuated based on MAF from the Beta distribution with paraemters weights.beta or weights will be extracted from the group File if available [default=FALSE]"),
  make_option("--is_output_markerList_in_groupTest", type="logical", default=FALSE,
    help="Whether to output the marker lists included in the set-based tests for each mask.[default=TRUE]"),
  make_option("--is_Firth_beta", type="logical", default=FALSE,
    help="Whether to estimate effect sizes using approx Firth, only for binary traits [default=FALSE]"),
  make_option("--pCutoffforFirth", type="numeric", default=0.01,
    help="p-value cutoff to use approx Firth to estiamte the effect sizes. Only for binary traits. The effect sizes of markers with p-value <= pCutoffforFirth will be estimated using approx Firth [default=0.01]"),
  make_option("--is_fastTest", type="logical", default=FALSE,
    help="Whether to use the fast mode for single-variant tests. Not used for set-based tests (--groupFile). [default=FALSE]"),
  make_option("--is_noadjCov", type="logical", default=TRUE,
        help="Whether to use the fast score test that does not regress covariates out of the genotype. Only used when the sparse GRM is not used for the test (no --sparseGRMFile, or the first pass of --is_fastTest=TRUE). If FALSE and no --sparseGRMFile is given, --is_fastTest is ignored. See the README for the option combinations. [default=TRUE]"),
  make_option("--max_MAC_for_ER", type="numeric", default=4,
    help="p-values of genetic variants with MAC <= max_MAC_for_ER will be calculated via efficient resampling (exact test). It can be used for up to 20 samples with non-zero dosage; for more, step 2 stops with an error message. [default=4]"),
  make_option("--nThreads", type="integer", default=1,
    help="Optional. Number of threads (CPUs) to use for single-variant tests with --idstoIncludeFile: the ID list is split into this many parts, which are analyzed in parallel and joined. The parts are kept as <SAIGEOutputFile>.part_*. Other analyses, including --groupFile and --condition, use one thread [default=1]."),
 make_option("--subSampleFile", type="character",default="",
    help="Path to the file that contains one column for IDs of samples that are included in Step 1 and will be also included in Step 2. This option is used when any sample included in Step 1 but does not have dosages/genotypes for Step 2. Please make sure it contains one column of sample IDs that will be used for subsetting samples from the Step 1 results for Step 2 jobs. Note: Thi option has not been fully evaluated. If more than 5% of the samples in Step 1 are missing in Step 2, please consider re-run Step 1. ")
)


parser <- OptionParser(usage="%prog [options]", option_list=option_list)

args <- parse_args(parser, positional_arguments = 0)
opt <- args$options
print(opt)


convertoNumeric = function(x,stringOutput){
	y= tryCatch(expr = as.numeric(x),warning = function(w) {return(NULL)})
	if(is.null(y)){
		stop(stringOutput, " is not numeric\n")
	}
	#else{
	#	cat(stringOutput, " is ", y, "\n")
	#}
	return(y)	
}


#weights.beta.rare <- as.numeric(strsplit(opt$weights.beta.rare,",")[[1]])
#weights.beta.rare <- convertoNumeric(x=strsplit(opt$weights.beta.rare,",")[[1]], "weights.beta.rare")
#weights.beta.common <- convertoNumeric(x=strsplit(opt$weights.beta.common,",")[[1]], "weights.beta.common")
#if(sum(weights.beta.common!=weights.beta.rare) > 0){stop("weights.beta.common option is not functioning, so weights.beta.common needs to be equal to weights.beta.rare")}
weights.beta <- convertoNumeric(x=strsplit(opt$weights.beta,",")[[1]], "weights.beta")

cateVarRatioMinMACVecExclude <- convertoNumeric(x=strsplit(opt$cateVarRatioMinMACVecExclude,",")[[1]], "cateVarRatioMinMACVecExclude")
cateVarRatioMaxMACVecInclude <- convertoNumeric(x=strsplit(opt$cateVarRatioMaxMACVecInclude,",")[[1]], "cateVarRatioMaxMACVecInclude")
if(is.null(opt$weights_for_condition)){
	weights_for_condition=NULL
}else{
	weights_for_condition <- convertoNumeric(x=strsplit(opt$weights_for_condition,",")[[1]], "weights_for_condition")
}

maxMAF_in_groupTest = convertoNumeric(x=strsplit(opt$maxMAF_in_groupTest,",")[[1]], "maxMAF_in_groupTest")
maxMAC_in_groupTest = convertoNumeric(x=strsplit(opt$maxMAC_in_groupTest,",")[[1]], "maxMAC_in_groupTest")

annotation_in_groupTest = gsub(":",";",opt$annotation_in_groupTest)
annotation_in_groupTest = unlist(strsplit(annotation_in_groupTest,",")[[1]])

#try(if(length(which(opt == "")) > 0) stop("Missing arguments"))

##by Alex Petty @pettyalex
if (BLASctl_installed){
  # Set number of threads for BLAS to 1, this step does not benefit from multithreading or multiprocessing
  original_num_threads <- blas_get_num_procs()
  blas_set_num_threads(1)
}

print("opt$r.corr")
print(opt$r.corr)

nThreads = opt$nThreads
if(is.na(nThreads) || nThreads < 1) stop("--nThreads must be a whole number of 1 or more")
# Several threads are only implemented for single-variant tests with --idstoIncludeFile, by splitting the ID list.
# In set-based tests this would divide the sets, and with --condition the conditioning markers would be in one part only.
useThreads = nThreads > 1 && opt$idstoIncludeFile != "" && opt$groupFile == "" && opt$condition == ""
oneThreadNote = if(nThreads > 1 && !useThreads) "--nThreads > 1 is only used for single-variant tests with --idstoIncludeFile and without --groupFile or --condition. The analysis is run with one thread." else ""
if(oneThreadNote != "") cat("NOTE:", oneThreadNote, "\n")
if(!useThreads){
  SPAGMMATtest(vcfFile=opt$vcfFile,
             vcfFileIndex=opt$vcfFileIndex,
             vcfField=opt$vcfField,
             savFile=opt$savFile,
             vcfFilters=opt$vcfFilters,
             savFileIndex=opt$savFileIndex,
             bgenFile=opt$bgenFile,
             bgenFileIndex=opt$bgenFileIndex,
             sampleFile=opt$sampleFile,
             bedFile=opt$bedFile,
             bimFile=opt$bimFile,
             famFile=opt$famFile,
             pgenPrefix=opt$pgenPrefix,
             AlleleOrder=opt$AlleleOrder,
             idstoIncludeFile = opt$idstoIncludeFile,
             rangestoIncludeFile = opt$rangestoIncludeFile,
             chrom=opt$chrom,
             is_imputed_data=opt$is_imputed_data,
             min_MAF = opt$minMAF,
             min_MAC = opt$minMAC,
             min_Info = opt$minInfo,
             max_missing = opt$maxMissing,
             impute_method = opt$impute_method,
             LOCO=opt$LOCO,
             GMMATmodelFile=opt$GMMATmodelFile,
             varianceRatioFile=opt$varianceRatioFile,
             SAIGEOutputFile=opt$SAIGEOutputFile,
             markers_per_chunk=opt$markers_per_chunk,
             groups_per_chunk=opt$groups_per_chunk,
             markers_per_chunk_in_groupTest=opt$markers_per_chunk_in_groupTest,
             is_output_moreDetails =opt$is_output_moreDetails,
             is_overwrite_output = opt$is_overwrite_output,
             maxMAF_in_groupTest = maxMAF_in_groupTest,
             maxMAC_in_groupTest = maxMAC_in_groupTest,
             minGroupMAC_in_BurdenTest = opt$minGroupMAC_in_BurdenTest,
             annotation_in_groupTest = annotation_in_groupTest,
             groupFile = opt$groupFile,
             sparseGRMFile=opt$sparseGRMFile,
             sparseGRMSampleIDFile=opt$sparseGRMSampleIDFile,
             relatednessCutoff=opt$relatednessCutoff,
             sampleFile_male=opt$sampleFile_male,
             is_rewrite_XnonPAR_forMales=opt$is_rewrite_XnonPAR_forMales,
             X_PARregion=opt$X_PARregion,
             MACCutoff_to_CollapseUltraRare = opt$MACCutoff_to_CollapseUltraRare,
             cateVarRatioMinMACVecExclude = cateVarRatioMinMACVecExclude,
             cateVarRatioMaxMACVecInclude = cateVarRatioMaxMACVecInclude,
             weights.beta = weights.beta,
             r.corr = opt$r.corr,
             condition = opt$condition,
             weights_for_condition = weights_for_condition,
             SPAcutoff = opt$SPAcutoff,
             dosage_zerod_cutoff = opt$dosage_zerod_cutoff,
             dosage_zerod_MAC_cutoff = opt$dosage_zerod_MAC_cutoff,
             is_Firth_beta = opt$is_Firth_beta,
             pCutoffforFirth = opt$pCutoffforFirth,
             is_single_in_groupTest = opt$is_single_in_groupTest,
             is_no_weight_in_groupTest = opt$is_no_weight_in_groupTest,
             is_output_markerList_in_groupTest = opt$is_output_markerList_in_groupTest,
             is_fastTest = opt$is_fastTest,
	     max_MAC_use_ER = opt$max_MAC_for_ER,
	     subSampleFile = opt$subSampleFile,
	     is_noadjCov = opt$is_noadjCov)


}else{ #if(!useThreads)
    Check_File_Exist(opt$idstoIncludeFile, "idstoIncludeFile")
    outFile <- path.expand(opt$SAIGEOutputFile)
    # Split the ID list, in its order and without empty lines and repeated IDs, into at most nThreads parts of about equal size
    ids <- unique(trimws(readLines(opt$idstoIncludeFile, warn = FALSE)))
    ids <- ids[nzchar(ids)]
    if(length(ids) == 0) stop("No variant IDs are found in ", opt$idstoIncludeFile)
    nParts <- min(nThreads, length(ids))
    ids_parts <- split(ids, ceiling(as.numeric(seq_along(ids)) * nParts / length(ids)))
    # VCF, BCF and SAV input: as for --condition, an ID that does not exist (2 bases after the last one) is added for each
    # chromosome of a part, so that no part has only one position on a chromosome. Up to 1.5.5 such a list found nothing in VCF
    # and BCF files. This is fixed in variant_group_iterator.hpp (site_info_to_region); the extra ID adds no row to the output.
    if(opt$vcfFile != "" || opt$savFile != "") ids_parts <- lapply(ids_parts, function(x){
      chr <- sub(":.*", "", x)
      last <- which(chr != c(chr[-1], ""))
      extra <- sprintf("%s:%.0f:N:N", chr[last], suppressWarnings(as.numeric(sub("^[^:]*:([^:]*).*", "\\1", x[last]))) + 2)
      c(x, extra)[order(c(seq_along(x), last))]
    })
    output_files <- paste0(outFile, ".part_", formatC(seq_len(nParts), width = nchar(nParts), flag = "0", format = "d"))
    split_files <- paste0(output_files, ".ids")
    # With --is_overwrite_output=FALSE, the finished parts of an earlier run with the same IDs and options are kept. The others start again.
    options_files <- paste0(output_files, ".options")
    run_options <- opt[setdiff(sort(names(opt)), c("nThreads", "is_overwrite_output", "help"))]
    run_options <- c(paste("SAIGE", packageVersion("SAIGE")), paste0("--", names(run_options), "=", vapply(run_options, function(x) format(x, digits = 15), "")))
    same_lines <- function(f, x) file.exists(f) && identical(readLines(f), x)
    same_run <- mapply(same_lines, split_files, ids_parts) & vapply(options_files, same_lines, TRUE, x = run_options)
    outIndexFile <- paste0(outFile, ".index")  # only written with one thread
    if(!opt$is_overwrite_output && file.exists(outFile)){
      if(!all(same_run) || file.exists(outIndexFile)) stop("The output file ", outFile, " already exists and is not from a run with the same IDs, options and number of threads. Use another --SAIGEOutputFile or --is_overwrite_output=TRUE.")
    }else{
      unlink(c(outFile, outIndexFile), expand = FALSE)  # the output is written at the end, only if all parts are complete
    }
    index_files <- paste0(output_files, ".index")
    finished <- !opt$is_overwrite_output & same_run & file.exists(output_files) &
      vapply(index_files, function(f) file.exists(f) && "Have completed the analyses of all chunks." %in% readLines(f), TRUE)
    unlink(c(output_files[!finished], index_files[!finished]), expand = FALSE)
    invisible(mapply(writeLines, ids_parts, split_files))
    for(f in options_files) writeLines(run_options, f)
    cat(length(ids), "variant IDs are analyzed in", nParts, "parts:", output_files[1], "...;", sum(finished), "of them are kept from an earlier run\n")

    fixed_params <- list(vcfFile=opt$vcfFile,
             vcfFileIndex=opt$vcfFileIndex,
             vcfField=opt$vcfField,
             vcfFilters=opt$vcfFilters,
             savFile=opt$savFile,
             savFileIndex=opt$savFileIndex,
             bgenFile=opt$bgenFile,
             bgenFileIndex=opt$bgenFileIndex,
             sampleFile=opt$sampleFile,
             bedFile=opt$bedFile,
             bimFile=opt$bimFile,
             famFile=opt$famFile,
             pgenPrefix=opt$pgenPrefix,
             AlleleOrder=opt$AlleleOrder,
             rangestoIncludeFile = opt$rangestoIncludeFile,
             chrom=opt$chrom,
             is_imputed_data=opt$is_imputed_data,
             min_MAF = opt$minMAF,
             min_MAC = opt$minMAC,
             min_Info = opt$minInfo,
             max_missing = opt$maxMissing,
             impute_method = opt$impute_method,
             LOCO=opt$LOCO,
             GMMATmodelFile=opt$GMMATmodelFile,
             varianceRatioFile=opt$varianceRatioFile,
             markers_per_chunk=opt$markers_per_chunk,
             groups_per_chunk=opt$groups_per_chunk,
             markers_per_chunk_in_groupTest=opt$markers_per_chunk_in_groupTest,
             is_output_moreDetails =opt$is_output_moreDetails,
             is_overwrite_output = opt$is_overwrite_output,
             maxMAF_in_groupTest = maxMAF_in_groupTest,
             maxMAC_in_groupTest = maxMAC_in_groupTest,
             minGroupMAC_in_BurdenTest = opt$minGroupMAC_in_BurdenTest,
             annotation_in_groupTest = annotation_in_groupTest,
             groupFile = opt$groupFile,
             sparseGRMFile=opt$sparseGRMFile,
             sparseGRMSampleIDFile=opt$sparseGRMSampleIDFile,
             relatednessCutoff=opt$relatednessCutoff,
             sampleFile_male=opt$sampleFile_male,
             is_rewrite_XnonPAR_forMales=opt$is_rewrite_XnonPAR_forMales,
             X_PARregion=opt$X_PARregion,
             MACCutoff_to_CollapseUltraRare = opt$MACCutoff_to_CollapseUltraRare,
             cateVarRatioMinMACVecExclude = cateVarRatioMinMACVecExclude,
             cateVarRatioMaxMACVecInclude = cateVarRatioMaxMACVecInclude,
             weights.beta = weights.beta,
             r.corr = opt$r.corr,
             condition = opt$condition,
             weights_for_condition = weights_for_condition,
             SPAcutoff = opt$SPAcutoff,
             dosage_zerod_cutoff = opt$dosage_zerod_cutoff,
             dosage_zerod_MAC_cutoff = opt$dosage_zerod_MAC_cutoff,
             is_Firth_beta = opt$is_Firth_beta,
             pCutoffforFirth = opt$pCutoffforFirth,
             is_single_in_groupTest = opt$is_single_in_groupTest,
             is_no_weight_in_groupTest = opt$is_no_weight_in_groupTest,
             is_output_markerList_in_groupTest = opt$is_output_markerList_in_groupTest,
             is_fastTest = opt$is_fastTest,
             max_MAC_use_ER = opt$max_MAC_for_ER,
             subSampleFile = opt$subSampleFile,
	    is_noadjCov = opt$is_noadjCov)


	param_list <- mapply(function(SAIGEOutputFile, idstoIncludeFile) {
  	c(fixed_params, list(SAIGEOutputFile = SAIGEOutputFile, idstoIncludeFile = idstoIncludeFile))  # Combine fixed and variable params
	}, output_files, split_files, SIMPLIFY = FALSE)

	# Each worker returns "done", "no variants" (none of the IDs of this part can be tested, for example because they are on
	# another chromosome than --chrom; with one thread they are left out as well) or its error message.
	# A worker that was killed returns NULL.
	status <- rep("done", nParts)
	results <- mclapply(param_list[!finished], function(params) {
	  tryCatch({
	    do.call(SPAGMMATtest, params)  # Unpack the parameters and call the function
	    "done"
	  }, error = function(e) if(grepl("^No (selected )?markers .*are (found|left)", conditionMessage(e))) "no variants" else conditionMessage(e))
	}, mc.cores = max(1, sum(!finished)))
	status[!finished] <- vapply(results, function(x) if(is.null(x)) "the worker process ended without a result (killed, for example because of too little memory?)" else as.character(x)[1], "")

	failed <- !(status %in% c("done", "no variants"))
	if(any(failed)){
	  stop(sum(failed), " of ", nParts, " parts failed, so ", outFile, " is not written.\n", paste0(output_files[failed], ": ", status[failed], collapse = "\n"))
	}
	if(all(status == "no variants")) stop("No markers of ", opt$idstoIncludeFile, " are found")
	if(any(status == "no variants")) cat("No variants to test in", paste(output_files[status == "no variants"], collapse = ", "), "\n")

	# Join the parts, with the header of the first one. A variant that is listed in two forms (for example rsID and chr:pos:a1:a2)
	# can be in two parts: only its rows in the first of them are written. Only the positions found in several parts are compared.
	done_files <- normalizePath(output_files[status == "done"])
	headers <- vapply(done_files, function(f) c(readLines(f, n = 1), "")[1], "")
	if(length(unique(headers)) > 1) stop("The parts have different columns, so ", outFile, " is not written. Run the analysis again with --is_overwrite_output=TRUE.")
	pos <- unique(rbindlist(lapply(done_files, fread, sep = "\t", quote = "", select = c("CHR", "POS"), colClasses = c(CHR = "character")), idcol = "part"))
	shared_file <- paste0(outFile, ".part_shared")
	fwrite(pos[duplicated(pos, by = c("CHR", "POS")), c("CHR", "POS")], shared_file, sep = "\t", quote = FALSE)
	joined <- paste0(outFile, ".part_joined")
	rc <- system(paste("awk -F '\\t'", shQuote('FNR == 1 {file++; if(file != 2) next}
	  file == 1 {shared[$1, $2]; next}
	  ($1, $2) in shared {k = $1 FS $2 FS $3 FS $4 FS $5; if(!(k in first)) first[k] = file; if(first[k] != file) next}
	  {print}'), paste(shQuote(c(normalizePath(shared_file), done_files)), collapse = " "), ">", shQuote(joined)))
	unlink(shared_file, expand = FALSE)
	if(rc != 0) stop("The parts could not be joined into ", joined)
	if(file.exists(outFile) && tools::md5sum(outFile) != tools::md5sum(joined)) stop("The output file ", outFile, " already exists and differs from the joined parts in ", joined, ". Use another --SAIGEOutputFile or --is_overwrite_output=TRUE.")
	if(!file.rename(joined, outFile)) stop("The output file ", outFile, " can't be written")
  }



if(BLASctl_installed){
  # Restore originally configured BLAS thread count
  blas_set_num_threads(original_num_threads)
}

if(oneThreadNote != "") warning(oneThreadNote, call. = FALSE)  # again at the end of the log
