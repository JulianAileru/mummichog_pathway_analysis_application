# Mummichog PSEA for one peak list, driven by a JSON parameter file written by mummichog_app.r_runner.
#
#   Rscript run_psea.R params.json
#
# Run with the working directory set to the renv project (r-env/) so its .Rprofile activates the renv.
# MetaboAnalystR writes many intermediate files to getwd(), so the analysis runs in a temporary directory
# and only these are copied to params$raw_dir:
#   mummichog_pathway_enrichment_mummichog.csv   pathway table (cpd.hits = significant empirical compounds)
#   mummichog_matched_compound_all.csv           every m/z -> compound/adduct match with its empirical compound
#   library_pathways.csv, library_compounds.csv  the pathway library used, exported from <library>.qs
#   peaks_to_paths_*.png                         MetaboAnalystR's pathway plot (if params$plot)
#   versions.json                                R / MetaboAnalystR / qs2 versions

suppressPackageStartupMessages({
  library(jsonlite)
  library(MetaboAnalystR)
  library(qs2)  # MetaboAnalystR reads/writes via qs2 at run time but doesn't declare it
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: Rscript run_psea.R params.json")
p <- jsonlite::fromJSON(args[1])

input   <- normalizePath(p$input, mustWork = TRUE)
raw_dir <- normalizePath(p$raw_dir, mustWork = FALSE)
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

work <- tempfile("mummichog_")
dir.create(work)
old_wd <- setwd(work)
on.exit({ setwd(old_wd); unlink(work, recursive = TRUE) }, add = TRUE)

cat(sprintf("MetaboAnalystR %s | %s | %s mode, %s ppm, p < %s, %s %s\n",
            packageVersion("MetaboAnalystR"), basename(input), p$ion_mode, p$ppm, p$pvalue,
            p$library, p$version))

mSet <- InitDataObjects("mass_all", "mummichog", FALSE, p$dpi)
mSet <- SetPeakFormat(mSet, p$peak_format)
mSet <- UpdateInstrumentParameters(mSet, p$ppm, p$ion_mode,
                                   if (isTRUE(p$force_primary_ion)) "yes" else "no", p$rt_frac)
mSet <- Read.PeakListData(mSet, input)
mSet <- SanityCheckMummichogData(mSet)
mSet <- SetPeakEnrichMethod(mSet, "mum", p$version)
mSet <- SetMummichogPval(mSet, p$pvalue)
mSet <- PerformPSEA(mSet, p$library, "current", p$min_lib_size, p$permutations)
if (isTRUE(p$plot)) {
  mSet <- tryCatch(PlotPeaks2Paths(mSet, "peaks_to_paths_", "png", p$dpi, width = NA),
                   error = function(e) { message("PlotPeaks2Paths failed: ", conditionMessage(e)); mSet })
}

# Export the pathway library actually used, so Python can map pathways -> member compounds.
lib_file <- paste0(p$library, ".qs")
if (!file.exists(lib_file)) stop("MetaboAnalystR did not leave the library file ", lib_file, " in its working directory")
lib <- qs2::qs_read(lib_file)
pathways <- data.frame(pathway = rep(lib$pathways$name, lengths(lib$pathways$cpds)),
                       kegg    = unlist(lib$pathways$cpds, use.names = FALSE))
compounds <- data.frame(kegg = lib$cpd.lib$id,
                        name = lib$cpd.lib$name,
                        mw   = unname(lib$cpd.lib$mw),
                        hmdb = if (is.null(lib$cpd.lib$hmdb_ids)) NA_character_ else unname(lib$cpd.lib$hmdb_ids))
write.csv(pathways,  "library_pathways.csv",  row.names = FALSE)
write.csv(compounds, "library_compounds.csv", row.names = FALSE)
writeLines(jsonlite::toJSON(list(R = as.character(getRversion()),
                                 MetaboAnalystR = as.character(packageVersion("MetaboAnalystR")),
                                 qs2 = as.character(packageVersion("qs2"))),
                            auto_unbox = TRUE, pretty = TRUE), "versions.json")

required <- c("mummichog_pathway_enrichment_mummichog.csv", "mummichog_matched_compound_all.csv",
              "library_pathways.csv", "library_compounds.csv", "versions.json")
missing <- required[!file.exists(required)]
if (length(missing)) stop("MetaboAnalystR did not produce: ", paste(missing, collapse = ", "))
keep <- c(required, list.files(pattern = "^peaks_to_paths_.*\\.png$"))
ok <- file.copy(keep, file.path(raw_dir, keep), overwrite = TRUE)
if (!all(ok)) stop("could not copy to ", raw_dir, ": ", paste(keep[!ok], collapse = ", "))
cat("done:", paste(keep, collapse = ", "), "\n")
