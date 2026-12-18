# Install the R side of mummichog-app (MetaboAnalystR 4.3.0 @ xia-lab c32fb9c, qs2 0.2.2, R 4.6.x).
# Run from this folder so .Rprofile activates the renv:
#   cd r-env && Rscript setup.R
#
# renv links packages from its global cache when they are already there, so this is fast on a machine
# that has another MetaboAnalystR renv. If a Bioconductor package fails to compile from source (e.g. edgeR
# needing gfortran), copy it from another renv library first, then rerun this script:
#   Rscript -e 'renv::hydrate(packages = c("edgeR", "sva"),
#                             sources = normalizePath("<other project>/renv/library/<platform>/<R>/<arch>"))'

if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = "https://cloud.r-project.org")
renv::restore(prompt = FALSE, exclude = "MetaboAnalystR")

# MetaboAnalystR is installed by hand: its GitHub tree commits a Meta/ folder, so renv (>= 1.3) classifies the
# source tarball as a *binary* package, "installs" it by unpacking it, and reports "install failed" with no
# output. Build it from source at the locked commit, dropping Meta/ and recording the lockfile's Remote*
# fields in DESCRIPTION so renv sees it as in sync with renv.lock.
local({
  rec <- jsonlite::read_json("renv.lock")$Packages$MetaboAnalystR
  installed <- tryCatch(packageDescription("MetaboAnalystR", fields = "RemoteSha"), warning = function(w) NA)
  if (identical(installed, rec$RemoteSha)) return(invisible())
  tb <- tempfile(fileext = ".tar.gz")
  download.file(sprintf("https://codeload.github.com/%s/%s/tar.gz/%s",
                        rec$RemoteUsername, rec$RemoteRepo, rec$RemoteSha), tb, mode = "wb", quiet = TRUE)
  src <- tempfile(); untar(tb, exdir = src)
  pkg <- list.files(src, full.names = TRUE)[1]
  unlink(file.path(pkg, "Meta"), recursive = TRUE)
  remote <- rec[grep("^Remote", names(rec))]
  desc <- read.dcf(file.path(pkg, "DESCRIPTION"))
  desc <- desc[, setdiff(colnames(desc), names(remote)), drop = FALSE]
  write.dcf(cbind(desc, as.data.frame(remote)), file.path(pkg, "DESCRIPTION"))
  install.packages(pkg, repos = NULL, type = "source", lib = .libPaths()[1])
  if (!identical(packageDescription("MetaboAnalystR", fields = "RemoteSha"), rec$RemoteSha))
    stop("MetaboAnalystR install failed")
})
renv::status()

suppressPackageStartupMessages({
  library(MetaboAnalystR)
  library(qs2)
})
cat(sprintf("OK: R %s, MetaboAnalystR %s, qs2 %s\n",
            getRversion(), packageVersion("MetaboAnalystR"), packageVersion("qs2")))
