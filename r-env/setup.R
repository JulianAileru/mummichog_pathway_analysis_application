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
renv::restore(prompt = FALSE)

suppressPackageStartupMessages({
  library(MetaboAnalystR)
  library(qs2)
})
cat(sprintf("OK: R %s, MetaboAnalystR %s, qs2 %s\n",
            getRversion(), packageVersion("MetaboAnalystR"), packageVersion("qs2")))
