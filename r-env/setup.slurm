#!/bin/bash
#SBATCH --job-name=r-env-setup
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=r-env-setup_%j.log

# Builds the renv in r-env/ (see README "Install"). Submit from r-env/:  sbatch setup.slurm
set -euo pipefail

module purge
# Keep conda/pixi out of the build: otherwise packages (e.g. igraph, XML, RCurl) pick up conda's
# xml2-config/curl-config and link to conda's libicu/libxml2, which then fail to load.
conda deactivate 2>/dev/null || true
PATH=$(echo "$PATH" | tr ':' '\n' | grep -vE 'anaconda|conda|\.pixi' | paste -sd:)
export PATH
unset CONDA_PREFIX PKG_CONFIG_PATH
module load gcc/12.2.0 r/4.6.0
# The gcc/12.2.0 module puts its C++ include dir on CPATH, so C code picks up the C++ <stdatomic.h>
# and fails (e.g. fs's bundled libuv: 'memory_order_relaxed undeclared'). gcc finds its own headers anyway.
unset CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH
echo "xml2-config: $(command -v xml2-config || echo none)  curl-config: $(command -v curl-config || echo none)"

cd "${SLURM_SUBMIT_DIR}"
export MAKEFLAGS="-j${SLURM_CPUS_PER_TASK}"
export Ncpus="${SLURM_CPUS_PER_TASK}"

echo "Host: $(hostname)  Start: $(date)"
Rscript --version
Rscript -e 'options(Ncpus = as.integer(Sys.getenv("Ncpus"))); source("setup.R")'
echo "Done: $(date)"
