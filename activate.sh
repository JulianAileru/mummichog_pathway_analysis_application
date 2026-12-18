# Set up this terminal for mummichog-app (CLI and web app) on Longleaf. Source it, don't execute it:
#   source activate.sh

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
  echo "Run this as: source activate.sh" >&2
  exit 1
fi

_mummichog_root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# The R version r-env/ was built with (see r-env/setup.slurm).
module load r/4.6.0

# renv keeps one library per OS release. The packages were built on RHEL 9.7, so point other nodes
# (e.g. 9.8) at that library. Update this if r-env/ is rebuilt on a different release.
export RENV_PATHS_PREFIX=linux-rhel-9.7

source "$_mummichog_root/.venv/bin/activate"
unset _mummichog_root
