# Plot the collected benchmark logs into public/ for GitLab Pages.
# Runs on the shell runner, there is no matrix so this is one cached job.
module load lang/JuliaHPC/1.12.6-foss-2025a
export JULIA_DEPOT_PATH="$PWD/.julia-depot"

python3 "$CI_PROJECT_DIR/ci/parse_results.py" logs summary.csv

julia --project="$CI_PROJECT_DIR/ci/plots" -e 'using Pkg; Pkg.instantiate()'
julia --project="$CI_PROJECT_DIR/ci/plots" "$CI_PROJECT_DIR/ci/plots/plot_results.jl" summary.csv public
