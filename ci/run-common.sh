# Common setup for one benchmark combination, runs after ci/env.sh.
module load "$JULIA_MODULE"

# Keep the Julia depot inside the managed work directory.
export JULIA_DEPOT_PATH="$PWD/.julia-depot"

julia_tag="${JULIA_MODULE##*/}"
julia_flags="--cpu-target=$cpu_arch --optimize=$optlevel --check-bounds=no --math-mode=user --project=$CI_PROJECT_DIR"

printf "#\n# CPU Info\n#\n"
lscpu

printf "#\n# Julia Info\n#\n"
julia $julia_flags -e 'using InteractiveUtils; versioninfo()'

mkdir -p results
