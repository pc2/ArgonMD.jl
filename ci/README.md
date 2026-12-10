# CI for the ArgonMD benchmarks

The pipeline reruns the full Otus sweep through the hpc-ci component: serial at 50000 atoms with 10 steps and 100000 atoms with 3 steps, multithreading at 524288 atoms with 6 steps, and MPI at 4194304 atoms with 16 steps and 8388608 atoms with 4 steps on one to eight nodes.
Each matrix combination in `ci/matrix.txt` becomes one content-addressed Slurm job, so reruns only schedule combinations whose inputs changed.

## Testing another Julia version

Add the module name to every `JULIA_MODULE` line in `ci/matrix.txt`, for example `lang/JuliaHPC/1.13.3-foss-2025a`.
Available JuliaHPC modules on Otus can be listed with `find_module -a | grep JuliaHPC` after loading the `lang` gateway.
Keep `julia` in `Project.toml` compatible with the versions you test.

## Files

- `.gitlab-ci.yml` includes two matrix-step components and two collect components, plus the `argonmd-summary` and `pages` jobs.
- `ci/env.sh` resets the module environment and sets the CPU target.
- `ci/run-common.sh` loads the selected Julia module and prints system info.
- `ci/run-serial.sh`, `ci/run-mt.sh`, `ci/run-mpi.sh` run one benchmark combination and tee the log into `results/`.
- `ci/parse_results.py` turns collected logs into a CSV summary.
- `ci/plot.sh` and `ci/plots/plot_results.jl` render the summary CSV into PNG figures with CairoMakie.
- `ci/make_index.py` writes the Pages `index.html`.

## Plots and Pages

The `argonmd-plots` step consumes all benchmark logs through `upstream_inputs`, parses them into `summary.csv`, and renders one figure set per Julia version into `public/`.
The `pages` job collects both result sets, copies the figures, `summary.csv`, and the raw logs into `public/`, and publishes it as a GitLab Pages artifact on the default branch.
The old `PC2-results/Otus/*/plots.jl` scripts hardcode the measured values by hand, the CI figures are generated from the stored logs instead.

## GitHub status check

`.github/workflows/gitlab-ci.yml` polls the public GitLab API for the pipeline of each pushed commit and posts it to GitHub as the `gitlab-ci` commit status, using only the built-in `GITHUB_TOKEN`.
The GitLab workflow rules allow push pipelines on all branches so pull request branches get a check too.
The Pages site is linked in the root `README.md` at https://pages.uni-paderborn.de/pc2-ci/julia/ArgonMD.jl/.

## Stored results

Every combination is stored under `HPC_CI_STORAGE_DIR/argonmd/0.1.0/argonmd/<content-key>/` as `payload.tar.gz` plus `hpc-ci-manifest.json`, with each `results/*.log` also stored individually as an extract.
The `<job>-index.json` artifact of each precheck is an `hpc-ci/result-set` JSON snapshot of all combinations, and `python3 hpc_ci.py browse --job argonmd` lists everything in storage without running a pipeline.

## Local checks

Compute the content key of one combination without submitting anything, from the repository root:

```bash
BENCH=serial NODES=1 MODULE=Serial_01 N_ATOMS=100000 MD_STEPS=3 JULIA_MODULE=lang/JuliaHPC/1.13.3-foss-2025a \
CI_PROJECT_DIR=$PWD CI_PROJECT_ID=local HPC_CI_PACKAGE_NAME=argonmd HPC_CI_PACKAGE_VERSION=0.1.0 \
HPC_CI_STORAGE_DIR=/scratch/pc2-mitarbeiter/papeg/argon-md/storage \
python3 hpc_ci.py key --step argonmd \
  --matrix-keys BENCH,NODES,MODULE,N_ATOMS,MD_STEPS,THREADS,CHUNK_MULT,LAUNCHER,JULIA_MODULE \
  --command-files "ci/run-common.sh ci/run-{BENCH}.sh" \
  --source-paths "src benchmark Project.toml Manifest.toml ci/matrix.txt ci/env.sh ci/run-common.sh ci/run-serial.sh ci/run-mt.sh ci/run-mpi.sh" \
  --env-file ci/env.sh --publish-paths results --extract-paths "results/*.log" --failure-paths "results/*.log"
```

Fetch `hpc_ci.py` from the pinned component commit first, see the hpc-ci-steps skill.
