# MPI benchmark, system size comes from the matrix.
export JULIA_NUM_THREADS="${THREADS},0"
export JULIA_EXCLUSIVE=1

log="results/${BENCH}__${MODULE}__t${THREADS}__c1__n${NODES}__a${N_ATOMS}__s${MD_STEPS}__${LAUNCHER}__${julia_tag}.log"
printf "\n# %s on %s node(s) with %s atoms is running ...\n\n" "$MODULE" "$NODES" "$N_ATOMS"
if [ "$LAUNCHER" = srun ]; then
  srun --ntasks="$NODES" --cpus-per-task="$THREADS" --cpu-bind=verbose \
    julia $julia_flags -- "$CI_PROJECT_DIR/benchmark/run_benchmark.jl" "$MODULE" "$N_ATOMS" "$MD_STEPS" 2>&1 | tee "$log"
else
  cpu_stride=$((192 / THREADS))
  cpu_list=$(seq -s, 0 "$cpu_stride" 191)
  taskset --cpu-list "$cpu_list" \
    julia $julia_flags -- "$CI_PROJECT_DIR/benchmark/run_benchmark.jl" "$MODULE" "$N_ATOMS" "$MD_STEPS" 2>&1 | tee "$log"
fi
