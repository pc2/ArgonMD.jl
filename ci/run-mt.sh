# Multithreaded benchmark, system size comes from the matrix.
export JULIA_NUM_THREADS="${THREADS},0"
cpu_stride=$((192 / THREADS))
cpu_list=$(seq -s, 0 "$cpu_stride" 191)
export NUM_CHUNKS=$((THREADS * CHUNK_MULT))

log="results/${BENCH}__${MODULE}__t${THREADS}__c${CHUNK_MULT}__n${NODES}__a${N_ATOMS}__s${MD_STEPS}__plain__${julia_tag}.log"
printf "\n# %s with %s threads and %s chunks is running ...\n\n" "$MODULE" "$THREADS" "$NUM_CHUNKS"
taskset --cpu-list "$cpu_list" \
  julia $julia_flags -- "$CI_PROJECT_DIR/benchmark/run_benchmark.jl" "$MODULE" "$N_ATOMS" "$MD_STEPS" 2>&1 | tee "$log"
