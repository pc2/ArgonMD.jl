# Serial benchmark on one pinned core, system size comes from the matrix.
export JULIA_NUM_THREADS=1,0

log="results/${BENCH}__${MODULE}__t1__c1__n1__a${N_ATOMS}__s${MD_STEPS}__plain__${julia_tag}.log"
printf "\n# %s with %s atoms and %s MD steps is running ...\n\n" "$MODULE" "$N_ATOMS" "$MD_STEPS"
taskset --cpu-list 8 \
  julia $julia_flags -- "$CI_PROJECT_DIR/benchmark/run_benchmark.jl" "$MODULE" "$N_ATOMS" "$MD_STEPS" 2>&1 | tee "$log"
