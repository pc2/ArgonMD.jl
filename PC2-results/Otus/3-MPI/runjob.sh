#!/usr/bin/env bash
#SBATCH --nodes=8
#SBATCH --exclusive
#SBATCH --time=24:00:00
#SBATCH --error=sl_%j.errFile
#SBATCH --output=sl_%j.outFile
#SBATCH --partition=normal
#SBATCH --switches=1
#SBATCH --collectors=off
#SBATCH --clustercockpit=off
#
# modules
#
module reset
module load lang/JuliaHPC/1.12.6-foss-2025a

printf "#\n# CPU Info\n#\n"
lscpu

cpu_arch=znver5
optlevel=3

printf "#\n# Julia Info\n#\n"
julia --cpu-target=${cpu_arch} --optimize=${optlevel} --check-bounds=no \
      --math-mode=user --project=@. -e 'using InteractiveUtils; versioninfo()'

n_atoms=$((2**23))
md_steps=4
#
# Baseline: Multithreaded code
#
for modname in Multithreaded_05
do
  printf "\n# %s is running ...\n\n" $modname
  for t in 192
  do
    export JULIA_NUM_THREADS=${t},0
    cpu_stride=$((192 / ${t}))
    cpu_list=$(seq -s, 0 ${cpu_stride} 191)
    taskset --cpu-list ${cpu_list} \
      julia --cpu-target=${cpu_arch} --optimize=${optlevel} --check-bounds=no \
            --math-mode=user --project=@. -- ../../../benchmark/run_benchmark.jl $modname $n_atoms $md_steps
    sleep 10
  done
done
#
# MPI code
#
for modname in MPI_01
do
  printf "\n# %s is running ...\n\n" $modname
  for n in $(seq 1 ${SLURM_NNODES})
  do
    t=192
    export JULIA_NUM_THREADS=${t},0
    export JULIA_EXCLUSIVE=1
    srun --ntasks=${n} --cpus-per-task=${t} --cpu-bind=verbose \
    julia --cpu-target=${cpu_arch} --optimize=${optlevel} --check-bounds=no \
          --math-mode=user --project=@. -- ../../../benchmark/run_benchmark.jl $modname $n_atoms $md_steps
    sleep 10
  done
done
