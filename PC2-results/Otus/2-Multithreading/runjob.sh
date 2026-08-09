#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=24:00:00
#SBATCH --error=sl_%j.errFile
#SBATCH --output=sl_%j.outFile
#SBATCH --partition=normal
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

n_atoms=$((2**19))
md_steps=6
#
# Baseline: the best serial code
#
for modname in Serial_12
do
  export JULIA_NUM_THREADS=1,0
  printf "\n# %s is running ...\n\n" $modname
  taskset --cpu-list 1 \
    julia --cpu-target=${cpu_arch} --optimize=${optlevel} --check-bounds=no \
          --math-mode=user --project=@. -- ../../../benchmark/run_benchmark.jl $modname $n_atoms $md_steps
  sleep 10
done
#
# Multithreaded code
#
for modname in Multithreaded_01 Multithreaded_02 Multithreaded_03 Multithreaded_04 Multithreaded_05
do
  printf "\n# %s is running ...\n\n" $modname
  for t in 1 24 48 96 192
  do
    export JULIA_NUM_THREADS=${t},0
    cpu_stride=$((192 / ${t}))
    cpu_list=$(seq -s, 0 ${cpu_stride} 191)
    export NUM_CHUNKS=${t}
    taskset --cpu-list ${cpu_list} \
      julia --cpu-target=${cpu_arch} --optimize=${optlevel} --check-bounds=no \
            --math-mode=user --project=@. -- ../../../benchmark/run_benchmark.jl $modname $n_atoms $md_steps
    sleep 10
  done
  #
  # run Multithreaded_01 with 10x chunks
  #
  if [ "Multithreaded_01" = $modname ]; then
  printf "\n# %s (with 10x chunks) is running ...\n\n" $modname
  for t in 1 24 48 96 192
  do
    export JULIA_NUM_THREADS=${t},0
    cpu_stride=$((192 / ${t}))
    cpu_list=$(seq -s, 0 ${cpu_stride} 191)
    export NUM_CHUNKS=$((${t} * 10))
    taskset --cpu-list ${cpu_list} \
      julia --cpu-target=${cpu_arch} --optimize=${optlevel} --check-bounds=no \
            --math-mode=user --project=@. -- ../../../benchmark/run_benchmark.jl $modname $n_atoms $md_steps
    sleep 10
  done
  fi
done
