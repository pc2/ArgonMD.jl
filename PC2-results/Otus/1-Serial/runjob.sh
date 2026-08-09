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

n_atoms=50000
md_steps=10
#
# Serial code
#
for modname in Serial_01 Serial_02 Serial_03 Serial_04 \
               Serial_05 Serial_06 Serial_08 Serial_09 \
               Serial_10 Serial_11 Serial_12
do
  export JULIA_NUM_THREADS=1,0
  printf "\n# %s is running ...\n\n" $modname
  taskset --cpu-list 8 \
    julia --cpu-target=${cpu_arch} --optimize=${optlevel} --check-bounds=no \
          --math-mode=user --project=@. -- ../../../benchmark/run_benchmark.jl $modname $n_atoms $md_steps
  sleep 10
done
