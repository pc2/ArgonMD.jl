using Pkg

Pkg.activate(dirname(@__DIR__))
Pkg.instantiate()

using ArgonMD

function usage()
  println("")
  println("Usage:")
  println("")
  println("  $(PROGRAM_FILE) <module_name> <number_of_argon_atoms> [md_steps]")
  println("    - module_name: a module name, e.g., Serial_01, Serial_02, etc.")
  println("    - number_of_argon_atoms: number of argon atoms for benchmarking.")
  println("    - md_steps: number of MD steps for benchmarking (default = 10).")
  println("")
  exit(1)
end

function main()
  modules = Dict(
      #
      # 1. Serial codes
      #
      "Serial_01" => ArgonMD.Serial_01.run_ArgonMD,  # Baseline for serial implementation
      "Serial_02" => ArgonMD.Serial_02.run_ArgonMD,  # Serial code with full type stability
      "Serial_03" => ArgonMD.Serial_03.run_ArgonMD,  # Serial code using fixed-size vectors to avoid frequent heap allocations
      "Serial_04" => ArgonMD.Serial_04.run_ArgonMD,  # Serial code with an SoA (Structure of Arrays) memory layout
      "Serial_05" => ArgonMD.Serial_05.run_ArgonMD,  # Serial code that exploits pairwise symmetry for accelerations
      "Serial_06" => ArgonMD.Serial_06.run_ArgonMD,  # Serial code with cache blocked memory accesses
      "Serial_07" => "Serial_07 cannot be compiled", # Serial code with `@turbo` vectorization in a loop containing an if-condition (causes compile-time error)
      "Serial_08" => ArgonMD.Serial_08.run_ArgonMD,  # Serial code with `@simd` vectorization in a loop containing an if-condition
      "Serial_09" => ArgonMD.Serial_09.run_ArgonMD,  # Serial code with masked SIMD vectorization using `@turbo`
      "Serial_10" => ArgonMD.Serial_10.run_ArgonMD,  # Serial code with masked SIMD vectorization using `@simd`
      "Serial_11" => ArgonMD.Serial_11.run_ArgonMD,  # Serial code based on 08 with minimized arithmetic operations
      "Serial_12" => ArgonMD.Serial_12.run_ArgonMD,  # Serial code based on 10 with minimized arithmetic operations
      #
      # 2. Multithreaded codes
      #
      "Multithreaded_01" => ArgonMD.Multithreaded_01.run_ArgonMD, # Multithreaded code using `@spawn` with atomic operations and lock to avoid race conditions
      "Multithreaded_02" => ArgonMD.Multithreaded_02.run_ArgonMD, # Multithreaded code using `@threads` without lock serialization
      "Multithreaded_03" => ArgonMD.Multithreaded_03.run_ArgonMD, # Multithreaded code using `@threads` with a cyclic scheduler to balance workload
      "Multithreaded_04" => ArgonMD.Multithreaded_04.run_ArgonMD, # Multithreaded code using `@threads` with a static balanced scheduler
      "Multithreaded_05" => ArgonMD.Multithreaded_05.run_ArgonMD, # Multithreaded code using `@threads` with a dynamic balanced scheduler
      "Multithreaded_06" => ArgonMD.Multithreaded_06.run_ArgonMD, # Based on 03 without cache blocking to demonstrate the adverse impact on performance and parallelization
      "Multithreaded_07" => ArgonMD.Multithreaded_07.run_ArgonMD, # Based on 04 without cache blocking to demonstrate the adverse impact on performance and parallelization
      "Multithreaded_08" => ArgonMD.Multithreaded_08.run_ArgonMD, # Based on 05 without cache blocking to demonstrate the adverse impact on performance and parallelization
      #
      # 3. MPI codes
      #
      "MPI_01" => ArgonMD.MPI_01.run_ArgonMD, # MPI + multithreading
                                              # - static scheduler for inter-node workload distribution
                                              # - dynamic scheduler for intra-node workload sharing
  )
  #
  # parse command line arguments
  #
  !(length(ARGS) in (2, 3)) && usage()
  modname = ARGS[1]
  n_atoms = parse(Int64, ARGS[2])
  n_steps = (3 == length(ARGS)) ? parse(Int64, ARGS[3]) : 10
  #
  # run the benchmark
  #
  if haskey(modules, modname)
    run = modules[modname]
    run(n_atoms, n_steps)
  else
    println("Error: Unknown module $(modname)")
  end
end

main()
