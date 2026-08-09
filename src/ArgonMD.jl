"""
    ArgonMD

This module provides submodules for performing molecular dynamics (MD) simulations
of liquid argon in a cubic box with periodic boundary conditions (PBC), using the
Lennard-Jones (LJ) potential to model interactions between argon atoms.

For background and mathematical formulas, please refer to

Molecular Modelling: Principles and Applications (2nd Edition)
Andrew R. Leach, Pearson Education Limited 1996, 2001.
"""

module ArgonMD

const Logo = raw"
+-------------------------------------+
|   o                     o   o o-o   |
|  / \                    |\ /| |  \  |
| o---o o-o o--o o-o o--o | o | |   o |
| |   | |   |  | | | |  | |   | |  /  |
| o   o o   o--o o-o o  o o   o o-o   |
|              |                      |
|           o--o                      |
+-------------------------------------+"

using StaticArrays
using LoopVectorization

include("constants/constants.jl")
include("utils/utils.jl")

#
# 1. Serial code
#
include("1-Serial/01_baseline.jl")
using .Serial_01
include("1-Serial/02_type_stable.jl")
using .Serial_02
include("1-Serial/03_fixedsize_vectors.jl")
using .Serial_03
include("1-Serial/04_SoA_memory.jl")
using .Serial_04
include("1-Serial/05_unique_pairs.jl")
using .Serial_05
include("1-Serial/06_cache_blocking.jl")
using .Serial_06
##include("1-Serial/07_turbo_if_error.jl") # causes compile-time error
##using .Serial_07
include("1-Serial/08_simd_if.jl")
using .Serial_08
include("1-Serial/09_turbo_masked.jl")
using .Serial_09
include("1-Serial/10_simd_masked.jl")
using .Serial_10
include("1-Serial/11_simd_if_min_ops.jl")
using .Serial_11
include("1-Serial/12_simd_masked_min_ops.jl")
using .Serial_12
#
# 2. Multithreaded code
#
include("2-Multithreading/01_spawn_atomic_lock.jl")
using .Multithreaded_01
include("2-Multithreading/02_threads_lock_free.jl")
using .Multithreaded_02
include("2-Multithreading/03_cyclic_scheduler.jl")
using .Multithreaded_03
include("2-Multithreading/04_static_balanced_scheduler.jl")
using .Multithreaded_04
include("2-Multithreading/05_dynamic_balanced_scheduler.jl")
using .Multithreaded_05
include("2-Multithreading/06_cyclic_scheduler_no_cache_blocking.jl")
using .Multithreaded_06
include("2-Multithreading/07_static_balanced_scheduler_no_cache_blocking.jl")
using .Multithreaded_07
include("2-Multithreading/08_dynamic_balanced_scheduler_no_cache_blocking.jl")
using .Multithreaded_08
#
# 3. MPI code
#
include("3-MPI/01_internode-static_intranode-dynamic.jl")
using .MPI_01

end # module ArgonMD
