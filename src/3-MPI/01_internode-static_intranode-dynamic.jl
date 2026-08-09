"""
    MPI_01

This module provides an MPI + multithreading code of ArgonMD.jl:
- inter-node workload distribution via the static scheduler
- intra-node workload sharing via the dynamic scheduler
- for computational complexity O(N), e.g., calculate kinetic energy, temperature,
  and update positions and velocities, use multithreading only
- for computational complexity O(N²), e.g., calculate potential energy and accelerations,
  use MPI + multithreading parallelization
"""

module MPI_01

using Printf
using MPI

using ..ArgonMD: Logo
using ..ArgonMD.Constants
using ..ArgonMD.Utils

export run_ArgonMD

"""
Headline: A short comment on this implementation.
"""
const Headline = raw"
!
! MPI_01: MPI + multithreading, using the static scheduler for inter-node workload distribution and the dynamic scheduler for intra-node workload sharing
!
"

# - L1D cache size per AMD Gen 5 CPU core: 48 KiB
# - block size: (L1D_BS_i + L1D_BS_j) * 6 * 8 = 46848
#   - 6: positions and accelerations in xyz
#   - 8: size of Float64 in byte
# L1D cache block size for i atoms
const L1D_BS_i =  16
# L1D cache block size for j atoms
const L1D_BS_j = 960

"""
Init_ch_size: Initial chunk size for dynamic balanced scheduler
"""
const Init_ch_size = 512

"""
Decr_ch_size: Decreasing chunk size for dynamic balanced scheduler
"""
const Decr_ch_size = 64

"""
Min_ch_size: Minimal chunk size for dynamic balanced scheduler
"""
const Min_ch_size = 64

"""
ArBox: An object for a box of argon atoms.
"""
struct ArBox
  # positions in Ångstrom
  x::Vector{Float64}
  y::Vector{Float64}
  z::Vector{Float64}
  # velocities in Ångstrom·fs⁻¹
  u::Vector{Float64}
  v::Vector{Float64}
  w::Vector{Float64}
  # accelerations in Ångstrom·fs⁻²
  a::Vector{Float64}
  b::Vector{Float64}
  c::Vector{Float64}
end

"""
ArBox: A constructor that only allocates memory without initialization.
"""
function ArBox(n)
  ArBox(Vector{Float64}(undef, n),
        Vector{Float64}(undef, n),
        Vector{Float64}(undef, n),
        Vector{Float64}(undef, n),
        Vector{Float64}(undef, n),
        Vector{Float64}(undef, n),
        Vector{Float64}(undef, n),
        Vector{Float64}(undef, n),
        Vector{Float64}(undef, n))
end

"""
MDsetup: An object for setting an MD simulation.
"""
@kwdef mutable struct MDsetup
  #
  # User input parameters
  #
  n_atoms::Int64   =     0 # total number of argon atoms
  #
  # Derived parameters for the MD simulation
  #
  len_box::Float64 =   0.0 # length of the simulation box in Ångstrom
  #
  # Hardcoded parameters for simplified MD setup
  #
  rcutoff::Float64 = K_CUT # cutoff radius in Ångstrom
  delta_t::Float64 =   1.0 # MD time step in fs (1 fs = 10⁻¹⁵ sec)
  n_steps::Int64   =     1 # number of MD steps
  n_pstep::Int64   =     1 # print results for every `n_pstep` MD steps
  savtraj::Bool    = false # save trajectory in xyz-format
end

"""
Profiling: An object for profiling ArgonMD.jl.
"""
@kwdef mutable struct Profiling
  kin::Int64    = -1 # walltime (in ns) for computing kinetic energy and temperature
  pot::Int64    = -1 # walltime (in ns) for computing potential energy and acceleration
  update::Int64 = -1 # walltime (in ns) for updating positions and velocities of atoms
  mdstep::Int64 = -1 # walltime (in ns) for one MD step
end

"""
Acc_buf_all_threads: An object for acceleration buffer for all threads.
"""
struct Acc_buf_all_threads
  x::Vector{Float64} # Acc in x-axis for all threads (in Ångstrom·fs⁻²)
  y::Vector{Float64} # Acc in y-axis for all threads (in Ångstrom·fs⁻²)
  z::Vector{Float64} # Acc in z-axis for all threads (in Ångstrom·fs⁻²)
end

"""
Acc_buf_all_threads: A constructor that only allocates memory without initialization.
"""
function Acc_buf_all_threads(n_atoms, num_threads)
  Acc_buf_all_threads(Vector{Float64}(undef, n_atoms * num_threads),
                      Vector{Float64}(undef, n_atoms * num_threads),
                      Vector{Float64}(undef, n_atoms * num_threads))
end

"""
    setup_box!(md_sim, argon_box, chunks, num_threads)

Set up an MD simulation box of argon atoms with initial positions and velocities.
`chunks` specifies the division of atoms in the box for multithreaded parallelization.
"""
function setup_box!(md_sim, argon_box, chunks, num_threads)
  #
  # Set up the MD simulation box
  #
  n = md_sim.n_atoms
  md_sim.len_box, pos = initialize_box(n)
  Threads.@threads :static for t in 1:num_threads
    ch = chunks[t]
    @fastmath @inbounds @simd for i in ch
      argon_box.x[i] = pos[(i - 1) * K_xyz + 1]
      argon_box.y[i] = pos[(i - 1) * K_xyz + 2]
      argon_box.z[i] = pos[(i - 1) * K_xyz + 3]
      argon_box.u[i] = 0.0
      argon_box.v[i] = 0.0
      argon_box.w[i] = 0.0
      argon_box.a[i] = 0.0
      argon_box.b[i] = 0.0
      argon_box.c[i] = 0.0
    end
  end
  return nothing
end

"""
    pbc(x, a)

Apply periodic boundary conditions so that argon atoms stay in the simulation box.

More details in Molecular Modelling: Principles and Applications, A. R. Leach, 2001:
- See 6.5.1 Periodic Boundary Conditions
- See Appendix 6.4 Translating Particle Back into Central Box for Three Box Shapes
"""
@inline function pbc(x, a)
  return x - a * round(x / a)
end

"""
    calc_ekin_temp(md_sim, argon_box, chunks, num_threads)

Calculate the kinetic energy and temperature.
`chunks` specifies the division of atoms in the box for multithreaded parallelization.

Computational scaling: O(N), where N is the number of atoms.
More details in Molecular Modelling: Principles and Applications, A. R. Leach, 2001:
- See Eq. (7.41) in 7.4.1 Calculating the Temperature
"""
function calc_ekin_temp(md_sim, argon_box, chunks, num_threads)
  n_atoms = md_sim.n_atoms
  #
  # Calculate the kinetic energy
  #
  ekin_atomic = Threads.Atomic{Float64}(0.0)
  Threads.@threads :static for t in 1:num_threads
    ch = chunks[t]
    ekin_priv = 0.0
    @fastmath @inbounds @simd for i in ch
      v_x = argon_box.u[i]
      v_y = argon_box.v[i]
      v_z = argon_box.w[i]
      ekin_priv += v_x * v_x + v_y * v_y + v_z * v_z
    end
    Threads.atomic_add!(ekin_atomic, ekin_priv)
  end
  ekin = ekin_atomic[] * 0.25 * K_m * K_2mvv
  #
  # Calculate the temperature
  #
  nc    = 3.0 # number of constraints: 3 for simulation using PBCs
  temp  = 2.0 * ekin / (K_Boltzmann * (3.0 * n_atoms - nc))
  return ekin, temp
end

"""
    calc_epot_acc!(md_sim, argon_box, chunks, num_threads, acc_buf, static_ch, myrank)

Calculate the potential energy and acceleration on argon atoms.
`chunks` specifies the division of atoms in the box for multithreaded parallelization.
`acc_buf` is an acceleration buffer for all threads.
`static_ch` is the static balanced scheduler for inter-node workload distribution.

Computational scaling: O(N²), where N is the number of atoms.
Scaling factor may be slightly better due to the radius cutoff in computation.
More details in Molecular Modelling: Principles and Applications, A. R. Leach, 2001:
- See Eq. (4.63) in 4.10.3 Modelling Van der Waals Interactions
"""
function calc_epot_acc!(md_sim, argon_box, chunks, num_threads, acc_buf, static_ch, myrank)
  n_atoms = md_sim.n_atoms
  r2cut   = md_sim.rcutoff * md_sim.rcutoff
  len_box = md_sim.len_box
  #
  # Calculate the potential energy and acceleration
  #
  epot_atomic = Threads.Atomic{Float64}(0.0)
  i_curr      = Threads.Atomic{Int64}(first(static_ch)) # index of the current atom
  Threads.@threads :static for t in 1:num_threads
    t0 = t - 1
    # reset the acceleration buffer
    @fastmath @inbounds @simd for i in 1:n_atoms
      acc_buf.x[t0 * n_atoms + i] = 0.0
      acc_buf.y[t0 * n_atoms + i] = 0.0
      acc_buf.z[t0 * n_atoms + i] = 0.0
    end
    epot_priv = 0.0
    ch_size = Init_ch_size # initial chunk size for the dynamic balanced scheduler
    while true
      ch_first = Threads.atomic_add!(i_curr, ch_size)
      ch_first > last(static_ch) && break
      ch_last  = min(ch_first + ch_size - 1, last(static_ch))
      ch_size  = max(ch_size - Decr_ch_size, Min_ch_size) # update the dynamic chunk size
    for i_b in ch_first:L1D_BS_i:ch_last # i block of atoms
      i_b_end = min(i_b + L1D_BS_i - 1, ch_last)
    for j_b in i_b+1:L1D_BS_j:n_atoms # j block of atoms
      j_b_end = min(j_b + L1D_BS_j - 1, n_atoms)
    for i in i_b:i_b_end # i atom
      i_pos_x = argon_box.x[i]
      i_pos_y = argon_box.y[i]
      i_pos_z = argon_box.z[i]
      i_acc_x = acc_buf.x[t0 * n_atoms + i]
      i_acc_y = acc_buf.y[t0 * n_atoms + i]
      i_acc_z = acc_buf.z[t0 * n_atoms + i]
      j_b_start = max(i+1, j_b)
      @fastmath @inbounds @simd for j in j_b_start:j_b_end # j atom
        j_pos_x = argon_box.x[j]
        j_pos_y = argon_box.y[j]
        j_pos_z = argon_box.z[j]
        j_acc_x = acc_buf.x[t0 * n_atoms + j]
        j_acc_y = acc_buf.y[t0 * n_atoms + j]
        j_acc_z = acc_buf.z[t0 * n_atoms + j]
        # distance between atoms i and j
        d_ij_x = pbc(i_pos_x - j_pos_x, len_box)
        d_ij_y = pbc(i_pos_y - j_pos_y, len_box)
        d_ij_z = pbc(i_pos_z - j_pos_z, len_box)
        r2     = d_ij_x * d_ij_x + d_ij_y * d_ij_y + d_ij_z * d_ij_z
        r2i    = ifelse(r2 < r2cut, 1.0 / r2, 0.0)
        r6i    = r2i * r2i * r2i
        # force between atoms i and j, then divided by (r·m)
        f_ij       = (K_12σ12 * r6i - K_6σ6) * r6i * r2i * K_4ε_mi
        # potential energy due to atoms i and j
        epot_priv += (  K_σ12 * r6i -  K_σ6) * r6i
        # acceleration on atom i in x, y, and z-axis
        acc_x = d_ij_x * f_ij
        acc_y = d_ij_y * f_ij
        acc_z = d_ij_z * f_ij
        i_acc_x += acc_x
        i_acc_y += acc_y
        i_acc_z += acc_z
        # acceleration on atom j in x, y, and z-axis
        j_acc_x -= acc_x
        j_acc_y -= acc_y
        j_acc_z -= acc_z
        acc_buf.x[t0 * n_atoms + j] = j_acc_x
        acc_buf.y[t0 * n_atoms + j] = j_acc_y
        acc_buf.z[t0 * n_atoms + j] = j_acc_z
      end # end of j atom
      acc_buf.x[t0 * n_atoms + i] = i_acc_x
      acc_buf.y[t0 * n_atoms + i] = i_acc_y
      acc_buf.z[t0 * n_atoms + i] = i_acc_z
    end # end of i atom
    end # end of j block of atoms
    end # end of i block of atoms
    end # end of while-true-loop
    # use atomic add to update the potential energy
    Threads.atomic_add!(epot_atomic, epot_priv)
  end
  # accumulate the acceleration buffer
  Threads.@threads :static for t in 1:num_threads
    ch = chunks[t]
    for t0 in 0:num_threads-1
      @fastmath @inbounds @simd for i in ch
        argon_box.a[i] += acc_buf.x[t0 * n_atoms + i]
        argon_box.b[i] += acc_buf.y[t0 * n_atoms + i]
        argon_box.c[i] += acc_buf.z[t0 * n_atoms + i]
      end
    end
  end
  #
  # MPI collective communication
  # - potential energy
  epot_root = MPI.Reduce(epot_atomic[], +, MPI.COMM_WORLD)
  epot      = iszero(myrank) ? K_4ε * epot_root : 0.0
  # - acceleration
  MPI.Reduce!(argon_box.a, +, MPI.COMM_WORLD)
  MPI.Reduce!(argon_box.b, +, MPI.COMM_WORLD)
  MPI.Reduce!(argon_box.c, +, MPI.COMM_WORLD)
  return epot
end

"""
    update_posvel!(md_sim, argon_box, chunks, num_threads, acc_buf, static_ch, myrank)

Update the positions and velocities by using the velocity Verlet algorithm and also
compute the potential energy and acceleration on each atom at the new position.
`chunks` specifies the division of atoms in the box for multithreaded parallelization.
`acc_buf` is an acceleration buffer for all threads.
`static_ch` is the static balanced scheduler for inter-node workload distribution.

Computational scaling:

The for-loops in this function scale linearly, i.e., O(N), where N is the number of atoms,
to update the atomic positions and velocities. However, the overall computational cost
scales O(N²), since the potential energy and acceleration must be computed for all atoms.

More details in Molecular Modelling: Principles and Applications, A. R. Leach, 2001:
- See Eqs. (7.14) to (7.17) in 7.3.1 Finite Difference Methods
"""
function update_posvel!(md_sim, argon_box, chunks, num_threads, acc_buf, static_ch, myrank)
  n_atoms = md_sim.n_atoms
  #
  # Update the positions and velocities of argon atoms
  #
  # Note: The Verlet algorithm updates the velocities through a two-half-step procedure.
  Δt         = md_sim.delta_t
  Δt_K_2mvvi = md_sim.delta_t * K_2mvvi
  # 1st half-step update
  if iszero(myrank)
  Threads.@threads :static for t in 1:num_threads
    ch = chunks[t]
    @fastmath @inbounds @simd for i in ch
      argon_box.u[i] += Δt_K_2mvvi * argon_box.a[i]
      argon_box.v[i] += Δt_K_2mvvi * argon_box.b[i]
      argon_box.w[i] += Δt_K_2mvvi * argon_box.c[i]
      argon_box.x[i] += Δt         * argon_box.u[i]
      argon_box.y[i] += Δt         * argon_box.v[i]
      argon_box.z[i] += Δt         * argon_box.w[i]
      argon_box.a[i]  = 0.0
      argon_box.b[i]  = 0.0
      argon_box.c[i]  = 0.0
    end
  end
  else
  Threads.@threads :static for t in 1:num_threads
    ch = chunks[t]
    @fastmath @inbounds @simd for i in ch
      argon_box.a[i]  = 0.0
      argon_box.b[i]  = 0.0
      argon_box.c[i]  = 0.0
    end
  end
  end
  #
  # MPI collective communication
  #
  MPI.Bcast!(argon_box.x, MPI.COMM_WORLD)
  MPI.Bcast!(argon_box.y, MPI.COMM_WORLD)
  MPI.Bcast!(argon_box.z, MPI.COMM_WORLD)
  start_pot = time_ns()
  epot = calc_epot_acc!(md_sim, argon_box, chunks, num_threads, acc_buf, static_ch, myrank)
  stop_pot = time_ns()
  # 2nd half-step update
  if iszero(myrank)
  Threads.@threads :static for t in 1:num_threads
    ch = chunks[t]
    @fastmath @inbounds @simd for i in ch
      argon_box.u[i] += Δt_K_2mvvi * argon_box.a[i]
      argon_box.v[i] += Δt_K_2mvvi * argon_box.b[i]
      argon_box.w[i] += Δt_K_2mvvi * argon_box.c[i]
    end
  end
  end
  return epot, stop_pot - start_pot
end

"""
    run_ArgonMD(n, md_steps)

Perform molecular dynamics (MD) simulation of liquid argon in a cubic box with periodic
boundary conditions, using the Lennard-Jones potential to model atomic interactions.
`n` is the number of atoms in the simulation box. `md_steps` is the number of MD steps.
"""
function run_ArgonMD(n, md_steps)
  #
  # MPI.jl
  #
  MPI.Init()
  myrank = MPI.Comm_rank(MPI.COMM_WORLD)
  nranks = MPI.Comm_size(MPI.COMM_WORLD)
  #
  # Julia multithreading
  #
  if VERSION < v"1.12.0"
    iszero(myrank) && error("Julia version 1.12 or later is required.")
    MPI.Abort(MPI.COMM_WORLD, 1)
  end
  @assert Threads.nthreads(:interactive) == 0
  num_threads = Threads.nthreads(:default)
  #
  # ArgonMD.jl
  #
  if iszero(myrank)
    println(Logo)
    println(Headline)
    @printf("\n")
    @printf("number of MPI processes: %d\n", nranks)
    @printf("number of Julia threads per rank: %d\n", num_threads)
    @printf("\n")
    flush(stdout)
  end
  #
  # the static balanced scheduler for inter-node workload distribution
  #
  static_ch_first = zeros(Int64, nranks)
  static_ch_last  = zeros(Int64, nranks)
  dist_n_p!(n, nranks, static_ch_first, static_ch_last, num_threads)
  static_ch = (static_ch_first[myrank + 1]):(static_ch_last[myrank + 1])
  #
  # For O(n) computation:
  # `chunks` specifies the division of all argon atoms in the box among Julia threads
  chunks = collect(Iterators.partition(1:n, cld(n, num_threads)))
  #
  # Prepare the simulation
  #
  md_sim    = MDsetup(n_atoms = n,
                      n_steps = md_steps)   # set up the MD simulation
  argon_box = ArBox(n)                      # a cubic argon box for the MD simulation
  # each MPI process maintains a full replica of `argon_box`
  iszero(myrank) && @printf("Setting up an MD simulation box ...\n")
              setup_box!(md_sim, argon_box, # set up the MD simulation box
                         chunks, num_threads)
  v         = md_sim.len_box * 1.0e-8       # box length in cm
  v         = v * v * v                     # box volume in cm³
  ρ         = K_m * n / (K_NA * v)          # density of liquid argon in g·cm⁻³
  walltime  = Profiling()                   # initialize walltime
  if iszero(myrank)
    @printf("\n")
    @printf("- number of Ar  atoms: %8d\n",          md_sim.n_atoms)
    @printf("- length of cubic box: %8.3f Å\n",      md_sim.len_box)
    @printf("- density of the  box: %8.3f g·cm⁻³\n", ρ             )
    @printf("- MD simulation steps: %8d\n",          md_sim.n_steps)
    @printf("- MPI workload distribution:\n"                       )
    for p in 0:nranks-1
      range_atoms = iszero(p) ? static_ch : MPI.recv(MPI.COMM_WORLD, source = p)
      @printf("  - rank %d: atoms %d ⇒ %d\n", p, first(range_atoms), last(range_atoms))
    end
    @printf("\n")
    @printf("%6s %12s %20s %20s %20s", "Step", "T [K]", "Eₖ [kcal/mol]", "Eₚₒₜ [kcal/mol]", "Eₜₒₜ [kcal/mol]")
    flush(stdout)
  else
    MPI.send(static_ch, MPI.COMM_WORLD, dest = 0)
  end
  #
  # Initial MD step
  #
  # `acc_buf` is an acceleration buffer for all threads.
  acc_buf = Acc_buf_all_threads(n, num_threads)
  # - Compute the potential energy and acceleration
  t1 = time_ns()
  epot = calc_epot_acc!(md_sim, argon_box, chunks, num_threads, acc_buf, static_ch, myrank)
  # - Compute the kinetic energy and temperature
  t2 = time_ns()
  if iszero(myrank)
    ekin, temp = calc_ekin_temp(md_sim, argon_box, chunks, num_threads)
  end
  t3 = time_ns()
  walltime.kin = t3 - t2
  walltime.pot = t2 - t1
  if iszero(myrank)
    md_basic_print(md_sim, 0, temp, ekin, epot)
  end
  #
  # Run the MD simulation of liquid argon
  #
  start_time = time_ns() * 1.0e-9
  for istep in 1:md_sim.n_steps
    # - Update the positions and velocities of argon atoms
    t1 = time_ns()
    epot, walltime.pot = update_posvel!(md_sim, argon_box, chunks, num_threads, acc_buf, static_ch, myrank)
    # - Compute the kinetic energy and temperature
    t2 = time_ns()
    if iszero(myrank)
      ekin, temp = calc_ekin_temp(md_sim, argon_box, chunks, num_threads)
    end
    t3 = time_ns()
    walltime.kin    = t3 - t2
    walltime.update = t2 - t1 - walltime.pot
    walltime.mdstep = t3 - t1
    if iszero(myrank)
      md_basic_print(md_sim, istep, temp, ekin, epot)
    end
  end
  stop_time = time_ns() * 1.0e-9
  if iszero(myrank)
    @printf("\n")
    @printf("\nMD Simulation Done!\n")
    @printf("\n")
    @printf("- MPI root process: walltime for %d MD steps: %10.3f sec\n", md_sim.n_steps, stop_time - start_time)
    @printf("\n")
    flush(stdout)
  end
end

end # module MPI_01
