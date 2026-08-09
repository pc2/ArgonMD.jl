"""
    Multithreaded_01

This module provides a multithreaded code of ArgonMD.jl using `@spawn` for task-based multithreading.
Atomic operations and lock are employed to ensure thread-safe updates without data race conditions.
"""

module Multithreaded_01

using Printf

using ..ArgonMD: Logo
using ..ArgonMD.Constants
using ..ArgonMD.Utils

export run_ArgonMD

"""
Headline: A short comment on this implementation.
"""
const Headline = raw"
!
! Multithreaded_01: Multithreaded code using `@spawn` with atomic operations and lock to avoid race conditions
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
    setup_box!(md_sim, argon_box, chunks)

Set up an MD simulation box of argon atoms with initial positions and velocities.
`chunks` specifies the division of atoms in the box for task-based multithreading.
For verification of initial positions the minimal pairwise distance is returned.
"""
function setup_box!(md_sim, argon_box, chunks)
  @printf("Setting up an MD simulation box ...\n")
  #
  # Set up the MD simulation box
  #
  n = md_sim.n_atoms
  md_sim.len_box, pos = initialize_box(n)
  @sync for ch in chunks
    Threads.@spawn begin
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
    end # end of task
  end
  #
  # find the minimal pairwise distance
  #
  r_min_atomic = Threads.Atomic{Float64}(floatmax(Float64))
  @sync for ch in chunks
    Threads.@spawn begin
      r_min_priv = floatmax(Float64)
      for i in ch
        i_pos_x = argon_box.x[i]
        i_pos_y = argon_box.y[i]
        i_pos_z = argon_box.z[i]
        @fastmath @inbounds @simd for j in 1:i-1
          x = i_pos_x - argon_box.x[j]
          y = i_pos_y - argon_box.y[j]
          z = i_pos_z - argon_box.z[j]
          r = x * x + y * y + z * z
          r_min_priv = min(r, r_min_priv)
        end
      end
      Threads.atomic_min!(r_min_atomic, r_min_priv)
    end # end of task
  end
  return sqrt(r_min_atomic[])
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
    calc_ekin_temp(md_sim, argon_box, chunks)

Calculate the kinetic energy and temperature.
`chunks` specifies the division of atoms in the box for task-based multithreading.

Computational scaling: O(N), where N is the number of atoms.
More details in Molecular Modelling: Principles and Applications, A. R. Leach, 2001:
- See Eq. (7.41) in 7.4.1 Calculating the Temperature
"""
function calc_ekin_temp(md_sim, argon_box, chunks)
  n_atoms = md_sim.n_atoms
  #
  # Calculate the kinetic energy
  #
  ekin_atomic = Threads.Atomic{Float64}(0.0)
  @sync for ch in chunks
    Threads.@spawn begin
      ekin_priv = 0.0
      @fastmath @inbounds @simd for i in ch
        v_x = argon_box.u[i]
        v_y = argon_box.v[i]
        v_z = argon_box.w[i]
        ekin_priv += v_x * v_x + v_y * v_y + v_z * v_z
      end
      Threads.atomic_add!(ekin_atomic, ekin_priv)
    end # end of task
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
    calc_epot_acc!(md_sim, argon_box, chunks)

Calculate the potential energy and acceleration on argon atoms.
`chunks` specifies the division of atoms in the box for task-based multithreading.

Computational scaling: O(N²), where N is the number of atoms.
Scaling factor may be slightly better due to the radius cutoff in computation.
More details in Molecular Modelling: Principles and Applications, A. R. Leach, 2001:
- See Eq. (4.63) in 4.10.3 Modelling Van der Waals Interactions
"""
function calc_epot_acc!(md_sim, argon_box, chunks)
  n_atoms = md_sim.n_atoms
  r2cut   = md_sim.rcutoff * md_sim.rcutoff
  len_box = md_sim.len_box
  #
  # Calculate the potential energy and acceleration
  #
  # use atomic variable and lock to prevent data race conditions
  epot_atomic = Threads.Atomic{Float64}(0.0) # for potential energy
  acc_lock    = ReentrantLock()              # for acceleration vectors
  @sync for ch in chunks
    Threads.@spawn begin
      epot_priv  = 0.0
      acc_x_priv = zeros(n_atoms)
      acc_y_priv = zeros(n_atoms)
      acc_z_priv = zeros(n_atoms)
      ch_first   = first(ch)
      ch_last    = last(ch)
      for i_b in ch_first:L1D_BS_i:ch_last # i block of atoms
        i_b_end   = min(i_b + L1D_BS_i - 1, ch_last)
      for j_b in i_b+1:L1D_BS_j:n_atoms # j block of atoms
        j_b_end   = min(j_b + L1D_BS_j - 1, n_atoms)
      for i in i_b:i_b_end # i atom
        i_pos_x = argon_box.x[i]
        i_pos_y = argon_box.y[i]
        i_pos_z = argon_box.z[i]
        i_acc_x = acc_x_priv[i]
        i_acc_y = acc_y_priv[i]
        i_acc_z = acc_z_priv[i]
        j_b_start = max(i+1, j_b)
        @fastmath @inbounds @simd for j in j_b_start:j_b_end # j atom
          j_pos_x = argon_box.x[j]
          j_pos_y = argon_box.y[j]
          j_pos_z = argon_box.z[j]
          j_acc_x = acc_x_priv[j]
          j_acc_y = acc_y_priv[j]
          j_acc_z = acc_z_priv[j]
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
          acc_x_priv[j] = j_acc_x
          acc_y_priv[j] = j_acc_y
          acc_z_priv[j] = j_acc_z
        end # end of j atom
        acc_x_priv[i] = i_acc_x
        acc_y_priv[i] = i_acc_y
        acc_z_priv[i] = i_acc_z
      end # end of i atom
      end # end of j block of atoms
      end # end of i block of atoms
      #
      # Use atomic add to update the potential energy
      #
      Threads.atomic_add!(epot_atomic, epot_priv)
      #
      # Update acceleration using lock to prevent data race
      #
      lock(acc_lock)
      try
        @fastmath @inbounds @simd for i in ch_first:n_atoms
          argon_box.a[i] += acc_x_priv[i]
          argon_box.b[i] += acc_y_priv[i]
          argon_box.c[i] += acc_z_priv[i]
        end
      finally
        unlock(acc_lock)
      end
    end # end of task
  end
  return K_4ε * epot_atomic[]
end

"""
    update_posvel!(md_sim, argon_box, chunks)

Update the positions and velocities by using the velocity Verlet algorithm and also
compute the potential energy and acceleration on each atom at the new position.
`chunks` specifies the division of atoms in the box for task-based multithreading.

Computational scaling:

The for-loops in this function scale linearly, i.e., O(N), where N is the number of atoms,
to update the atomic positions and velocities. However, the overall computational cost
scales O(N²), since the potential energy and acceleration must be computed for all atoms.

More details in Molecular Modelling: Principles and Applications, A. R. Leach, 2001:
- See Eqs. (7.14) to (7.17) in 7.3.1 Finite Difference Methods
"""
function update_posvel!(md_sim, argon_box, chunks)
  n_atoms = md_sim.n_atoms
  #
  # Update the positions and velocities of argon atoms
  #
  # Note: The Verlet algorithm updates the velocities through a two-half-step procedure.
  Δt         = md_sim.delta_t
  Δt_K_2mvvi = md_sim.delta_t * K_2mvvi
  # 1st half-step update
  @sync for ch in chunks
    Threads.@spawn begin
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
    end # end of task
  end
  start_pot = time_ns()
  epot = calc_epot_acc!(md_sim, argon_box, chunks)
  stop_pot = time_ns()
  # 2nd half-step update
  @sync for ch in chunks
    Threads.@spawn begin
      @fastmath @inbounds @simd for i in ch
        argon_box.u[i] += Δt_K_2mvvi * argon_box.a[i]
        argon_box.v[i] += Δt_K_2mvvi * argon_box.b[i]
        argon_box.w[i] += Δt_K_2mvvi * argon_box.c[i]
      end
    end # end of task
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
  # Julia multithreading
  #
  if VERSION < v"1.12.0"
    error("Julia version 1.12 or later is required.")
  end
  @assert Threads.nthreads(:interactive) == 0
  num_threads = Threads.nthreads(:default)
  #
  # ArgonMD.jl
  #
  println(Logo)
  println(Headline)
  # `chunks` specifies the division of argon atoms in the box among tasks
  num_chunks = parse(Int64, ENV["NUM_CHUNKS"]) # number of chunks to divide atoms
  chunks = Iterators.partition(1:n, cld(n, num_chunks))
  @printf("\n")
  @printf("number of Julia  worker  threads: %d\n", num_threads)
  @printf("number of chunks to divide atoms: %d\n", num_chunks)
  @printf("\n")
  flush(stdout)
  #
  # Prepare the simulation
  #
  md_sim    = MDsetup(n_atoms = n,
                      n_steps = md_steps)   # set up the MD simulation
  argon_box = ArBox(n)                      # a cubic argon box for the MD simulation
  rij_min   = setup_box!(md_sim, argon_box, # set up the MD simulation box
                         chunks)
  v         = md_sim.len_box * 1.0e-8       # box length in cm
  v         = v * v * v                     # box volume in cm³
  ρ         = K_m * n / (K_NA * v)          # density of liquid argon in g·cm⁻³
  walltime  = Profiling()                   # initialize walltime
  @printf("\n")
  @printf("- number of Ar  atoms: %8d\n",          md_sim.n_atoms)
  @printf("- length of cubic box: %8.3f Å\n",      md_sim.len_box)
  @printf("- density of the  box: %8.3f g·cm⁻³\n", ρ             )
  @printf("- minimal pairwise  r: %8.3f Å\n",      rij_min       )
  @printf("- MD simulation steps: %8d\n",          md_sim.n_steps)
  @printf("\n")
  @printf("%6s %12s %20s %20s %20s", "Step", "T [K]", "Eₖ [kcal/mol]", "Eₚₒₜ [kcal/mol]", "Eₜₒₜ [kcal/mol]")
  @printf("%18s%18s%18s%18s", "t_kin [sec]", "t_pot [sec]", "t_update [sec]", "t_MD_step [sec]")
  flush(stdout)
  #
  # Initial MD step
  #
  # - Compute the potential energy and acceleration
  t1 = time_ns()
  epot = calc_epot_acc!(md_sim, argon_box, chunks)
  # - Compute the kinetic energy and temperature
  t2 = time_ns()
  ekin, temp = calc_ekin_temp(md_sim, argon_box, chunks)
  t3 = time_ns()
  walltime.kin = t3 - t2
  walltime.pot = t2 - t1
  md_print_timing(md_sim, 0, temp, ekin, epot, walltime)
  #
  # Run the MD simulation of liquid argon
  #
  start_time = time_ns() * 1.0e-9
  for istep in 1:md_sim.n_steps
    # - Update the positions and velocities of argon atoms
    t1 = time_ns()
    epot, walltime.pot = update_posvel!(md_sim, argon_box, chunks)
    # - Compute the kinetic energy and temperature
    t2 = time_ns()
    ekin, temp = calc_ekin_temp(md_sim, argon_box, chunks)
    t3 = time_ns()
    walltime.kin    = t3 - t2
    walltime.update = t2 - t1 - walltime.pot
    walltime.mdstep = t3 - t1
    md_print_timing(md_sim, istep, temp, ekin, epot, walltime)
  end
  stop_time = time_ns() * 1.0e-9
  @printf("\n")
  @printf("\nMD Simulation Done!\n")
  @printf("\n")
  @printf("- walltime for %d MD steps: %10.3f sec\n", md_sim.n_steps, stop_time - start_time)
  @printf("\n")
  flush(stdout)
end

end # module Multithreaded_01
