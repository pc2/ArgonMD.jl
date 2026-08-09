"""
    Utils

This module provides utilities for simulating liquid argon.
"""

module Utils

using Printf
using ..Constants

export initialize_box
export md_basic_print, md_print_timing, md_save_traj
export dist_n_p!

"""
    initialize_box(n)

Initialize a cubic simulation box containing `n` argon atoms with lattice positions.
The box length is chosen to reproduce the density of liquid argon (ρ = 1.3954 g·cm⁻³).
"""
function initialize_box(n)
  #
  # length of the cubic box
  #
  len = cbrt(n * K_m / (K_NA * K_ρ)) * 1.0e8 # in Ångstrom
  #
  # initialize positions of argon atoms
  #
  nx  = ceil(Int, cbrt(n))
  dx  = len / nx
  idx = 0
  pos = zeros(K_xyz * nx * nx * nx)
  for z in 1:nx
    for y in 1:nx
      for x in 1:nx
        pos[idx * K_xyz + 1] = (x - 0.5) * dx
        pos[idx * K_xyz + 2] = (y - 0.5) * dx
        pos[idx * K_xyz + 3] = (z - 0.5) * dx
        idx += 1
      end
    end
  end
  return len, pos
end

"""
    md_basic_print(md_sim, istep, temp, ekin, epot)

Print basic information for a molecular dynamics (MD) simulation step, including
the step index, temperature, kinetic energy, potential energy, and total energy.
"""
function md_basic_print(md_sim, istep, temp, ekin, epot)
  !iszero(istep % md_sim.n_pstep) && return
  @printf("\n%6d %12.3f %20.8e %20.8e %20.8e", istep, temp, ekin, epot, ekin + epot)
  flush(stdout)
end

"""
    md_print_timing(md_sim, istep, temp, ekin, epot, walltime)

Besides basic information about an MD step, also print timing for individual functions.
"""
function md_print_timing(md_sim, istep, temp, ekin, epot, walltime)
  !iszero(istep % md_sim.n_pstep) && return
  md_basic_print(md_sim, istep, temp, ekin, epot)
  @printf("%18.3e%18.3f", walltime.kin * 1.0e-9, walltime.pot * 1.0e-9)
  walltime.update > 0 ? @printf("%18.3e", walltime.update * 1.0e-9) : @printf("%18s", "---")
  walltime.mdstep > 0 ? @printf("%18.3f", walltime.mdstep * 1.0e-9) : @printf("%18s", "---")
  flush(stdout)
end

"""
    md_save_traj(md_sim, istep, temp, ekin, epot, argon_box)

Besides basic information about an MD step, also save the trajectory of an MD simulation.
"""
function md_save_traj(md_sim, istep, temp, ekin, epot, argon_box)
  !iszero(istep % md_sim.n_pstep) && return
  md_basic_print(md_sim, istep, temp, ekin, epot)
  !md_sim.savtraj && return
  traj_xyz = open("traj.xyz", "a")
  @printf(traj_xyz, "%d\nMD step = %d\n", md_sim.n_atoms, istep)
  for i in 1:md_sim.n_atoms
    @printf(traj_xyz, "Ar")
    @printf(traj_xyz, "%25.8f", pbc(argon_box.x[i], md_sim.len_box))
    @printf(traj_xyz, "%25.8f", pbc(argon_box.y[i], md_sim.len_box))
    @printf(traj_xyz, "%25.8f", pbc(argon_box.z[i], md_sim.len_box))
    @printf(traj_xyz, "\n")
  end
end

"""
    dist_n_p!(n, p, ch_first, ch_last, min_ch)

Distribute `n` atoms across `p` abstract compute units contiguously so that the total
workload is roughly evenly distributed to chunks of different sizes (with a minimal
size of `min_ch`). `ch_first` and `ch_last` are vectors containing the indices of the
first and last elements in the chunks, respectively.
"""
function dist_n_p!(n, p, ch_first, ch_last, min_ch)
  nn = n * (n - 1.0)
  for i in 1:p-1
    w = i * nn / p # workload for i compute units
    ch_last[ i  ] = max(floor(Int64, n - 0.5 * (1.0+sqrt(4*n*n-4*n-4*w+1))), min_ch)
    ch_first[i+1] = ch_last[i] + 1
  end
  ch_first[1] = 1
  ch_last[p]  = n
end

end
