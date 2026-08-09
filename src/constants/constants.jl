"""
    Constants

This module provides numerical and physical constants for molecular dynamics (MD)
simulation of liquid argon in a cubic box with periodic boundary conditions (PBC).

References

- A. Rahman, Correlations in the motion of atoms in liquid argon,
  Phys. Rev., Vol. 136, No. 2A, 19 Oct. 1964.
- E. Tiesinga et al. CODATA recommended values of the fundamental physical constants: 2018,
  Rev. Mod. Phys., Vol. 93, No. 2, April-June 2021.
- T. Prohaska et al. Standard atomic weights of the elements 2021 (IUPAC Technical Report),
  Pure Appl. Chem. 94(5), 573-600, 2022.
"""

module Constants

export K_xyz, K_NA, K_Boltzmann
export K_m, K_ρ, K_ε, K_σ, K_CUT, K_2mvv
export K_4ε, K_4ε_mi, K_σ12, K_12σ12, K_σ6, K_6σ6, K_2mvvi

const K_xyz       =    3                 # xyz in 3-dimension
const K_k         =    1.380649e-23      # Boltzmann constant in J·K⁻¹
const K_NA        =    6.02214076e23     # Avogadro constant in mol⁻¹
const K_kcal      = 4184.0               # 1 kcal = 4184 J
const K_Boltzmann = K_k * K_NA / K_kcal  # Boltzmann constant in kcal·mol⁻¹·K⁻¹
const K_m         =   39.95              # mass of argon atoms in g·mol⁻¹
const K_ρ         =    1.3954            # density of liquid argon in g·cm⁻³
const K_ε         =  120.0 * K_Boltzmann # ε for the LJ-potential in kcal·mol⁻¹
const K_σ         =    3.4               # σ for the LJ-potential in Ångstrom
const K_CUT       =   16.0               # cutoff radius in Ångstrom

#
# conversion factor for 2·m·v² (not ½·m·v²) in kcal/mol
#
# - 2         = 2.0
# - 1 g·mol⁻¹ = 10⁻³ kg·Nᴀ⁻¹
# - 1 Å       = 10⁻¹⁰ m
# - 1 fs      = 10⁻¹⁵ s
# - 1 kcal    = 4184 J
const K_2mvv  = 2.0 * 1.0e-3 * 1.0e-10 * 1.0e-10 * 1.0e15 * 1.0e15 / K_kcal

#
# constants for minimizing arithmetic operations
#
const K_4ε    = ( 4.0 * K_ε   ) #  4·ε
const K_4ε_mi = (K_4ε / K_m   ) #  4·ε/m
const K_σ12   = (       K_σ^12) #    σ¹²
const K_12σ12 = (12.0 * K_σ^12) # 12·σ¹²
const K_σ6    = (       K_σ^6 ) #    σ⁶
const K_6σ6   = ( 6.0 * K_σ^6 ) #  6·σ⁶
const K_2mvvi = 1.0 / K_2mvv    #  1/(2·m·v²)

end # module Constants
