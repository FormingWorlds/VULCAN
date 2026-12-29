"""
----

Physical constants in cgs units, except `hc` in erg nm.

Values taken from the [astropy package](http://docs.astropy.org/en/stable/index.html).

----
"""

from __future__ import annotations

kb = 1.38064852e-16  # Boltzmann constant (erg K^-1)
Navo = 6.02214086e23  # Avogadro's number
# The universal gas constant R = kb * Navo and the specific gas constant = R_uni/molar mass)

hc = 1.98644582e-9  # Planck constant times the light speed (erg nm)
au = 1.49597871e13  # Astronomical Unit (cm)
r_sun = 6.957e10  # solar radius (cm)
r_jup = 7.1492e9  # Jupiter equatorial radius (cm)
ag0 = 0  # the asymmetry factor in RT (0 for isotropic scattering)

spacer = '-' * 65
