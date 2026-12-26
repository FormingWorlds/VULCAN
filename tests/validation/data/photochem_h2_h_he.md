# H2, H and He at 2000 K in the code Photochem

`photochem_h2_h_he_eddy.csv` and `photochem_h2_h_he_molecular.csv` hold the steady state of a closed
column from Photochem 0.9.3 (Wogan et al. 2023, https://doi.org/10.3847/PSJ/aced83), class
`EvoAtmosphere`, which solves for number densities at fixed heights. `tests/test_mixing_law.py` reads
them.

- Grid: 100 layers of 4.2e6 cm at 2000 K, with a gravity of 2000 cm s-2 at the bottom of a planet with
  a radius of 1e11 cm.
- Start: H2 0.85 and He 0.15 by number, 1e4 dyn cm-2 at the bottom. No flux at either end, no light.
- Reactions: H2 + M -> H + H + M with 1e-18 cm3 s-1 and H + H + M -> H2 + M with 1e-32 cm6 s-1.
- Masses: H 1.0, H2 2.0, He 4.0 g/mol.
- Mixing: K = 1e10 cm2 s-1 (eddy) and 3e7 cm2 s-1 (molecular). Photochem also has molecular diffusion in
  both runs, with the coefficient 1.52e18 (1/m_i + 1/mu)^0.5 T^0.5 / n cm2 s-1. For H in the top layer
  this is 0.1 % of K in the first run and 38 % of K in the second.
- Relative tolerance 1e-8; a run ends at the first step after 1e11 s.

Columns: height and height of the layer [cm], temperature [K], K [cm2 s-1], gravity [cm s-2], number
densities [cm-3], pressure from the weight above and from n k T [dyn cm-2], mean molar mass [g/mol].
