---
title: vulcan.saturation
---

`saturation_pressure` takes a temperature in K and gives a pressure in dyn cm$^{-2}$, for the gases in `TABLES` and `LAWS`. The
[explanation](../../Explanations/condensation.md#saturation-vapor-pressures) has the source and the range of each curve.
`supersaturation` gives the density of a gas above its saturation density in cm$^{-3}$, which drives the growth and the evaporation of particles.

A gas in `TABLES` has a file `thermo/saturation/<gas>.csv` with 6 header lines, then rows with the temperature [K], log$_{10}$ of the pressure [Pa] and the heat of evaporation
[J kg$^{-1}$]. A gas in `LAWS` has a formula.

::: vulcan.saturation
    options:
      members:
        - saturation_pressure
        - supersaturation
        - TABLES
        - LAWS
      inherited_members: false
      show_source: true
      show_if_no_docstring: true
