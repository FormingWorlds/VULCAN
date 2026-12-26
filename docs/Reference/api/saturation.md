---
title: vulcan.saturation
---

`saturation_pressure` takes a temperature in K and gives a pressure in dyn cm$^{-2}$, for the gases in `TABLES` and `LAWS`. The
[explanation](../../Explanations/condensation.md#saturation-vapor-pressures) has the source and the range of each curve, and
`thermo/saturation/` the files.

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
