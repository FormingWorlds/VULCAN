---
title: vulcan.water_hold
---

Rule 1 of [held water](../../Explanations/held_water.md) is one operation in the code. It adds the change of the held layers to the layer below,
each weighted by its height, and sets the change of the held layers to zero. The same operation acts on the tendency (the change of each density
per second) and on the matrix of the solver.

::: vulcan.water_hold
    options:
      members:
        - WaterHold
        - check_hold_config
        - cloud_layers
        - layer_heights
        - FREE_ERROR
        - MAX_ERROR
        - MAX_PRESSURE
        - MAX_WATER
        - P_ROUND
        - ROUND_OFF
        - WARN_CHANGE
        - WARN_DRIFT
      inherited_members: false
      show_source: true
      show_if_no_docstring: true
