#!/usr/bin/env python3
"""Check of set_grid_step of MakeDictionaries.py (--grid-step-per-width): for
every step the rule can give, TRENTo's own arithmetic, ceil(2 grid-max /
grid-step) in double precision (trento/src/event.cxx), must give the cell
count written for MUSIC; otherwise the driver stops the run.
Run: python3 tests/test_grid_step.py"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                ".."))
import MakeDictionaries as md

n = lowered = 0
for half in (10.0, 15.0, 20.0, 25.0):
    for k in range(100, 501):
        dx = k/1000.0
        cfg = {"trento_dict": {"nucleon-width": dx, "grid-max": half},
               "free_streaming_dict": {}, "music_dict": {}}
        md.set_grid_step(cfg, (1.0, 0.05, 1.0))
        t, f, m = cfg["trento_dict"], cfg["free_streaming_dict"], cfg["music_dict"]
        assert t["grid-step"] == dx == f["grid_step"]
        cells = m["Grid_size_in_x"]
        assert cells == m["Grid_size_in_y"] and cells % 2 == 0
        # what TRENTo does with the two numbers, as it reads them from text
        g, s = float(repr(t["grid-max"])), float(repr(t["grid-step"]))
        assert int(math.ceil(2.*g/s)) == cells, (half, dx, g, cells)
        # the box covers the template's half-width and is not a cell larger
        assert cells*dx/2 >= half - 1e-9 and (cells - 2)*dx/2 < half
        # the three codes get the same half-width, within 2e-6 fm of the cells'
        assert f["grid_max"] == t["grid-max"]
        assert m["X_grid_size_in_fm"] == m["Y_grid_size_in_fm"] == round(2*g, 6)
        assert -1e-9 <= cells*dx/2 - g < 2.5e-6
        n += 1
        lowered += cells*dx/2 - g > 5e-7
assert lowered > 0   # the case exists (0.177 fm at 20 fm is one)
print("test_grid_step: all checks passed (%d steps, half-width lowered by "
      "1e-6 fm in %d)" % (n, lowered))
