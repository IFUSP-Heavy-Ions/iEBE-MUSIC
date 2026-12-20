#!/usr/bin/env python3
"""Check of the collision width in MakeDictionaries.py: b-max follows the
width of the nucleon-nucleon collision profile (the design column
collision-width, or the template's trento_dict['collision-width']) when a
point has one and the nucleon width otherwise, and the writer of the TRENTo
input in config/parameters_dict_master.py leaves the key out when it is None.
Run: python3 tests/test_collision_width.py"""
import os
import re
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
import MakeDictionaries as md

row = {"WS_radius": "6.62", "WS_diffusiveness": "0.546", "beta_2": "0.05",
       "beta_3": "0.08", "sigma_plane": "0.02", "sigma_beta_3": "0.03",
       "beta_4": "-0.04", "nucleon-width": "1.1"}
plain = md.bmax_from_design(row, 7.0)
# no collision width: the nucleon width, as before the option
assert plain == md.bmax_from_design(row, 7.0, None)
# the nucleon width in the collision's place gives the same number
assert md.bmax_from_design(row, 7.0, 1.1) == plain
# the width enters linearly, and the nucleon width no longer matters
for cw in (0.45, 0.55, 0.65):
    b = md.bmax_from_design(row, 7.0, cw)
    assert abs((plain - b) - (1.1 - cw)) < 1e-12
    assert md.bmax_from_design(dict(row, **{"nucleon-width": "0.6"}), 7.0,
                               cw) == b

# the master: the key exists, defaults to None, and the writer skips None
master = open(os.path.join(ROOT, "config", "parameters_dict_master.py")).read()
assert re.search(r"^    'collision-width': None,$", master, re.M)
assert re.search(
    r'if key_name == "collision-width" and value is None:\s+'
    r'# absent from the file unless it is set\s+continue', master)
print("test_collision_width: all checks passed")
