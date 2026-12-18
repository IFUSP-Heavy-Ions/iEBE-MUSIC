#!/usr/bin/env python3
"""Check of sanitize_strings_file of codes/hydro_plus_UrQMD_driver.py: the
eta_s_0 = nan that 3dMCGlauber writes for a participant with tau_0 = 0.
Run: python3 tests/test_strings_nan.py (needs the driver's Python modules)"""
import os, sys, tempfile
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
# the driver imports the database readers, which generate_jobs.py puts next to it
for sub in ("codes", "utilities/3DMCGlauber_database", "utilities/IPGlasma_database"):
    sys.path.insert(0, os.path.join(ROOT, sub))
import hydro_plus_UrQMD_driver as driver

HEAD = ["# b = 0.59 fm Npart = 3 Ncoll = 2 Nstrings = 2\n",
        "# mass[GeV]  m_over_sigma[fm]  tau_form[fm]  tau_0[fm]  eta_s_0  x_perp[fm]  y_perp[fm]\n"]
GOOD = " 9.38e-01   2.06e-01   5.0e-01   1.25e-01   3.1e-01  -2.84e-02   2.74e-02\n"
REMNANT = " 9.38e-01   2.06e-01   5.0e-01   0.00000000e+00             -nan  -2.84e-02   2.74e-02\n"
BROKEN = " 9.38e-01   2.06e-01   5.0e-01   1.25e-01              nan  -2.84e-02   2.74e-02\n"

with tempfile.TemporaryDirectory() as tmp:
    name = os.path.join(tmp, "strings.dat")

    # a file without nan is not rewritten
    with open(name, "w") as f:
        f.writelines(HEAD + [GOOD, GOOD])
    before = open(name, "rb").read()
    assert driver.sanitize_strings_file(name) == 0
    assert open(name, "rb").read() == before

    # the nan of a tau_0 = 0 row becomes 0, every other field keeps its text;
    # a nan in a row with tau_0 > 0 stays, for MUSIC to refuse
    with open(name, "w") as f:
        f.writelines(HEAD + [GOOD, REMNANT, BROKEN, REMNANT])
    assert driver.sanitize_strings_file(name) == 2
    lines = open(name).readlines()
    assert lines[:3] == HEAD + [GOOD] and lines[4] == BROKEN
    for i in (3, 5):
        cols = lines[i].split()
        want = REMNANT.split()
        assert float(cols[4]) == 0.0 and "nan" not in lines[i]
        assert cols[:4] == want[:4] and cols[5:] == want[5:]
    # and a second pass finds nothing left to change
    assert driver.sanitize_strings_file(name) == 0

print("test_strings_nan: all checks passed")
