#!/usr/bin/env python3
"""eta/s(T) and zeta/s(T) of a run from a model or a table, as the files MUSIC
reads with T_dependent_Shear_to_S_ratio 23 and T_dependent_zeta_over_s 23.

A parameter file asks for it with

    visc_dict = {
        'eta':  {'model': "eta_model_<sha>.json", 'model_sha256': "...",
                 'coordinates': {'eta_z1': 0.3, ...}},
        'zeta': {'table': "zeta_over_s.dat"},
        'T_grid_GeV': [0.10, 0.60],          # optional, this is the default
    }

Either of 'eta' and 'zeta' may be left out; that coefficient then keeps the
parametric form of music_dict.  A 'model' is a frozen model of eos_models.py
(the same bounded Gaussian process as for c_s^2: value = ceiling/(1 + e^phi),
spec key cs2_max = the ceiling, column_prefix e.g. "eta_z") or of
viscosity_models.py (that process in the QGP joined to a hadron-gas branch
below the crossover); a 'table' is a text file with columns T [GeV], value.  File names are looked up next to the
parameter file, then in the working directory (a grid worker gets them in the
job folder).

MUSIC's format (src/transport_coeffs.cpp, fixed in IFUSP MUSIC 56fbb41; before
that commit the reader gave zero viscosity without a message):
EOS/shear_1DGen.bin and EOS/bulk_1DGen.bin in MUSIC's working folder, each
exactly 100 pairs of float32 (T [GeV], value) on ONE uniform T grid shared by
both files, interpolated linearly and constant beyond the ends.  The curve is
therefore resampled on 100 nodes over T_grid_GeV, and held at its end values
outside the range the model or table covers.  Since IFUSP MUSIC b78d2ec the
curve of a file is used as given (before, eta/s was clipped at 0.5), and the
shear relaxation time is limited by shear_relax_time_max (the master sets
100 fm): a hadron-gas eta/s of order 1 needs both.

    viscosity_for_run.py <parameter file> <out dir>     write the files (check)
"""
import hashlib
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eos_models  # noqa: E402
import viscosity_models  # noqa: E402

N_NODES = 100  # fixed in MUSIC's reader
DEFAULT_GRID = (0.10, 0.60)  # GeV
FILES = {"eta": "shear_1DGen.bin", "zeta": "bulk_1DGen.bin"}
MUSIC_OPTION = {"eta": "T_dependent_Shear_to_S_ratio",
                "zeta": "T_dependent_zeta_over_s"}
RECORD = "viscosity_tables.txt"


def locate(name, param_dir):
    for cand in (name if os.path.isabs(name) else os.path.join(param_dir, name),
                 os.path.basename(name)):
        if os.path.isfile(cand):
            return os.path.abspath(cand)
    raise FileNotFoundError("viscosity input %s not found next to the "
                            "parameter file or in the working directory"
                            % name)


def sha256_of(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def curve(which, source, param_dir, Tn):
    """(T [GeV], value, description) of one coefficient; Tn are the nodes
    MUSIC will read (a model that can be evaluated anywhere is evaluated
    there)."""
    keys = set(source)
    if "model" in keys:
        unknown = keys - {"model", "model_sha256", "coordinates"}
        if unknown:
            raise ValueError("visc_dict['%s']: unknown keys %s"
                             % (which, sorted(unknown)))
        mpath = locate(source["model"], param_dir)
        digest = sha256_of(mpath)
        want = source.get("model_sha256")
        if want and want != digest:
            raise ValueError("%s: sha256 %s, the parameter file says %s"
                             % (mpath, digest, want))
        frozen = eos_models.load_frozen(mpath)
        if viscosity_models.is_blend(frozen):
            T = Tn
            value = viscosity_models.value_of(
                frozen, source.get("coordinates") or {}, Tn)
        else:
            z = eos_models.coordinates(frozen,
                                       source.get("coordinates") or {})
            T, value = eos_models.cs2_of(frozen, z)
        what = "model %s sha256 %s coordinates %s" % (
            os.path.basename(mpath), digest,
            json.dumps(source.get("coordinates") or {}, sort_keys=True))
    elif keys == {"table"}:
        tpath = locate(source["table"], param_dir)
        data = np.loadtxt(tpath, ndmin=2)
        if data.shape[1] < 2 or len(data) < 2:
            raise ValueError("%s: need columns T [GeV], value" % tpath)
        T, value = data[:, 0], data[:, 1]
        what = "table %s sha256 %s" % (os.path.basename(tpath),
                                       sha256_of(tpath))
    else:
        raise ValueError("visc_dict['%s'] needs 'model' (+ 'coordinates') "
                         "or 'table'" % which)
    T, value = np.asarray(T, float), np.asarray(value, float)
    if np.any(np.diff(T) <= 0):
        raise ValueError("visc_dict['%s']: T must increase" % which)
    if not np.all(np.isfinite(value)) or np.any(value < 0):
        raise ValueError("visc_dict['%s']: values must be finite and >= 0"
                         % which)
    return T, value, what


def nodes(visc_dict):
    lo, hi = [float(x) for x in visc_dict.get("T_grid_GeV", DEFAULT_GRID)]
    if not 0 < lo < hi:
        raise ValueError("visc_dict['T_grid_GeV'] must be [low, high], "
                         "0 < low < high")
    return np.linspace(lo, hi, N_NODES)


def check_keys(visc_dict):
    unknown = set(visc_dict) - {"eta", "zeta", "T_grid_GeV"}
    if unknown:
        raise ValueError("visc_dict: unknown keys %s" % sorted(unknown))
    if not set(visc_dict) & {"eta", "zeta"}:
        raise ValueError("visc_dict needs 'eta' and/or 'zeta'")


def write_tables(visc_dict, param_dir, out_dir):
    """Write MUSIC's files for the coefficients of visc_dict into out_dir and
    return {name: sha256}.  The text record viscosity_tables.txt holds the
    nodes as MUSIC will see them (float32) and where they came from."""
    check_keys(visc_dict)
    Tn = nodes(visc_dict)
    os.makedirs(out_dir, exist_ok=True)
    digests, columns, header = {}, [Tn.astype("<f4")], []
    for which in ("eta", "zeta"):
        if which not in visc_dict:
            continue
        T, value, what = curve(which, visc_dict[which], param_dir, Tn)
        # constant beyond the range of the source, as MUSIC is beyond the
        # nodes
        on_nodes = np.interp(Tn, T, value)
        pairs = np.column_stack([Tn, on_nodes]).astype("<f4")
        target = os.path.join(out_dir, FILES[which])
        pairs.tofile(target + ".tmp")
        os.replace(target + ".tmp", target)
        digests[FILES[which]] = sha256_of(target)
        columns.append(pairs[:, 1])
        header.append("%s/s: %s; source covers %.4f-%.4f GeV; %s sha256 %s"
                      % (which, what, T[0], T[-1], FILES[which],
                         digests[FILES[which]]))
    names = ["T[GeV]"] + [w + "/s" for w in ("eta", "zeta") if w in visc_dict]
    np.savetxt(os.path.join(out_dir, RECORD), np.column_stack(columns),
               fmt="%.7g", header="\n".join(header + [" ".join(names)]))
    return digests


def tables_for_run(visc_dict, param_file, model_parameters):
    """The files of a run, in model_parameters/MUSIC (generate_jobs.py links
    them into each event's MUSIC/EOS)."""
    return write_tables(visc_dict,
                        os.path.dirname(os.path.abspath(param_file)),
                        os.path.join(model_parameters, "MUSIC"))


def input_files(visc_dict, param_dir):
    """The model and table files a job must be shipped with."""
    return [locate(visc_dict[w][k], param_dir)
            for w in ("eta", "zeta") if w in visc_dict
            for k in ("model", "table") if k in visc_dict[w]]


def main():
    import runpy
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    param_file = os.path.abspath(sys.argv[1])
    visc = dict(runpy.run_path(param_file).get("visc_dict") or {})
    if not visc:
        sys.exit("%s: no visc_dict" % param_file)
    for name, digest in write_tables(visc, os.path.dirname(param_file),
                                     sys.argv[2]).items():
        print("%s  %s" % (digest, os.path.join(sys.argv[2], name)))


if __name__ == "__main__":
    main()
