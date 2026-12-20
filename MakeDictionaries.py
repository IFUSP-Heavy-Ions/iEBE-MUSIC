#!/usr/bin/env python3
"""Generate one parameter dictionary per design-point row.

The script reads the design matrix in the repository root (default: ./design),
uses the realistic TRENTo template as the base configuration, and writes one
folder per design point named DesignPoint1, DesignPoint2, ... under the current
working directory. Each folder contains a generated Python parameter file named
parameter_dictionary_design_point_{k}.py with k = 1, 2, 3, ...

Usage:
    python3 MakeDictionaries.py
    python3 MakeDictionaries.py design
    python3 MakeDictionaries.py --design /path/to/design --start-design-point 1 --end-design-point 250

Design-matrix columns (csv.DictReader; every one is required unless noted):

    WS_radius, WS_diffusiveness, beta_2, gamma, beta_3
        Woods-Saxon radius [fm], diffusiveness [fm], quadrupole deformation,
        triaxiality [deg], octupole deformation (magnitude).
    beta_4             optional; hexadecapole deformation (the Y_40 term of the
                       Isobar-Sampler, signed: unlike beta_3 its sign is not a
                       rotation).  Without the column the dictionaries carry
                       no beta_4 key and the sampler uses 0.
    sigma_k            standard deviation of the gamma-distributed nucleon
                       weight gamma_i (arXiv:2011.01430's fluctuation axis).
                       Converted here to TRENTo's `fluctuation` k = 1/sigma_k^2.
                       A `fluctuation` column (k itself) is still accepted and
                       used only when `sigma_k` is absent.
    nucleon-width      w [fm]
    collision-width    optional; Gaussian width [fm] of the nucleon-nucleon
                       collision profile (trento_dict['collision-width']).
                       With it, or with the key set in the template, the
                       nucleus-nucleus cross section and b-max follow this
                       width, and nucleon-width is only the width over which
                       a participant deposits (it still sets the grid step).
                       Without either, nucleon-width does both.
    normalization      optional; TRENTo energy-deposition normalization, defaults
                       to the template's 5.73
    reduced-thickness  TRENTo reduced thickness
    tau                tau_0 and the free-streaming time [fm/c]
    beta_max           optional; support of the bounded beta_2 draw, defaults to
                       the template value or 0.5 if the template has none
    number_nucleons    optional; mass number A, defaults to the template value
    correlation_length, correlation_strength
                       optional; step-function short-range correlation of
                       the nucleon sampler: range [fm] and depth (-1 is a
                       hard core, 0 none); default to the template's values
    correlation_volume optional, instead of correlation_length; the
                       sampler's volume of the correlation,
                       (4 pi / 3) correlation_strength correlation_length^3
                       [fm^3], negative for a repulsive core (-2.14 for a
                       hard core of 0.8 fm).  The length written to the
                       dictionary follows from it and the depth (column or
                       template), so a design can be uniform in the excluded
                       volume.  0 means no correlation: depth 0 is written.
    cross-section      optional; TRENTo inelastic nucleon-nucleon cross-section
                       sigma_NN [fm^2], a campaign constant (4.23 = 42.3 mb at
                       200 GeV, 6.8 = 68 mb at ~5 TeV); defaults to the template
    shear_viscosity_3_eta_over_s_T_kink_in_GeV, ..._low_T_slope_in_GeV,
    ..._high_T_slope_in_GeV, ..._at_kink
                       T_eta, a_low, a_high, (eta/s)_kink
    shear_relax_time_factor    b_pi = T tau_pi/(eta/s)
    bulk_viscosity_3_max, bulk_viscosity_3_T_peak_in_GeV,
    bulk_viscosity_3_width_in_GeV, bulk_viscosity_3_lambda_asymm
                       (zeta/s)_max, T_zeta, w_zeta, lambda_zeta. These CSV
                       columns are written to the master as
                       bulk_viscosity_3_zeta_over_s_*; the names must match
                       config/parameters_dict_master.py exactly, because the
                       user dict is merged with dict.update() and a misspelt key
                       is carried along unused while the master default wins.
    T_freeze           freeze-out temperature [GeV]
    deltaf_newRTA_gamma  optional; exponent gamma of the energy dependence of
                       the relaxation time in the RTA delta f of iSS
                       (bulk_deltaf_kind 31), 0 <= gamma <= 1.5.  With this
                       column every design point is particlized once, with its
                       own gamma (model name `RTA`), unless --deltaf-models
                       says otherwise.

Tabulated equation of state (MUSIC EOS_to_use 24, docs/chain.md): optional
columns EOS_gp_sample (s0, s1, ... or just the number), EOS_gp_type (hrg, pwr,
w), EOS_gp_l, EOS_gp_sigma, T_sw [MeV], gp_type (constrained, unconstrained,
training), EOS_gp_mean select the table per design point; any of them switches
the design point to EOS_to_use 24.  The tables themselves stay outside the
chain: --eos-gp-dir sets control_dict['EOS_gp_dir'], the folder that holds
EOS-gp/.

Equation of state built per design point (--eos-model, codes/eos_builder):
MUSIC reads a table made for each run from a speed of sound c_s^2(T) above
the switching temperature (always T_freeze) and, below it, the hadron gas of
the list iSS samples.  --eos-model takes a model spec (or an already frozen
model, see codes/eos_builder/eos_models.py); the model is frozen once into
<output dir>/eos_model_<sha256 prefix>.json and every design point gets
eos_dict = {'cs2_model': that file, 'cs2_model_sha256': ..., 'coordinates':
{its design columns}}.  The model names its design columns (e.g. eos_z1 ...
eos_zK, or eos_seed); they must all be present.  The table itself is built
when the job is generated (generate_jobs.py), or beforehand with
codes/eos_builder/eos_for_run.py prebuild, which the submit files then ship.

Viscosities from models (--eta-model, --zeta-model,
codes/eos_builder/viscosity_for_run.py): eta/s(T) and/or zeta/s(T) of each
design point from a frozen model of the same kind (a bounded Gaussian process
in its Karhunen-Loeve coordinates; spec key cs2_max is the ceiling of the
curve and column_prefix names the design columns, e.g. eta_z and zeta_z), or
from a model of codes/eos_builder/viscosity_models.py (that process in the QGP
joined to a hadron-gas branch; two more columns, the hadronic amplitude and
the midpoint of the joining window in GeV, e.g. eta_za and eta_Tm).
The model is frozen into <output dir>/eta_model_<sha256 prefix>.json (or
zeta_model_...) and every design point gets visc_dict = {'eta': {'model':
that file, 'model_sha256': ..., 'coordinates': {its design columns}}, ...}
plus music_dict's options 23, which read the files generate_jobs.py writes.
The parametric columns of that coefficient (shear_viscosity_3_*, or
bulk_viscosity_3_*) are then not needed and must be absent from the design;
shear_relax_time_factor is still required.
    particle_list      optional; iSS's hadron list: 0 (the afterburner's
                       list) or 21 (PDG2021+); sets iss_dict['particle_list'],
                       so the EoS's hadron gas follows it

Grid spacing that follows the nucleon width (--grid-step-per-width C,MIN,MAX):
every design point gets dx = C * nucleon-width, limited to [MIN, MAX] fm and
rounded to 0.001 fm, for TRENTo, the free streaming and MUSIC alike; the
template's half-width is rounded up to a whole number of cells.  The
discretisation error of v_n follows dx / w (checked for Pb-Pb at
dx / w = 0.13-1.0: below 1 % up to about 0.36), so a fixed ratio keeps it
uniform over the design and saves hydro time at large w.  Without the
option the template's spacing is used at every design point.

Hydro box per event, fitted per design point (--box-rules FILE): FILE is the
output of scripts/fit_box_rules.py, a "lnmult" rule of the driver
(half-width = max(R999 + floor_offset, a + b ln(mult) + n_sigma sigma) + pad)
with one (a, b, sigma) per design point in "by_point" and a wide "default".
Each dictionary gets control_dict['adaptive_grid'] = True and its own
control_dict['adaptive_grid_coeffs'] (its entry as the rule's "default",
labelled point:<k> in the event's grid_extent file; points without an entry
keep the file's default).  The file names the design it was fitted for
("design_md5"); another design is refused.  Without the option the
template's box settings are used.

Viscous corrections at particlization (--deltaf-models): every hydro surface
is particlized once per model, with the same seeds, into the group
deltaf_<name> of the event file.  Without the option (and without a
deltaf_newRTA_gamma column) the template's list is used, Grad22,CE,PTB.
    Grad22, CE, PTB    22-moment, Chapman-Enskog, Pratt-Torrieri-Bernhard
    RTA                RTA delta f with gamma from the design column
    RTA<nnn>           RTA delta f with gamma = nnn/100 at every design point,
                       e.g. RTA000, RTA050, RTA100, RTA150
    none               one particlization with iss_dict as it is, results at
                       the top level of the event file
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import pprint
import re
from pathlib import Path
import runpy

DEFAULT_DESIGN_NAME = "design"


def default_template_config() -> dict:
    """Return a built-in realistic template configuration.

    The script can run in arbitrary directories without a repo checkout because the
    default behavior is based on this embedded template instead of a repository file.
    """
    return {
        "control_dict": {
            "initial_state_type": "TRENTo",
            "walltime": "20:00:00",
            "afterburner_type": "decay",
            "save_hydro_surfaces": False,
            "save_UrQMD_files": False,
            # each hydro surface is particlized once per delta f model, with
            # the same seeds; results in spvn_results_<id>/deltaf_<name>
            "deltaf_models": {
                "Grad22": {"deltaf_model": 0, "bulk_deltaf_kind": 20},
                "CE": {"deltaf_model": 0, "bulk_deltaf_kind": 21},
                "PTB": {"deltaf_model": 1, "bulk_deltaf_kind": 21},
            },
        },
        "isobars_conf_dict_target": {
            "isobar_samples": {
                "description":
                    "Options for the isobar nucleon-position samples",
                "number_configs": {
                    "description": "Number of configurations to be sampled.",
                    "value": 1
                },
                "number_nucleons": {
                    "description": "Mass number A of the nuclei.",
                    "value": 96
                },
                "seed_source": {
                    "description":
                        "Nucleon seeds: 'philox' (deterministic, no file) or 'file' (HDF5 pool).",
                    "value":
                        "philox"
                },
                "master_seed": {
                    "description":
                        "Master seed for the philox source. Never change once events exist.",
                    "value":
                        8675309
                },
                "pool_modulus": {
                    "description": "Size of the virtual nucleus pool, 2**32.",
                    "value": 4294967296
                },
                "output_path": {
                    "description": "Output directory where to save",
                    "dirname": "nuclei_target"
                },
                "number_of_parallel_processes": {
                    "description":
                        "Number of processes to compute in parallel.",
                    "value":
                        -1
                },
            },
            "isobar_properties": {
                "description": "Nuclear properties of isobars to be sampled.",
                "isobar1": {
                    "isobar_name": "target",
                    "WS_radius": {
                        "description": "Woods-Saxon radius parameter R",
                        "value": 6.38
                    },
                    "WS_diffusiveness": {
                        "description": "Woods-Saxon diffusiveness parameter a",
                        "value": 0.535
                    },
                    "beta_2": {
                        "description": "Quadrupolar deformation",
                        "value": 0.0
                    },
                    "gamma": {
                        "description": "Quadrupolar deformation angle (rad)",
                        "value": 0.0
                    },
                    "beta_3": {
                        "description": "Octupolar deformation",
                        "value": 0.0
                    },
                    "correlation_length": {
                        "description": "Short-range correlation length (fm)",
                        "value": 0.4
                    },
                    "correlation_strength": {
                        "description": "Short-range correlation strength",
                        "value": 0.0
                    },
                },
            },
        },
        "isobars_conf_dict_projectile": {
            "isobar_samples": {
                "description":
                    "Options for the isobar nucleon-position samples",
                "number_configs": {
                    "description": "Number of configurations to be sampled.",
                    "value": 1
                },
                "number_nucleons": {
                    "description": "Mass number A of the nuclei.",
                    "value": 96
                },
                "seed_source": {
                    "description":
                        "Nucleon seeds: 'philox' (deterministic, no file) or 'file' (HDF5 pool).",
                    "value":
                        "philox"
                },
                "master_seed": {
                    "description":
                        "Master seed for the philox source. Never change once events exist.",
                    "value":
                        8675309
                },
                "pool_modulus": {
                    "description": "Size of the virtual nucleus pool, 2**32.",
                    "value": 4294967296
                },
                "output_path": {
                    "description": "Output directory where to save",
                    "dirname": "nuclei_projectile"
                },
                "number_of_parallel_processes": {
                    "description":
                        "Number of processes to compute in parallel.",
                    "value":
                        -1
                },
            },
            "isobar_properties": {
                "description": "Nuclear properties of isobars to be sampled.",
                "isobar1": {
                    "isobar_name": "projectile",
                    "WS_radius": {
                        "description": "Woods-Saxon radius parameter R",
                        "value": 6.38
                    },
                    "WS_diffusiveness": {
                        "description": "Woods-Saxon diffusiveness parameter a",
                        "value": 0.535
                    },
                    "beta_2": {
                        "description": "Quadrupolar deformation",
                        "value": 0.0
                    },
                    "gamma": {
                        "description": "Quadrupolar deformation angle (rad)",
                        "value": 0.0
                    },
                    "beta_3": {
                        "description": "Octupolar deformation",
                        "value": 0.0
                    },
                    "correlation_length": {
                        "description": "Short-range correlation length (fm)",
                        "value": 0.4
                    },
                    "correlation_strength": {
                        "description": "Short-range correlation strength",
                        "value": 0.0
                    },
                },
            },
        },
        "trento_dict": {
            "type": "self",
            "projectile": [
                "nuclei_target/target.hdf", "nuclei_projectile/projectile.hdf"
            ],
            "number-events": 1,
            "quiet": False,
            "output": "initial_condition",
            "reduced-thickness": 0.0,
            # k, the gamma shape parameter of the nucleon weights. It is derived
            # from the design matrix's sigma_k as k = 1/sigma_k**2; the value
            # here is only a placeholder for a bare template run.
            "fluctuation": 1.0,
            "nucleon-width": 0.5,
            "cross-section": 4.23,
            "normalization": 5.73,
            "b-min": 0,
            "b-max": 0.75,
            "grid-max": 15.0,
            "grid-step": 0.2,
        },
        "free_streaming_dict": {
            "tau": 1.0,
            "grid_max": 15.0,
            "grid_step": 0.2,
        },
        "music_dict": {
            "beastMode": 2,
            # 9: full free-streaming T^munu (e, u^mu, pi^munu, Pi); 92 was
            # e only, which discarded the flow and ~17% of the energy
            "Initial_profile": 9,
            "s_factor": 1.0,
            "Initial_time_tau_0": 1.0,
            "Delta_Tau": 0.005,
            "X_grid_size_in_fm": 30.0,
            "Y_grid_size_in_fm": 30.0,
            "Grid_size_in_x": 150,
            "Grid_size_in_y": 150,
            "boost_invariant": 1,
            "EOS_to_use": 9,
            "quest_revert_strength": 1.0,
            "Viscosity_Flag_Yes_1_No_0": 1,
            "Include_Shear_Visc_Yes_1_No_0": 1,
            "T_dependent_Shear_to_S_ratio": 3,
            "shear_viscosity_3_eta_over_s_T_kink_in_GeV": 0.18,
            "shear_viscosity_3_eta_over_s_low_T_slope_in_GeV": -1.0,
            "shear_viscosity_3_eta_over_s_high_T_slope_in_GeV": 0.0,
            "shear_viscosity_3_eta_over_s_at_kink": 0.12,
            "shear_relax_time_factor": 5.0,
            "Include_Bulk_Visc_Yes_1_No_0": 1,
            "T_dependent_zeta_over_s": 3,
            "bulk_viscosity_3_zeta_over_s_max": 0.1,
            "bulk_viscosity_3_zeta_over_s_T_peak_in_GeV": 0.18,
            "bulk_viscosity_3_zeta_over_s_width_in_GeV": 0.05,
            "bulk_viscosity_3_zeta_over_s_lambda_asymm": 0.0,
            "Include_second_order_terms": 1,
            "Include_vorticity_terms": 0,
            "use_eps_for_freeze_out": 0,
            "T_freeze": 0.12,
            "N_freeze_out": 1,
        },
        "iss_dict": {
            "hydro_mode": 1,
            "include_deltaf_shear": 1,
            "include_deltaf_bulk": 1,
            "bulk_deltaf_kind": 21,
            "sample_upto_desired_particle_number": 1,
            "number_of_particles_needed": 100000,
            "local_charge_conservation": 0,
            "global_momentum_conservation": 0,
        },
        "hadronic_afterburner_toolkit_dict": {
            "event_buffer_size": 100000,
            "compute_correlation": 0,
            "flag_charge_dependence": 0,
            "compute_corr_rap_dep": 0,
            "resonance_weak_feed_down_flag": 1,
            # bin edges pT_min + i (pT_max - pT_min)/npT: 0.05 GeV bins, so
            # every experimental cut in use (0.15, 0.2, 0.3, 0.5, 2, 3, 5) is
            # an edge
            "pT_min": 0.0,
            "pT_max": 5.0,
            "npT": 100,
            "rap_min": -1.0,
            "rap_max": 1.0,
            "rap_type": 1,
            "vn_rapidity_dis_pT_min": 0.2,
            "vn_rapidity_dis_pT_max": 2.0,
        },
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "design",
        nargs="?",
        type=Path,
        default=None,
        help=
        "Path to the design matrix file. Defaults to ./design in the working directory.",
    )
    parser.add_argument(
        "--design",
        dest="design_flag",
        type=Path,
        default=None,
        help="Alternative flag form for the design matrix path.",
    )
    parser.add_argument(
        "--template",
        type=Path,
        default=None,
        help=
        "Path to the template parameter file. Defaults to the realistic template in this repo.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help=
        "Directory in which to create DesignPointN folders. Defaults to the current working directory.",
    )
    parser.add_argument(
        "--start-design-point",
        type=int,
        default=1,
        help="First design-point number to generate, inclusive.",
    )
    parser.add_argument(
        "--end-design-point",
        type=int,
        default=None,
        help=
        "Last design-point number to generate, inclusive. Defaults to the final row.",
    )
    parser.add_argument(
        "--deltaf-models",
        default=None,
        help="Comma-separated viscous corrections to particlize every surface "
        "with: Grad22, CE, PTB, RTA (gamma from the design column "
        "deltaf_newRTA_gamma), RTA<nnn> (gamma = nnn/100), or 'none'. "
        "Default: the template's list, or RTA if the design has the column.",
    )
    parser.add_argument(
        "--eos-model",
        type=Path,
        default=None,
        help="Speed-of-sound model of the per-design-point EoS (a spec or a "
        "frozen model, codes/eos_builder/eos_models.py); its design columns "
        "become each point's eos_dict['coordinates'].",
    )
    parser.add_argument(
        "--eta-model",
        type=Path,
        default=None,
        help="Model of eta/s(T) (a spec or a frozen model, "
        "codes/eos_builder/eos_models.py or viscosity_models.py); its "
        "design columns become each "
        "point's visc_dict['eta']['coordinates'] and replace the "
        "shear_viscosity_3_* columns.",
    )
    parser.add_argument(
        "--zeta-model",
        type=Path,
        default=None,
        help="Model of zeta/s(T), as --eta-model; replaces the "
        "bulk_viscosity_3_* columns.",
    )
    parser.add_argument(
        "--grid-step-per-width",
        default=None,
        metavar="C,MIN,MAX",
        help="Grid spacing dx = C * nucleon-width, limited to [MIN, MAX] fm, "
        "at every design point (e.g. 0.35,0.15,0.40). Default: the "
        "template's spacing.",
    )
    parser.add_argument(
        "--box-rules",
        type=Path,
        default=None,
        help="Per-design-point coefficients of the per-event hydro box "
        "(scripts/fit_box_rules.py); switches the adaptive box on.",
    )
    parser.add_argument(
        "--eos-gp-dir",
        default=None,
        help="Folder holding EOS-gp/ (tables of MUSIC's EOS_to_use 24); "
        "written to control_dict['EOS_gp_dir'].",
    )
    args = parser.parse_args()
    if args.design_flag is not None:
        args.design = args.design_flag
    return args


def find_template_path(template_arg: Path | None, cwd: Path) -> Path | None:
    if template_arg is not None:
        template_path = template_arg.resolve()
        if not template_path.exists():
            raise FileNotFoundError(f"Template file not found: {template_path}")
        return template_path

    candidates = [
        cwd/"parameters_dict_user_TRENTo_realistic.py",
        cwd/"config"/"design_points"/"parameters_dict_user_TRENTo_realistic.py",
    ]

    repo_root = Path(__file__).resolve().parent
    candidates.extend([
        repo_root/"config"/"design_points"
        /"parameters_dict_user_TRENTo_realistic.py",
        repo_root/"parameters_dict_user_TRENTo_realistic.py",
    ])

    for candidate in candidates:
        if candidate.exists():
            return candidate.resolve()

    return None


def find_design_path(design_arg: Path | None, cwd: Path) -> Path:
    if design_arg is not None:
        return design_arg.resolve()

    candidate = cwd/DEFAULT_DESIGN_NAME
    if candidate.exists():
        return candidate.resolve()

    raise FileNotFoundError(
        f"Could not locate the design matrix at {candidate}. Use --design to provide the path explicitly."
    )


def load_template(template_path: Path | None):
    if template_path is None:
        return default_template_config()

    ns = runpy.run_path(str(template_path))
    # Keep only the variables defined in the template file; they are required by the generated dictionaries.
    return ns


# sigma_NN [fm^2] at which the b_max expression below was set up (the
# template's 200 GeV value).  At another sigma_NN, b_max moves with the
# nucleon-nucleon interaction range sqrt(sigma_NN/pi).
SIGMA_NN_REF = 4.23


def bmax_from_design(row: dict[str, str],
                     sigma_nn: float = SIGMA_NN_REF,
                     collision_width: float | None = None) -> float:
    """Compute the TRENTo maximum impact parameter from the design-point values.

    This follows the exact design expression:

        b_max = 1.789 * sqrt{ R^2 * [1 + (7/(4*pi)) * (beta_2^2 + beta_3^2
                                                       + beta_4^2)]
        + (7*pi^2/3) * a^2 } + w + 0.5
        + sqrt(sigma_NN/pi) - sqrt(4.23 fm^2/pi)

    The last term is zero at the 200 GeV sigma_NN the expression was tuned at.
    A larger sigma_NN makes nucleons collide at larger separation, so without it
    more of sigma_inel lies beyond b_max: at 6.8 fm^2 (A=76, ~5 TeV) the share
    below b_max fell from 0.79-0.92 to 0.75-0.90, and the term (+0.31 fm)
    restores it.

    where R is WS_radius, a is WS_diffusiveness, and w is the width of the
    nucleon-nucleon collision profile: `collision_width` when the point has one
    (trento_dict['collision-width']), nucleon-width otherwise. Note the
    deformation coefficient is 7/(4*pi) = 0.557, not 7*pi/4 = 5.50: the harmonic
    mean-square of the deformation enters the radius squared, so the coefficient has
    to be much less than one. 7*pi/4 (which an earlier draft of this docstring
    carried) would give b_max = 23 fm at the all-max corner and roughly double the
    cost of every batch.

    The deformation entering the formula is the *largest* one the design point will
    actually realise, not the mean: the plane-form fluctuation and the beta_3
    width are per-configuration draws, and at the all-max corner the realised
    beta_2 reaches 0.66 against a design value of 0.5 (0.68 if both components of
    the plane draw sit at +2 sigma, which the 0.5 fm constant below absorbs).
    Using the mean alone makes b_max short there, which biases the most peripheral
    events of exactly the design points where deformation matters most. Each width
    is added at 2 sigma.
    """
    R = float(row["WS_radius"])
    a = float(row["WS_diffusiveness"])
    w = (float(row["nucleon-width"])
         if collision_width is None else float(collision_width))
    beta_2 = float(row["beta_2"]) + 2.0*f_sigma(row, "sigma_plane")
    beta_3 = float(row["beta_3"]) + 2.0*f_sigma(row, "sigma_beta_3")

    # beta_4 (optional column) has no event-by-event width
    beta_4 = f_sigma(row, "beta_4")

    deformation_term = (7.0/(4.0*math.pi))*(beta_2**2 + beta_3**2 + beta_4**2)
    bmax = 1.789*math.sqrt(R**2*(1.0 + deformation_term) + (7.0*math.pi**2/3.0)*
                           (a**2)) + w + 0.5
    bmax += math.sqrt(sigma_nn/math.pi) - math.sqrt(SIGMA_NN_REF/math.pi)
    return bmax


def set_target_and_projectile_shapes(config: dict, row: dict[str, str]) -> None:
    for section_name in ("target", "projectile"):
        if section_name == "target":
            section = config["isobars_conf_dict_target"]["isobar_properties"][
                "isobar1"]
        else:
            section = config["isobars_conf_dict_projectile"][
                "isobar_properties"]["isobar1"]

        section["WS_radius"]["value"] = float(row["WS_radius"])
        section["WS_diffusiveness"]["value"] = float(row["WS_diffusiveness"])
        section["beta_2"]["value"] = float(row["beta_2"])
        # The design matrix documents gamma in degrees (the prior is [0, 60] deg,
        # the sampler's fundamental domain), but the sampler's `gamma` key is in
        # radians everywhere. Passing the degrees straight through turns 60 into
        # 60 rad and silently scrambles the triaxiality axis.
        section["gamma"]["value"] = math.radians(float(row["gamma"]))
        section["beta_3"]["value"] = float(row["beta_3"])
        if str(row.get("beta_4", "")).strip():
            section["beta_4"] = {
                "description": "Hexadecapole deformation (Y_40), signed",
                "value": float(row["beta_4"])
            }


def update_template_values(config: dict, row: dict[str, str],
                           viscosity_models=()) -> None:
    # Keep the same dictionary structure and defaults as the realistic template.
    set_target_and_projectile_shapes(config, row)

    free_stream = config["free_streaming_dict"]
    music = config["music_dict"]
    trento = config["trento_dict"]

    free_stream["tau"] = float(row["tau"])
    music["Initial_time_tau_0"] = float(row["tau"])

    # design file values for all TRENTo and hydro parameters
    trento["reduced-thickness"] = float(row["reduced-thickness"])
    # TRENTo's `fluctuation` is k, the *shape* parameter of the gamma
    # distribution that weights each nucleon (gamma_param_unit_mean(k): unit
    # mean, variance 1/k, so standard deviation 1/sqrt(k)). The JETSCAPE design
    # axis is sigma_k, the standard deviation of that same gamma, so
    #     k = 1 / sigma_k**2
    # exactly. arXiv:2011.01430 varies sigma_k over [0.3, 2.0], which maps to
    # k in [0.25, 11.1]. Either column is accepted; sigma_k wins if both exist
    # because it is the parameter with the physical meaning.
    if "sigma_k" in row:
        sigma_k = float(row["sigma_k"])
        if sigma_k <= 0.0:
            raise ValueError(f"sigma_k must be positive, got {sigma_k}")
        trento["fluctuation"] = 1.0/sigma_k**2
        print(f"  sigma_k = {sigma_k:.4f} -> TRENTo fluctuation k = "
              f"{trento['fluctuation']:.4f}")
    else:
        trento["fluctuation"] = float(row["fluctuation"])
    trento["nucleon-width"] = float(row["nucleon-width"])
    # TRENTo normalization, the paper's overall multiplicity scale. It used to be
    # frozen at the template's 5.73, which made the single most important design
    # axis unreachable from the design matrix.
    if str(row.get("normalization", "")).strip():
        trento["normalization"] = float(row["normalization"])
    # sigma_NN sets the collision energy as far as TRENTo is concerned; the
    # template's 4.23 fm^2 is the 200 GeV value, so an LHC-energy design carries
    # its own (constant) column.
    if str(row.get("cross-section", "")).strip():
        trento["cross-section"] = float(row["cross-section"])
    # A collision profile of its own: from the design column, or the value the
    # template fixes for every point.
    if str(row.get("collision-width", "")).strip():
        trento["collision-width"] = float(row["collision-width"])
    collision_width = trento.get("collision-width")
    if collision_width is not None and float(collision_width) <= 0.0:
        raise ValueError(
            f"collision-width must be positive, got {collision_width}")
    trento["b-max"] = bmax_from_design(
        row, float(trento.get("cross-section", SIGMA_NN_REF)),
        collision_width)

    if "eta" not in viscosity_models:
        music["shear_viscosity_3_eta_over_s_T_kink_in_GeV"] = float(
            row["shear_viscosity_3_eta_over_s_T_kink_in_GeV"])
        music["shear_viscosity_3_eta_over_s_low_T_slope_in_GeV"] = float(
            row["shear_viscosity_3_eta_over_s_low_T_slope_in_GeV"])
        music["shear_viscosity_3_eta_over_s_high_T_slope_in_GeV"] = float(
            row["shear_viscosity_3_eta_over_s_high_T_slope_in_GeV"])
        music["shear_viscosity_3_eta_over_s_at_kink"] = float(
            row["shear_viscosity_3_eta_over_s_at_kink"])
    music["shear_relax_time_factor"] = float(row["shear_relax_time_factor"])

    # CSV columns keep their historical short names; the master expects the
    # bulk_viscosity_3_zeta_over_s_* spelling, and a mismatch here is silent.
    if "zeta" not in viscosity_models:
        music["bulk_viscosity_3_zeta_over_s_max"] = float(
            row["bulk_viscosity_3_max"])
        music["bulk_viscosity_3_zeta_over_s_T_peak_in_GeV"] = float(
            row["bulk_viscosity_3_T_peak_in_GeV"])
        music["bulk_viscosity_3_zeta_over_s_width_in_GeV"] = float(
            row["bulk_viscosity_3_width_in_GeV"])
        music["bulk_viscosity_3_zeta_over_s_lambda_asymm"] = float(
            row["bulk_viscosity_3_lambda_asymm"])

    music["T_freeze"] = float(row["T_freeze"])


def format_python_string(value: str,
                         in_list: bool = False,
                         quote: str = '"') -> str:
    escaped = value.replace('\\', '\\\\')
    escaped = escaped.replace('\n', '\\n').replace('\r',
                                                   '\\r').replace('\t', '\\t')
    if quote == "'":
        escaped = escaped.replace("'", "\\'")
    else:
        escaped = escaped.replace('"', '\\"')
    return quote + escaped + quote


def format_python_value(value,
                        indent: int = 0,
                        in_list: bool = False,
                        key_quote: str = "'",
                        string_quote: str = '"'):
    pad = " "*indent
    next_pad = " "*(indent + 4)

    if isinstance(value, dict):
        if not value:
            return "{}"
        lines = ["{"]
        items = list(value.items())
        for index, (key, item) in enumerate(items):
            suffix = ","
            nested_value = format_python_value(item,
                                               indent + 4,
                                               in_list=False,
                                               key_quote='"',
                                               string_quote=string_quote)
            lines.append(
                f"{next_pad}{key_quote}{key}{key_quote}: {nested_value}{suffix}"
            )
        lines.append(f"{pad}}}")
        return "\n".join(lines)

    if isinstance(value, list):
        if not value:
            return "[]"

        rendered_items = []
        for item in value:
            if isinstance(item, str):
                rendered_items.append(
                    format_python_string(item, in_list=True, quote="'"))
            elif isinstance(item, (int, float, bool)) or item is None:
                rendered_items.append(repr(item))
            else:
                rendered_items = None
                break

        if rendered_items is not None:
            rendered = ", ".join(rendered_items)
            if len(rendered) <= 80:
                return f"[{rendered}]"

        lines = ["["]
        for index, item in enumerate(value):
            suffix = ","
            nested_value = format_python_value(item,
                                               indent + 4,
                                               in_list=True,
                                               key_quote='"',
                                               string_quote='"')
            lines.append(f"{next_pad}{nested_value}{suffix}")
        lines.append(f"{pad}]")
        return "\n".join(lines)

    if isinstance(value, str):
        return format_python_string(value, in_list=in_list, quote=string_quote)

    if isinstance(value, bool):
        return "True" if value else "False"

    if value is None:
        return "None"

    return repr(value)


def python_literal(value):
    return format_python_value(value,
                               indent=0,
                               in_list=False,
                               key_quote="'",
                               string_quote='"')


def f_sigma(row: dict[str, str], key: str) -> float:
    """Read an optional deformation-width column; absent means a fixed shape."""
    return float(row[key]) if str(row.get(key, "")).strip() else 0.0


def f_str(row: dict[str, str], key: str, default: str) -> str:
    """Read an optional string column; absent means the default."""
    v = str(row.get(key, "")).strip()
    return v if v else default


def f_beta_max(row: dict[str, str], samples: dict) -> float:
    """Upper bound on the quadrupole strength for the bounded Beta draw.

    Absent means "use the template's value". This is the support of the Option B
    draw, so a design point asking for a mean and width wider than beta_max can
    represent is rejected at generation time rather than silently clipped.
    """
    if str(row.get("beta_max", "")).strip():
        return float(row["beta_max"])
    template_value = samples.get("beta_max", {}).get("value")
    if template_value is not None:
        return float(template_value)
    # The embedded template carries no beta_max, so a design matrix that omits
    # the column used to die here even though the column is documented optional.
    # Fall back to the top of the beta_2 prior used for 76Ge/76Se.
    return 0.5


def f_correlation(row: dict[str, str], props: dict | None, key: str,
                  default: float) -> float:
    """Short-range correlation of the nucleon sampler (correlation_length in
    fm, correlation_strength; -1 is a hard core): the design column if
    present, else the template's value.  Until 2026-11-24 both were written
    as 0.4 and 0 whatever the template said."""
    if str(row.get(key, "")).strip():
        return float(row[key])
    if props and key in props:
        return float(props[key]["value"])
    return default


def correlation_step(row: dict[str, str],
                     props: dict | None) -> tuple[float, float]:
    """(correlation_length, correlation_strength) of a design point.

    With a correlation_volume column the length follows from the volume
    V = (4 pi / 3) strength length^3 (the sampler's definition, fm^3) and the
    depth; the sampler itself only reads length and strength for the step
    function.  V and the depth must have the same sign, and V = 0 switches
    the correlation off (depth 0, the template's length)."""
    c_strength = f_correlation(row, props, "correlation_strength", 0.0)
    if not str(row.get("correlation_volume", "")).strip():
        return f_correlation(row, props, "correlation_length", 0.4), c_strength
    if str(row.get("correlation_length", "")).strip():
        raise ValueError("the design has both correlation_volume and "
                         "correlation_length; give one of them")
    volume = float(row["correlation_volume"])
    template_length = f_correlation({}, props, "correlation_length", 0.4)
    if volume == 0.0:
        return template_length, 0.0
    if c_strength == 0.0 or (volume < 0.0) != (c_strength < 0.0):
        raise ValueError(
            f"correlation_volume {volume} needs a correlation_strength of "
            f"the same sign, got {c_strength}")
    if c_strength < -1.0:
        raise ValueError(
            f"correlation_strength {c_strength} is below -1 (a hard core)")
    c_length = (3.0 * volume / (4.0 * math.pi * c_strength))**(1.0 / 3.0)
    return round(c_length, 12), c_strength


def format_isobar_dict(section_name: str, row: dict[str, str],
                       samples: dict, props: dict | None = None) -> str:
    label = "target" if section_name == "target" else "projectile"
    c_length, c_strength = correlation_step(row, props)
    seed_source = samples["seed_source"]["value"]
    master_seed = samples["master_seed"]["value"]
    pool_modulus = samples["pool_modulus"]["value"]
    # Mass number comes from the design matrix when the column is present. It
    # used to be hardcoded to 96, which silently pinned every generated design
    # point to Zr/Ru even when the CSV asked for something else.
    if str(row.get("number_nucleons", "")).strip():
        n_nucleons = int(float(row["number_nucleons"]))
    else:
        n_nucleons = int(samples["number_nucleons"]["value"])
    lines = [
        f'isobars_conf_dict_{section_name} = {{',
        '    "isobar_samples": {',
        '        "description": "Options for the isobar nucleon-position samples",',
        '        "number_configs": {',
        '            "description": "Number of configurations to be sampled.",',
        '            "value": 1,',
        '        },',
        '        "number_nucleons": {',
        '            "description": "Mass number A of the nuclei.",',
        f'            "value": {n_nucleons},',
        '        },',
        '        "seed_source": {',
        '            "description": "Nucleon seeds: philox (deterministic from master_seed and pool address) or file (HDF5 pool).",',
        f'            "value": "{seed_source}",',
        '        },',
        '        "master_seed": {',
        '            "description": "Master seed for the philox source. Must never change once events exist; recorded in EMULATOR_SWEEP_PLAN.md.",',
        f'            "value": {master_seed},',
        '        },',
        '        "pool_modulus": {',
        '            "description": "Size of the virtual nucleus pool, 2**32. Event g maps to addresses (2g)*2654435761 and (2g+1)*2654435761 mod this.",',
        f'            "value": {pool_modulus},',
        '        },',
        '        "output_path": {',
        '            "description": "Output directory where to save",',
        f'            "dirname": "nuclei_{label}",',
        '        },',
        '        "number_of_parallel_processes": {',
        '            "description": "Number of processes to compute in parallel.",',
        '            "value": -1,',
        '        },',
        '    },',
        '    "isobar_properties": {',
        '        "description": "Nuclear properties of isobars to be sampled.",',
        '        "isobar1": {',
        f'            "isobar_name": "{label}",',
        f'            "WS_radius": {{"description": "Woods-Saxon radius parameter R", "value": {float(row["WS_radius"])}}},',
        f'            "WS_diffusiveness": {{"description": "Woods-Saxon diffusiveness parameter a", "value": {float(row["WS_diffusiveness"])}}},',
        f'            "beta_2": {{"description": "Quadrupolar deformation", "value": {float(row["beta_2"])}}},',
        f'            "gamma": {{"description": "Quadrupolar deformation angle (rad); design matrix supplies degrees", "value": {math.radians(float(row["gamma"]))}}},',
        f'            "beta_3": {{"description": "Octupolar deformation", "value": {float(row["beta_3"])}}},',
        *([
            f'            "beta_4": {{"description": "Hexadecapole deformation (Y_40), signed", "value": {f_sigma(row, "beta_4")}}},'
        ] if str(row.get("beta_4", "")).strip() else []),
        # Event-by-event deformation widths. Optional CSV columns; absent (or 0)
        # keeps the design point at a fixed shape, i.e. the previous behaviour.
        f'            "sigma_beta_2": {{"description": "Event-by-event width of beta_2; 0 fixes the shape", "value": {f_sigma(row, "sigma_beta_2")}}},',
        f'            "sigma_beta_3": {{"description": "Event-by-event width of beta_3; 0 fixes the shape", "value": {f_sigma(row, "sigma_beta_3")}}},',
        f'            "sigma_gamma": {{"description": "Event-by-event width of gamma_lit (rad); folded onto [0, pi/3], 0 fixes gamma", "value": {f_sigma(row, "sigma_gamma")}}},',
        f'            "beta_max": {{"description": "Upper bound on quadrupole strength (Option B); uniform wedge prior is beta_max/2 with sd beta_max/sqrt(12)", "value": {f_beta_max(row, samples)}}},',
        f'            "shape_distribution": {{"description": "Per-event shape draw: wedge (Option B) or plane (Gaussian in the deformation plane, folded per draw)", "value": "{f_str(row, "shape_distribution", "plane")}"}},',
        f'            "sigma_plane": {{"description": "Width of the plane-form Gaussian; 0 is rigid, and works at beta_2 = 0", "value": {f_sigma(row, "sigma_plane")}}},',
        f'            "plane_anisotropy": {{"description": "Splits sigma_plane with fixed geometric mean; 0 is isotropic, positive favours prolate/oblate, negative favours triaxial", "value": {f_sigma(row, "plane_anisotropy")}}},',
        f'            "correlation_length": {{"description": "Short-range correlation length (fm)", "value": {c_length}}},',
        f'            "correlation_strength": {{"description": "Short-range correlation strength", "value": {c_strength}}},',
        '        },',
        '    },',
        '}',
    ]
    return "\n".join(lines)


def write_design_point_file(output_dir: Path, index_one_based: int,
                            config: dict, row: dict[str, str]) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    file_name = f"parameter_dictionary_design_point_{index_one_based}.py"
    output_path = output_dir/file_name
    # Defaults (seed_source, master_seed, pool_modulus, mass number) come from
    # the template this design point is generated against.
    samples = config["isobars_conf_dict_target"]["isobar_samples"]

    lines = [
        "#!/usr/bin/env python3",
        '"""',
        f"Design point {index_one_based} for TRENTo + free-streaming + MUSIC + UrQMD test batch.",
        '"""',
        "",
        "# control parameters",
        "",
        f"control_dict = {python_literal(config['control_dict'])}",
        "",
        "# No isobar_seed_file: nucleon positions are generated deterministically",
        "# from isobars_conf_dict_*['isobar_samples']['seed_source'] (\"philox\").",
        "# Only the legacy seed_source \"file\" reads a pool; generate one with",
        "# utilities/make_seed_pool.py and set isobar_seed_file to its path.",
        "",
        "# isobar-sample",
        "",
        format_isobar_dict("target", row, samples,
                           config["isobars_conf_dict_target"]
                           ["isobar_properties"]["isobar1"]),
        "",
        format_isobar_dict("projectile", row, samples,
                           config["isobars_conf_dict_projectile"]
                           ["isobar_properties"]["isobar1"]),
        "",
    ]

    for name in [
            "trento_dict",
            "free_streaming_dict",
            "music_dict",
            "iss_dict",
            "hadronic_afterburner_toolkit_dict",
    ]:
        value = config[name]
        lines.append(f"{name} = {python_literal(value)}")
        lines.append("")
    if config.get("eos_dict"):
        lines.append("# equation of state built for this run "
                     "(codes/eos_builder/eos_for_run.py)")
        lines.append(f"eos_dict = {python_literal(config['eos_dict'])}")
        lines.append("")
    if config.get("visc_dict"):
        lines.append("# eta/s(T), zeta/s(T) from models "
                     "(codes/eos_builder/viscosity_for_run.py)")
        lines.append(f"visc_dict = {python_literal(config['visc_dict'])}")
        lines.append("")

    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    output_path.chmod(0o755)


DELTAF_PRESETS = {
    "Grad22": {
        "deltaf_model": 0,
        "bulk_deltaf_kind": 20
    },
    "CE": {
        "deltaf_model": 0,
        "bulk_deltaf_kind": 21
    },
    "PTB": {
        "deltaf_model": 1,
        "bulk_deltaf_kind": 21
    },
}
RTA_GAMMA_MAX = 1.5  # the iSS tables cover gamma = 0, 0.5, 1, 1.5


def rta_model(gamma: float) -> dict:
    if not 0.0 <= gamma <= RTA_GAMMA_MAX:
        raise ValueError(
            f"deltaf_newRTA_gamma = {gamma} is outside [0, {RTA_GAMMA_MAX}]")
    return {
        "deltaf_model": 0,
        "bulk_deltaf_kind": 31,
        "deltaf_newRTA_gamma": gamma,
    }


def set_deltaf_models(config: dict, row: dict[str, str],
                      spec: str | None) -> None:
    """Choose the viscous corrections of one design point.

    Nothing changes without --deltaf-models and without a
    deltaf_newRTA_gamma column, so earlier campaigns regenerate unchanged.
    """
    row_gamma = None
    if str(row.get("deltaf_newRTA_gamma", "")).strip():
        row_gamma = float(row["deltaf_newRTA_gamma"])
        # also the single particlization of --deltaf-models none
        config["iss_dict"].update(rta_model(row_gamma))
    if spec is None:
        if row_gamma is not None:
            config["control_dict"]["deltaf_models"] = {
                "RTA": rta_model(row_gamma)
            }
        return
    if spec.strip().lower() == "none":
        config["control_dict"].pop("deltaf_models", None)
        return
    models = {}
    for name in (s.strip() for s in spec.split(",")):
        if name in DELTAF_PRESETS:
            models[name] = dict(DELTAF_PRESETS[name])
        elif name == "RTA":
            if row_gamma is None:
                raise ValueError(
                    "--deltaf-models RTA needs a deltaf_newRTA_gamma column "
                    "in the design; use RTA<nnn> for a fixed gamma")
            models[name] = rta_model(row_gamma)
        elif re.fullmatch(r"RTA\d{3}", name):
            models[name] = rta_model(int(name[3:])/100.0)
        else:
            raise ValueError(
                f"--deltaf-models: unknown model {name!r} (Grad22, CE, PTB, "
                "RTA, RTA<nnn>, none)")
    if not models:
        raise ValueError("--deltaf-models: empty list")
    config["control_dict"]["deltaf_models"] = models


EOS_GP_COLUMNS = {
    "EOS_gp_sample": str, "EOS_gp_type": str, "EOS_gp_l": int,
    "EOS_gp_sigma": int, "T_sw": int, "gp_type": str, "EOS_gp_mean": str,
}


def set_eos_gp(config: dict, row: dict[str, str],
               eos_gp_dir: str | None) -> None:
    """Tabulated EoS of one design point from optional design columns."""
    given = {k: str(row[k]).strip() for k in EOS_GP_COLUMNS
             if str(row.get(k, "")).strip()}
    if eos_gp_dir:
        config["control_dict"]["EOS_gp_dir"] = eos_gp_dir
    if not given:
        return
    music = config["music_dict"]
    music["EOS_to_use"] = 24
    for key, value in given.items():
        if EOS_GP_COLUMNS[key] is int:
            music[key] = int(round(float(value)))
        elif key == "EOS_gp_sample" and value.replace(".", "", 1).isdigit():
            music[key] = "s%d" % int(float(value))
        else:
            music[key] = value


PARTICLE_LISTS = {"0": 0, "21": 21, "pdg2021plus": 21}


def parse_grid_step_rule(text: str | None):
    """(C, MIN, MAX) of --grid-step-per-width, or None."""
    if text is None:
        return None
    try:
        c, lo, hi = (float(x) for x in text.split(","))
    except ValueError:
        raise ValueError(
            "--grid-step-per-width takes C,MIN,MAX, e.g. 0.35,0.15,0.40")
    if not (c > 0.0 and 0.0 < lo <= hi):
        raise ValueError(
            f"--grid-step-per-width: need C > 0 and 0 < MIN <= MAX, got {text}")
    return c, lo, hi


def set_grid_step(config: dict, rule) -> None:
    """Grid spacing proportional to the nucleon width.

    dx = C * w, limited to [MIN, MAX] and rounded to 0.001 fm, written to
    TRENTo, the free streaming and MUSIC. The half-width becomes the smallest
    whole number of cells that covers the template's, because the three
    codes must agree on the cell count (the driver stops otherwise). The
    adaptive box, when on, keeps this dx and resizes the box per event.
    """
    if rule is None:
        return
    c, lo, hi = rule
    trento = config["trento_dict"]
    free_stream = config["free_streaming_dict"]
    music = config["music_dict"]
    dx = round(min(hi, max(lo, c*float(trento["nucleon-width"]))), 3)
    half_cells = int(math.ceil(float(trento["grid-max"])/dx - 1e-9))
    grid_max = round(half_cells*dx, 6)
    # TRENTo makes ceil(2 grid-max/grid-step) cells. In floating point that is
    # one more than 2*half_cells for about one step in eight (0.177 fm:
    # 40.002/0.177 = 226.00000000000003), and the driver then stops the run
    # because MUSIC's cell count differs from the table's. Lower the
    # half-width by 1e-6 fm until TRENTo's own arithmetic gives the count.
    while int(math.ceil(2.*grid_max/dx)) > 2*half_cells:
        grid_max = round(grid_max - 1e-6, 6)
    trento["grid-step"] = dx
    trento["grid-max"] = grid_max
    free_stream["grid_step"] = dx
    free_stream["grid_max"] = grid_max
    music["X_grid_size_in_fm"] = round(2*grid_max, 6)
    music["Y_grid_size_in_fm"] = round(2*grid_max, 6)
    music["Grid_size_in_x"] = 2*half_cells
    music["Grid_size_in_y"] = 2*half_cells


BOX_RULE_BOOKKEEPING = ("by_point", "by_eos", "design_md5", "fit")


def load_box_rules(rules_path: Path | None, design_path: Path):
    """The box rules of --box-rules, checked against the design."""
    if rules_path is None:
        return None
    with rules_path.open("r", encoding="utf-8") as f:
        rules = json.load(f)
    if rules.get("rule") != "lnmult" or "default" not in rules:
        raise ValueError(
            f"{rules_path}: need a \"lnmult\" rule with a \"default\" entry")
    want = rules.get("design_md5")
    have = hashlib.md5(design_path.read_bytes()).hexdigest()
    if want is not None and want != have:
        raise ValueError(
            f"{rules_path} was fitted for another design (md5 {want}, "
            f"this one {have}); its design-point numbers do not apply")
    for key, entry in (rules.get("by_point") or {}).items():
        if not key.isdigit() or len(entry) != 3:
            raise ValueError(f"{rules_path}: bad by_point entry {key!r}")
    return rules


def set_box_rule(config: dict, rules, index_one_based: int) -> None:
    """This design point's hydro-box rule, as the campaign's own
    adaptive_grid_coeffs (generate_jobs.py ships it to the event folder).

    The driver looks coefficients up by EoS table and falls back on
    "default"; here the point's own entry is written as that default, so
    nothing but this point's numbers travels with its jobs.
    """
    if rules is None:
        return
    coeffs = {
        k: v for k, v in rules.items() if k not in BOX_RULE_BOOKKEEPING
    }
    entry = (rules.get("by_point") or {}).get(str(index_one_based))
    if entry is not None:
        coeffs["default"] = [float(v) for v in entry]
        coeffs["default_label"] = f"point:{index_one_based}"
    else:
        coeffs["default_label"] = "default"
    config["control_dict"]["adaptive_grid_coeffs"] = coeffs
    config["control_dict"]["adaptive_grid"] = True


def set_particle_list(config: dict, row: dict[str, str]) -> None:
    """iSS's hadron list from the optional design column particle_list."""
    value = str(row.get("particle_list", "")).strip()
    if not value:
        return
    key = value.lower()
    if key.replace(".", "", 1).isdigit():
        key = str(int(float(key)))
    if key not in PARTICLE_LISTS:
        raise ValueError(f"particle_list = {value!r}: 0, 21 or PDG2021Plus")
    config["iss_dict"]["particle_list"] = PARTICLE_LISTS[key]


def freeze_eos_model(model_path: Path, output_dir: Path, stem="eos_model"):
    """The frozen speed-of-sound model (or, with another stem, viscosity
    model) in output_dir under its content name: (path, sha256, frozen
    model)."""
    import hashlib
    import json
    import shutil
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent/"codes"
                           /"eos_builder"))
    import eos_models
    import viscosity_models
    data = json.loads(model_path.read_text())
    output_dir.mkdir(parents=True, exist_ok=True)
    blend = viscosity_models.is_blend(data)
    if blend and stem == "eos_model":
        raise SystemExit(f"{model_path}: model {data['model']} is a "
                         "viscosity model, not a speed-of-sound model")
    if "columns" in data:  # already frozen: copy it as it is
        digest = hashlib.sha256(model_path.read_bytes()).hexdigest()
        target = output_dir/f"{stem}_{digest[:12]}.json"
        if not target.exists():
            shutil.copyfile(model_path, target)
        return target, digest, data
    frozen = (viscosity_models if blend else eos_models).freeze(
        data, str(model_path.resolve().parent))
    staging = output_dir/f"{stem}.tmp.json"
    digest = eos_models.save_frozen(frozen, str(staging))
    target = output_dir/f"{stem}_{digest[:12]}.json"
    staging.replace(target)
    return target, digest, frozen


def set_eos_model(config: dict, row: dict[str, str], eos_model) -> None:
    """eos_dict of one design point: the frozen model and its coordinates."""
    if eos_model is None:
        return
    path, digest, frozen = eos_model
    coords = {}
    for col in frozen["columns"]:
        value = str(row.get(col, "")).strip()
        if not value:
            raise ValueError(f"--eos-model needs the design column {col}")
        coords[col] = (int(float(value)) if col.endswith("seed")
                       else float(value))
    config["music_dict"]["EOS_to_use"] = 24
    config["eos_dict"] = {
        "cs2_model": str(path.resolve()),
        "cs2_model_sha256": digest,
        "coordinates": coords,
    }


PARAMETRIC_VISCOSITY_COLUMNS = {
    "eta": ("shear_viscosity_3_eta_over_s_T_kink_in_GeV",
            "shear_viscosity_3_eta_over_s_low_T_slope_in_GeV",
            "shear_viscosity_3_eta_over_s_high_T_slope_in_GeV",
            "shear_viscosity_3_eta_over_s_at_kink"),
    "zeta": ("bulk_viscosity_3_max", "bulk_viscosity_3_T_peak_in_GeV",
             "bulk_viscosity_3_width_in_GeV", "bulk_viscosity_3_lambda_asymm"),
}
VISCOSITY_OPTION = {"eta": "T_dependent_Shear_to_S_ratio",
                    "zeta": "T_dependent_zeta_over_s"}


def set_viscosity_models(config: dict, row: dict[str, str],
                         viscosity_models: dict) -> None:
    """visc_dict of one design point: the frozen models of eta/s(T) and/or
    zeta/s(T) and their coordinates.  music_dict's options 23 are written
    too, so that a chain without visc_dict support stops (MUSIC finds no
    file) instead of running the template's parametric curve."""
    if not viscosity_models:
        return
    visc = {}
    for which, (path, digest, frozen) in viscosity_models.items():
        present = [c for c in PARAMETRIC_VISCOSITY_COLUMNS[which]
                   if str(row.get(c, "")).strip()]
        if present:
            raise ValueError(f"--{which}-model replaces the design columns "
                             f"{', '.join(present)}: remove them")
        coords = {}
        for col in frozen["columns"]:
            value = str(row.get(col, "")).strip()
            if not value:
                raise ValueError(
                    f"--{which}-model needs the design column {col}")
            coords[col] = (int(float(value)) if col.endswith("seed")
                           else float(value))
        visc[which] = {"model": str(path.resolve()), "model_sha256": digest,
                       "coordinates": coords}
        config["music_dict"][VISCOSITY_OPTION[which]] = 23
    config["visc_dict"] = visc


def main() -> None:
    args = parse_args()
    cwd = Path.cwd()
    output_dir = (args.output_dir or cwd).resolve()
    design_path = find_design_path(args.design, cwd)
    template_path = find_template_path(args.template, cwd)

    rows = []
    with design_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)

    if not rows:
        raise RuntimeError(f"No design points found in {design_path}.")

    start_design_point = args.start_design_point
    end_design_point = args.end_design_point or len(rows)
    if start_design_point < 1 or end_design_point < start_design_point:
        raise ValueError("Design-point range must satisfy 1 <= start <= end.")
    if end_design_point > len(rows):
        raise ValueError(
            f"Design-point range ends at {end_design_point}, but the design has only {len(rows)} rows."
        )

    grid_step_rule = parse_grid_step_rule(args.grid_step_per_width)
    box_rules = load_box_rules(args.box_rules, design_path)
    eos_model = (freeze_eos_model(args.eos_model, output_dir)
                 if args.eos_model else None)
    if eos_model:
        print(f"EoS model: {eos_model[0]} (columns "
              f"{', '.join(eos_model[2]['columns'])})")
    viscosity_models = {}
    for which, model_path in (("eta", args.eta_model),
                              ("zeta", args.zeta_model)):
        if model_path:
            viscosity_models[which] = freeze_eos_model(
                model_path, output_dir, stem=f"{which}_model")
            print(f"{which}/s model: {viscosity_models[which][0]} (columns "
                  f"{', '.join(viscosity_models[which][2]['columns'])})")
    columns = [c for m in ([eos_model] if eos_model else [])
               + list(viscosity_models.values()) for c in m[2]["columns"]]
    if len(set(columns)) != len(columns):
        raise SystemExit("the EoS, eta/s and zeta/s models share design "
                         "columns: give each its own column_prefix")

    template_ns = load_template(template_path)
    base_config = {
        name: template_ns[name] for name in [
            "control_dict",
            "isobars_conf_dict_target",
            "isobars_conf_dict_projectile",
            "trento_dict",
            "free_streaming_dict",
            "music_dict",
            "iss_dict",
            "hadronic_afterburner_toolkit_dict",
        ]
    }

    for zero_based_index, row in enumerate(rows):
        one_based_index = zero_based_index + 1
        if one_based_index < start_design_point or one_based_index > end_design_point:
            continue
        config = {
            key: value.copy() if isinstance(value, dict) else value
            for key, value in base_config.items()
        }
        # deep-copy the nested dicts to avoid cross-design pollution
        config["control_dict"] = dict(base_config["control_dict"])
        config["isobars_conf_dict_target"] = {
            k: (v.copy() if isinstance(v, dict) else v)
            for k, v in base_config["isobars_conf_dict_target"].items()
        }
        config["isobars_conf_dict_projectile"] = {
            k: (v.copy() if isinstance(v, dict) else v)
            for k, v in base_config["isobars_conf_dict_projectile"].items()
        }
        config["trento_dict"] = dict(base_config["trento_dict"])
        config["free_streaming_dict"] = dict(base_config["free_streaming_dict"])
        config["music_dict"] = dict(base_config["music_dict"])
        config["iss_dict"] = dict(base_config["iss_dict"])
        config["hadronic_afterburner_toolkit_dict"] = dict(
            base_config["hadronic_afterburner_toolkit_dict"])
        config["control_dict"]["walltime"] = "20:00:00"

        update_template_values(config, row, viscosity_models)
        set_grid_step(config, grid_step_rule)
        set_box_rule(config, box_rules, one_based_index)
        set_deltaf_models(config, row, args.deltaf_models)
        set_eos_gp(config, row, args.eos_gp_dir)
        set_particle_list(config, row)
        set_eos_model(config, row, eos_model)
        set_viscosity_models(config, row, viscosity_models)

        dir_name = f"DesignPoint{one_based_index}"
        point_dir = output_dir/dir_name
        write_design_point_file(point_dir, one_based_index, config, row)

    generated_count = end_design_point - start_design_point + 1
    print(
        f"Generated {generated_count} design-point folders under {output_dir}")


if __name__ == "__main__":
    main()
