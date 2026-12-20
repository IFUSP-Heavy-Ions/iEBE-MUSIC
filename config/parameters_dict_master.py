#!/usr/bin/env python3
"""
    This script contains all the default parameters in the iEBE-MUSIC package.
"""

from os import path, makedirs
import sys
import shutil
import argparse
import yaml
from yaml.representer import SafeRepresenter
from pathlib import Path

# control parameters
control_dict = {
    'walltime': "10:00:00",  # walltime to run
    'initial_state_type':
        "TRENTo",  # options: TRENTo, IPGlasma, IPGlasma+KoMPoST,
    #          3DMCGlauber_dynamical, 3DMCGlauber_consttau
    'afterburner_type': "SMASH",  # options: UrQMD, decay, SMASH
    'save_ipglasma_results': False,  # flag to save IPGlasma results
    'save_kompost_results': False,  # flag to save kompost results
    'save_hydro_surfaces': False,  # flag to save hydro surfaces
    'save_UrQMD_files': True,  # flag to save UrQMD files
    'compute_photon_emission':
        False,  # flag to compute EM radiation from hydrodynamic medium
    'compute_polarization': False,  # flag to save spin polarization results
    # {name: {iSS overrides}} particlizes every surface once per model (same
    # seeds) into spvn_results_<id>/deltaf_<name>; None: one particlization
    # with iss_dict as is.  All three afterburners.
    'deltaf_models': None,
    # Standard per-event output, qn_<id>.h5 (docs/standard_output.md): exact
    # per-species, per-pT-bin sums of the final particles, for every
    # afterburner.  With UrQMD and SMASH only particles with |y| < y_cut are
    # summed, because the cascade has edges: y_cut None means the sampled
    # range (iss_dict y_LB, y_RB) minus afterburner_edge_margin on each side
    # (1.25 units leaves <= 0.2 % in yields and <pT>, see
    # docs/notes/afterburner_rapidity_window.md).
    'standard_output': True,
    # also write the hadronic_afterburner_toolkit tables, spvn_results_<id>.h5
    # (the only output before the standard one; still read by the adapter for
    # earlier campaigns).  Off by default since 2026-11-20.
    'toolkit_tables': False,
    'afterburner_y_cut': None,
    'afterburner_edge_margin': 1.25,
    # HBT sums in the standard output (docs/standard_output.md, section 9):
    # per identical species, K_T bin, Phi bin and q point, the pair weights
    # |S|^2 - N from which the analysis builds C(q).  None/False: off.  True:
    # the defaults, about 185 kB per event and delta f variant.  A dict
    # overrides them, e.g. {'variants': ['PTB'], 'n_phi': 24}; keys:
    # variants ("all" or a list of deltaf_models names), rows ([[211, -211]]:
    # pi+pi+ and pi-pi- summed), kt_edges, n_phi, q_mags, y_cut, edge_margin.
    'hbt': None,
    # iSS runs per hydro event (run_afterburner.sh).  Each run draws
    # max(1, int(number_of_particles_needed/iss_calls/(6 dN/dy of thermal
    # pi+))) oversamples, so with sample_upto_desired_particle_number = 1 an
    # event gets about number_of_particles_needed/(6 dN/dy) samples, but never
    # fewer than iss_calls.  10 is what every campaign before 2026-11-25 used
    # (at least 10 samples per event); 1 lets central events have only a few.
    'iss_calls': 10,
    # Transverse box per event (codes/hydro_plus_UrQMD_driver.py,
    # apply_adaptive_grid): TRENTo runs on the box above, the IC's RMS radius
    # predicts the freeze-out size, and TRENTo reruns on the chosen box. A
    # MUSIC run whose freeze-out reaches the edge is redone in a larger box.
    # The rule comes from config/adaptive_grid.json unless
    # 'adaptive_grid_coeffs' gives a campaign's own: either c0..c4, sigma,
    # k_tail, n_sigma, or {"rule": "lnmult", ...} with one (a, b, sigma) per
    # EoS table (plan_lnmult_half_width); both take max_half_width,
    # min_half_width, retry_growth, max_retries.
    'adaptive_grid': False,
    'adaptive_grid_coeffs': None,
    'EOSType': 0,
    'EOSId': 0,
    'EOSFileName': "EoS.pkl",
    'debugFlag': False,
    'usePosteriorParameters': False,
    'PosteriorChainFilePath': "config/arXiv_2408.00537",
    'PosteriorParamSet': 0,  # -1: choose randoomly
    'PosteriorParamSetFlag': 0,  # 0: choose from sorted chain
    # 1: choose from parameter clusters
}

# isobar-sample
isobars_conf_dict_target = {
    "isobar_samples": {
        "description": "Options for the isobar nucleon‑position samples",
        "number_configs": {
            "description": "Number of configurations to be sampled.",
            "value": 5000,
        },
        "number_nucleons": {
            "description": "Mass number A of the nuclei.",
            "value": 197,
        },
        "seeds_file": {
            "description":
                "Input file with list of seeds for nucleon positions.",
            "filename":
                "nucleon-seeds.hdf",
        },
        "output_path": {
            "description": "Output directory where to save",
            "dirname": "nuclei_target",
        },
        "number_of_parallel_processes": {
            "description":
                ("Number of processes to compute in parallel. A value of -1 "
                 "automatically selects the number of CPUs present."),
            "value": -1,
        },
    },
    "isobar_properties": {
        "description": (
            "Nuclear properties of isobars to be sampled. "
            "Entries = isobar1, isobar2, ... Results are saved to isobar_name.hdf"
        ),
        "isobar1": {
            "isobar_name": "Au",
            "WS_radius": {
                "description": "Woods‑Saxon radius parameter R",
                "value": 6.38
            },
            "WS_diffusiveness": {
                "description": "Woods‑Saxon diffusiveness parameter a",
                "value": 0.535
            },
            "beta_2": {
                "description": "Quadrupolar deformation β₂",
                "value": 0
            },
            "gamma": {
                "description":
                    "Triaxiality angle gamma_lit (rad), Bohr-Mottelson convention: 0 = axial prolate, pi/6 = max triaxial, pi/3 = axial oblate",
                "value":
                    0
            },
            "beta_3": {
                "description": "Octupolar deformation β₃",
                "value": 0
            },
            "correlation_length": {
                "description": "Radius of step‑function correlation C(r) (fm)",
                "value": 0
            },
            "correlation_strength": {
                "description": "Depth of correlation (≥ −1)",
                "value": -1
            },
        },
    },
}

isobars_conf_dict_projectile = {
    "isobar_samples": {
        "description": "Options for the isobar nucleon‑position samples",
        "number_configs": {
            "description": "Number of configurations to be sampled.",
            "value": 5000,
        },
        "number_nucleons": {
            "description": "Mass number A of the nuclei.",
            "value": 197,
        },
        "seeds_file": {
            "description":
                "Input file with list of seeds for nucleon positions.",
            "filename":
                "nucleon-seeds.hdf",
        },
        "output_path": {
            "description": "Output directory where to save",
            "dirname": "nuclei_projectile",
        },
        "number_of_parallel_processes": {
            "description":
                ("Number of processes to compute in parallel. A value of -1 "
                 "automatically selects the number of CPUs present."),
            "value": -1,
        },
    },
    "isobar_properties": {
        "description": (
            "Nuclear properties of isobars to be sampled. "
            "Entries = isobar1, isobar2, ... Results are saved to isobar_name.hdf"
        ),
        "isobar1": {
            "isobar_name": "Au",
            "WS_radius": {
                "description": "Woods‑Saxon radius parameter R",
                "value": 6.38
            },
            "WS_diffusiveness": {
                "description": "Woods‑Saxon diffusiveness parameter a",
                "value": 0.535
            },
            "beta_2": {
                "description": "Quadrupolar deformation β₂",
                "value": 0
            },
            "gamma": {
                "description":
                    "Triaxiality angle gamma_lit (rad), Bohr-Mottelson convention: 0 = axial prolate, pi/6 = max triaxial, pi/3 = axial oblate",
                "value":
                    0
            },
            "beta_3": {
                "description": "Octupolar deformation β₃",
                "value": 0
            },
            "correlation_length": {
                "description": "Radius of step‑function correlation C(r) (fm)",
                "value": 0
            },
            "correlation_strength": {
                "description": "Depth of correlation (≥ −1)",
                "value": -1
            },
        },
    },
}

# Seeds generation configuration for Isobar-Sampler (used when initial_state_type == "TRENTo")
seeds_conf_dict = {
    'number_configs':
        10000,  # total number of nucleon-position seeds to generate
    'number_of_parallel_processes': 1,  # -1: auto-detect available CPUs
}

# TRENTo
trento_dict = {
    'type':
        "self",  # self: generate initial condition on the fly #'database_name?'
    'projectile': ['nuclei_target/Au.hdf',
                   'nuclei_projectile/Au.hdf'],  # projectile nucleus name
    #'projectile': "Pb", # projectile/target nucleus name
    'number-events': 1,  # number of events
    'quiet': True,  ###
    'output': 'test_path.dat',
    'reduced-thickness': 0,  ###
    'fluctuation': 1,  # gamma fluctuations
    # True: each nucleon's gamma weight is the quantile of one uniform number
    # (TRENTo --fluctuation-quantile, IFUSP fork 23f7e4a or later), so an
    # event keeps its nucleons' quantiles when `fluctuation` changes.  Needed
    # for common events between design points that differ in sigma_k.  Not
    # the default's random stream: events differ from those drawn with False.
    # False writes nothing, so earlier TRENTo builds keep working.
    'fluctuation-quantile': False,
    'nucleon-width': 0.5,  # nucleon width
    # Gaussian width [fm] of the nucleon-nucleon collision profile (TRENTo
    # --collision-width, IFUSP fork 00f6c54 or later): a pair collides with
    # P = 1 - exp(-sigma_gg exp(-d^2/4w_c^2)/(4 pi w_c^2)), sigma_gg fitted to
    # `cross-section`, whatever `nucleon-width` is.  The nucleus-nucleus cross
    # section, the participants and b-max then depend on this width only, and
    # `nucleon-width` is the width over which a participant deposits.  None:
    # nothing is written and the collision profile has the nucleon width, as
    # before the option existed (earlier TRENTo builds keep working).
    'collision-width': None,
    'cross-section': 6.4,  # inelastic nucleon-nucleon cross-section
    'normalization': 1,  # normalization
    'b-min': 0,  # minimum b
    'b-max': 14,  # maximum b
    'grid-max': 10,  #####
    'grid-step': 0.2,  #####
}

free_streaming_dict = {
    'tau': 1.0,  # free-streaming duration (fm/c)
    'grid_max': 10.0,  # transverse half-size (fm)
    'grid_step': 0.2,  # transverse grid spacing (fm)
    # 'conformal': massless free streaming at the speed of light (Duke's
    #   freestream); hydro starts with P + Pi = e/3.
    # 'local_velocity': every point streams with v^2 = 3 alpha P(e)/e,
    #   e = profile/tau and P(e) the run's own equation of state, clipped to
    #   [v_min, v_max] (codes/freestream_local_code, the IFUSP fork of
    #   github.com/warduz/local_v_fs).  With alpha = 1 hydro starts with the
    #   equilibrium pressure and almost no bulk pressure.  Needs
    #   Initial_profile 94 (the bulk pressure is read from the table; set
    #   automatically) and EOS_to_use 9, 91 or 24.
    'model': 'conformal',
    'alpha': 1.0,
    'v_min': 0.0,
    'v_max': 1.0,
}
FREE_STREAMING_MODELS = ('conformal', 'local_velocity')

# IPGlasma
ipglasma_dict = {
    'type': "self",  # minimumbias or fixed (pre-generated)
    # self (generate on the fly)

    # path for the database file (for type == minimumbias or fixed)
    'database_name_pattern': "IPGlasma_database/AuAu_C{0:s}.h5",

    # all parameters below are for (type == self)
    'mode': 1,  # run mode
    'readMultFromFile': 0,
    'size': 800,  # number of grid points of IP-Glasma computation
    'L': 30.,  # grid size in the transverse plane
    'Nc': 3,  # number of color
    'm': 0.2,  # infrared cut-off mass (GeV)
    'rmax': 100.,
    'UVdamp': 0.,
    'Jacobianm': 0.35,
    'g': 1.,  # strong coupling constant
    'SubNucleonParamType': 0,  # 0: do not use posterior parameter sets
    # 1: use subnucleon parameters from variant Nq posterior distribution
    # 2: use subnucleon parameters from fixed Nq = 3 posterior distribution
    'SubNucleonParamSet':
        -1,  # -1: choose a random set from the posterior distribution
    # 0: choose the MAP parameter set
    # positive intergers: choose a fixed set of parameter for sub-nucleonic structure
    'BG': 4.,
    'BGq': 0.3,
    'BGqVar': 0.0,
    'dqMin': 0.0,
    'omega': 1.0,
    'useSmoothNucleus': 0,
    'useConstituentQuarkProton': 0,
    'NqFluc': 0.0,
    'shiftConstituentQuarkProtonOrigin': 1,
    'runningCoupling': 0,
    'muZero': 0.3,
    'minimumQs2ST': 0.,
    'setWSDeformParams': 0,
    'R_WS': 6.6,
    'a_WS': 0.52,
    'dR_np': 0.,
    'da_np': 0.,
    'beta2': 0.0,
    'beta3': 0.0,
    'beta4': 0.0,
    'gamma': 0.0,
    'force_dmin_flag': 1,  # flag to force d_min for deformed nuclei
    'd_min': 0.9,  # fm
    'c': 0.2,
    'g2mu': 0.1,
    'useFatTails': 0,
    'tDistNu': 3,
    'smearQs': 1,
    'smearingWidth': 0.6,
    'protonAnisotropy': 0,
    'roots': 200.,
    'usePseudoRapidity': 0,
    'Rapidity': 0.,
    'useFluctuatingx': 1,
    'xFromThisFactorTimesQs': 1,
    'useNucleus': 1,
    'useGaussian': 0,
    'nucleonPositionsFromFile': 0,
    'NucleusQsTableFileName': "qs2Adj_vs_Tp_vs_Y_200.in",
    'QsmuRatio': 0.8,
    'samplebFromLinearDistribution': 1,
    'runWith0Min1Avg2MaxQs': 2,
    'runWithThisFactorTimesQs': 0.5,
    'runWithLocalQs': 0,
    'runWithkt': 0,
    'Ny': 50,
    'useSeedList': 0,
    'seed': 3,
    'useTimeForSeed': 0,
    'Projectile': "Au",
    'Target': "Au",
    'bmin': 0.,
    'bmax': 20.,
    'rotateReactionPlane': 0,
    'lightNucleusOption': 1,
    'useFixedNpart': 0,
    'averageOverThisManyNuclei': 1,
    'SigmaNN': 42.,
    'gaussianWounding': 1,
    'inverseQsForMaxTime': 0,
    'maxtime': 0.4,
    'dtau': 0.1,
    'LOutput': 30,
    'sizeOutput': 512,
    'computeGluonMultiplicity': 0,
    'etaSizeOutput': 1,
    'detaOutput': 0,
    'writeOutputs': 1,
    'writeEvolution': 0,
    'readInitialWilsonLines': 0,
    'writeWilsonLines': 0,
    'writeOutputsToHDF5': 0,
    'useJIMWLK': 0,
    'mu0_jimwlk': 0.28,
    'simpleLangevin': 1,
    'alphas_jimwlk': 0,
    'jimwlk_ic_x': 0.01,
    'x_projectile_jimwlk': 0.001,
    'x_target_jimwlk': 0.001,
    'Ds_jimwlk': 0.005,
    'Lambda_QCD_jimwlk': 0.040,
    'm_jimwlk': 0.4,
    'saveSnapshots': 0,
    'xSnapshotList': [5e-3, 2e-3, 0.0001, 0.00005, 0.00001]
}

# 3DMCGlauber model
mcglauber_dict = {
    'database_name': "self",  # self: generate initial condition on the fly
    'Projectile': "Pb",  # projectile nucleus name
    'Target': "Pb",  # target nucleus name
    'nucleon_configuration_from_file': 0,
    'light_nucleus_option':
        0,  # light nucleus configurations from different nuclear structure theory
    'roots': 17.3,  # collision energy (GeV)
    'useQuarks': 1,  # switch to use valence quarks
    'Q2': 1.,  # the scale when evaluating the pdf
    'b_min': 0.,  # minimum impact parameter (fm)
    'b_max': 20.,  # maximum impact parameter (fm)
    'cenMin': 0,  # centrality cut lower bound (%)
    'cenMax': 100,  # centrality cut upper bound (%)
    'seed': -1,  # random seed (-1: system)
    'N_sea_partons': 1,  # the number of soft gluon hot spots
    'only_event_statistics': 0,  # flag to only output the event_summary file
    'batch_density_output': 0,  # flag to generate density profiles in a batch
    'outputInitialEst': 1,  # flag to output initial state var vs. eta_s
    'cache_tables': 1,  # 1: use pre-generated tables for valence quark x
    # 0: re-generate tables for valence quark x
    'baryon_junctions': 0,  # 0: baryon number assumed to be at string end
    # 1: baryon number transported assuming baryon
    # junctions (at smaller x)
    # see arXiv:nucl-th/9602027
    'lambdaB': 0.2,  # parameter the controls the strength of
    # the baryon junction stopping
    'lambdaBs': 1.0,  # Fraction of single-to-double string stopping
    'baryonInStringProb':
        1.0,  # the relative probility to put a baryon charge in the string
    # rather than at the wounded nucleon remnant
    'BG': 4.,  # Gaussian width for sampling the valence quark positions
    'shadowing_factor':
        1.0,  # a shadowning factor for producing strings from multiple scatterings
    'fluct_Nstrings_per_NN_collision':
        1,  # fluctuate number of strings produced per NN collision
    'QCD_string_production_mode': 1,  # string production mode
    # 1: strings are produced randomly in the binary collision list
    # 2: strings are produced at the last binary collision
    'rapidity_loss_method': 2,  # 1: LEXUS
    # 2: parameterization
    # 3: parameterization with logit-normal fluctuation
    # 4: piece-wise param. with logit-normal fluct.
    'remnant_energy_loss_fraction':
        0.5,  # nucleon remnants energy loss fraction (fraction of string's y_loss) [0, 1]
    'yloss_param_slope':
        1.50,  # the slope parameter for yloss parameterization [0., 1.]
    'yloss_param_alpha1':
        2.50,  # the small y ~ y^alpha1 for yloss parameterization (>=1.)
    'yloss_param_alpha2':
        0.25,  # the large y ~ y^alpha2 for yloss parameterization [0., 1.]
    'yloss_param_fluct_var_RHIC':
        0.60,  # the variance of the logit-normal parameterized y_loss fluctuation
    'yloss_param_fluct_var_LHC':
        0.80,  # the variance of the logit-normal parameterized y_loss fluctuation
    'ylossParam4At2': 1.60,  # rapidity_loss_method == 4: yloss at y_init = 2
    'ylossParam4At4': 2.15,  # rapidity_loss_method == 4: yloss at y_init = 4
    'ylossParam4At6': 2.45,  # rapidity_loss_method == 4: yloss at y_init = 6
    'ylossParam4At10': 2.95,  # rapidity_loss_method == 4: yloss at y_init = 10
    'ylossParam4var':
        0.6,  # rapidity_loss_method == 4: variance of yloss fluct.
    'evolve_QCD_string_mode': 2,  # string evolution mode
    # 1: deceleration with fixed rapidity loss (m/sigma = 1 fm, dtau = 0.5 fm)
    # 2: deceleration with LEXUS sampled rapidit loss (both dtau and sigma fluctuate)
    # 3: deceleration with LEXUS sampled rapidit loss (m/sigma = 1 fm, dtau fluctuates)
    # 4: deceleration with LEXUS sampled rapidit loss (dtau = 0.5 fm, m/sigma fluctuates)
    'tau_form_mean': 0.5,
    'tau_form_fluct_gamma_beta': 1.0,
}

# KoMPoST
kompost_dict = {
    'KoMPoSTInputs': {
        'tIn': 0.1,
        'tOut': 0.8,
        'InputFile': "Tmunu.dat",
        'OutputFileTag': "ekt_tIn01_tOut08",
    },
    'KoMPoSTParameters': {
        'EtaOverS': 0.12,  # specific shear viscosity
        'EtaOverSTemperatureScale': 0.1,
        'EVOLUTION_MODE':
            1,  # 0 for free-streaming, 1: for "KoMPoST" EKT evolution
        'ENERGY_PERTURBATIONS': 1,
        'MOMENTUM_PERTURBATIONS': 1,
        'DECOMPOSITION_METHOD': 1,
    },
    'EventInput': {
        'normFactor':
            0.287,  # Tmunu is normalized by this factor after being read in
        'afm': 0.0664062,  # lattice spacing in fm
        'Ns': 512,  # number of grid points on a square lattice
        'xSTART': 0,  # The first grid point to include in the x direction
        'xEND': 511,  # The last grid point to include in the x direction
        'ySTART': 0,  # The first grid point to include in the y direction
        'yEND': 511,  # The last grid point to include in the y direction
    },
}

# MUSIC
music_dict = {
    'echo_level': 1,  # control the mount of message output to screen
    'beastMode': 0,
    # KT face fluxes: 0 limits the same quantities as MUSIC before the gpu
    # code base and reproduces it within noise; 1 (MUSIC's own default when
    # beastMode > 0) is 1.4-1.5x faster but less accurate on coarse grids
    # (dx/w 0.33-0.40: v4 up to +1.7 %, v5 about +3 %).
    'face_reconstruction': 0,
    # beastMode > 0 may coarsen dtau up to this factor; 8 keeps the 0.04 fm/c
    # cap of the old code at Delta_Tau 0.005 (MUSIC's default is 4).
    'beastModeMaxCoarsenFactor': 8,
    'mode': 2,  # MUSIC running mode 2: Evolution only.
    'Initial_profile': 9,  # type of initial condition 
    # 9: IPGlasma (full Tmunu),
    #   -- 91: e and u^\mu,
    #   -- 92: e only,
    #   -- 93: e, u^\mu, and pi^\munu
    # 11: 3dMCGlauber initial condition at a constant tau surface
    #     based on the nuclear thickness funciton TA and TB
    #   -- 111: second parameterization of eta profile
    # 13: dynamical initialization (3dMCGlauber_dynamical)
    #   -- 131: 3dMCGlauber with zero nucleus thickness

    # parameters for the eta profiles in entropy density and net baryon density
    # Initial_profile == 11, 111, 112, 113
    'Initial_participantList_Filename': 'initial/participants_event.dat',
    'ecm': 200.,  # collision energy
    'Eta_plateau_size':
        5.4,  # [-Eta_plateau_size/2, Eta_plateau_size/2] for entropy density
    'Eta_fall_off': 0.3,  # Gaussian width fall off for entropy density
    'eta_rhob_0': 1.5,  # peak position of the net baryon density
    'eta_rhob_width_1': 0.2,  # Gaussian width for |eta| > |eta_0|
    'eta_rhob_width_2': 1.0,  # Gaussian width for |eta| < |eta_0|

    # parameters for Initial_profile == 13 or 131
    'string_source_sigma_x': 0.5,  # the transverse size of the hotspot [fm]
    'string_source_sigma_eta': 0.5,  # the smearning size of the hotspot in eta
    # The two keys below changed meaning in MUSIC, so a parameter set fitted
    # with an older MUSIC has to be converted or checked before it is used:
    #  stringTransverseShiftFrac f: at this chain's MUSIC the string sits at
    #    x_c + f (0.5 - etaFrac) (x_l - x_r), at most 2 fm from x_c; before
    #    upstream ed1c446 (2026-05-08; e.g. upstream main at 84734ad) it was
    #    x_c + f (0.5 - etaFrac) (x_l - x_r)/2, so a set made there with f
    #    needs f/2 here.
    #  stringPreEqFlowFactor a: the flow rapidity is a r/sigma_x since
    #    upstream a3572dd (84734ad has it), a r before.
    'stringTransverseShiftFrac':
        0.0,  # control the shift of transverse coord as a function of eta for string
    'stringPreEqFlowFactor': 0.0,  # pre-Eq. flow factor

    # read in initial conditions from external file (Initial_profile == 9x)
    'Initial_Distribution_input_filename': 'initial/epsilon-u-Hydro.dat',
    's_factor': 0.190,  # normalization factor read in initial data file
    # scale factor for the initial viscous tensor (Initial_profile 9x).  With
    # FlagResumTransportCoeff = 1 it is instead the cap on
    # 1.5 (R_pi + R_Pi) of the initial viscous tensor.
    'preEqVisFactor': 1.0,
    'Initial_time_tau_0':
        0.4,  # starting time of the hydrodynamic evolution (fm/c)
    'Delta_Tau': 0.005,  # time step to use in the evolution [fm/c]
    'Total_evolution_time_tau':
        30.,  # the maximum allowed running evolution time (fm/c)
    'boost_invariant': 1,  # whether the simulation is boost-invariant 
    'Eta_grid_size': 14.0,  # spatial rapidity range
    # [-Eta_grid_size/2, Eta_grid_size/2 - delta_eta]
    'Grid_size_in_eta':
        1,  # number of the grid points in spatial rapidity direction
    'X_grid_size_in_fm':
        20.0,  # spatial range along x direction in the transverse plane
    # [-X_grid_size_in_fm/2, X_grid_size_in_fm/2]
    'Y_grid_size_in_fm':
        20.0,  # spatial range along x direction in the transverse plane
    # [-X_grid_size_in_fm/2, X_grid_size_in_fm/2]
    'Grid_size_in_x': 200,  # number of the grid points in x direction
    'Grid_size_in_y': 200,  # number of the grid points in y direction
    'gridPadding': 3,  # grid padding size in the transverse plane (fm)
    'EOS_to_use': 9,  # type of the equation of state
    # 0: ideal gas
    # 1: EOS-Q from azhydro
    # 7: lattice EOS s95p-v1.2 for UrQMD
    # 9: hotQCD EOS with UrQMD
    # 14: neos_BQS lattice EoS at finite mu_B
    # 17: BEST lattice EoS at finite mu_B
    # transport coefficients
    'quest_revert_strength': 10.0,  # the strength of the viscous regulation
    # Resummed transport coefficients: eta, zeta and the second-order
    # coefficients are multiplied by 1/(1 + atanh^2(alpha (R_pi + R_Pi))),
    # R_pi = sqrt(pi^{mu nu} pi_{mu nu})/(e + P), R_Pi = |Pi|/(e + P), and the
    # viscous tensor is kept below 1.5 (R_pi + R_Pi) = 1.  A different set of
    # evolution equations: results with 1 are not comparable to those with 0.
    'FlagResumTransportCoeff': 0,
    'FlagResetCausality': 0,  # not read by the pinned MUSIC
    'resumTransCoeffAlpha': 1.5,  # alpha above
    'Viscosity_Flag_Yes_1_No_0': 1,  # turn on viscosity in the evolution
    'Include_Shear_Visc_Yes_1_No_0': 1,  # include shear viscous effect
    'Shear_to_S_ratio':
        0.12,  # constant \eta/s, used only when T_dependent_Shear_to_S_ratio == 0
    # T_dependent_Shear_to_S_ratio selects the shape of \eta/s(T):
    #   0: constant \eta/s = Shear_to_S_ratio
    #   1: MUSIC's original hard-coded T dependence (arXiv:1502.01675)
    #   2: "duke" form, shear_viscosity_2_{min,slope,curv}, Tc = 0.154 GeV
    #   3: kinked-linear, the JETSCAPE parametrisation
    #        eta/s = (eta/s)_kink + low_T_slope *(T - T_kink)  for T < T_kink
    #        eta/s = (eta/s)_kink + high_T_slope*(T - T_kink)  for T > T_kink
    #      (clamped at 1e-3). This is what arXiv:2011.01430 Table 1 varies.
    'T_dependent_Shear_to_S_ratio': 3,
    'shear_viscosity_3_eta_over_s_T_kink_in_GeV':
        0.18,  # T_eta, the temperature of the \eta/s kink
    'shear_viscosity_3_eta_over_s_low_T_slope_in_GeV':
        -1.0,  # a_low, d(\eta/s)/dT below the kink [GeV^-1]
    'shear_viscosity_3_eta_over_s_high_T_slope_in_GeV':
        0.0,  # a_high, d(\eta/s)/dT above the kink [GeV^-1]
    'shear_viscosity_3_eta_over_s_at_kink': 0.12,  # (eta/s)_kink
    'shear_relax_time_factor':
        5.0,  # b_pi = T*tau_pi/(\eta/s); MUSIC's default
    # upper limit of tau_pi = b_pi*eta/(e + P) [fm]. MUSIC's default is 10 fm,
    # which binds inside the fluid once b_pi*(eta/s)/T > 10 fm (b_pi = 8 and a
    # hadron-gas eta/s > 0.85 at 136 MeV) and then leaves a kink in the
    # response to eta/s; with 100 fm only cells below T ~ 25 MeV are limited.
    # Read by IFUSP MUSIC from b78d2ec on (ignored before).
    'shear_relax_time_max': 100.0,
    'muB_dependent_Shear_to_S_ratio':
        1,  # flag to use temperature dep. \eta/s(T, muB)
    'shear_muBf0p2':
        1.,  # piece-wise eta/s(muB) for muB_dependent_Shear_to_S_ratio == 7
    'shear_muBf0p4':
        1.,  # piece-wise eta/s(muB) for muB_dependent_Shear_to_S_ratio == 7
    'Include_Bulk_Visc_Yes_1_No_0': 1,  # include bulk viscous effect
    # T_dependent_zeta_over_s selects the shape of \zeta/s(T). Option 3 is the
    # skewed Cauchy of arXiv:2011.01430 Table 1:
    #   zeta/s = (zeta/s)_max / (1 + ((T - T_zeta)/(w_zeta*(lambda*sign+1)))^2)
    # with sign = +/-1 above/below the peak. Option 7 (MUSIC's
    # "bigbroadP") has a fixed amplitude and cannot be tuned at all.
    'T_dependent_zeta_over_s': 3,
    'bulk_viscosity_3_zeta_over_s_max': 0.1,  # (zeta/s)_max
    'bulk_viscosity_3_zeta_over_s_T_peak_in_GeV': 0.18,  # T_zeta
    'bulk_viscosity_3_zeta_over_s_width_in_GeV': 0.05,  # w_zeta
    'bulk_viscosity_3_zeta_over_s_lambda_asymm':
        0.0,  # lambda_zeta, fixed at 0 (symmetric peak), NOT a design axis
    'bulk_relax_time_factor': 1.0/14.55,  # MUSIC's default, recorded
    'Include_second_order_terms':
        1,  # include second order non-linear coupling terms
    'Include_vorticity_terms': 0,  # include vorticity coupling terms
    'Include_Rhob_Yes_1_No_0': 0,
    'turn_on_baryon_diffusion': 0,
    'kappa_coefficient': 0.4,

    # switches to output evolution information
    'output_hydro_debug_info': 0,  # flag to output debug information
    'output_evolution_data': 0,  # flag to output evolution history to file
    'output_movie_flag': 0,
    'output_evolution_T_cut': 0.145,
    'outputBinaryEvolution': 1,  # output evolution file in binary format
    'output_evolution_every_N_eta': 1,  # output evolution file every Neta steps
    'output_evolution_every_N_x': 1,  # output evolution file every Nx steps
    'output_evolution_every_N_y': 1,  # output evolution file every Ny steps
    'output_evolution_every_N_timesteps':
        10,  # output evolution every Ntime steps

    # parameters for freeze out and Cooper-Frye
    'Do_FreezeOut_Yes_1_No_0': 1,  # flag to find freeze-out surface
    'Do_FreezeOut_lowtemp': 1,  # flag to include cold corona
    'freeze_out_tau_start_max':
        2,  # the maximum freeze-out starting time [fm/c]
    'freeze_out_method': 4,  # method for hyper-surface finder
    # 4: Cornelius
    'freeze_surface_in_binary':
        0,  # switch to output surface file in binary format
    'average_surface_over_this_many_time_steps':
        10,  # the step skipped in the tau
    'freeze_Ncell_x_step': 1,
    'freeze_Ncell_eta_step': 1,
    'use_eps_for_freeze_out': 1,  # find freeze-out surface 
    # 0: use temperature, 1: use energy density
    'N_freeze_out': 1,
    'eps_switch': 0.18,
    'eps_freeze_max': 0.18,
    'eps_freeze_min': 0.18,
    'freeze_eps_flag': 0,  #0: use eps_freeze_max and eps_freeze_min
    #1: read eps_freeze from an external file
}

# photon_emission
photon_dict = {
    'hydro_flag': 2,  # read in mode for hydro medium
    # 0: read in hdf5 file
    # 1: read in binary file output from MUSIC
    # 2: read in binary file output from new MUSIC (no grid)
    # 3: read in binary file output from new MUSIC (on grid)
    'hydro_nskip_tau': 1,  # read in hydro slice every hydro_nskip_tau
    # steps from the medium file
    # (only works for hydro_flag = 1)
    'Xmin': -15.0,  # minimum points along x direction
    'dx': 0.1,  # lattice spacing along x direction
    'Ymin': -15.0,  # minimum points along y direction
    'dy': 0.1,  # lattice spacing along y direction
    'tau_start': 0.4,  # emission start time (fm)
    'tau_end': 30.0,  # emission end time (fm)
    'dTau': 0.1,  # lattice spacing along tau direction
    'neta': 10,  # number of points in eta direction
    'eta_i': 0.0,  # beginning value of eta slice
    'eta_f': 3.0,  # end value of eta slice
    'np': 20,  # number of points for photon momentum
    'nphi': 40,  # number of points for angles of photons momenta
    'nrapidity': 1,  # number of points for photon rapidity
    'photon_q_i': 0.2,  # the smallest photon momentum to be calculated
    'photon_q_f': 4.0,  # the largest photon momentum to be calculated
    'photon_phi_q_i': 0.0,  # the smallest angle of photon momentum
    'photon_phi_q_f': 6.2831853,  # the largest angle of photon momentum
    'photon_y_i': 0.0,  # the smallest photon rapidity
    'photon_y_f': 0.0,  # the largest photon rapidity
    'nMInv': 11,  # number of points for dilepton invariant mass
    'dilepton_mass_i': 1.0,  # the smallest dilepton mass (GeV)
    'dilepton_mass_f': 3.0,  # the largest dilepton mass (GeV)
    'dilepton_y_i': -0.5,  # the dilepton rapidity integration limit
    'dilepton_y_f': 0.5,  # the dilepton rapidity integration limit
    'dileptonType': 0,  # 0: electrons, 1: muons
    'alpha_s': 0.2,  # value of alpha_s used in the NLO QGP dilepton rate
    'norder': 10,  # calculate photon vn to norder
    'turn_on_muB': 1,  # flag to include muB dependence in photon rates
    'T_dec': 0.105,  # freeze out temperature (GeV)
    'T_sw_high': 0.180,  # high end of the switching temperature
    'T_sw_low': 0.1795,  # low end of the switching temperature
    'T_cuthigh': 0.80,  # maximum allowed emission T (GeV)
    'T_cutlow': 0.10,  # minimum allowed emission T (GeV)
    'calHGIdFlag':
        0,  # Flag to decide whether to calculate individual HG channels
    'PhotonemRatetableInfo_Emin':
        0.05,  # minimum photon energy in the photon rate tables
    'PhotonemRatetableInfo_Tmin':
        0.10,  # minimum temperature in the photon rate tables
    'PhotonemRatetableInfo_dE':
        0.05,  # lattice space of energy in the photon rate tables
    'PhotonemRatetableInfo_dT':
        0.002,  # lattice space of temperature in the photon rate tables
    'HydroinfoVisflag':
        1,  # determine whether to read in the viscous evolution information
    'HydroinfoBuffersize':
        500,  # set the buffer size for hydro evolution profile
    'turn_off_transverse_flow':
        0,  # flag to turn off transverse flow in the photon calculation
    'enable_polyakov_suppression':
        0,  # apply the polyakov suppression to QGP photon rates
    'differential_flag':
        0,  # determine whether to output differential photon yield and vn
    # 1: differential in T and tau
    # 2: differential in x and tau
    # 10: differeitial in all options above
    'nTaucut':
        50,  # number of points in tau (range of tau is specified by tau_start and tau_end)
    'nTcut':
        50,  # number of points in T (range of T is specified by T_cuthigh and T_cutlow)
    'n_xperp_cut': 101,  # number of points in x
    'xperp_cuthigh': 10.0,  # maximum value in x (fm)
    'xperp_cutlow': -10.0,  # minimum value in x (fm)
}

# iSS
iss_dict = {
    'hydro_mode': 2,  # mode for reading in freeze out information
    'afterburner_type': 1,  # 0: PDG_Decay, 1: UrQMD, 2: SMASH
    # hadron list iSS samples, decays and takes its hadron gas (regulateEOS)
    # from: 0 the afterburner's (urqmd_v3.3+ for UrQMD and decays only,
    # SMASH's for SMASH); 21 PDG2021+ (arXiv:2309.01737, 761 species), for
    # decays only or SMASH (which then reads the same list); not with UrQMD,
    # whose species are fixed.  The hydro EoS should come from the same list.
    'particle_list': 0,
    'turn_on_bulk': 0,  # read in bulk viscous pressure
    'turn_on_rhob': 0,  # read in net baryon chemical potential
    'turn_on_diff': 0,  # read in baryon diffusion current
    'regulateEOS': 1,  # flag to regulate T and mu with pure HRG EOS
    'include_deltaf_shear': 1,  # include delta f contribution from shear
    'include_deltaf_bulk': 1,  # include delta f contribution from bulk
    'include_deltaf_diffusion':
        0,  # include delta f contribution from diffusion
    # 0: 14-moment approximation, 1: relaxation time approximation,
    # 20: 22-moment, 21: Chapman-Enskog (NEoS-BQS tables, shear and bulk),
    # 31: relaxation time approximation with tau_R ~ E^gamma, shear and bulk,
    #     no conserved charges (gamma = deltaf_newRTA_gamma)
    'bulk_deltaf_kind': 1,
    # bulk_deltaf_kind 31 only: 0 <= gamma <= 1.5 (tables at 0, 0.5, 1, 1.5,
    # interpolated linearly); iSS exits outside that range
    'deltaf_newRTA_gamma': 1.0,
    'restrict_deltaf': 0,  # flag to apply restriction on the size of delta f
    'deltaf_max_ratio': 1.0,  # the maximum allowed size of delta f w.r.t f0
    # (restrict_deltaf/deltaf_max_ratio are read only by MC_sampling < 4; the
    # MC_sampling 4 sampler clamps 1 + delta f to [0, 2] instead)
    'deltaf_model': 0,  # 0: linear delta f of bulk_deltaf_kind (20: 22-moment,
    # 21: Chapman-Enskog); 1: PTB modified equilibrium, positive definite,
    # needs bulk_deltaf_kind 21 (iSS branch QGP-USP of IFUSP-Heavy-Ions/iSS)
    'ptb_min_eigenvalue': 0.1,  # PTB regulator: smallest allowed eigenvalue
    # of the momentum transformation over (1 + lambda_Pi)
    'quantum_statistics': 1,  # include quantum statistics (1: yes, 0: no)
    'calculate_polarization': 0,  # switch to compute Lambda's polarization
    'polarizationRapType': 1,  # 0: rapidity; 1: pseudorapidity; 2: both
    'randomSeed': -1,  # If <0, use system clock.
    'calculate_vn': 0,  # 1/0: whether to calculate the 
    'MC_sampling': 4,  # 0/1/2/3: whether to perform Monte-Carlo sampling
    # (not required for spectra calculation).
    # 0: No sampling.
    # 1: use dN_dxtdetady to sample.
    # 2: use dN_dxtdy to sample.
    # 3: use dN_pTdpTdphidy to sample
    #    (overwrites calculate_vn to be 1).
    'sample_upto_desired_particle_number':
        0,  # 1: flag to run sampling until desired
    # particle numbers is reached
    'number_of_repeated_sampling': 10,  # number of repeaded sampling
    'number_of_particles_needed': 100000,  # number of hadrons to sample
    'maximum_sampling_events': 10000,
    # The number of samplings of an event is number_of_particles_needed over
    # six times dN/dy of thermal pi+ (never above maximum_sampling_events).
    # 0: that yield includes delta f, as the sampler draws it (every campaign
    # so far).  1: the equilibrium yield.  The linear bulk delta f can remove
    # most thermal pions when zeta/s is large at T_freeze (the hadrons are
    # then mostly heavy resonances), and with 0 such an event is sampled many
    # times more than asked for: 13 times in a central Pb-Pb event with 23
    # thermal pi+ of 3240 hadrons per unit rapidity, 6.5 GB of memory instead
    # of 0.6.  Only the count changes; one sampling is the same either way.
    'sampling_count_from_equilibrium_yield': 0,
    'sample_y_minus_eta_s_range': 4,  # y_minus_eta_s will be sampled
    'sample_pT_up_to': -1,  # Up to this value will pT be sampled; 
    # if<0 then use the largest value in the pT table.
    'dN_dy_sampling_model': 30,  # 30: Use Poisson distribution to sample the 
    #      whole dN_dy.
    'dN_dy_sampling_para1': 0.16,  # Additional parameters for dN/dy sampling. 
    # -- For dN_dy_sampling_model==10 or 20,
    'perform_decays': 0,  # flag to perform resonance decay
    'perform_checks': 0,  # flag to perform tests for the sampler
    'include_spectators': 0,  # flag to include spectators
    'local_charge_conservation': 0,  # flag to impose local charge conservation
    'global_momentum_conservation': 0,  # flag to impose GMC
    'y_LB': -5.0,  # lower bound for y-sampling; 
    'y_RB': 5.0,  # upper bound for y-sampling;
    'output_samples_into_files':
        0,  # output particle samples into individual files
    'store_samples_in_memory': 1,  # flag to store particle samples in memory
    'use_OSCAR_format': 1,  # output results in OSCAR format
    # output results in OSCAR2013 format; set dynamically for each afterburner
    'use_OSCAR2013': 0,
    'use_gzip_format': 0,  # output results in gzip format (only works with
    # store_samples_in_memory = 1)
    'use_binary_format': 0,
    'calculate_vn_to_order': 9,  # v_n's are calculated up to this order
    'use_pos_dN_only':
        0,  # 1: all negative emission functions will be skipped. 
    'grouping_particles': 1,  # 0/1: Particles will be re-order according to 
    # their mass. This parameter combined with
    # grouping_tolerance parameter can make particles
    # with similar mass and chemical potentials to be
    # sampled together.
    'grouping_tolerance': 0.01,  # If two particles adjacent in the table have 
    # mass and chemical potentials close within this
    # relative tolerance, they are considered to be
    # identical and will be sampled successively
    # without regenerating the dN / (dxt deta dy)
    # matrix for efficiency.
    'minimum_emission_function_val':
        1e-30,  # If dN/(dx_t deta dy) is evaluated to 
    # be smaller than this value, then it
    # is replaced by this value.
    'use_historic_flow_output_format': 0,
    'eta_s_LB': -0.5,  # lower bound for eta_s sampling; used only when 
    # sampling using total energy flux
    'eta_s_RB': 0.5,  # upper bound for eta_s sampling.
    'use_dynamic_maximum': 0,  # 0/1: Whether to automatically reduce the 
    # guessed maximum after some calculations.
    # Work only when MC_sampling is set to 2.
    'adjust_maximum_after': 100000,  # Used only when use_dynamic_maximum=1. 
    # After the number of sampling given by
    # this parameter the guessed maximum is
    # adjusted.
    'adjust_maximum_to': 1.2,  # [1,inf]: When guessed maximum is adjusted, 
    # it is adjusted to the "observed maximum"
    # multiplied by this value. Note that the
    # "observed maximum" is measured relative to
    # the guessed maximum. See code for details.
    'calculate_dN_dtau': 0,  # Output dN_dtau table. Only applicable 
    # if MC_sampling parameter is set to 1.
    'bin_tau0': 0.6,  # used to generate bins for 
    # calculate_dN_dtau_using_dN_dxtdeta function
    'bin_dtau': 0.2,  # used to generate bins for 
    # calculate_dN_dtau_using_dN_dxtdeta function
    'bin_tau_max': 17.0,  # used to generate bins for 
    # calculate_dN_dtau_using_dN_dxtdeta function
    'calculate_dN_dx': 0,  # Output dN_dx table. Only applicable 
    # if MC_sampling parameter is set to 1.
    'bin_x_min': -10.0,  # used to generate bins for 
    # calculate_dN_dx_using_dN_dxtdeta function
    'bin_dx': 0.5,  # used to generate bins 
    # for calculate_dN_dx_using_dN_dxtdeta function
    'bin_x_max': 10.0,  # used to generate bins for 
    # calculate_dN_dx_using_dN_dxtdeta function
    'calculate_dN_dphi': 0,  # Output dN_dphi table. Only applicable 
    # if calculate_vn parameter is set to 1.
    'calculate_dN_deta': 1,  # Output dN_deta table. Only applicable 
    # if MC_sampling parameter is set to 1.
    'calculate_dN_dxt': 1,  # Output dN_dxt table. Only applicable 
    # if MC_sampling parameter is set to 1.
    'output_dN_dxtdy_4all': 0,  # Output dN_dxtdy table. Only applicable 
    # if MC_sampling parameter is set to 2.
}

#SMASH

smash_config_dict = {
    "Logging": {
        "default": "INFO",
    },
    "General": {
        "Modus": "List",
        "Time_Step_Mode": "Fixed",
        "Delta_Time": 0.1,
        "End_Time": 100.0,
        "Randomseed": -1,
        "Nevents": 50,
    },
    "Output": {
        "Output_Interval": 10.0,
        "Particles": {
            "Format": ["Binary"],  # Options: "ASCII", "Binary", "Oscar2013"
            "Extended":
                True,
            "Quantities": [
                "t", "x", "y", "z", "mass", "p0", "px", "py", "pz", "pdg", "ID",
                "charge", "ncoll", "form_time", "xsecfac", "proc_id_origin",
                "proc_type_origin", "time_last_coll", "pdg_mother1",
                "pdg_mother2", "baryon_number", "strangeness"
            ],
        },
    },
    "Modi": {
        "List": {
            "File_Directory": "list",
            "File_Prefix": "OSCAR.DAT",
            "Shift_Id": 0,
        },
    },
}

# hadronic afterburner toolkit
hadronic_afterburner_toolkit_dict = {
    'echo_level': 9,  # control the mount of print messages
    'read_in_mode': 21,  # mode for reading in particle information
    # 0: reads outputs from OSCAR outputs
    # 1: reads outputs from UrQMD outputs
    # 2: reads outputs from zipped UrQMD outputs
    # 21: reads outputs from binary UrQMD outputs
    # 3: reads outputs from Sangwook's UrQMD outputs
    #    (without header lines)
    # 4: reads outputs from UrQMD 3.3p2 outputs
    # 10: reads outputf from gzip outputs
    'ecoOutput': 1,  # 1: only save Qn without errorbars
    'analyze_flow': 1,  # 0/1: flag to perform flow analysis
    'analyze_HBT': 0,  # 0/1: flag to perform HBT analysis
    'analyze_balance_function': 0,  # 0/1: flag to analyze Balance function
    'analyze_ebe_yield': 0,  # 0/1: flag to analyze ebe dis. of particle yield
    'read_in_real_mixed_events': 0,  # 0/1: read in real mixed events
    'randomSeed': -1,
    'particle_monval': 211,  # particle Monte-Carlo number
    'distinguish_isospin':
        1,  # flag whether to distinguish the isospin of particles
    'event_buffer_size': 100000,  # the number of events read in at once
    'resonance_weak_feed_down_flag': 0,  # include weak feed down contribution
    'resonance_feed_down_flag': 0,  # perform resonance feed down
    # (will read in all hadrons and filter particle
    #  after decays are performed)
    'select_resonances_flag':
        0,  # perform resonance decays only for selected particle species
    'resonance_weak_feed_down_Sigma_to_Lambda_flag':
        0,  # include weak feed down contribution
    # turn on only for Lambda (monval=3122)
    # for Sigma^0 -> Lambda + gamma
    'net_particle_flag': 0,  # flag to collect net particle yield distribution
    # Parameters for single particle spectra and vn
    'rapidity_shift': 0.,
    'readRapidityShiftFromFile': 0,
    'order_max':
        10,  # the maximum harmonic order (= order_max - 1 ) of anisotropic flow
    # for charged hadron; order_max = 6 for identified particles
    'compute_correlation': 0,  # flag to compute correlation function
    'flag_charge_dependence':
        0,  # flag to compute charge dependence correlation
    'compute_corr_rap_dep':
        0,  # flag to compute the rapidity dependent multi-particle correlation
    'npT': 41,  # number of pT points for pT-differential spectra and vn
    'pT_min': 0.05,  # the minimum value of transverse momentum (GeV)
    'pT_max': 4.05,  # the maximum value of transverse momentum (GeV)
    'rap_min':
        -0.5,  # minimum value of rapidity integration range for mid-rapidity observables 
    'rap_max':
        0.5,  # maximum value of rapidity integration range for mid-rapidity observables 
    'rap_type': 1,  # 0: for pseudo-rapidity; 1: for rapidity
    'dNdy_normalization_width':
        0.0,  # boost-invariant dN/dy: normalise the no-cut yield by this width
    # (the sampled y_RB - y_LB); 0 = off, which is what (3+1)-d runs must use
    'rapidity_distribution': 1,  # 1: output particle rapidity distribution 
    'n_rap': 141,  # numpber of points in rapidity distr.
    'rapidity_dis_min': -7.0,  # minimum value of particle rapidity distribution
    'rapidity_dis_max': 7.0,  # maximum value of particle rapidity distribution
    'vn_rapidity_dis_pT_min':
        0.20,  # the minimum value of pT for vn rap. distr.
    'vn_rapidity_dis_pT_max': 3.0,  # the maximum value of pT for vn rap. distr.
    'rapidityPTDistributionFlag': 0,  # output Qn vectors in (eta, pT)
    'pidwithRapidityPTDistribution': 0,
    'pidwithPseudoRapCuts': 0,  # Analyze pid particles Qn vectors with
    # pseudo-rapidity cuts in additional to the
    # default rapidity cuts
    'check_spatial_dis': 0,  # flag to check dN/dtau distribution
    'intrinsic_detas': 0.1,  # deta_s in the output samples
    'intrinsic_dtau': 0.01,  # dtau in the output samples
    'intrinsic_dx': 0.1,  # dx in the output samples
    # Parameters for HBT correlation functions
    'long_comoving_boost':
        1,  # whether qlong will be boost by the pair velocity
    'needed_number_of_pairs': 30000000,  # number of pairs for eack K point
    'number_of_oversample_events':
        100,  # number of the combined events in the numerator
    'number_of_mixed_events':
        50,  # number of the mixed events in the denorminator
    'invariant_radius_flag': 0,  # 0: compute 3D HBT correlation function
    # 1: compute 1D HBT correlation function for q_inv
    'azimuthal_flag':
        0,  # 0: compute the azimuthal averaged HBT correlation function
    # 1: compute azimuthal dependent HBT correlation function
    'kT_differenitial_flag':
        1,  # 0: integrate the pair momentum k_T over  a given kT range for correlation function
    # 1: compute the correlation function at each specifiec kT point
    'n_KT': 5,  # number of the pair momentum k_T to calculate
    'KT_min': 0.15,  # minimum value of the pair momentum k_T 
    'KT_max': 0.55,  # maximum value of the pair momentum k_T 
    'n_Kphi': 48,  # number of the azimuthal angles for the pair momentum k_T
    # (range is assumed to be from 0 to 2*pi)
    'HBTrap_min': -0.5,  # minimum accept rapidity for particle pair
    'HBTrap_max': 0.5,  # maximum accept rapidity for particle pair
    'qnpts':
        31,  # number of points for momentum q (difference of the pair momentum) for correlaction function
    'q_min': -0.15,  # minimum value for momentum q (GeV)
    'q_max': 0.15,  # maximum value for momentum q (GeV)
    'reject_decay_flag': 0,  # reject particles from resonance decays
    # 0: no rejection
    # 1: reject particles from all decay channels
    # 2: reject particles only from long lived resonance decays (future)
    'tau_reject': 10.,  # reject decay particle whose tau_f > tau_reject
    # only effective when reject_decay_flag == 2
    # options for calculting Balance function
    'particle_alpha': 9998,  # monte carlo number for particle alpha
    'particle_beta': -9998,  # monte carlo number for particle beta
    'Bnpts': 21,  # number of bins for the balance function
    'Brap_max': 2.0,  # the maximum \Delta y rapidity for balance function
    'BpT_min': 0.2,  # the minimum pT cut for particles used in balance function
    'BpT_max': 3.0,  # the maximum pT cut for particles used in balance function
}

# Add Isobar and TRENTo option

Parameters_list = [(ipglasma_dict, "input", 3), (kompost_dict, "setup.ini", 4),
                   (mcglauber_dict, "input", 0),
                   (music_dict, "music_input_mode_2", 2),
                   (photon_dict, "parameters.dat", 1),
                   (iss_dict, "iSS_parameters.dat", 1),
                   (hadronic_afterburner_toolkit_dict, "parameters.dat", 1),
                   (trento_dict, "input", 5),
                   (isobars_conf_dict_target, "isobars-conf_target.yaml", 6),
                   (isobars_conf_dict_projectile,
                    "isobars-conf_projectile.yaml", 6),
                   (smash_config_dict, "config.yaml", 7)]

path_list = [
    'model_parameters/IPGlasma/', 'model_parameters/KoMPoST/',
    'model_parameters/3dMCGlauber/', 'model_parameters/MUSIC/',
    'model_parameters/photonEmission_hydroInterface/', 'model_parameters/iSS/',
    'model_parameters/hadronic_afterburner_toolkit/', 'model_parameters/TRENTo',
    'model_parameters/Isobar-Sampler_target',
    'model_parameters/Isobar-Sampler_projectile', 'model_parameters/SMASH'
]

#add um comentario aqui
###################################################################################################


class QuotedStr(str):
    pass


def quoted_str_representer(dumper, data):
    return dumper.represent_scalar('tag:yaml.org,2002:str', data, style='"')


yaml.add_representer(QuotedStr, quoted_str_representer, Dumper=yaml.SafeDumper)


class FlowList(list):
    pass


def flow_list_representer(dumper, data):
    return dumper.represent_sequence('tag:yaml.org,2002:seq',
                                     data,
                                     flow_style=True)


yaml.add_representer(QuotedStr, quoted_str_representer, Dumper=yaml.SafeDumper)
yaml.add_representer(FlowList, flow_list_representer, Dumper=yaml.SafeDumper)

FLOW_KEYS = {"Format", "Quantities"}
EXEMPT_TOP_LEVEL = {"General", "Logging"}


def _in_exempt(path):
    return bool(path) and path[0] in EXEMPT_TOP_LEVEL


def transform_rhs(obj, path=None, parent_key=None):
    if path is None:
        path = []

    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            out[k] = transform_rhs(v, path + [k], k)
        return out

    if isinstance(obj, list):
        seq = [transform_rhs(x, path, parent_key) for x in obj]
        return FlowList(seq) if parent_key in FLOW_KEYS else seq

    if isinstance(obj, str):
        if _in_exempt(path):
            return obj
        return QuotedStr(obj)

    return obj


########################################################################################################


def update_parameters_dict(par_dict_path, ran_seed):
    """This function update the parameters dictionaries with user's settings"""
    par_diretory = path.dirname(par_dict_path)
    sys.path.insert(0, par_diretory)
    print(par_diretory)
    parameters_dict = __import__(par_dict_path.split('.py')[0].split('/')[-1])
    initial_condition_type = parameters_dict.control_dict['initial_state_type']
    if initial_condition_type in ("IPGlasma", "IPGlasma+KoMPoST"):
        ipglasma_dict.update(parameters_dict.ipglasma_dict)

        # set random seed
        if ran_seed == -1:
            ipglasma_dict['useTimeForSeed'] = 1
        else:
            ipglasma_dict['seed'] = ran_seed
            ipglasma_dict['useTimeForSeed'] = 0

        if 'Initial_profile' not in parameters_dict.music_dict:
            parameters_dict.music_dict['Initial_profile'] = 9
        if 'Initial_Distribution_input_filename' not in parameters_dict.music_dict:
            parameters_dict.music_dict[
                'Initial_Distribution_input_filename'] = (
                    'initial/epsilon-u-Hydro.dat')
        if 'boost_invariant' not in parameters_dict.music_dict:
            parameters_dict.music_dict['boost_invariant'] = 1

        if 'Include_Rhob_Yes_1_No_0' not in parameters_dict.music_dict:
            parameters_dict.music_dict['Include_Rhob_Yes_1_No_0'] = 0
        if initial_condition_type == "IPGlasma+KoMPoST":
            # update KoMPoST parameters
            for subdict in parameters_dict.kompost_dict:
                kompost_dict[subdict].update(
                    parameters_dict.kompost_dict[subdict])
            parameters_dict.music_dict['s_factor'] = 1.0
            parameters_dict.music_dict['Initial_time_tau_0'] = (
                kompost_dict['KoMPoSTInputs']['tOut'])
###########################################################################################
    elif initial_condition_type == "TRENTo":
        isobars_conf_dict_target.update(
            parameters_dict.isobars_conf_dict_target)
        isobars_conf_dict_projectile.update(
            parameters_dict.isobars_conf_dict_projectile)
        trento_dict.update(parameters_dict.trento_dict)
        if hasattr(parameters_dict, 'seeds_conf_dict'):
            seeds_conf_dict.update(parameters_dict.seeds_conf_dict)
        if hasattr(parameters_dict, 'free_streaming_dict'):
            unknown = (set(parameters_dict.free_streaming_dict)
                       - set(free_streaming_dict))
            if unknown:
                raise ValueError("free_streaming_dict: unknown keys %s"
                                 % sorted(unknown))
            free_streaming_dict.update(parameters_dict.free_streaming_dict)
        fs_model = free_streaming_dict['model']
        if fs_model not in FREE_STREAMING_MODELS:
            raise ValueError("free_streaming_dict['model'] must be one of %s"
                             % (FREE_STREAMING_MODELS,))
        if fs_model == 'local_velocity':
            if not (0. <= float(free_streaming_dict['v_min'])
                    <= float(free_streaming_dict['v_max']) <= 1.):
                raise ValueError("free_streaming_dict: need "
                                 "0 <= v_min <= v_max <= 1")
            if not float(free_streaming_dict['alpha']) > 0.:
                raise ValueError("free_streaming_dict['alpha'] must be > 0")
            # MUSIC's profile 9 sets Pi = e/3 - P(e) itself, the conformal
            # value; 94 reads Pi from the table the driver writes.
            profile = parameters_dict.music_dict.setdefault(
                'Initial_profile', 94)
            if int(profile) == 9:
                raise ValueError(
                    "free_streaming_dict['model'] = 'local_velocity' needs "
                    "music_dict['Initial_profile'] = 94 (9 would replace its "
                    "bulk pressure by the conformal e/3 - P)")
            eos_id = int(parameters_dict.music_dict.get(
                'EOS_to_use', music_dict['EOS_to_use']))
            if eos_id not in (9, 91, 24):
                raise ValueError(
                    "free_streaming_dict['model'] = 'local_velocity' takes "
                    "its velocity from the run's equation of state, which "
                    "the driver can read for EOS_to_use 9, 91 and 24 only "
                    "(got %d)" % eos_id)
        if 'Initial_Distribution_input_filename' not in parameters_dict.music_dict:
            parameters_dict.music_dict[
                'Initial_Distribution_input_filename'] = ('initial/e.dat')
        if 'boost_invariant' not in parameters_dict.music_dict:
            parameters_dict.music_dict['boost_invariant'] = 1


###########################################################################################

    else:
        mcglauber_dict.update(parameters_dict.mcglauber_dict)

        mcglauber_dict['seed'] = ran_seed  # set random seed

        if 'Initial_profile' not in parameters_dict.music_dict:
            parameters_dict.music_dict['Initial_profile'] = 13
        if 'Initial_Distribution_input_filename' not in parameters_dict.music_dict:
            parameters_dict.music_dict[
                'Initial_Distribution_input_filename'] = 'initial/strings.dat'
        if 'boost_invariant' not in parameters_dict.music_dict:
            parameters_dict.music_dict['boost_invariant'] = 0

        if 'Include_Rhob_Yes_1_No_0' not in parameters_dict.music_dict:
            parameters_dict.music_dict['Include_Rhob_Yes_1_No_0'] = 1

    if parameters_dict.music_dict['boost_invariant'] == 1:
        parameters_dict.iss_dict['hydro_mode'] = 1
    else:
        parameters_dict.iss_dict['hydro_mode'] = 2

    if 'calculate_polarization' in parameters_dict.iss_dict.keys():
        if parameters_dict.iss_dict['calculate_polarization'] == 1:
            parameters_dict.music_dict['output_vorticity'] = 1

    music_dict.update(parameters_dict.music_dict)
    # An equation of state built for this run (eos_dict, see
    # codes/eos_builder): MUSIC reads the table generate_jobs.py writes to
    # model_parameters/MUSIC/eos_table.txt, whose hadron gas below T_freeze
    # is the list iSS samples.  (Not *.dat: run_hydro.sh deletes MUSIC/*.dat
    # before every event.)
    if getattr(parameters_dict, 'eos_dict', None):
        if int(parameters_dict.music_dict.get('EOS_to_use', 24)) != 24:
            raise ValueError("eos_dict builds a table for EOS_to_use 24, but "
                             "music_dict sets EOS_to_use = %s"
                             % parameters_dict.music_dict['EOS_to_use'])
        if int(music_dict.get('use_eps_for_freeze_out', 1)) != 0:
            raise ValueError("eos_dict anchors the hadron gas at T_freeze: "
                             "set music_dict['use_eps_for_freeze_out'] = 0")
        music_dict['EOS_to_use'] = 24
        music_dict['EOS_table_file'] = 'eos_table.txt'
    # eta/s(T), zeta/s(T) from a model or a table (visc_dict, see
    # codes/eos_builder/viscosity_for_run.py): generate_jobs.py writes
    # model_parameters/MUSIC/{shear,bulk}_1DGen.bin and links them into each
    # event's MUSIC/EOS, where MUSIC's options 23 read them.  (These options
    # need IFUSP MUSIC 56fbb41 or later; before it they gave zero viscosity.)
    visc_dict = getattr(parameters_dict, 'visc_dict', None)
    if visc_dict:
        unknown = set(visc_dict) - {'eta', 'zeta', 'T_grid_GeV'}
        if unknown or not set(visc_dict) & {'eta', 'zeta'}:
            raise ValueError("visc_dict takes 'eta' and/or 'zeta' and "
                             "'T_grid_GeV'; got %s" % sorted(visc_dict))
        if 'eta' in visc_dict:
            music_dict['T_dependent_Shear_to_S_ratio'] = 23
        if 'zeta' in visc_dict:
            music_dict['T_dependent_zeta_over_s'] = 23
    elif int(parameters_dict.control_dict.get('EOSType', 0)) != 42:
        # (EOSType 42 fetches its own files from a database)
        for key in ('T_dependent_Shear_to_S_ratio', 'T_dependent_zeta_over_s'):
            if int(music_dict.get(key, 0)) == 23:
                raise ValueError("music_dict['%s'] = 23 reads a file that "
                                 "only a visc_dict provides" % key)
    if 'compute_photon_emission' in parameters_dict.control_dict:
        if parameters_dict.control_dict['compute_photon_emission']:
            music_dict['output_evolution_data'] = 2

    if 'photon_dict' in dir(parameters_dict):
        photon_dict.update(parameters_dict.photon_dict)

    try:
        afterburner_type = parameters_dict.control_dict['afterburner_type']
    except KeyError:
        afterburner_type = "UrQMD"
    afterburner_type_str = str(afterburner_type).strip().lower()
    iss_dict.update(parameters_dict.iss_dict)
    iss_dict['randomSeed'] = ran_seed
    iss_calls = int(parameters_dict.control_dict.get('iss_calls', 10))
    iss_dict['number_of_particles_needed'] = (int(
        iss_dict['number_of_particles_needed']/iss_calls))
    hadronic_afterburner_toolkit_dict.update(
        parameters_dict.hadronic_afterburner_toolkit_dict)
    hadronic_afterburner_toolkit_dict['randomSeed'] = ran_seed
    # Boost-invariant (2+1)-d runs: the toolkit adds a dedicated no-cut dN/dy
    # analysis that keeps every particle and divides by the rapidity width iSS
    # sampled the parents from.
    #
    # This is only valid for the decays-only path. iSS is (2+1)-d and draws its
    # parents uniformly over [y_LB, y_RB], so the total number of daughters is
    # exactly dN/dy times that width. UrQMD and SMASH are 3+1-d cascades: they
    # transport particles in rapidity and change particle number, so the
    # window-to-plateau argument no longer holds and the width stays 0.
    if (music_dict['boost_invariant'] == 1
            and afterburner_type_str in ("decay", "pdg_decay")):
        hadronic_afterburner_toolkit_dict['dNdy_normalization_width'] = (
            float(iss_dict['y_RB']) - float(iss_dict['y_LB']))
    else:
        hadronic_afterburner_toolkit_dict['dNdy_normalization_width'] = 0.0
    if afterburner_type_str in ("decay", "pdg_decay"):
        iss_dict['use_OSCAR_format'] = 0
        iss_dict['use_binary_format'] = 1
        iss_dict['perform_decays'] = 1
        hadronic_afterburner_toolkit_dict['read_in_mode'] = 9
    elif afterburner_type_str == "urqmd":
        iss_dict['afterburner_type'] = 1
        iss_dict['output_samples_into_files'] = 1
        iss_dict['store_samples_in_memory'] = 0
        iss_dict['use_OSCAR_format'] = 1
        # osc2u -> UrQMD expects legacy OSCAR format, not OSCAR2013
        iss_dict['use_OSCAR2013'] = 0
        iss_dict['use_binary_format'] = 0
        iss_dict['perform_decays'] = 0
    ##################################################################################
    if hasattr(parameters_dict, 'smash_config_dict'):
        smash_config_dict.update(parameters_dict.smash_config_dict)
    if afterburner_type_str == "smash":
        # HotQCD matched to SMASH's hadron gas, unless a tabulated EoS (24) was
        # chosen, which is then the user's to build from the right list
        if music_dict['EOS_to_use'] != 24:
            music_dict['EOS_to_use'] = 91
        iss_dict['afterburner_type'] = 2
        iss_dict['output_samples_into_files'] = 1
        iss_dict['store_samples_in_memory'] = 0
        iss_dict['use_OSCAR_format'] = 1
        iss_dict['use_OSCAR2013'] = 1
        iss_dict['use_binary_format'] = 0
        iss_dict['perform_decays'] = 0
    particle_list = int(iss_dict.get('particle_list', 0))
    if particle_list not in (0, 21):
        raise ValueError("iss_dict['particle_list'] = %s: 0 (the afterburner's"
                         " list) or 21 (PDG2021+)" % particle_list)
    if particle_list == 21 and afterburner_type_str == "urqmd":
        raise ValueError("iss_dict['particle_list'] = 21 (PDG2021+) runs with"
                         " afterburner 'decay' or 'SMASH'; UrQMD's species"
                         " are fixed")
    ###################################################################################


def update_parameters_bayesian(bayes_file):
    parfile = open(bayes_file, "r")
    for line in parfile:
        key, val = line.split()
        if key in control_dict.keys():
            control_dict[key] = int(val)

        if key in ipglasma_dict.keys():
            ipglasma_dict[key] = float(val)

        if key in mcglauber_dict.keys():
            mcglauber_dict[key] = float(val)

        if key in music_dict.keys():
            music_dict[key] = float(val)

        if key in iss_dict.keys():
            iss_dict[key] = float(val)

        if key in hadronic_afterburner_toolkit_dict.keys():
            hadronic_afterburner_toolkit_dict[key] = float(val)


def output_parameters_to_files(workfolder="."):
    """This function outputs parameters in dictionaries to files"""
    workfolder = path.abspath(workfolder)
    print(
        "\U0001F375  Output input parameter files to {}...".format(workfolder))
    for idict, (parameters_dict, fname, itype) in enumerate(Parameters_list):
        output_folder = path.join(workfolder, path_list[idict])
        if not path.exists(output_folder):
            makedirs(output_folder)
        f = open(path.join(output_folder, fname), "w")
        for key_name in parameters_dict:
            if itype in (0, 2):
                f.write("{parameter_name}  {parameter_value}\n".format(
                    parameter_name=key_name,
                    parameter_value=parameters_dict[key_name]))
            elif itype == 1:
                f.write("{parameter_name} = {parameter_value}\n".format(
                    parameter_name=key_name,
                    parameter_value=parameters_dict[key_name]))
            elif itype == 3:
                if key_name in ("type", "database_name_pattern"):
                    continue
                if isinstance(parameters_dict[key_name], list):
                    varStr = ",".join(
                        [str(var) for var in parameters_dict[key_name]])
                    f.write(f"{key_name}  {varStr}\n")
                else:
                    f.write("{parameter_name}  {parameter_value}\n".format(
                        parameter_name=key_name,
                        parameter_value=parameters_dict[key_name]))
            elif itype == 4:
                f.write("[{}]\n".format(key_name))
                for subkey_name in parameters_dict[key_name]:
                    f.write("{parameter_name} = {parameter_value}\n".format(
                        parameter_name=subkey_name,
                        parameter_value=parameters_dict[key_name][subkey_name]))
            elif itype == 5:
                if key_name == "type":
                    continue
                value = parameters_dict[key_name]
                if key_name == "fluctuation-quantile":
                    # a switch: absent from the file unless it is on
                    if not value:
                        continue
                    value = "true"
                if key_name == "collision-width" and value is None:
                    # absent from the file unless it is set
                    continue

                if isinstance(value, list):
                    for v in value:
                        f.write(f"{key_name} = {v}\n")
                else:
                    f.write(f"{key_name} = {value}\n")
            elif itype == 6:
                yaml.safe_dump(parameters_dict, f, sort_keys=False)

            elif itype == 7:
                data = transform_rhs(smash_config_dict)
                yaml.dump(
                    data,
                    f,
                    Dumper=yaml.SafeDumper,
                    sort_keys=False,
                    default_flow_style=False,
                    allow_unicode=True,
                    indent=2,
                    width=4096,
                )
                break

        if itype == 2:
            f.write("EndOfData")
        elif itype == 3:
            f.write("EndOfFile")
        f.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description='\U0000269B Welcome to iEBE-MUSIC parameter master',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-path',
                        '--path',
                        metavar='',
                        type=str,
                        default='.',
                        help='output folder path')
    parser.add_argument('-par',
                        '--par_dict',
                        metavar='',
                        type=str,
                        default='parameters_dict_user',
                        help='user-defined parameter dictionary filename')
    parser.add_argument('-b',
                        '--bayes_file',
                        metavar='',
                        type=str,
                        default='',
                        help='parameters from bayesian analysis')
    parser.add_argument('-seed',
                        '--random_seed',
                        metavar='',
                        type=int,
                        default=-1,
                        help='input random seed')
    args = parser.parse_args()
    update_parameters_dict(path.abspath(args.par_dict), args.random_seed)
    if args.bayes_file != "":
        update_parameters_bayesian(args.bayes_file)
    output_parameters_to_files(args.path)
