#!/usr/bin/env bash

set -euo pipefail

# download the code package

clone_repo_at_commit() {
  local repo_url=$1
  local repo_dir=$2
  local target_commit=$3
  local target_branch=${4:-}

  rm -fr "${repo_dir}"
  if [ -n "${target_branch}" ]; then
    git clone --depth=1 -b "${target_branch}" "${repo_url}" "${repo_dir}"
  else
    git clone --depth=1 "${repo_url}" "${repo_dir}"
  fi
  (
    cd "${repo_dir}"
    git fetch --depth=1 origin "${target_commit}"
    git checkout "${target_commit}"
    test "$(git rev-parse HEAD)" = "${target_commit}"
  )
  rm -fr "${repo_dir}/.git"
}

clone_repo_at_tag() {
  local repo_url=$1
  local repo_dir=$2
  local target_tag=$3

  rm -fr "${repo_dir}"
  git clone --depth=1 -b "${target_tag}" "${repo_url}" "${repo_dir}"
  rm -fr "${repo_dir}/.git"
}

# Every code that this chain modifies is fetched from a fork that carries the
# modification as ordinary commits on its QGP-USP branch -- nothing is patched
# or overlaid here.  To change a component, commit to its fork and bump the
# SHA below.  The forks are:
#   github.com/mluzum/Isobar-Sampler                         (the sampler's home)
#   github.com/IFUSP-Heavy-Ions/{trento,MUSIC,iSS,hadronic_afterburner_toolkit}

# download Isobar-Sampler (used by TRENTo initial conditions)
# QGP-USP = Public_Release bc586de + deterministic (Philox) nucleon seeds, the
# 2.8x faster sampler and event-by-event beta2/beta3/gamma fluctuations; the
# pin adds configuration_stride (one call for the nuclei of many events).
clone_repo_at_commit \
  https://github.com/mluzum/Isobar-Sampler.git \
  isobar_sampler_code \
  b5eab9313f9884ddc97c4d0bcab7152e0345c25f \
  QGP-USP

# download TRENTo (used by TRENTo initial conditions)
# QGP-USP = Duke-QCD/trento 10960b2 + the nucleon-configuration interface
# (4837013, previously fetched from jppicchetti/trento_sync); the pin adds
# --first-event-id, a batch mode that reproduces single-event runs exactly,
# and --fluctuation-quantile (trento_dict['fluctuation-quantile']), nucleon
# weights that stay common between runs with different fluctuation parameters,
# and --collision-width (trento_dict['collision-width']), a nucleon-nucleon
# collision profile with a width of its own.  Without those options events
# are identical to 54aa461's.
clone_repo_at_commit \
  https://github.com/IFUSP-Heavy-Ions/trento.git \
  trento_code \
  00f6c542064534eff52ad07b75d2df58d94d5952 \
  QGP-USP

# download 3DMCGlauber
clone_repo_at_commit \
  https://github.com/mluzum/3dMCGlauber \
  3dMCGlauber_code \
  1d9856c6ce2bbad28059ed8815ebdf246aa37cdf

# download IPGlasma
clone_repo_at_commit \
  https://github.com/chunshen1987/ipglasma \
  ipglasma_code \
  bf92fe1758a61acc5cf84dff2428b83570ea81fa \
  ipglasma_jimwlk

# download KoMPoST
clone_repo_at_commit \
  https://github.com/chunshen1987/KoMPoST \
  kompost_code \
  ad5fe9d3b26434bb1d5c29820499ef26808b5a47

# free streaming with a local velocity (free_streaming_dict['model'] =
# 'local_velocity'): fs_alpha.py of the IFUSP fork of github.com/warduz/local_v_fs
# (itself a fork of Duke's freestream), a vectorized rewrite of the model at
# c6e92a1 that takes the run's equation of state.  One Python module;
# generate_jobs.py copies it into the event folders that use it.  The
# conformal free streaming stays the freestream package of pip (Dockerfile).
clone_repo_at_commit \
  https://github.com/IFUSP-Heavy-Ions/local_v_fs.git \
  freestream_local_code \
  e285a190ca1f7f209c77e755adf9f681efcd4a85 \
  QGP-USP

# download MUSIC (XSCAPE branch for SMASH/UrQMD compatibility)
# QGP-USP = MUSIC-fluid/MUSIC branch gpu at 7fbf23c (faster CPU code and the
# GPU port; includes the resummed transport coefficients,
# music_dict['FlagResumTransportCoeff']) + the IFUSP changes: the tabulated EoS
# of luizafperin/MUSIC (EOS_to_use 24), read from an explicit file
# (EOS_table_file: the table codes/eos_builder makes for each run) or from
# Luiza's EOS-gp/ layout (control_dict['EOS_gp_dir']); the bulk relaxation
# time with |1/3 - c_s^2|; a beastMode time-step doubling that does not depend
# on the rounding of dx; regulated W and Pi in the cells the vacuum skip
# freezes; and a stop when a freeze-out surface cell has u^tau above
# freezeout_max_utau (500).  The pin is a merge commit whose tree is the
# branch gpu-port at 96ce213; the code before it (XSCAPE cfcc264 + the same
# IFUSP changes) is its first parent 2dddc18, last pinned here as 26a2d40.
# The chain runs it with music_dict['face_reconstruction'] = 0 and
# ['beastModeMaxCoarsenFactor'] = 8 (config/parameters_dict_master.py), which
# reproduce the old code within statistical noise at 1.8-2.0 times its speed;
# see docs/chain.md.
# 56fbb41 = 8e04ace + the test references of 0a8c4b8 + the readers of
# eta/s(T), zeta/s(T) from files (T_dependent_Shear_to_S_ratio 23,
# T_dependent_zeta_over_s 23; a visc_dict), which gave zero viscosity before.
# Runs that do not use those options are bit-identical to 8e04ace.
# b78d2ec = 56fbb41 + (d7c50fd) the cells frozen out at tau_0
# (Do_FreezeOut_lowtemp) written per unit rapidity in boost-invariant runs:
# they had a tenth of their weight, 0.2-2 % of the entropy at T_sw 136 MeV
# and up to 14 % in peripheral events at 165 MeV; + the input
# shear_relax_time_max (limit of tau_pi, default 10 fm as before) and eta/s
# of a file used as given (it was clipped at 0.5).  The hydro evolution is
# bit-identical to 56fbb41 when shear_relax_time_max is 10; only d sigma_tau
# of the tau_0 rows of the surface changes.
clone_repo_at_commit \
  https://github.com/IFUSP-Heavy-Ions/MUSIC.git \
  MUSIC_code \
  b78d2ecd4ded4cc6a32bd29d68979ba29d10aa45 \
  QGP-USP

# download iSS particle sampler
# QGP-USP = chunshen1987/iSS XSCAPE at d242555 (OSCAR2013 output compatible with
# SMASH) + the PTB (Pratt-Torrieri-Bernhard) delta f: iss_dict['deltaf_model'] = 1
# samples a positive-definite modified equilibrium instead of the linear delta f,
# which the MC_sampling 4 sampler clamps to [-1, 1]; deltaf_model 0 (default) is
# byte-identical to upstream.
# The pin adds the RTA delta f with tau_R ~ E^gamma of upstream's branch newRTA
# (never merged there): iss_dict['bulk_deltaf_kind'] = 31 with
# iss_dict['deltaf_newRTA_gamma'], its coefficient tables inside the repository,
# and accepts MUSIC's EOS_to_use 24.  It selects the hadron list with
# iss_dict['particle_list'] (21: PDG2021+), and its decayer goes through every
# channel of the table (before 67f4a4f mothers that drew a four-body channel,
# or one marked closed, vanished: ~2% of the final pions).
# 70668cd = 0926acb + iss_dict['sampling_count_from_equilibrium_yield']: with 1
# the number of samplings of an event is counted from the equilibrium pi+
# yield instead of the yield with delta f (a large bulk delta f can remove
# most thermal pions, and the event was then sampled up to the cap).  With 0,
# the default, the output is bit-identical to 0926acb.
clone_repo_at_commit \
  https://github.com/IFUSP-Heavy-Ions/iSS.git \
  iSS_code \
  70668cd0bdc7f541dc986bf0c803c845a94ed8f2 \
  QGP-USP
if ! grep -q "sampling_count_from_equilibrium_yield" iSS_code/src/FSSW.cpp; then
  echo "ERROR: iSS_code does not carry sampling_count_from_equilibrium_yield" >&2
  exit 1
fi
if ! grep -q "deltaf_model_" iSS_code/src/FSSW.cpp; then
  echo "ERROR: iSS_code does not carry the PTB delta f" >&2
  exit 1
fi
if ! grep -q "deltaf_newRTA_gamma_" iSS_code/src/FSSW.cpp \
    || [ ! -f iSS_code/iSS_tables/deltaf_tables/newRTA/bulk/cs2-cfv-weights-quant.dat ]; then
  echo "ERROR: iSS_code does not carry the RTA delta f (kind 31) and its tables" >&2
  exit 1
fi
if ! grep -q "perform_n_body_decay" iSS_code/src/particle_decay.cpp; then
  echo "ERROR: iSS_code does not carry the decayer that honours every channel" >&2
  exit 1
fi
# PDG2021+ tables for iss_dict['particle_list'] = 21 (fetched, GPL-3)
bash iSS_code/utilities/get_PDG2021Plus.sh iSS_code/iSS_tables

# download photonEmission wrapper
clone_repo_at_commit \
  https://github.com/chunshen1987/photonEmission_hydroInterface \
  photonEmission_hydroInterface_code \
  b80fb78c154cc9131162c8205615faffc86d6a49

# download UrQMD afterburner
clone_repo_at_commit \
  https://Chunshen1987@bitbucket.org/Chunshen1987/urqmd_afterburner.git \
  urqmd_code \
  09eeac28b5861d68d166c1f89b2e97e0a0ebfe8f
# In afterburner mode (events read from a file) UrQMD reads the seed of its
# input file (rsd) only after it has seeded itself from the clock, so every run
# differed even with rsd set.  The patch applies the seed once it is read.
(cd urqmd_code/urqmd && patch -p1 --forward < ../../patches/urqmd_fixed_seed.patch)
if ! grep -q "fixed seed makes the afterburner reproducible" \
    urqmd_code/urqmd/src/output.f; then
  echo "ERROR: urqmd_code does not carry patches/urqmd_fixed_seed.patch" >&2
  exit 1
fi

# download SMASH afterburner
clone_repo_at_tag \
  https://github.com/smash-transport/smash.git \
  smash_code \
  SMASH-3.2.2

# PDG2021+ hadron list in SMASH's format (iss_dict['particle_list'] = 21):
# SMASH 3.2.2 reads it with -p/-d unchanged.  The decay file is the one with
# radiative decays, the same channels as the list iSS samples and decays with
# (iSS_code/utilities/get_PDG2021Plus.sh).  GPL-3, fetched at a pinned commit
# of github.com/jordissm/PDG2021Plus (arXiv:2309.01737) and checked.
PDG2021PLUS_COMMIT=002232d34bd3e15df037a2c63d6a6d8d051f5220
mkdir -p smash_code/PDG2021Plus
for pair in \
    "PDG2021Plus-1.0_particles.txt fb973ace2193647c2bd8aaa0b324392ef74b99875910333b2fc270cf35d28980" \
    "PDG2021Plus-1.0_intermediate_decaymodes.txt a91bf7bbbd060dfc23d5cff9915edcfa0e8cbf119cdb650636b8a865d9961bc2"; do
  read -r name sum <<< "${pair}"
  curl -fsSL --retry 3 -o "smash_code/PDG2021Plus/${name}" \
    "https://raw.githubusercontent.com/jordissm/PDG2021Plus/${PDG2021PLUS_COMMIT}/hadron-lists/PDG2021Plus/for_SMASH/${name}"
  echo "${sum}  smash_code/PDG2021Plus/${name}" | sha256sum -c --quiet -
done

# download and build Pythia8 (required to compile SMASH)
#
# Cloned from the ALICE mirror at an exact commit instead of downloaded from
# pythia.org. Every pythia.org tarball path now returns 404 from CI, including
# the current release, and those paths are not stable anyway -- the previous
# pythia8315.tgz URL worked when this image was last built on 2026-10-08 and
# stopped working afterwards. A git pin is immutable in a way a URL is not.
# The tag is v8315-alice1, i.e. PYTHIA 8.3.15, the version SMASH is built against.
#
# PYTHIA_INSTALL_DIR must remain ${HOME}/pythia8315: compile_code_packages.sh
# hardcodes that path via -DPythia_CONFIG_EXECUTABLE when configuring SMASH.
PYTHIA_REPO="https://github.com/alisw/pythia8.git"
PYTHIA_COMMIT="3c980c58fc8fd2a089e5f3aa40135208463c9b38"  # tag v8315-alice1
PYTHIA_VERSION="pythia8315"
PYTHIA_INSTALL_DIR="${HOME}/${PYTHIA_VERSION}"
if [ ! -f "${PYTHIA_INSTALL_DIR}/bin/pythia8-config" ]; then
    echo "Building Pythia8 (${PYTHIA_VERSION}) in ${PYTHIA_INSTALL_DIR} ..."
    (
        cd /tmp
        rm -rf pythia8-src
        git clone --quiet "${PYTHIA_REPO}" pythia8-src
        cd pythia8-src
        git checkout --quiet "${PYTHIA_COMMIT}"
        test "$(git rev-parse HEAD)" = "${PYTHIA_COMMIT}"
        # Defensive: some CI/container checkouts run with core.fileMode=false,
        # which would leave configure non-executable.
        chmod +x configure
        ./configure --prefix="${PYTHIA_INSTALL_DIR}"
        make -j2
        make install
        cd /tmp
        rm -rf pythia8-src
    )
    if [ ! -f "${PYTHIA_INSTALL_DIR}/bin/pythia8-config" ]; then
        echo "ERROR: Pythia8 install did not produce ${PYTHIA_INSTALL_DIR}/bin/pythia8-config" >&2
        exit 1
    fi
else
    echo "Pythia8 already installed at ${PYTHIA_INSTALL_DIR}, skipping."
fi


# download hadronic afterburner toolkit
# QGP-USP = chunshen1987/hadronic_afterburner_toolkit main at 2326ba2 + the
# boost-invariant (2+1)-d dN/dy: keep every particle and divide by the rapidity
# width iSS sampled the parents from, instead of cutting at an acceptance window
# and dividing by that window. Without this the yield is biased low by the
# daughters that leak outside the window, and it costs ~10x the statistics.
clone_repo_at_commit \
  https://github.com/IFUSP-Heavy-Ions/hadronic_afterburner_toolkit.git \
  hadronic_afterburner_toolkit_code \
  d00b6c95b8e17cad22de45c340a80ed15586f9eb \
  QGP-USP
if ! grep -q "dNdy_normalization_width" hadronic_afterburner_toolkit_code/src/Analysis.cpp; then
  echo "ERROR: hadronic_afterburner_toolkit_code does not carry the boost-invariant dN/dy" >&2
  exit 1
fi

#download deltaf_tables for iSS
(
  cd iSS_code/iSS_tables/deltaf_tables/urqmd
  # Older iSS layouts required downloading these tables; the pinned commit
  # already ships them. Keep backward compatibility by running the script
  # only when it exists.
  if [ -x download_NEoS4D_deltafCoeffs.sh ]; then
    bash download_NEoS4D_deltafCoeffs.sh
  elif [ -f download_NEoS4D_deltafCoeffs.sh ]; then
    bash ./download_NEoS4D_deltafCoeffs.sh
  else
    echo "download_NEoS4D_deltafCoeffs.sh not found; using bundled deltaf tables"
  fi
)

# download nucleus configurations for 3D-Glauber
(cd 3dMCGlauber_code/tables; bash download_nucleusTables.sh;)
# download nucleus configurations for IP-Glasma
(cd ipglasma_code/nucleusConfigurations; bash download_nucleusTables.sh;)
# download essential EOS files for hydro simulations
# SMASH_binary argument provides binary EOS tables required when SMASH is the afterburner
(cd MUSIC_code/EOS; bash download_hotQCD.sh SMASH_binary; bash download_hotQCD.sh; bash download_Neos2D.sh bqs;)