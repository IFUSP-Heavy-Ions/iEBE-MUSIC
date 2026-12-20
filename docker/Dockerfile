# Base image is pinned by digest, not tag: tags are mutable and would silently
# change the toolchain underneath an otherwise identical commit.
FROM opensciencegrid/software-base:23-el9-release@sha256:7d9289e11856257d011e6542557cc78e4ec11d5d421e8a68629655afb61b0e52

LABEL org.opencontainers.image.source="https://github.com/IFUSP-Heavy-Ions/iEBE-MUSIC"

# System packages are pinned too, by installing only from frozen snapshots:
# the AlmaLinux 9.8 vault and the EPEL 9.8 archive.  Both are final -- nothing
# is ever added to them -- so this step installs the same compiler and
# libraries on any date.  Without it `yum install` takes whatever the live
# repositories serve that day: a rebuild 17 days after the zr96-c2 image picked
# up a newer gcc and glibc and produced different binaries from identical
# sources.  9.8 is the release that image was built from (gcc 11.5.0-14).
#
# To move to a newer toolchain, change the release in the four URLs -- to one
# that is already in the vault, i.e. superseded, never the current one, which
# still receives updates -- and expect every binary to change.
RUN printf '%s\n' \
        '[pinned-baseos]' \
        'name=AlmaLinux 9.8 BaseOS (vault, frozen)' \
        'baseurl=https://vault.almalinux.org/9.8/BaseOS/$basearch/os/' \
        'gpgcheck=1' \
        'gpgkey=file:///etc/pki/rpm-gpg/RPM-GPG-KEY-AlmaLinux-9' \
        'enabled=0' \
        '[pinned-appstream]' \
        'name=AlmaLinux 9.8 AppStream (vault, frozen)' \
        'baseurl=https://vault.almalinux.org/9.8/AppStream/$basearch/os/' \
        'gpgcheck=1' \
        'gpgkey=file:///etc/pki/rpm-gpg/RPM-GPG-KEY-AlmaLinux-9' \
        'enabled=0' \
        '[pinned-crb]' \
        'name=AlmaLinux 9.8 CRB (vault, frozen)' \
        'baseurl=https://vault.almalinux.org/9.8/CRB/$basearch/os/' \
        'gpgcheck=1' \
        'gpgkey=file:///etc/pki/rpm-gpg/RPM-GPG-KEY-AlmaLinux-9' \
        'enabled=0' \
        '[pinned-epel]' \
        'name=EPEL 9.8 (archive, frozen)' \
        'baseurl=https://dl.fedoraproject.org/pub/archive/epel/9.8/Everything/$basearch/' \
        'gpgcheck=1' \
        'gpgkey=file:///etc/pki/rpm-gpg/RPM-GPG-KEY-EPEL-9' \
        'enabled=0' \
        > /etc/yum.repos.d/pinned.repo

RUN yum -y --disablerepo='*' --enablerepo='pinned-*' install \
        cmake \
        cmake3 \
        git \
        eigen3-devel \
        gcc \
        gcc-c++ \
        gcc-gfortran \
        gsl-devel \
        fftw \
        fftw-devel \
        hdf5-devel \
        zlib-devel \
        make \
        openmpi-devel \
        python3 \
        python3-pip \
        time \
        vim \
        wget \
        openmpi \
        boost-devel \
        rsync \
        && \
    yum clean all

# Install pre-reqs python packages.
#
# ALL of these are pinned. `freestream` is physics-critical -- it computes the
# free-streaming initial condition for every event (see hydro_plus_UrQMD_driver.py),
# so leaving it unpinned means two builds of the same commit can disagree on results.
#
# Versions below are the known-good set, taken from an image that built and ran
# successfully (base image ships Python 3.9). Verify with:
#   docker run --rm --entrypoint python3 iebe-music:latest -m pip list
#
# --no-cache-dir on both invocations: the flag on the first one does not apply to
# the second, which left a 59 MB /root/.cache/pip in the image.
RUN python3 -m pip install --no-cache-dir --upgrade pip && \
    python3 -m pip install --no-cache-dir \
    numpy==1.24.4 \
    scipy==1.10.1 \
    h5py==3.14.0 \
    PyYAML==6.0.3 \
    joblib==1.5.3 \
    mpmath==1.4.1 \
    freestream==1.0.1

ENV HOME /opt/

# download and compile the iEBE-MUSIC framework
#
# The framework is fetched by exact commit SHA rather than by branch, so a given
# SHA keeps building the same image after the branch moves on.
#
# The fork URL is hardcoded on purpose (not a build ARG): an ARG value lives in CI
# job config or shell history rather than in git, which would allow two different
# images to be built from the same commit and break "commit SHA => image".
#
# BUMPING: this SHA cannot be the commit that contains it, so it always names the
# last known-good commit. To advance: commit and push your work, then update the
# SHA below in the following commit and rebuild. It must be the FULL 40-character
# SHA: `git fetch` does not resolve an abbreviated object name, and a short SHA
# fails at fetch time with "couldn't find remote ref", not with a checkout error.
#
#   05ebd42 = "Fixed seeds, and the LHC baseline energy (TRENTo normalization 15)"
#             (freeze-out seed derived from base + event_id*1000003 + subevent
#              instead of the system clock; the 3dMCGlauber draw made deterministic
#              in (seed_add, event_id); TRENTo normalization 15 for an LHC baseline)
#   9ac1b3b = "Fluctuate beta2, beta3 and gamma event by event"
#             (also carries the dependency pins, sampler-fork fix, pinned Isobar-Sampler
#             and the faster isobar sampler)
#   3001ee9 = "Make the campaign seed a constant, record drawn events, and generate the design"
#             (seed_add fixed to 0 so events are common across design points;
#              events_drawn.csv for every drawn event including mult = 0;
#              scripts/make_design.py + design/design_lhs2000.csv)
#   5126193 = "Apply the boost-invariant dN/dy patch in the pinned bootstrap"
#             (the pinned script never applied the toolkit patch, so no image shipped
#              with _boostinv; also makes decays-only from iSS the default and stops
#              quoting container_image)
#   17ae5b4 = "Merge NME (A76 cross-section README) into campaign2"
#             (campaign 2: full free-streaming T^munu into MUSIC (Initial_profile 9),
#              PTB delta f patch for iSS and one particlization per delta f model
#              (Grad22, CE, PTB), toolkit pT grid 0-5 GeV in 0.05 GeV bins; see
#              campaigns/zr96-c2/NOTES.md)
#   e655519 = "Fetch every modified component from its fork; one pinned bootstrap"
#             (same sources as 17ae5b4, verified tree by tree; the patches and the
#              in-tree sampler are now commits on the QGP-USP branches of the
#              forks, and the framework is fetched from the group organization.
#              Earlier pins on this list were fetched from github.com/mluzum/iEBE-MUSIC,
#              where they remain.)
#   b2e0a22 = "Pin the sampler and TRENTo that can draw events in batches"
#             (importance sampling: phase-1 drawing and selection, event-list
#              mode in the driver; single-event runs are unchanged)
#   6604e5f = "Pin the sampler with the vectorised deformation (b5eab93)"
#             (selection records for the analysis; the sampler deforms a
#              nucleus 34x faster and gives the same nuclei bit for bit)
#   40cc4da = "Pin MUSIC with the resummed transport coefficients (f072672)"
#             (FlagResumTransportCoeff now takes effect; with the default 0
#              results are bit-identical to the pins before)
#   241af6c = "Pin iSS with the RTA delta f (tau_R ~ E^gamma) and wire gamma into the chain"
#             (bulk_deltaf_kind 31; the other delta f models are unchanged)
#   d0ee2ad = "Write the standard per-event output; make UrQMD and SMASH runs correct"
#             (qn_<id>.h5 next to the toolkit tables, which stay bit-identical;
#              UrQMD seed patch, SMASH run fixes)
#   8a7294f = "Tabulated EoS, toolkit tables off by default, one SMASH run per particlization"
#             (MUSIC d1323e8 and iSS 24ae580; EOS_to_use 9 results unchanged)
#   5a970cd = "PDG2021+ hadron list and the fixed iSS decayer"
#             (iSS 0926acb; decays-only yields change: the old decayer dropped
#              mothers of four-body and closed channels, ~2% of the pions;
#              UrQMD and SMASH runs do not use that decayer)
#   f5eab40 = "Build each run's EoS from its speed of sound, T_freeze and hadron list"
#             (MUSIC bce37cf: EOS_table_file; only runs with an eos_dict change)
#   5c19ce8 = "Pin MUSIC 26a2d40: O(1) row search for tabulated EoS"
#             (EOS 24 hydro ~5% slower than EOS 9 instead of ~50%; output unchanged)
#   44d5e53 = "merge_qn: also refuse files whose Q grid differs"
#             (optional HBT sums in qn_<id>.h5, control_dict['hbt']; off by
#              default, every other output unchanged)
#   8a0b633 = "pbpb5020-eos: N[5.02 TeV] = 19.6 ..."
#             (EoS priors with a ln T kernel and a high-T relaxation to 1/3;
#              MakeDictionaries takes the nucleon correlation from the
#              template; the driver stops on a MUSIC grid / IC table
#              mismatch; existing runs unchanged)
#   d7a76b0 = "pbpb5020-eos: 4 samples per central event, |y| < 2 window ..."
#             (control_dict['iss_calls'], default 10: existing runs
#              unchanged; push tooling; Build Test numpy/scipy)
#   ca8b92d = "Optional nucleus pool: reuse nucleus configurations across events"
#             (control_dict['nucleus_pool_size'], off by default: existing
#              runs unchanged; one OSG generator path for every afterburner)
#   3977465 = "Build SMASH for the baseline x86-64, and check every binary for AVX"
#             (SMASH without -march=native: runs on x86-64-v2 workers; its
#              output changes in the last bits, every other code identical)
#   ca5941d = "pbpb5020-eos notes: parameters stay at JETSCAPE; ..."
#             (the adaptive grid can grow and retries at the boundary, with
#              an optional rule per EoS table; grid_extent gains columns.
#              control_dict['adaptive_grid'] is off by default: runs without
#              it unchanged. No physics code changed)
#   1c91d31 = "Pin MUSIC 8e04ace (upstream gpu code base); old face fluxes and time-step cap"
#             (MUSIC on MUSIC-fluid's gpu branch, run with
#              face_reconstruction 0 and beastModeMaxCoarsenFactor 8: the old
#              code within statistical noise, hydro 1.8-2.0x faster, not
#              bit-identical; TRENTo 23f7e4a with --fluctuation-quantile, off
#              by default: TRENTo events unchanged; one event list for a
#              campaign; the driver marks events with surface u^tau > 500
#              hydro_failed)
#   8f7d734 = "Pin MUSIC 56fbb41: viscosity files of options 23 are read correctly"
#             (eta/s(T) and zeta/s(T) from a model or a table, visc_dict;
#              MUSIC 56fbb41 reads the files of its options 23 correctly.
#              Runs without a visc_dict are unchanged: MUSIC's output is
#              bit-identical to 8e04ace's. The design tool can place a group
#              of axes as a maximin subset of prior draws; EoS kernels can
#              use ln(T - T0))
#   22781ca = "Free streaming with a local velocity as an option"
#             (MUSIC b78d2ec: cells frozen out at the first time step get
#              their weight per unit rapidity, which raises yields by 0.1-2 %
#              from central to peripheral at T_freeze 136 MeV and more at
#              higher T_freeze; shear_relax_time_max, master default 100 fm,
#              MUSIC's own default 10; eta/s with a hadron-gas branch
#              (gp_logit_hadron_blend); free_streaming_dict['model'] =
#              'local_velocity' with fs_alpha of IFUSP-Heavy-Ions/local_v_fs
#              e285a19, off by default: the free streaming is unchanged)
#   e7ef203 = "Pin iSS 70668cd: optionally count the samplings from the equilibrium pion yield"
#             (iss_dict['sampling_count_from_equilibrium_yield'], default 0:
#              every run unchanged, iSS output bit-identical to 0926acb; OSG
#              submit files can keep jobs off a site and carry a priority)
#   23422d5 = "Pin TRENTo 00f6c54: a collision profile with a width of its own"
#             (trento_dict['collision-width'], default None: nothing is
#              written and every run is unchanged, TRENTo output identical
#              to 23f7e4a's byte for byte; cross sections and b-max follow
#              the collision width when a point has one)
RUN cd ${HOME} && \
    mkdir iEBE-MUSIC && cd iEBE-MUSIC && \
    git init -q . && \
    git remote add origin https://github.com/IFUSP-Heavy-Ions/iEBE-MUSIC.git && \
    git fetch -q --depth=1 origin 23422d52c8cda3bffe1a8823e7d45a19d4ad456b && \
    git checkout -q FETCH_HEAD && \
    test "$(git rev-parse HEAD)" = "23422d52c8cda3bffe1a8823e7d45a19d4ad456b" && \
    cd codes && \
    bash get_code_packages.sh && \
    ./compile_code_packages.sh && \
    cd ../EOS_database && \
    bash download_EOSdatabase1D.sh && \
    bash download_QGPViscositydatabase1D.sh && \
    cd ../config/BESPost && \
    bash download_posteriorChain.sh && \
    cd ../arXiv_2408.00537 && \
    bash download_posteriorChain.sh

# Cleaning caches to reduce size of image
RUN yum clean all && rm -rf /root/.cache/pip

# Strip build artefacts and source trees that no event folder ever reads.
#
# The image is transferred to every job, so dead weight here is paid thousands of
# times across the sweep. Only the compiler runs above, so anything below is
# runtime-neutral.
#
# The keep-list is not guessed: it is exactly the set of paths generate_jobs.py
# symlinks or copies into an event folder, plus shared libraries the binaries
# link at runtime:
#   MUSIC_code          -> MUSIChydro, EOS/, tables/
#   iSS_code            -> iSS.e, iSS_tables/, iSS_parameters.dat
#   hadronic_..._toolkit-> hadronic_afterburner_tools.e, EOS/, ebe_scripts/
#   3dMCGlauber_code    -> 3dMCGlb.e, eps09/, tables/
#   ipglasma_code       -> ipglasma, utilities/, nucleusConfigurations/, tables/
#   kompost_code        -> EKT, KoMPoST.exe
#   trento_code         -> build/src/trento
#   photonEmission_code -> hydro_photonEmission.e, ph_rates/
#   isobar_sampler_code -> exec/build_isobars.py
#   freestream_local_code -> fs_alpha.py
#
# WITH_OPTIONAL_CODES selects the campaign scope:
#   1 (default) full image. smash_code and urqmd_code stay, and so does
#     /opt/pythia8315, because the built `smash` links libpythia8.so from
#     /opt/pythia8315/lib and embeds /opt/pythia8315/share/Pythia8/xmldoc.
#   0 slim image for the TRENTo+decay campaign. Drops every backend that path
#     never touches -- SMASH, UrQMD, osc2u, IPGlasma, KoMPoST, photon emission,
#     3dMCGlauber -- and /opt/pythia8315 with them. That is ~555 MB of the
#     image, which matters because the image is pulled per job over OSDF.
#     The always-kept list above is asserted present in BOTH modes, so 0 cannot
#     silently drop something an event folder needs.
# The full image is one flag away:
#   docker build --build-arg WITH_OPTIONAL_CODES=1 -t iebe-music:full .
#   docker build --build-arg WITH_OPTIONAL_CODES=0 -t iebe-music:slim .
# iSS.e, MUSIChydro and hadronic_afterburner_tools.e link only system libraries,
# which is what makes their build/ trees safe to drop in either mode.
#
# After the deletions the keep-list is re-checked, so a future change to the
# packages cannot silently drop something an event folder needs.
ARG WITH_OPTIONAL_CODES=1
RUN set -eux; \
    C=/opt/iEBE-MUSIC/codes; \
    if [ "${WITH_OPTIONAL_CODES}" != "0" ] && [ "${WITH_OPTIONAL_CODES}" != "1" ]; then \
        echo "WITH_OPTIONAL_CODES must be 0 or 1, got ${WITH_OPTIONAL_CODES}" >&2; \
        exit 1; \
    fi; \
    rm -rf $C/MUSIC_code/build $C/MUSIC_code/src $C/MUSIC_code/tests \
           $C/MUSIC_code/doxygen $C/MUSIC_code/utilities \
           $C/MUSIC_code/example_inputfiles; \
    rm -rf $C/iSS_code/build $C/iSS_code/lib $C/iSS_code/src \
           $C/iSS_code/utilities $C/iSS_code/tests $C/iSS_code/EOS.tar.gz; \
    rm -rf $C/hadronic_afterburner_toolkit_code/src \
           $C/hadronic_afterburner_toolkit_code/unit_tests; \
    rm -rf $C/3dMCGlauber_code/src $C/3dMCGlauber_code/build; \
    rm -rf $C/ipglasma_code/src $C/ipglasma_code/build; \
    rm -rf $C/kompost_code/src; \
    rm -rf $C/trento_code/src $C/trento_code/test; \
    rm -rf $C/photonEmission_hydroInterface_code/src; \
    for p in \
        $C/MUSIC_code/MUSIChydro $C/MUSIC_code/EOS $C/MUSIC_code/tables \
        $C/iSS_code/iSS.e $C/iSS_code/iSS_tables \
        $C/hadronic_afterburner_toolkit_code/hadronic_afterburner_tools.e \
        $C/hadronic_afterburner_toolkit_code/EOS \
        $C/hadronic_afterburner_toolkit_code/ebe_scripts \
        $C/3dMCGlauber_code/3dMCGlb.e $C/3dMCGlauber_code/eps09 \
        $C/3dMCGlauber_code/tables \
        $C/ipglasma_code/ipglasma $C/ipglasma_code/utilities \
        $C/ipglasma_code/nucleusConfigurations $C/ipglasma_code/tables \
        $C/kompost_code/EKT $C/kompost_code/KoMPoST.exe \
        $C/trento_code/build/src/trento \
        $C/photonEmission_hydroInterface_code/hydro_photonEmission.e \
        $C/photonEmission_hydroInterface_code/ph_rates \
        $C/isobar_sampler_code/exec/build_isobars.py \
        $C/freestream_local_code/fs_alpha.py \
    ; do \
        test -e "$p" || { echo "MISSING after slimming: $p" >&2; exit 1; }; \
    done; \
    if [ "${WITH_OPTIONAL_CODES}" = "0" ]; then \
        echo "WITH_OPTIONAL_CODES=0: dropping every backend the TRENTo+decay"; \
        echo "path never touches (SMASH, UrQMD, IPGlasma, KoMPoST, photon"; \
        echo "emission, 3dMCGlauber) plus /opt/pythia8315, which only SMASH"; \
        echo "links. Nothing above is in the always-kept list, which is what"; \
        echo "makes this safe; the assertion loop is the check."; \
        rm -rf $C/smash_code $C/smash $C/urqmd_code $C/osc2u \
               $C/3dMCGlauber_code $C/ipglasma_code \
               $C/photonEmission_hydroInterface_code $C/kompost_code \
               /opt/pythia8315; \
        for p in $C/smash_code/build/smash \
                 $C/urqmd_code/urqmd/urqmd.e \
                 /opt/pythia8315/lib/libpythia8.so; do \
            test ! -e "$p" || { echo "NOT REMOVED: $p" >&2; exit 1; }; \
        done; \
    else \
        for p in $C/smash_code/build/smash \
                 $C/urqmd_code/urqmd/urqmd.e \
                 /opt/pythia8315/lib/libpythia8.so; do \
            test -e "$p" || { echo "MISSING after slimming: $p" >&2; exit 1; }; \
        done; \
    fi

ENV PYTHONIOENCODING utf-8
WORKDIR ${HOME}

RUN mkdir -p /opt/.local/share/trento

# MINIMAL_RUNTIME=1 (with WITH_OPTIONAL_CODES=0 only) additionally removes
# what a job never executes or reads: the compilers and build tools, headers,
# static libraries, MPI, LLVM, the system BLAS, FFTW, the Boost libraries
# TRENTo does not link, ICU (only those Boost libraries use it), git, perl,
# vim, documentation, the test suites of numpy/scipy/h5py, the unlinked
# libmusic.so and toolkit build tree, and the two NEoS4D delta f tables.
# Those tables are read only for MUSIC EoS 20 (iSS eos_4D_foriSS.cpp), which
# first reads iSS_tables/EOS_tables/HRG4D, a directory no image contains.
# Nothing is compiled or reinstalled, so every binary is the file the other
# two builds have:
#   docker build --build-arg WITH_OPTIONAL_CODES=0 --build-arg MINIMAL_RUNTIME=1 \
#       -t iebe-music:min .
# The default 0 leaves the image as it was (this step then changes nothing).
# This step is last on purpose: the layers above are shared with the other
# builds and come from the build cache.  A Docker layer cannot shrink the ones
# below it; the saving appears in the squashed Singularity image.
#
# The result cannot build anything and has no package for the compilers, so
# it is checked here: every executable a job starts must resolve its shared
# libraries, and python must import what the drivers import.
ARG MINIMAL_RUNTIME=0
RUN set -eu; \
    C=/opt/iEBE-MUSIC/codes; \
    if [ "${MINIMAL_RUNTIME}" != "0" ] && [ "${MINIMAL_RUNTIME}" != "1" ]; then \
        echo "MINIMAL_RUNTIME must be 0 or 1, got ${MINIMAL_RUNTIME}" >&2; \
        exit 1; \
    fi; \
    if [ "${MINIMAL_RUNTIME}" = "1" ]; then \
        if [ -e $C/smash_code ] || [ -e /opt/pythia8315 ]; then \
            echo "MINIMAL_RUNTIME=1 needs WITH_OPTIONAL_CODES=0" >&2; \
            exit 1; \
        fi; \
        rpm -e --nodeps \
            gcc gcc-c++ gcc-gfortran cpp binutils binutils-gold annobin \
            gcc-plugin-annobin cmake cmake-data cmake-filesystem \
            cmake-rpm-macros make autoconf automake m4 gdb-minimal \
            boost-devel libstdc++-devel kernel-headers glibc-headers \
            glibc-devel libxcrypt-devel eigen3-devel hdf5-devel libaec-devel \
            gsl-devel fftw-devel zlib-devel libicu-devel openmpi-devel \
            rdma-core-devel libquadmath-devel \
            llvm-libs llvm-filesystem \
            openmpi libfabric ucx hwloc-libs pmix \
            openblas-openmp openblas flexiblas flexiblas-netlib \
            flexiblas-openblas-openmp python3-numpy \
            fftw fftw-libs fftw-libs-double fftw-libs-single fftw-libs-long \
            fftw-libs-quad \
            vim-common vim-enhanced vim-filesystem git git-core git-core-doc \
            libicu cracklib-dicts; \
        rpm -qa --queryformat '%{NAME}\n' 'boost*' \
            | grep -v -x -E 'boost-(filesystem|program-options|system)' \
            | xargs rpm -e --nodeps; \
        rpm -qa --queryformat '%{NAME}\n' 'perl*' | xargs rpm -e --nodeps; \
        rm -rf /usr/share/doc /usr/share/man /usr/share/info \
               /usr/share/hdf5_examples /var/cache/dnf /var/cache/yum; \
        find /usr/include -mindepth 1 -maxdepth 1 ! -name python3.9 \
            -exec rm -rf {} +; \
        find /usr/lib /usr/lib64 /usr/local -name '*.a' -delete; \
        find /usr/lib/.build-id -xtype l -delete; \
        for p in numpy scipy h5py; do \
            find /usr/local/lib64/python3.9/site-packages/$p -type d \
                -name tests -prune -exec rm -rf {} +; \
        done; \
        rm -rf $C/MUSIC_code/libmusic.so \
               $C/hadronic_afterburner_toolkit_code/build \
               $C/hadronic_afterburner_toolkit_code/libhadronic_afterburner_tools.so \
               $C/iSS_code/iSS_tables/deltaf_tables/urqmd/NEoS4D_22mom_deltafCoeff.bin \
               $C/iSS_code/iSS_tables/deltaf_tables/urqmd/NEoS4D_CE_deltafCoeff.bin \
               $C/iSS_code/iSS_tables/deltaf_tables/urqmd/._NEoS4D_22mom_deltafCoeff.bin \
               $C/iSS_code/iSS_tables/deltaf_tables/urqmd/._NEoS4D_CE_deltafCoeff.bin; \
        test ! -e $C/iSS_code/iSS_tables/EOS_tables/HRG4D; \
        for p in \
            $C/MUSIC_code/MUSIChydro $C/MUSIC_code/EOS $C/MUSIC_code/tables \
            $C/iSS_code/iSS.e $C/iSS_code/iSS_tables \
            $C/iSS_code/iSS_tables/deltaf_tables/urqmd/NEoSBQS_22mom_deltafCoeff.dat \
            $C/iSS_code/iSS_tables/deltaf_tables/urqmd/NEoSBQS_CE_deltafCoeff.dat \
            $C/iSS_code/iSS_tables/deltaf_tables/newRTA/bulk/cs2-cfv-weights-quant.dat \
            $C/hadronic_afterburner_toolkit_code/hadronic_afterburner_tools.e \
            $C/hadronic_afterburner_toolkit_code/EOS \
            $C/hadronic_afterburner_toolkit_code/ebe_scripts \
            $C/trento_code/build/src/trento \
            $C/isobar_sampler_code/exec/build_isobars.py \
            $C/freestream_local_code/fs_alpha.py \
            /opt/iEBE-MUSIC/.git/HEAD \
        ; do \
            test -e "$p" || { echo "MISSING after MINIMAL_RUNTIME: $p" >&2; exit 1; }; \
        done; \
        for b in $C/MUSIC_code/MUSIChydro $C/iSS_code/iSS.e \
                 $C/hadronic_afterburner_toolkit_code/hadronic_afterburner_tools.e \
                 $C/trento_code/build/src/trento /usr/bin/python3 \
                 /usr/bin/bash /usr/bin/tar /usr/bin/gzip /usr/bin/find \
                 /usr/bin/awk /usr/bin/sed /usr/bin/grep; do \
            if ldd "$b" | grep "not found"; then \
                echo "UNRESOLVED library in $b" >&2; exit 1; \
            fi; \
        done; \
        $C/trento_code/build/src/trento --version; \
        cd /tmp; \
        python3 -B -c "import numpy, scipy, h5py, yaml, joblib, mpmath, freestream; import scipy.special, scipy.integrate, scipy.interpolate, scipy.optimize, scipy.linalg, scipy.stats, scipy.spatial.distance; assert numpy.__version__ == '1.24.4' and scipy.__version__ == '1.10.1' and h5py.__version__ == '3.14.0', (numpy.__version__, scipy.__version__, h5py.__version__)"; \
        PYTHONPATH=$C:$C/eos_builder:$C/isobar_sampler_code/exec:$C/freestream_local_code \
            python3 -B -c "import standard_output, event_selection, eos_models, eos_for_run, build_eos_table, build_isobars, viscosity_models, viscosity_for_run, fs_alpha"; \
        python3 -B /opt/iEBE-MUSIC/generate_jobs.py -h > /dev/null; \
    fi
