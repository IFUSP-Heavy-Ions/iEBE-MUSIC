#!/usr/bin/env python3
"""This script generate all the running jobs."""

import sys
import re
import os
from os import path, mkdir, remove
import shutil
import subprocess
import argparse
import pickle
import random
import time
import json
import yaml
from math import ceil
from glob import glob
from utilities.Pick_EOS_From_File import fetch_an_EOS
from utilities.Pick_QGPviscosity_From_File import fetchShearViscosity1D, fetchBulkViscosity1D

centrality_list = [(0.00, 0.15, '0-5', 0.05), (0.15, 0.30, '5-10', 0.05),
                   (0.30, 0.45, '10-20', 0.10), (0.45, 0.55, '20-30', 0.10),
                   (0.55, 0.65, '30-40', 0.10), (0.65, 0.75, '40-50', 0.10),
                   (0.75, 0.80, '50-60', 0.10), (0.80, 0.85, '60-70', 0.10),
                   (0.85, 0.90, '70-80', 0.10), (0.90, 0.95, '80-90', 0.10),
                   (0.95, 1.00, '90-100', 0.10)]

known_initial_types = [
    "IPGlasma", "IPGlasma+KoMPoST", "3DMCGlauber_dynamical",
    "3DMCGlauber_participants", "3DMCGlauber_consttau", "TRENTo"
]

known_afterburner_types = ["UrQMD", "decay", "SMASH"]

support_cluster_list = [
    'nersc', 'wsugrid', "osg", "local", "guillimin", "mcgill", 'stampede2',
    "anvil"
]


def write_script_header(cluster, script, n_threads, event_id, walltime,
                        working_folder):
    """This function write the header of the job submission script"""
    mem = 4*n_threads
    if cluster == "nersc":
        script.write("""#!/bin/bash -l
#SBATCH -p shared
#SBATCH -n 1
#SBATCH -J {0:s}
#SBATCH -t {1:s}
#SBATCH -L SCRATCH
""".format(event_id, walltime))
    elif cluster == "guillimin":
        script.write("""#!/usr/bin/env bash
#PBS -N {0:s}
#PBS -l nodes=1:ppn={1:d}
#PBS -l walltime={2:s}
#PBS -S /bin/bash
#PBS -e test.err
#PBS -o test.log
#PBS -A cqn-654-ad
#PBS -q sw
#PBS -d {3:s}
""".format(event_id, n_threads, walltime, working_folder))
    elif cluster == "mcgill":
        script.write("""#!/usr/bin/env bash
#PBS -N {0:s}
#PBS -l nodes=1:ppn={1:d}:irulan
#PBS -l walltime={2:s}
#PBS -S /bin/bash
#PBS -e test.err
#PBS -o test.log
#PBS -d {3:s}
""".format(event_id, n_threads, walltime, working_folder))
    elif cluster == "wsugrid":
        script.write("""#!/usr/bin/env bash
#SBATCH --job-name {0:s}
#SBATCH -q primary
#SBATCH -N 1
#SBATCH -n {1:d}
#SBATCH --mem={2:.0f}G
#SBATCH -t {3:s}
#SBATCH -e job.err
#SBATCH -o job.log

cd {4:s}
""".format(event_id, n_threads, mem, walltime, working_folder))
    elif cluster == "stampede2":
        script.write("""#!/usr/bin/env bash

source $WORK/iEBE-MUSIC/Cluster_supports/Stampede2/bashrc
""")
    elif cluster == "anvil":
        script.write("""#!/usr/bin/env bash

source $PROJECT/iEBE-MUSIC/Cluster_supports/Anvil/bashrc
""")
    elif cluster in ("local", "osg"):
        script.write("#!/bin/bash")
    else:
        print("\U0001F6AB  unrecoginzed cluster name :", cluster)
        print("Available options: ", support_cluster_list)
        exit(1)


def generate_Stampede2_mpi_job_script(folder_name, nodeType, n_nodes, n_jobs,
                                      n_threads, walltime):
    """This function generates job script for Stampede2"""
    working_folder = folder_name

    if nodeType not in ["skx", "icx", "knl"]:
        nodeType = "skx"

    queueName = '{}-normal'.format(nodeType)
    if nodeType == "knl":
        queueName = 'normal'

    script = open(path.join(working_folder, "submit_MPI_jobs.script"), "w")
    script.write("""#!/bin/bash -l
#SBATCH -J iEBEMUSIC
#SBATCH -o job.o%j
#SBATCH -e job.e%j
#SBATCH -p {0:s}
#SBATCH -N {1:d}
#SBATCH -n {2:d}
#SBATCH -t {3:s}
#SBATCH -A TG-PHY210068
##SBATCH -A TG-PHY200093

source $WORK/iEBE-MUSIC/Cluster_supports/Stampede2/bashrc

export OMP_PROC_BIND=true
export OMP_PLACES=threads
export OMP_NUM_THREADS={4:d}

module load ooops
set_io_param_batch $SLURM_JOBID 0 low

ibrun python3 job_MPI_wrapper.py

# after all runs finish, collect results into one hdf5 file
# and transfer it to $WORK
rm -fr temp
mkdir temp
./collect_events_singularity.sh `pwd` temp
mkdir -p $WORK/RESULTS
cp -r temp/* $WORK/RESULTS/
rm -fr `pwd`

""".format(queueName, n_nodes, n_jobs, walltime, n_threads))
    script.close()


def generate_Anvil_mpi_job_script(folder_name, queueName, n_nodes, nTaskPerNode,
                                  n_threads, walltime):
    """This function generates job script for Anvil"""
    working_folder = folder_name

    if queueName not in ["wholenode", "wide", "shared"]:
        queueName = "wholenode"

    script = open(path.join(working_folder, "submit_MPI_jobs.script"), "w")
    script.write("""#!/bin/bash -l
#SBATCH -J iEBEMUSIC
#SBATCH -o job.o%j
#SBATCH -e job.e%j
#SBATCH -p {0:s}
#SBATCH --nodes={1:d}
#SBATCH --ntasks-per-node={2:d}
#SBATCH --cpus-per-task={4:d}
#SBATCH --time={3:s}
#SBATCH -A phy210068

source $PROJECT/iEBE-MUSIC/Cluster_supports/Anvil/bashrc

export OMP_PROC_BIND=true
export OMP_PLACES=threads
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

mpirun -np $SLURM_NTASKS python3 job_MPI_wrapper.py

# after all runs finish, collect results into one hdf5 file
# and transfer it to $PROJECT
rm -fr temp
mkdir temp
./collect_events.sh `pwd` temp
mkdir -p $PROJECT/RESULTS
cp -r temp/* $PROJECT/RESULTS/
rm -fr `pwd`

""".format(queueName, n_nodes, nTaskPerNode, walltime, n_threads))
    script.close()


def generate_nersc_mpi_job_script(folder_name, nodeType, n_nodes, n_threads,
                                  n_jobs_per_node, walltime):
    """This function generates job script for NERSC"""
    working_folder = folder_name

    nodeOption = "haswell"
    if nodeType == "knl":
        nodeOption = "knl,quad,cache"

    script = open(path.join(working_folder, "submit_MPI_jobs.script"), "w")
    script.write("""#!/bin/bash -l
#SBATCH --qos=regular
#SBATCH -N {0:d}
#SBATCH -A m1820
#SBATCH -J music
#SBATCH -t {1:s}
#SBATCH -L SCRATCH
#SBATCH -C {2:s}
#SBATCH --mail-type=ALL
#SBATCH --mail-user=chunshen1987@gmail.com

export OMP_PROC_BIND=true
export OMP_PLACES=threads

num_of_nodes={0:d}
# run all the job
for (( nodeid=1; nodeid <= $num_of_nodes; nodeid++ ))
do
    export OMP_NUM_THREADS={3:d}
    srun -N 1 -n {4:d} -c {3:d} python job_MPI_wrapper.py {4:d} $nodeid &
done
wait
""".format(n_nodes, walltime, nodeOption, n_threads, n_jobs_per_node))
    script.close()


def generate_full_job_script(cluster_name, folder_name, database, initial_type,
                             n_hydro, ev0_id, n_urqmd, n_threads, para_dict,
                             afterburner_type):
    """This function generates full job script"""
    working_folder = folder_name
    event_id = working_folder.split('/')[-1]
    walltime = '100:00:00'

    if cluster_name == "osg":
        enableCheckPoint = True
    else:
        enableCheckPoint = False

    script = open(path.join(working_folder, "submit_job.script"), "w")
    write_script_header(cluster_name, script, n_threads, event_id, walltime,
                        working_folder)
    script.write("\nseed_add=${1:-0}\n")

    try:
        kompostFileName = para_dict.kompost_dict["KoMPoSTInputs"][
            "OutputFileTag"]
    except:
        kompostFileName = "ekt"

    trentoOutput = "test_path.dat"
    if hasattr(para_dict, 'trento_dict'):
        trentoOutput = para_dict.trento_dict.get('output', trentoOutput)

    control_dict = getattr(para_dict, 'control_dict', {})
    adaptiveGrid = bool(control_dict.get('adaptive_grid', False))

    free_stream_dict = getattr(para_dict, 'free_streaming_dict', {})
    freeStreamTau = float(free_stream_dict.get('tau', 1.0))
    freeStreamGridMax = float(free_stream_dict.get('grid_max', 10.0))
    freeStreamGridStep = float(free_stream_dict.get('grid_step', 0.2))

    script.write("""
python3 hydro_plus_UrQMD_driver.py {0:s} {1:s} {2:d} {3:d} {4:d} {5:d} {6} {7} {8} {9} $seed_add {10} {11} {12} {13:s} {14:s} {15:s} {16:g} {17:g} {18:g} {19:s}
""".format(initial_type, database, n_hydro, ev0_id, n_urqmd, n_threads,
           para_dict.control_dict["save_ipglasma_results"],
           para_dict.control_dict["save_kompost_results"],
           para_dict.control_dict["save_hydro_surfaces"],
           para_dict.control_dict["save_UrQMD_files"],
           para_dict.control_dict["compute_polarization"],
           para_dict.control_dict["compute_photon_emission"], enableCheckPoint,
           afterburner_type, kompostFileName, trentoOutput, freeStreamTau,
           freeStreamGridMax, freeStreamGridStep,
           "true" if adaptiveGrid else "false"))
    script.write("""

status=$?
if [ $status -ne 0 ]; then
    exit $status
fi""")
    script.close()


############## GENERATES SCRIPTS FOR TRENTo #######################
def generate_script_trento(folder_name, nthreads, trento_output, event_id,
                           nucleus_pool_size=None):
    """This function generates scripts for TRENTo simulation with Isobar-Sampler
    
    Args:
        folder_name: event folder path
        nthreads: number of threads
        trento_output: output filename for initial condition
        event_id: event index used only during folder generation
        nucleus_pool_size: control_dict['nucleus_pool_size']; None (default)
            gives every event two fresh nuclei and writes the same script as
            before the option existed (see nucleus_slots below)
    """

    working_folder = folder_name

    script = open(path.join(working_folder, "run_trento.sh"), "w")

    results_folder = 'trento_results'
    script.write("""#!/bin/bash

results_folder={0:s}
evid=$1
# TRENTo uses 0 as "no seed" in its RNG API, so shift the event index by one
# to keep the mapping event 0 -> seed 1, event 1 -> seed 2, etc.
trento_seed=$((evid + 1))

 (
cd TRENTo

mkdir -p $results_folder
rm -fr $results_folder/*
rm -fr nuclei_target nuclei_projectile
""".format(results_folder))

    if nthreads > 0:
        script.write("""
export OMP_NUM_THREADS={0:d}
""".format(nthreads))

    if nucleus_pool_size:
        pool = int(nucleus_pool_size)
        if pool < 1:
            raise ValueError("control_dict['nucleus_pool_size'] must be >= 1")
        # A finite pool of M configurations per side, reused across events
        # (TRENTo gives every use its own random 3D rotation, seeded by the
        # event id).  Event g = q*M + r takes target slot r and projectile
        # slot (r + q) mod M: the same addresses as without a pool for g < M,
        # and no (target, projectile) pair repeats before M**2 events.
        # scripts/draw_events.py --pool-slots uses the same mapping.
        nucleus_slots = (
            "nucleus_pool_size={0:d}\n"
            "target_slot=$(( evid % nucleus_pool_size ))\n"
            "projectile_slot=$(( (evid + evid / nucleus_pool_size) "
            "% nucleus_pool_size ))\n"
            "target_start=$(address_of $(( 2 * target_slot )))\n"
            "projectile_start=$(address_of $(( 2 * projectile_slot + 1 )))\n"
        ).format(pool)
    else:
        nucleus_slots = ("target_start=$(address_of $(( 2 * evid )))\n"
                         "projectile_start=$(address_of $(( 2 * evid + 1 )))\n")

    trento_script = """
    # Run Isobar-Sampler ...

# Nucleus pool addresses for this event.
#
# Previously event `evid` used seed rows 2*evid and 2*evid+1, which bound the
# run to half the rows of the shipped pool (5000 events) and meant the row was
# only meaningful for that file. Addresses are now mapped through a Weyl
# sequence -- multiply by the golden-ratio constant mod 2^32 -- which is a
# bijection on [0, 2^32), so addresses do not repeat before 4.3e9 events and
# spread evenly over the pool. The mapping depends only on `evid`: never on
# any nuclear parameter, which is what keeps the design points synchronised.
address_of() { echo $(( ($1 * 2654435761) & 0xFFFFFFFF )); }
@NUCLEUS_SLOTS@printf "%s %s\n" "$target_start" "$projectile_start" > "$results_folder/start_configuration.txt"

TARGET_START=${target_start} PROJECTILE_START=${projectile_start} python3 - <<'PY'
import os
import yaml

target_start = int(os.environ["TARGET_START"])
projectile_start = int(os.environ["PROJECTILE_START"])

for conf_file, start in [
    ("Isobar-Sampler_target/isobars-conf_target.yaml", target_start),
    ("Isobar-Sampler_projectile/isobars-conf_projectile.yaml", projectile_start),
]:
    with open(conf_file, "r") as f:
        conf = yaml.safe_load(f)

    conf["isobar_samples"]["number_configs"]["value"] = 1
    conf["isobar_samples"]["start_configuration"] = {
        "description": "Starting configuration index in the seeds file",
        "value": int(start),
    }

    with open(conf_file, "w") as f:
        yaml.safe_dump(conf, f, sort_keys=False)
PY

(
cd Isobar-Sampler_target
./build_isobars.py isobars-conf_target.yaml > run.log
mv nuclei_target ..
)
(
cd Isobar-Sampler_projectile
./build_isobars.py isobars-conf_projectile.yaml  > run.log
mv nuclei_projectile ..
)
python3 - <<'PY'
from pathlib import Path

import h5py
import numpy as np


def dump_coords(hdf_path, txt_path):
    with h5py.File(hdf_path, "r") as f:
        dataset_name = next(iter(f.keys()))
        coords = f[dataset_name][:]

    if coords.ndim == 3:
        coords = coords[0]

    header = "x y z"
    np.savetxt(txt_path, coords, fmt="%.8e", header=header, comments="")


target_hdf = next(Path("nuclei_target").glob("*.hdf"))
projectile_hdf = next(Path("nuclei_projectile").glob("*.hdf"))

dump_coords(target_hdf, target_hdf.with_suffix(".txt"))
dump_coords(projectile_hdf, projectile_hdf.with_suffix(".txt"))
PY
# Run TRENTo...
./trento -c input --random-seed=$trento_seed > run.log
cp nuclei_target/*.hdf $results_folder/target_nucleus.hdf
cp nuclei_projectile/*.hdf $results_folder/projectile_nucleus.hdf
cp nuclei_target/*.txt $results_folder/target_nucleus.txt
cp nuclei_projectile/*.txt $results_folder/projectile_nucleus.txt
cp Isobar-Sampler_target/isobars-conf_target.yaml $results_folder/
cp Isobar-Sampler_projectile/isobars-conf_projectile.yaml $results_folder/
cp run.log $results_folder/
RESULTS_FOLDER="$results_folder" python3 - <<'PY'
import json
import os
from pathlib import Path

results_folder = Path(os.environ["RESULTS_FOLDER"])
run_log = Path("run.log").read_text().splitlines()

summary = {
    "impact_parameter": None,
    "euler_angles": [],
}

for line in run_log:
    if line.startswith("impact_parameter "):
        summary["impact_parameter"] = float(line.split()[1])
    elif line.startswith("euler_angles "):
        _, a1, a2, a3 = line.split()
        summary["euler_angles"].append([float(a1), float(a2), float(a3)])

with open(results_folder / "sampling_metadata.json", "w") as f:
    json.dump(summary, f, indent=2)
PY
mv __TRENTO_OUTPUT__ $results_folder/
 )
"""
    script.write(trento_script.replace("__TRENTO_OUTPUT__", trento_output)
                 .replace("@NUCLEUS_SLOTS@", nucleus_slots))
    script.close()


###################################################################


def generate_script_ipglasma(folder_name, nthreads, event_id, logfile):
    """This function generates script for IPGlasma simulation"""
    working_folder = folder_name

    script = open(path.join(working_folder, "run_ipglasma.sh"), "w")

    results_folder = 'ipglasma_results'
    script.write("""#!/bin/bash

results_folder={0:s}
evid=$1

(
cd ipglasma

mkdir -p $results_folder
rm -fr $results_folder/*

""".format(results_folder))

    if nthreads > 0:
        script.write("""
export OMP_NUM_THREADS={0:d}
""".format(nthreads))

    script.write("""
# IPGlasma evolution (run 1 event)
./ipglasma input 2>&1 {0}
""".format(logfile))

    script.write("""
for ifile in *.dat
do
    filename=$(echo ${ifile} | sed "s/0.dat/${evid}.dat/")
    cat ${ifile} | sed 's$N/A$0.0$g' | sed 's/Q_s/#Q_s/' > $results_folder/${filename}
    rm -fr ${ifile}
done
mv run.log $results_folder/
mv run.err $results_folder/
)
""")
    script.close()


def generate_script_kompost(folder_name, nthreads, logfile):
    """This function generates script for KoMPoST simulation"""

    working_folder = folder_name

    script = open(path.join(working_folder, "run_kompost.sh"), "w")

    hydro_results_folder = 'kompost_results'
    script.write("""#!/bin/bash

results_folder={0:s}

(
cd kompost

mkdir -p $results_folder
rm -fr $results_folder/*

""".format(hydro_results_folder))

    if nthreads > 0:
        script.write("""
export OMP_NUM_THREADS={0:d}
""".format(nthreads))

    script.write("""
# KoMPoST EKT evolution
./KoMPoST.exe setup.ini 2>&1 {0}
mv *.txt $results_folder
)
""".format(logfile))

    script.close()


def generate_script_hydro(folder_name, nthreads):
    """This function generates script for hydro simulation"""
    working_folder = folder_name

    script = open(path.join(working_folder, "run_hydro.sh"), "w")

    hydro_results_folder = 'hydro_results'
    script.write("""#!/bin/bash

results_folder={0:s}

(
cd MUSIC

rm -fr *.dat
rm -fr $results_folder

""".format(hydro_results_folder))

    if nthreads > 0:
        script.write("""
export OMP_NUM_THREADS={0:d}
""".format(nthreads))

    script.write("""
# hydro evolution
./MUSIChydro music_input_mode_2 > run.log
./sweeper.sh $results_folder
)
""")

    script.close()


def generate_script_photon(folder_name, nthreads, logfile):
    """This function generates script for photon radiation"""

    working_folder = folder_name

    script = open(path.join(working_folder, "run_photon.sh"), "w")

    script.write("""#!/bin/bash
(
cd photonEmission_hydroInterface

""")
    if nthreads > 0:
        script.write("""
export OMP_NUM_THREADS={0:d}
""".format(nthreads))

    script.write("""
# perform photon radiation
./hydro_photonEmission.e 2>&1 {0}
)
""".format(logfile))

    script.close()


def generate_script_spinPol(folder_name, nthreads, logfile, afterburner_type):
    """This function generates script for spin polarization"""
    working_folder = folder_name

    if afterburner_type == "SMASH":
        sub_ev_prefix = "SMASHev"
        results_dir = "SMASH_results"
    else:
        sub_ev_prefix = "UrQMDev"
        results_dir = "UrQMD_results"

    script = open(path.join(working_folder, "run_spinPol.sh"), "w")
    script.write("""#!/bin/bash

unalias ls 2>/dev/null

SubEventId=$1

(
cd {1:s}_$SubEventId

mkdir -p {2:s}
rm -fr {2:s}/*

export OMP_NUM_THREADS={0:d}""".format(nthreads, sub_ev_prefix, results_dir))
    script.write("""

cd iSS
mkdir -p results
rm -fr results/*
mv ../hydro_event/surface.dat results/surface.dat
mv ../hydro_event/music_input results/music_input
mv ../hydro_event/spectators.dat results/spectators.dat 2>/dev/null

""".format(nthreads))
    script.write("./iSS.e 2>&1 {0}\n".format(logfile))
    script.write("""

rm -fr ../hydro_event
)
""")
    script.close()


def generate_script_afterburner(folder_name, HBT_flag, afterburner_type,
                                logfile, iss_calls=10):
    """This function generates script for hadronic afterburner.

    iss_calls (control_dict['iss_calls']) is how many times iSS runs per hydro
    event, each run drawing its own oversamples; the default 10 writes the
    same script as before the option existed.
    """
    working_folder = folder_name
    iss_calls = int(iss_calls)
    if iss_calls < 1:
        raise ValueError("control_dict['iss_calls'] must be >= 1")

    if afterburner_type == "SMASH":
        sub_ev_prefix = "SMASHev"
        results_dir = "SMASH_results"
    else:
        sub_ev_prefix = "UrQMDev"
        results_dir = "UrQMD_results"

    script = open(path.join(working_folder, "run_afterburner.sh"), "w")
    script.write("""#!/bin/bash

unalias ls 2>/dev/null

SubEventId=$1
shift
# Any further arguments are iSS key=value overrides for this particlization
# (one call per delta f model, see deltaf_models.json); the seed below does
# not depend on them, so every model samples with the same random stream.
ISS_ARGS="$@"

(
cd {sub_ev_prefix}_$SubEventId

mkdir -p {results_dir}
rm -fr {results_dir}/*

surfaceFile=`ls hydro_event | grep "surface"`
for iev in {{0..{last_call}}}
do
    export OMP_NUM_THREADS=1
    cd iSS
    export OMP_NUM_THREADS=1
    # Freeze-out sampling seed. NEVER seeded from the system clock: iSS treats a
    # negative randomSeed as "use the clock", which made every run irreproducible.
    # The seed is derived from the base value, the global event id and the sub-event
    # index, so that (a) re-running an event reproduces it exactly, (b) different
    # events get different streams, and (c) the SAME event gets the SAME stream at
    # every grid resolution -- which is what makes a dx comparison a
    # common-random-numbers comparison instead of a noise-dominated one.
    # Note $SubEventId is the sub-event index (the UrQMDev_<n> folder), not the
    # global event id.  The base seed below is written once per job folder from
    # the id the folder starts at, so every event of a job shares this seed and
    # an event's seed depends on its job's block of ids.  When a job runs from
    # an event list the driver rewrites the base seed per event
    # (pin_event_seeds) so that it depends on the event id alone.
    BASESEED=`cat iSS_parameters.dat | grep "randomSeed" | cut -f 3 -d " "`
    if [ "$BASESEED" = "-1" ]; then
        BASESEED=8675309
    fi
    RANDOMSEED=$((BASESEED + SubEventId * 1000003 + iev))
    mkdir -p results
    rm -fr results/*
    ln -s ../../hydro_event/${{surfaceFile}} results/surface.dat
    cp ../hydro_event/music_input results/music_input
    cp ../hydro_event/spectators.dat results/spectators.dat 2>/dev/null
    if [ $SubEventId = "0" ] && [ $iev -eq "0" ]; then
    """.format(sub_ev_prefix=sub_ev_prefix, results_dir=results_dir,
               last_call=iss_calls - 1))
    script.write("    ./iSS.e randomSeed=$RANDOMSEED $ISS_ARGS 2>&1 {0}".format(
        logfile))
    script.write("""
    else
        ./iSS.e randomSeed=$RANDOMSEED $ISS_ARGS 2>&1 > run.log
    fi
    """)

    if afterburner_type == "UrQMD":
        script.write("""
    cd ../osc2u
    ./osc2u.e < ../iSS/OSCAR.DAT > run.log
    mv fort.14 ../urqmd/OSCAR.input
    rm -fr ../iSS/OSCAR.DAT
    cd ../urqmd
    # UrQMD's own random numbers, seeded from the iSS seed (the template
    # leaves rsd commented out, i.e. clock-seeded)
    sed -i "s/^#*rsd .*/rsd $((RANDOMSEED % 2147483647))/" uqmd.burner
    ./runqmd.sh > run.log
    mv particle_list.dat ../UrQMD_results/particle_list_${iev}.dat
    rm -fr OSCAR.input
    cd ..
    ../hadronic_afterburner_toolkit/convert_to_binary.e UrQMD_results/particle_list_${iev}.dat binary
    rm -fr UrQMD_results/particle_list_${iev}.dat
    cat UrQMD_results/particle_list_${iev}.bin >> UrQMD_results/particle_list.bin
    rm -fr UrQMD_results/particle_list_${iev}.bin
done
""")
    elif afterburner_type == "decay":
        script.write("""
    cat particle_samples.bin >> ../UrQMD_results/particle_list.bin
    rm -fr particle_samples.bin
    cd ..
done
        """)
    elif afterburner_type == "SMASH":
        # One SMASH run per particlization (all ten iSS calls together):
        # SMASH spends ~17 s before its first event and ~0.2 s per event, so
        # ten runs cost ten start-ups.  Each iSS call's events go to their own
        # input file, OSCAR.DAT0, OSCAR.DAT1, ..., which SMASH's List modus
        # reads in turn; the event count is what iSS actually wrote, the seed
        # follows the iSS seeds, and the output folder is fixed and
        # overwritten (SMASH would otherwise number new folders data/1, ...).
        script.write("""
    if [ $iev -eq 0 ]; then
        rm -f ../SMASH/list/OSCAR.DAT*
        nfile=0
        ntot=0
    fi
    nev=`grep -c "^# event [0-9]* out" OSCAR.DAT`
    if [ "$nev" -gt 0 ]; then
        mv OSCAR.DAT ../SMASH/list/OSCAR.DAT$nfile
        nfile=$((nfile + 1))
        ntot=$((ntot + nev))
    fi
    rm -f OSCAR.DAT
    cd ..
done
SMASHSEED=$(( (BASESEED + SubEventId * 1000003) % 2147483647 ))
if [ "$ntot" -gt 0 ]; then
    cd SMASH
    sed -e "s/^\\( *Nevents:\\).*/\\1 $ntot/" \\
        -e "s/^\\( *Randomseed:\\).*/\\1 $SMASHSEED/" \\
        list/config.yaml > list/config_run.yaml
    unset PYTHIA8DATA
    # a particle list of its own (iss_dict particle_list 21) is linked here
    SMASH_LIST=""
    if [ -e particles.txt ]; then
        SMASH_LIST="-p particles.txt -d decaymodes.txt"
    fi
    ./smash -i list/config_run.yaml $SMASH_LIST -o run_output -f > run.log
    cd ..
    mv SMASH/run_output/particles_oscar2013_extended.bin {results_dir}/particle_list.bin
    rm -fr SMASH/run_output SMASH/list/OSCAR.DAT*
else
    # nothing to transport: an empty list, which the driver reports
    touch {results_dir}/particle_list.bin
fi
""".format(results_dir=results_dir))
    if HBT_flag:
        script.write("""
    cd hadronic_afterburner_toolkit
    mkdir -p results
    cd results; rm -fr *
    ln -s ../../{results_dir}/particle_list.bin particle_list.bin
    cd ..
""".format(results_dir=results_dir))
        script.write('    if [ $SubEventId = "0" ]; then\n')
        script.write(
            "        ./hadronic_afterburner_tools.e analyze_flow=0 analyze_HBT=1 particle_monval=211 distinguish_isospin=1 event_buffer_size=500000 2>&1 {0}\n"
            .format(logfile))
        script.write("    else\n")
        script.write(
            "        ./hadronic_afterburner_tools.e analyze_flow=0 analyze_HBT=1 particle_monval=211 distinguish_isospin=1 event_buffer_size=500000 >> run.log\n"
        )
        script.write("    fi\n")
        script.write("    mv results/HBT* ../{results_dir}/ \n".format(
            results_dir=results_dir))
    script.write("""
    rm -fr hydro_event
)
""")
    script.close()


def generate_script_analyze_spvn(folder_name, HBT_flag, logfile):
    """This function generates script for analysis"""
    working_folder = folder_name

    script = open(path.join(working_folder, "run_analysis_spvn.sh"), "w")
    script.write("""#!/bin/bash

(
    cd hadronic_afterburner_toolkit
""")
    script.write(
        "   ./hadronic_afterburner_tools.e analyze_HBT=0 2>&1 {0}\n".format(
            logfile))
    if HBT_flag:
        script.write(
            "    python3 ./average_event_HBT_correlation_function.py .. results\n"
        )
    script.write(")\n")
    script.close()


def read_music_input(fname):
    """{key: value string} of a MUSIC input file (up to EndOfData)."""
    out = {}
    for line in open(fname):
        line = line.split("#")[0].split()
        if not line:
            continue
        if line[0].lower() == "endofdata":
            break
        if len(line) >= 2:
            out[line[0]] = line[1]
    return out


def eos_gp_table_relpath(music):
    """The table MUSIC's EOS_to_use 24 reads, relative to EOS/EOS-gp; the
    defaults are MUSIC's (src/read_in_parameters.cpp)."""
    l = int(float(music.get("EOS_gp_l", 400)))
    sigma = int(float(music.get("EOS_gp_sigma", 15)))
    t_sw = int(float(music.get("T_sw", 150)))
    gp_type = music.get("gp_type", "constrained")
    rel = ["Tsw_%d" % t_sw, gp_type]
    if gp_type == "unconstrained":
        rel.append(music.get("EOS_gp_mean", "0_3"))
    rel += ["l%d_s%d" % (l, sigma),
            "eos_%s_%s_l%d_s%d.dat" % (music.get("EOS_gp_type", "hrg"),
                                       music.get("EOS_gp_sample", "s0"),
                                       l, sigma)]
    return path.join(*rel)


def find_eos_gp_table(music, eos_gp_dir, code_path):
    """Path of the EOS_to_use 24 table, or raise.  Looked for in
    control_dict['EOS_gp_dir'] (a folder holding EOS-gp/ as laid out by
    MUSIC's EOS/download_EOS-gp.sh, or the table itself), then in the code's
    MUSIC_code/EOS, then -- on a grid worker, where the table arrives in the
    job folder -- in the working directory."""
    rel = eos_gp_table_relpath(music)
    candidates = []
    for base in [eos_gp_dir, path.join(code_path, "MUSIC_code", "EOS"), "."]:
        if not base:
            continue
        candidates += [path.join(base, "EOS-gp", rel), path.join(base, rel),
                       path.join(base, path.basename(rel))]
    for c in candidates:
        if path.isfile(c):
            return path.abspath(c), rel
    raise FileNotFoundError(
        "EOS_to_use 24: table EOS-gp/{} not found (looked in {}); set "
        "control_dict['EOS_gp_dir'] to the folder that holds EOS-gp/".format(
            rel, ", ".join(sorted(set(path.dirname(c) for c in candidates)))))


def link_eos_gp(event_folder, code_path, table, rel):
    """MUSIC/EOS of the event as a folder: the code's EOS entries plus
    EOS-gp/<rel> -> the table."""
    eos_dir = path.join(event_folder, "MUSIC", "EOS")
    mkdir(eos_dir)
    code_eos = path.abspath(path.join(code_path, "MUSIC_code", "EOS"))
    for name in os.listdir(code_eos):
        if name != "EOS-gp":
            os.symlink(path.join(code_eos, name), path.join(eos_dir, name))
    target = path.join(eos_dir, "EOS-gp", rel)
    os.makedirs(path.dirname(target))
    os.symlink(table, target)


def link_viscosity_tables(event_folder, param_folder, music):
    """eta/s(T), zeta/s(T) from files (MUSIC options 23, visc_dict): MUSIC
    reads EOS/shear_1DGen.bin and EOS/bulk_1DGen.bin in its working folder.
    The event's MUSIC/EOS, usually a link to the code's folder, becomes a
    folder of links to its entries plus the run's files in
    model_parameters/MUSIC."""
    names = [name for name, key in (
        ("shear_1DGen.bin", "T_dependent_Shear_to_S_ratio"),
        ("bulk_1DGen.bin", "T_dependent_zeta_over_s"))
        if int(float(music.get(key, 0))) == 23]
    if not names:
        return
    eos_dir = path.join(event_folder, "MUSIC", "EOS")
    if path.islink(eos_dir):
        code_eos = os.path.realpath(eos_dir)
        os.unlink(eos_dir)
        mkdir(eos_dir)
        for entry in os.listdir(code_eos):
            os.symlink(path.join(code_eos, entry), path.join(eos_dir, entry))
    for name in names:
        source = path.abspath(path.join(param_folder, "MUSIC", name))
        if not path.isfile(source):
            raise FileNotFoundError(
                "{} is missing: MUSIC's file for a viscosity read from a "
                "table (give the parameter file a visc_dict)".format(source))
        target = path.join(eos_dir, name)
        if path.lexists(target):
            os.unlink(target)
        os.symlink(source, target)


def chain_revision():
    """Framework commit, read from .git without calling git (inside the
    image the checkout belongs to another user, and git refuses it)."""
    try:
        gitdir = path.join(path.dirname(path.abspath(__file__)), ".git")
        head = open(path.join(gitdir, "HEAD")).read().strip()
        if not head.startswith("ref:"):
            return head
        ref = head.split(None, 1)[1]
        if path.exists(path.join(gitdir, ref)):
            return open(path.join(gitdir, ref)).read().strip()
        for line in open(path.join(gitdir, "packed-refs")):
            if line.strip().endswith(" " + ref):
                return line.split()[0]
    except OSError:
        pass
    return "unknown"


def read_iss_parameter(param_folder, key, default):
    """An integer parameter of the generated iSS_parameters.dat."""
    iss_par = path.join(param_folder, 'iSS', 'iSS_parameters.dat')
    try:
        for line in open(iss_par):
            if line.split("#")[0].split("=")[0].strip() == key:
                return int(float(line.split("#")[0].split("=")[1]))
    except (OSError, ValueError, IndexError):
        pass
    return default


def write_standard_output_conf(event_folder, param_folder, para_dict,
                               afterburner_type):
    """standard_output.json for the driver."""
    control = para_dict.control_dict
    if not control.get('standard_output', True):
        return
    iss_ab = read_iss_parameter(param_folder, "afterburner_type", 1)
    # the particle table iSS reads (iSS's particle_list_name())
    if read_iss_parameter(param_folder, "particle_list", 0) == 21:
        table = "pdg-PDG2021Plus.dat"
    else:
        table = {2: "pdg-SMASH.dat", 1: "pdg-urqmd_v3.3+.dat"}.get(
            iss_ab, "pdg-s95pv1.dat")
    root = {"chain_revision": chain_revision(),
            "parameter_file": path.basename(
                getattr(para_dict, '__file__', '') or '')}
    try:
        root["master_seed"] = int(para_dict.isobars_conf_dict_target[
            'isobar_samples']['master_seed']['value'])
    except (AttributeError, KeyError, TypeError, ValueError):
        pass
    conf = {
        "enabled": True,
        "afterburner": afterburner_type,
        "iss_table": table,
        # UrQMD/SMASH only: particles with |y| < y_cut are summed; None means
        # the sampled range minus edge_margin on each side
        "y_cut": control.get('afterburner_y_cut'),
        "edge_margin": control.get('afterburner_edge_margin', 1.25),
        # also write the hadronic_afterburner_toolkit tables
        # (spvn_results_<id>.h5), as before the standard output existed
        "toolkit_tables": bool(control.get('toolkit_tables', False)),
        # optional HBT sums: None/False off, True the defaults, or a dict of
        # overrides (standard_output.HBT_DEFAULTS)
        "hbt": control.get('hbt'),
        "root_attrs": root,
    }
    with open(path.join(event_folder, 'standard_output.json'), 'w') as f:
        json.dump(conf, f, indent=1)


def generate_event_folders(initial_condition_database, initial_condition_type,
                           package_root_path, code_path, working_folder,
                           cluster_name, event_id, event_id_offset,
                           n_hydro_per_job, n_urqmd_per_hydro, n_threads,
                           para_dict, afterburner_type, isobar_seed_file,
                           EOSType: int, EOSId: int, EOSFileName: str,
                           debugFlag: bool):
    """This function creates the event folder structure"""
    event_folder = path.join(working_folder, 'event_%d' % event_id)
    param_folder = path.join(working_folder, 'model_parameters')
    mkdir(event_folder)
    shutil.copy(path.join(code_path, 'hydro_plus_UrQMD_driver.py'),
                event_folder)

    #################################################################################
    shutil.copy(path.join(code_path, 'analysis_cli_optimized.py'), event_folder)
    shutil.copy(path.join(code_path, 'standard_output.py'), event_folder)
    #################################################################################

    shutil.copy(
        path.join(package_root_path, 'utilities', 'IPGlasma_database',
                  'fetch_IPGlasma_event_from_hdf5_database.py'), event_folder)
    shutil.copy(
        path.join(package_root_path, 'utilities', '3DMCGlauber_database',
                  'fetch_3DMCGlauber_event_from_hdf5_database.py'),
        event_folder)

    # Ship the adaptive-grid sizing coefficients next to the generated inputs.
    # The driver looks for this file in the event directory, in model_parameters,
    # or one level up in model_parameters, so it is versioned with the code but
    # still overridable by dropping a file into the working folder.
    # A campaign may carry its own rule in control_dict['adaptive_grid_coeffs']
    # (e.g. with the EoS term); it replaces the shipped file entirely.
    campaign_coeffs = getattr(para_dict, 'control_dict',
                              {}).get('adaptive_grid_coeffs')
    if campaign_coeffs:
        for folder in (param_folder, event_folder):
            with open(path.join(folder, 'adaptive_grid.json'), 'w') as f:
                json.dump(campaign_coeffs, f, indent=1, sort_keys=True)
    src_coeffs = path.join(package_root_path, 'config', 'adaptive_grid.json')
    if path.exists(src_coeffs) and not campaign_coeffs:
        try:
            shutil.copy(src_coeffs, path.join(param_folder,
                                              'adaptive_grid.json'))
            shutil.copy(src_coeffs, path.join(event_folder,
                                              'adaptive_grid.json'))
        except OSError:
            pass

    logfile = ""
    if cluster_name != "osg" or not debugFlag:
        logfile = " >> run.log"

    if (initial_condition_database == "self"
            or initial_condition_database == "fixCentrality"):
        if "3DMCGlauber" in initial_condition_type:
            mkdir(path.join(event_folder, '3dMCGlauber'))
            shutil.copyfile(path.join(param_folder, '3dMCGlauber/input'),
                            path.join(event_folder, '3dMCGlauber/input'))
            for link_i in ['3dMCGlb.e', 'eps09', 'tables']:
                subprocess.call("ln -s {0:s} {1:s}".format(
                    path.abspath(
                        path.join(code_path,
                                  '3dMCGlauber_code/{}'.format(link_i))),
                    path.join(event_folder, "3dMCGlauber/{}".format(link_i))),
                                shell=True)
        ############################## GENERATE FOLDER OF ISOBAR AND TRENTo ##########################
        elif "TRENTo" in initial_condition_type:
            trento_output = para_dict.trento_dict.get('output', 'test_path.dat')
            generate_script_trento(
                event_folder, n_threads, trento_output, event_id,
                para_dict.control_dict.get('nucleus_pool_size'))
            # Creation of Isobar and TRENTo event folders
            mkdir(path.join(event_folder, 'TRENTo'))
            mkdir(path.join(event_folder, 'TRENTo/Isobar-Sampler_target'))
            mkdir(path.join(event_folder, 'TRENTo/Isobar-Sampler_projectile'))

            target_yaml_src = path.join(
                param_folder, 'Isobar-Sampler_target/isobars-conf_target.yaml')
            projectile_yaml_src = path.join(
                param_folder,
                'Isobar-Sampler_projectile/isobars-conf_projectile.yaml')
            with open(target_yaml_src, "r") as f:
                target_conf = yaml.safe_load(f)

            with open(projectile_yaml_src, "r") as f:
                projectile_conf = yaml.safe_load(f)

            with open(
                    path.join(
                        event_folder,
                        'TRENTo/Isobar-Sampler_target/isobars-conf_target.yaml'
                    ), "w") as f:
                yaml.dump(target_conf, f, sort_keys=False)

            with open(
                    path.join(
                        event_folder,
                        'TRENTo/Isobar-Sampler_projectile/isobars-conf_projectile.yaml'
                    ), "w") as f:
                yaml.dump(projectile_conf, f, sort_keys=False)
            # Copying the input files to the folders created above
            shutil.copyfile(path.join(param_folder, 'TRENTo/input'),
                            path.join(event_folder, 'TRENTo/input'))

            # Only the 'file' source needs a seed in the sampler folders. With
            # 'philox' the rows are generated, so linking a pool file here
            # would be dead weight in every event folder.
            if isobar_seed_file:
                seed_file_abs = path.abspath(isobar_seed_file)
                seed_file_name = path.basename(seed_file_abs)
                legacy_seed_name = "nucleon-seeds.hdf"

                for sampler_dir in [
                        "TRENTo/Isobar-Sampler_projectile",
                        "TRENTo/Isobar-Sampler_target"
                ]:
                    subprocess.call("ln -sf {0:s} {1:s}".format(
                        seed_file_abs,
                        path.join(event_folder, sampler_dir, seed_file_name)),
                                    shell=True)
                    if seed_file_name != legacy_seed_name:
                        subprocess.call("ln -sf {0:s} {1:s}".format(
                            seed_file_abs,
                            path.join(event_folder, sampler_dir,
                                      legacy_seed_name)),
                                        shell=True)

        # Sets an absolute path to the Isobar and Trento exec
            subprocess.call("ln -s {0:s} {1:s}".format(
                path.abspath(
                    path.join(code_path,
                              'isobar_sampler_code/exec/build_isobars.py')),
                path.join(event_folder,
                          "TRENTo/Isobar-Sampler_projectile/build_isobars.py")),
                            shell=True)

            subprocess.call("ln -s {0:s} {1:s}".format(
                path.abspath(
                    path.join(code_path,
                              'isobar_sampler_code/exec/build_isobars.py')),
                path.join(event_folder,
                          "TRENTo/Isobar-Sampler_target/build_isobars.py")),
                            shell=True)

            subprocess.call("ln -s {0:s} {1:s}".format(
                path.abspath(
                    path.join(code_path, 'trento_code/build/src/trento')),
                path.join(event_folder, "TRENTo/trento")),
                            shell=True)
        ##############################################################################################
        elif initial_condition_type in ("IPGlasma", "IPGlasma+KoMPoST"):
            generate_script_ipglasma(event_folder, n_threads, event_id, logfile)
            mkdir(path.join(event_folder, 'ipglasma'))
            shutil.copyfile(path.join(param_folder, 'IPGlasma/input'),
                            path.join(event_folder, 'ipglasma/input'))
            link_list = [
                'qs2Adj_vs_Tp_vs_Y_200.in',
                'utilities',
                'ipglasma',
                'nucleusConfigurations',
                'tables',
            ]
            for link_i in link_list:
                subprocess.call("ln -s {0:s} {1:s}".format(
                    path.abspath(
                        path.join(code_path,
                                  'ipglasma_code/{}'.format(link_i))),
                    path.join(event_folder, "ipglasma/{}".format(link_i))),
                                shell=True)

    generate_full_job_script(cluster_name, event_folder,
                             initial_condition_database, initial_condition_type,
                             n_hydro_per_job, event_id_offset,
                             n_urqmd_per_hydro, n_threads, para_dict,
                             afterburner_type)

    if initial_condition_type == "IPGlasma+KoMPoST":
        generate_script_kompost(event_folder, n_threads, logfile)
        mkdir(path.join(event_folder, 'kompost'))
        shutil.copyfile(path.join(param_folder, 'KoMPoST/setup.ini'),
                        path.join(event_folder, 'kompost/setup.ini'))
        for link_i in ['EKT', 'KoMPoST.exe']:
            subprocess.call("ln -s {0:s} {1:s}".format(
                path.abspath(
                    path.join(code_path, 'kompost_code/{}'.format(link_i))),
                path.join(event_folder, "kompost/{}".format(link_i))),
                            shell=True)

    # MUSIC
    generate_script_hydro(event_folder, n_threads)

    shutil.copytree(path.join(code_path, 'MUSIC'),
                    path.join(event_folder, 'MUSIC'))
    shutil.copyfile(path.join(param_folder, 'MUSIC/music_input_mode_2'),
                    path.join(event_folder, 'MUSIC/music_input_mode_2'))
    targetFile = path.join(code_path, 'MUSIC_code/MUSIChydro')
    desLoc = path.join(event_folder, "MUSIC/MUSIChydro")
    subprocess.call(f"ln -s {targetFile} {desLoc}", shell=True)
    music_input = read_music_input(
        path.join(param_folder, 'MUSIC/music_input_mode_2'))
    if music_input.get("EOS_table_file"):
        # EoS table built for this run (eos_dict): next to the music input
        subprocess.call("ln -s {} {}".format(
            path.join(code_path, 'MUSIC_code/EOS'),
            path.join(event_folder, "MUSIC/EOS")), shell=True)
        os.symlink(
            path.abspath(path.join(param_folder, 'MUSIC',
                                   music_input["EOS_table_file"])),
            path.join(event_folder, 'MUSIC', music_input["EOS_table_file"]))
    elif int(float(music_input.get("EOS_to_use", 9))) == 24:
        # tabulated EoS: the one table this run reads, from outside the chain
        table, rel = find_eos_gp_table(
            music_input, para_dict.control_dict.get('EOS_gp_dir'), code_path)
        link_eos_gp(event_folder, code_path, table, rel)
        t_freeze = music_input.get("T_freeze")
        if t_freeze and (1000.*float(t_freeze)
                         > float(music_input.get("T_sw", 150))):
            print("WARNING: T_freeze = {} GeV is above the EoS table's "
                  "switching temperature T_sw = {} MeV".format(
                      t_freeze, music_input.get("T_sw", 150)))
    elif EOSType != 42:
        targetFile = path.join(code_path, 'MUSIC_code/EOS')
        desLoc = path.join(event_folder, "MUSIC/EOS")
        subprocess.call(f"ln -s {targetFile} {desLoc}", shell=True)
    else:
        eosDatabase = path.join(package_root_path, 'EOS_database', EOSFileName)
        eosFileName = fetch_an_EOS(eosDatabase, EOSId)
        mkdir(path.join(event_folder, "MUSIC/EOS"))
        shutil.move(eosFileName,
                    path.join(event_folder, "MUSIC/EOS/EoS_1DGen.bin"))
        shearFileName = fetchShearViscosity1D(
            path.join(package_root_path, 'EOS_database', 'eta_s.pkl'), EOSId)
        bulkFileName = fetchBulkViscosity1D(
            path.join(package_root_path, 'EOS_database', 'zeta_s.pkl'), EOSId)
        shutil.move(shearFileName,
                    path.join(event_folder, "MUSIC/EOS/shear_1DGen.bin"))
        shutil.move(bulkFileName,
                    path.join(event_folder, "MUSIC/EOS/bulk_1DGen.bin"))
    if EOSType != 42:
        link_viscosity_tables(event_folder, param_folder, music_input)

    if para_dict.control_dict['compute_photon_emission']:
        # photon
        generate_script_photon(event_folder, n_threads, logfile)
        mkdir(path.join(event_folder, 'photonEmission_hydroInterface'))
        shutil.copyfile(
            path.join(param_folder, 'photonEmission_hydroInterface',
                      'parameters.dat'),
            path.join(event_folder, 'photonEmission_hydroInterface',
                      'parameters.dat'))
        for link_i in ['ph_rates', 'hydro_photonEmission.e']:
            orgFilePath = path.abspath(
                path.join(code_path, 'photonEmission_hydroInterface_code',
                          '{}'.format(link_i)))
            trgFilePath = path.join(event_folder,
                                    "photonEmission_hydroInterface",
                                    "{}".format(link_i))
            subprocess.call("ln -s {0:s} {1:s}".format(orgFilePath,
                                                       trgFilePath),
                            shell=True)

    # particlization + hadronic afterburner
    HBT_flag = False
    if "analyze_HBT" in para_dict.hadronic_afterburner_toolkit_dict:
        if para_dict.hadronic_afterburner_toolkit_dict['analyze_HBT'] == 1:
            HBT_flag = True

    if para_dict.control_dict['compute_polarization']:
        generate_script_spinPol(event_folder, n_threads, logfile,
                                afterburner_type)

    generate_script_afterburner(event_folder, HBT_flag, afterburner_type,
                                logfile,
                                para_dict.control_dict.get('iss_calls', 10))

    generate_script_analyze_spvn(event_folder, HBT_flag, logfile)

    # Particlize each hydro surface once per delta f model (same surface, same
    # seeds).  control_dict['deltaf_models'] maps a model name to its iSS
    # parameter overrides; the driver reads the list from this file, and
    # without it runs iSS once with iSS_parameters.dat as before.
    # Free streaming with a local velocity (free_streaming_dict['model']):
    # the driver reads the model from this file and imports fs_alpha from
    # its own folder; without the file it runs the conformal free streaming
    # as before.
    fs_dict = getattr(para_dict, 'free_streaming_dict', {})
    if fs_dict.get('model', 'conformal') == 'local_velocity':
        fs_module = path.join(code_path, 'freestream_local_code',
                              'fs_alpha.py')
        if not path.isfile(fs_module):
            raise FileNotFoundError(
                "free_streaming_dict['model'] = 'local_velocity' needs {} "
                "(codes/get_code_packages.sh fetches it)".format(fs_module))
        shutil.copy(fs_module, event_folder)
        with open(path.join(event_folder, 'free_streaming.json'), 'w') as f:
            json.dump({'model': 'local_velocity',
                       'alpha': float(fs_dict.get('alpha', 1.0)),
                       'v_min': float(fs_dict.get('v_min', 0.0)),
                       'v_max': float(fs_dict.get('v_max', 1.0))},
                      f, indent=1)

    deltaf_models = para_dict.control_dict.get('deltaf_models')
    if deltaf_models:
        for name, overrides in deltaf_models.items():
            if not re.fullmatch(r"[A-Za-z0-9_-]+", name):
                raise ValueError(
                    "delta f model name {!r}: use letters, digits, - and _".
                    format(name))
            if not isinstance(overrides, dict):
                raise ValueError(
                    "delta f model {!r}: overrides must be a dict of iSS "
                    "parameters".format(name))
        with open(path.join(event_folder, 'deltaf_models.json'), 'w') as f:
            json.dump(deltaf_models, f, indent=1)

    # Standard per-event output (docs/standard_output.md): the driver sums the
    # final particles of every particlization into qn_<id>.h5.
    write_standard_output_conf(event_folder, param_folder, para_dict,
                               afterburner_type)

    sub_ev_prefix = "SMASHev" if afterburner_type == "SMASH" else "UrQMDev"

    nUrQMDFolders = n_urqmd_per_hydro
    if para_dict.control_dict['compute_polarization']:
        nUrQMDFolders += 1
    for iev in range(nUrQMDFolders):
        sub_event_folder = path.join(working_folder,
                                     'event_{}'.format(event_id),
                                     '{0}_{1}'.format(sub_ev_prefix, iev))
        mkdir(sub_event_folder)
        mkdir(path.join(sub_event_folder, 'iSS'))
        iSSParamFile = 'iSS/iSS_parameters.dat'
        shutil.copyfile(path.join(param_folder, iSSParamFile),
                        path.join(sub_event_folder, iSSParamFile))
        # iSS treats randomSeed < 0 as "use the system clock", which makes the
        # afterburner -- and hence every particle-level observable -- differ
        # between two runs of the *same* event. Measured: two identical local
        # runs of event 0 produced 19526 vs 19685 accepted particles.
        #
        # Pin it to the global event id instead. That keeps the required
        # property -- every event differs from every other -- while making each
        # event reproducible, which is what the common-random-numbers design
        # rests on. The WEYL offset decorrelates adjacent ids so neighbouring
        # events do not get correlated seeds.
        _iSS_SEED_BASE = 7919
        _iss_seed = _iSS_SEED_BASE + (int(event_id)*2654435761) % 2147483647
        # The afterburner parses this file with
        #   cut -f 3 -d " "  on the matching line, so the value must be the
        # THIRD space-separated field. The shipped line is "randomSeed = -1"
        # (no leading space). Preserve that exact shape or the parse silently
        # yields the keyword instead of the value.
        with open(path.join(sub_event_folder, iSSParamFile)) as f:
            _lines = f.readlines()
        with open(path.join(sub_event_folder, iSSParamFile), 'w') as f:
            for _line in _lines:
                if _line.strip().startswith('randomSeed'):
                    f.write('randomSeed = %d\n' % _iss_seed)
                else:
                    f.write(_line)
        if para_dict.control_dict['compute_polarization']:
            if iev < n_urqmd_per_hydro:
                f1 = open("temp.dat", "w")
                with open(path.join(sub_event_folder, iSSParamFile)) as f:
                    for line in f:
                        line2 = re.sub("calculate_polarization = 1",
                                       "calculate_polarization = 0", line)
                        f1.write(line2)
                f1.close()
                shutil.copyfile("temp.dat",
                                path.join(sub_event_folder, iSSParamFile))
            if iev == n_urqmd_per_hydro:
                f1 = open("temp.dat", "w")
                with open(path.join(sub_event_folder, iSSParamFile)) as f:
                    for line in f:
                        line2 = re.sub("MC_sampling = 4", "MC_sampling = 0",
                                       line)
                        f1.write(line2)
                f1.close()
                shutil.copyfile("temp.dat",
                                path.join(sub_event_folder, iSSParamFile))
            remove("temp.dat")

        if afterburner_type == "UrQMD":
            f1 = open("temp.dat", "w")
            with open(path.join(sub_event_folder, iSSParamFile)) as f:
                for line in f:
                    line2 = re.sub("output_samples_into_files = 0",
                                   "output_samples_into_files = 1", line)
                    line2 = re.sub("store_samples_in_memory = 1",
                                   "store_samples_in_memory = 0", line2)
                    f1.write(line2)
            f1.close()
            shutil.copyfile("temp.dat", path.join(sub_event_folder,
                                                  iSSParamFile))
            remove("temp.dat")

        for link_i in ['iSS_tables', 'iSS.e']:
            subprocess.call("ln -s {0:s} {1:s}".format(
                path.abspath(path.join(code_path,
                                       'iSS_code/{}'.format(link_i))),
                path.join(sub_event_folder, "iSS/{}".format(link_i))),
                            shell=True)
        if afterburner_type == "UrQMD":
            shutil.copytree(path.join(code_path, 'osc2u'),
                            path.join(sub_event_folder, 'osc2u'))
            shutil.copytree(path.join(code_path, 'urqmd'),
                            path.join(sub_event_folder, 'urqmd'))
            subprocess.call("ln -s {0:s} {1:s}".format(
                path.abspath(path.join(code_path, 'urqmd_code/urqmd/urqmd.e')),
                path.join(sub_event_folder, "urqmd/urqmd.e")),
                            shell=True)
        ############################# SMASH ####################################
        if afterburner_type == "SMASH":
            smash_dir = path.join(sub_event_folder, 'SMASH')
            smash_list_dir = path.join(smash_dir, 'list')
            mkdir(smash_dir)
            mkdir(smash_list_dir)

            subprocess.call("ln -s {0:s} {1:s}".format(
                path.abspath(path.join(code_path, 'smash_code/build/smash')),
                path.join(smash_dir, "smash")),
                            shell=True)
            shutil.copyfile(path.join(param_folder, 'SMASH/config.yaml'),
                            path.join(smash_list_dir, 'config.yaml'))
            if read_iss_parameter(param_folder, "particle_list", 0) == 21:
                # SMASH transports the PDG2021+ species iSS sampled
                pdg21 = path.abspath(path.join(code_path,
                                               'smash_code/PDG2021Plus'))
                for src, dst in (
                        ("PDG2021Plus-1.0_particles.txt", "particles.txt"),
                        ("PDG2021Plus-1.0_intermediate_decaymodes.txt",
                         "decaymodes.txt")):
                    if not path.isfile(path.join(pdg21, src)):
                        print("Error: %s is missing; run "
                              "codes/get_code_packages.sh" %
                              path.join(pdg21, src))
                        exit(1)
                    os.symlink(path.join(pdg21, src),
                               path.join(smash_dir, dst))
        #######################################################################
        if HBT_flag:
            shutil.copytree(
                path.join(code_path, 'hadronic_afterburner_toolkit'),
                path.join(sub_event_folder, 'hadronic_afterburner_toolkit'))
            shutil.copyfile(
                path.join(param_folder,
                          'hadronic_afterburner_toolkit/parameters.dat'),
                path.join(sub_event_folder,
                          'hadronic_afterburner_toolkit/parameters.dat'))
            for link_i in ['hadronic_afterburner_tools.e', 'EOS']:
                subprocess.call("ln -s {0:s} {1:s}".format(
                    path.abspath(
                        path.join(
                            code_path,
                            'hadronic_afterburner_toolkit_code/{}'.format(
                                link_i))),
                    path.join(
                        sub_event_folder,
                        "hadronic_afterburner_toolkit/{}".format(link_i))),
                                shell=True)
    shutil.copytree(path.join(code_path, 'hadronic_afterburner_toolkit'),
                    path.join(event_folder, 'hadronic_afterburner_toolkit'))
    shutil.copyfile(
        path.join(param_folder, 'hadronic_afterburner_toolkit/parameters.dat'),
        path.join(event_folder, 'hadronic_afterburner_toolkit/parameters.dat'))
    # The analysis binary reads a second, independent randomSeed. Left at the
    # default -1 it uses the system clock, and the _weakFD observables -- which
    # do their own FD/Monte-Carlo sampling inside hadronic_afterburner_tools.e
    # -- then differ between two runs of the same event. Measured: with iSS
    # already pinned, v2 and the event counts matched exactly while 69 of 72
    # remaining differing datasets were weakFD. Pin this one too, with a
    # different offset so it is not correlated with the iSS seed.
    _AB_SEED_BASE = 104729
    _ab_seed = _AB_SEED_BASE + (int(event_id)*2654435761) % 2147483647
    _ab_param = path.join(event_folder,
                          'hadronic_afterburner_toolkit/parameters.dat')
    with open(_ab_param) as f:
        _lines = f.readlines()
    with open(_ab_param, 'w') as f:
        for _line in _lines:
            if _line.strip().startswith('randomSeed'):
                f.write('randomSeed = %d\n' % _ab_seed)
            else:
                f.write(_line)
    for link_i in ['hadronic_afterburner_tools.e', 'EOS']:
        subprocess.call("ln -s {0:s} {1:s}".format(
            path.abspath(
                path.join(
                    code_path,
                    'hadronic_afterburner_toolkit_code/{}'.format(link_i))),
            path.join(event_folder,
                      "hadronic_afterburner_toolkit/{}".format(link_i))),
                        shell=True)


def create_a_working_folder(workfolder_path):
    try:
        mkdir(workfolder_path)
    except FileExistsError:
        print("The folder {} exists, do you want to delete it?".format(
            workfolder_path))
        user_answer = input()
        if 'y' in user_answer:
            shutil.rmtree(workfolder_path)
            mkdir(workfolder_path)
        else:
            print("bye~\n")
            exit(0)


def main():
    """This is the main funciton"""
    parser = argparse.ArgumentParser(
        description='\U0000269B Welcome to iEBE-MUSIC package',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-w',
                        '--working_folder_name',
                        metavar='',
                        type=str,
                        default='playground',
                        help='working folder path')
    parser.add_argument('-c',
                        '--cluster_name',
                        metavar='',
                        type=str,
                        default='local',
                        help='name of the cluster')
    parser.add_argument('--node_type',
                        metavar='',
                        type=str,
                        default='CPU',
                        help='Node type (work on stampede2, Anvil & nersc)')
    parser.add_argument('-n',
                        '--n_jobs',
                        metavar='',
                        type=int,
                        default=1,
                        help=('number of events to generate when no explicit '
                              'event range is given'))
    parser.add_argument('--event_start_id',
                        metavar='',
                        type=int,
                        default=0,
                        help='first global event index to generate')
    parser.add_argument('--event_end_id',
                        metavar='',
                        type=int,
                        default=-1,
                        help=('last global event index to generate '
                              '(inclusive; -1 keeps count-based mode)'))
    parser.add_argument('-n_hydro',
                        '--n_hydro_per_job',
                        metavar='',
                        type=int,
                        default=1,
                        help='number of hydro events per job to run')
    parser.add_argument('-n_urqmd',
                        '--n_urqmd_per_hydro',
                        metavar='',
                        type=int,
                        default=1,
                        help=('number of oversampled UrQMD events '
                              + 'per hydro to run'))
    parser.add_argument('-n_th',
                        '--n_threads',
                        metavar='',
                        type=int,
                        default=1,
                        help='number of threads used for each job')
    parser.add_argument('-par',
                        '--par_dict',
                        metavar='',
                        type=str,
                        default='parameters_dict_user.py',
                        help='user-defined parameter dictionary file')
    parser.add_argument('-b',
                        '--bayes_file',
                        metavar='',
                        type=str,
                        default='',
                        help='parameters from bayesian analysis')
    parser.add_argument('-id',
                        '--job_process_id',
                        metavar='',
                        type=int,
                        default='0',
                        help='Job process id number')
    parser.add_argument('-seed',
                        '--random_seed',
                        metavar='',
                        type=int,
                        default='-1',
                        help='Random Seed (-1: according to system time)')
    parser.add_argument('--nocopy', action='store_true')
    parser.add_argument("--continueFlag", action="store_true")
    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()
        exit(0)

    # print out all the arguments
    print("="*40)
    print("\U0000269B   Input parameters")
    print("="*40)
    for iarg in vars(args):
        print("\U0000269B   {}: {}".format(iarg, getattr(args, iarg)))
    print("="*40)

    try:
        working_folder_name = args.working_folder_name
        cluster_name = args.cluster_name.lower()
        n_jobs = args.n_jobs
        n_hydro_per_job = args.n_hydro_per_job
        n_urqmd_per_hydro = args.n_urqmd_per_hydro
        n_threads = args.n_threads
        job_id = args.job_process_id
        seed = args.random_seed
        event_start_id = args.event_start_id
        event_end_id = args.event_end_id
    except:
        parser.print_help()
        exit(0)

    code_package_path = path.abspath(path.dirname(__file__))

    if n_threads < n_urqmd_per_hydro:
        print("\U000026A0  "
              + "Warning: n_threads = {} < n_urqmd_per_hydro = {}!".format(
                  n_threads, n_urqmd_per_hydro))
        print("Will run UrQMD in parallel batches capped by n_threads.")

    if event_end_id >= 0 and event_end_id < event_start_id:
        print("\U0001F6AB  event_end_id must be >= event_start_id")
        exit(1)

    if event_end_id >= event_start_id and event_end_id >= 0:
        n_jobs = event_end_id - event_start_id + 1
        print("event range = {}..{} (n_jobs = {})".format(
            event_start_id, event_end_id, n_jobs))

    par_diretory = path.dirname(path.abspath(args.par_dict))
    sys.path.insert(0, par_diretory)
    parameter_dict = __import__(args.par_dict.split('.py')[0].split("/")[-1])
    isobar_seed_file = ""

    if cluster_name == "osg":
        if seed == -1:
            seed = 0
        seed += job_id
        print("seed = ", seed)
        args.nocopy = True

    initial_condition_type = parameter_dict.control_dict['initial_state_type']
    if initial_condition_type not in known_initial_types:
        print("\U0001F6AB  "
              + "Do not recognize the initial condition type: {}".format(
                  initial_condition_type))
        exit(1)

    try:
        afterburner_type = parameter_dict.control_dict['afterburner_type']
    except KeyError:
        afterburner_type = "UrQMD"
    if afterburner_type not in known_afterburner_types:
        print("\U0001F6AB  "
              + f"Do not recognize the afterburner type: {afterburner_type}")
        exit(1)

    initial_condition_database = ""
    if initial_condition_type == "IPGlasma":
        if parameter_dict.ipglasma_dict['type'] == "self":
            initial_condition_database = "self"
        else:
            initial_condition_database = (
                parameter_dict.ipglasma_dict['database_name_pattern'])
    ####################################################################TRENTo###############################################
    elif initial_condition_type == "TRENTo":
        if parameter_dict.trento_dict['type'] == "self":
            initial_condition_database = "self"
    ################################################################################################################################
    elif initial_condition_type == "IPGlasma+KoMPoST":
        if parameter_dict.ipglasma_dict['type'] == "self":
            initial_condition_database = "self"
        else:
            initial_condition_database = (
                parameter_dict.ipglasma_dict['database_name_pattern'])
    elif initial_condition_type == "3DMCGlauber_consttau":
        initial_condition_database = (
            parameter_dict.mcglauber_dict['database_name'])
        filelist = glob(
            path.join(initial_condition_database, 'nuclear_thickness_TA_*.dat'))
        nev = max(1, len(filelist))
        print("there are {} events found under the folder {}".format(
            nev, initial_condition_database))
        n_jobs = min(nev, n_jobs)
        n_hydro_per_job = int(ceil(nev/n_jobs))
        print("n_jobs = {}, n_hydro_per_job = {}".format(
            n_jobs, n_hydro_per_job))
    else:
        initial_condition_database = (
            parameter_dict.mcglauber_dict['database_name'])

    working_folder_name = path.abspath(working_folder_name)

    if path.exists(working_folder_name) and args.continueFlag:
        return

    create_a_working_folder(working_folder_name)

    shutil.copy(args.par_dict, working_folder_name)
    code_path = path.join(code_package_path, "codes")
    if not args.nocopy:
        code_path = path.join(working_folder_name, "codes")
        shutil.copytree("{}/codes".format(code_package_path), code_path)

    usePosteriorParameters = False
    if 'usePosteriorParameters' in parameter_dict.control_dict.keys():
        usePosteriorParameters = (
            parameter_dict.control_dict['usePosteriorParameters'])
    if usePosteriorParameters:
        if 'PosteriorChainFilePath' in parameter_dict.control_dict.keys():
            posteriorChainFilePath = (
                parameter_dict.control_dict['PosteriorChainFilePath'])
            setId = parameter_dict.control_dict['PosteriorParamSet']
            setFlag = parameter_dict.control_dict['PosteriorParamSetFlag']
            if setId == -1:
                if seed == -1:
                    random.seed(time.time())
                else:
                    random.seed(seed)
                setId = random.randint(0, 1000000)
            paramFile = path.join(working_folder_name, "iEBE_parameters.txt")
            subprocess.call(
                "(cd {}/{}; python3 parameterGenerator.py {} {} {} {})".format(
                    code_package_path, posteriorChainFilePath, setId, setFlag,
                    paramFile, parameter_dict.mcglauber_dict['roots']),
                shell=True)

    if args.bayes_file != "":
        args.bayes_file = path.join(path.abspath("."), args.bayes_file)
        subprocess.call("(cd {}/config; ".format(code_package_path)
                        + "python3 parameters_dict_master.py "
                        + "-path {} -par {} -b {} -seed {};)".format(
                            working_folder_name, path.abspath(args.par_dict),
                            args.bayes_file, seed),
                        shell=True)
    elif usePosteriorParameters:
        subprocess.call("(cd {}/config; ".format(code_package_path)
                        + "python3 parameters_dict_master.py "
                        + "-path {} -par {} -b {} -seed {};)".format(
                            working_folder_name, path.abspath(args.par_dict),
                            paramFile, seed),
                        shell=True)
    else:
        subprocess.call(
            "(cd {}/config; ".format(code_package_path)
            + "python3 parameters_dict_master.py "
            + "-path {} -par {} -seed {};)".format(
                working_folder_name, path.abspath(args.par_dict), seed),
            shell=True)

    if getattr(parameter_dict, 'eos_dict', None):
        # the run's EoS table, from its c_s^2, T_freeze and hadron list
        sys.path.insert(0, path.join(code_package_path, "codes",
                                     "eos_builder"))
        import eos_for_run
        eos_for_run.table_for_run(
            parameter_dict.eos_dict, path.abspath(args.par_dict),
            path.join(working_folder_name, "model_parameters"), code_path)
    if getattr(parameter_dict, 'visc_dict', None):
        # the run's eta/s(T) and zeta/s(T), as the files of MUSIC's options 23
        sys.path.insert(0, path.join(code_package_path, "codes",
                                     "eos_builder"))
        import viscosity_for_run
        viscosity_for_run.tables_for_run(
            parameter_dict.visc_dict, path.abspath(args.par_dict),
            path.join(working_folder_name, "model_parameters"))

    if (initial_condition_type not in ("IPGlasma", "IPGlasma+KoMPoST")
            or initial_condition_database != "self"):
        parameter_dict.control_dict['save_ipglasma_results'] = False
    if initial_condition_type != "IPGlasma+KoMPoST":
        parameter_dict.control_dict['save_kompost_results'] = False
    if 'compute_polarization' not in parameter_dict.control_dict.keys():
        parameter_dict.control_dict['compute_polarization'] = False
    if 'calculate_polarization' in parameter_dict.iss_dict.keys():
        if parameter_dict.iss_dict['calculate_polarization'] == 1:
            parameter_dict.control_dict['compute_polarization'] = True
    if 'compute_photon_emission' not in parameter_dict.control_dict.keys():
        parameter_dict.control_dict['compute_photon_emission'] = False

    EOSType = 9
    EOSId = 0
    EOSFileName = "EoS.pkl"
    if 'EOSType' in parameter_dict.control_dict.keys():
        EOSType = parameter_dict.control_dict['EOSType']
        EOSId = parameter_dict.control_dict['EOSId']
        if 'EOSFileName' in parameter_dict.control_dict.keys():
            EOSFileName = parameter_dict.control_dict['EOSFileName']

    debugFlag = False
    if 'debugFlag' in parameter_dict.control_dict.keys():
        debugFlag = parameter_dict.control_dict['debugFlag']

    # Nucleon seeds are either read from an HDF5 pool or generated deterministically
    # from (master_seed, pool address). Only the former needs a file at all, so
    # the whole seed-file dance below is skipped when the dictionary selects
    # 'philox'.
    isobar_seed_source = "file"
    for _side in ('target', 'projectile'):
        try:
            _conf = getattr(parameter_dict, 'isobars_conf_dict_' + _side)
            _v = _conf['isobar_samples']['seed_source']['value']
        except (AttributeError, KeyError, TypeError):
            continue
        isobar_seed_source = str(_v).strip().lower()

    if initial_condition_type == "TRENTo" and isobar_seed_source != "philox":
        if not hasattr(parameter_dict, 'isobar_seed_file'):
            print(
                "\U0001F6AB  Missing required `isobar_seed_file` in parameter dictionary:"
            )
            print(path.abspath(args.par_dict))
            exit(1)

        isobar_seed_file = getattr(parameter_dict, 'isobar_seed_file')
        if not isobar_seed_file:
            print(
                "\U0001F6AB  `isobar_seed_file` is empty in parameter dictionary:"
            )
            print(path.abspath(args.par_dict))
            exit(1)

        abs_seed = path.abspath(isobar_seed_file)

        seed_basename = path.basename(abs_seed)
        try:
            parameter_dict.isobars_conf_dict_target['isobar_samples'][
                'seeds_file']['filename'] = seed_basename
            parameter_dict.isobars_conf_dict_projectile['isobar_samples'][
                'seeds_file']['filename'] = seed_basename
        except Exception as e:
            print("Warning: could not set seeds filename in parameter_dict:", e)

        # If the provided file does not exist, fail early.
        if not path.exists(abs_seed):
            if cluster_name == "osg":
                fallback_candidates = [
                    path.join(path.dirname(path.abspath(args.par_dict)),
                              seed_basename),
                    path.join(path.abspath("."), seed_basename),
                    path.join(path.abspath("."), "shared_seeds", seed_basename),
                ]
                print("OSG seed lookup diagnostics:")
                print("  working_directory:", path.abspath("."))
                print("  param_file:", path.abspath(args.par_dict))
                print("  requested_seed:", isobar_seed_file)
                print("  abs_seed:", abs_seed)
                print("  candidate_paths:")
                for fallback_seed in fallback_candidates:
                    print("   -", fallback_seed, "exists=",
                          path.exists(fallback_seed))
                    if path.exists(fallback_seed):
                        print("Using fallback isobar seed file:", fallback_seed)
                        abs_seed = fallback_seed
                        break

            if not path.exists(abs_seed):
                print("\U0001F6AB  Specified isobar seed file not found:",
                      abs_seed)
                exit(1)

        # make sure future code uses the absolute path
        isobar_seed_file = abs_seed
    elif isobar_seed_source == "philox":
        isobar_seed_file = ""
        print(
            "\U0001F375  Nucleon seeds: deterministic (philox), no seed file needed"
        )

    cent_label = "XXX"
    cent_label_pre = cent_label
    if (initial_condition_database == "self"
            or initial_condition_database == "fixCentrality"):
        print("\U0001F375  Generate initial condition on the fly ... ")
    else:
        initial_condition_database = path.abspath(initial_condition_database)
        print("\U0001F375  "
              + "Pre-generated initial conditions from {} ...".format(
                  initial_condition_database.format(cent_label)))

    toolbar_width = 40
    sys.stdout.write("\U0001F375  Generating {} jobs [{}]".format(
        n_jobs, " "*toolbar_width))
    sys.stdout.flush()
    sys.stdout.write("\b"*(toolbar_width + 1))
    n_hydro_rescaled = n_hydro_per_job
    for iev in range(n_jobs):
        event_id = event_start_id + iev
        progress_i = (int(float(iev + 1)/n_jobs*toolbar_width)
                      - int(float(iev)/n_jobs*toolbar_width))
        for ii in range(progress_i):
            sys.stdout.write("#")
            sys.stdout.flush()
        if (initial_condition_type in ('IPGlasma', 'IPGlasma+KoMPoST')
                and parameter_dict.ipglasma_dict['type'] == 'minimumbias'):
            precent_local = float(iev)/float(n_jobs)
            for cen_min, cen_max, cen_label, cen_precent in centrality_list:
                if precent_local >= cen_min and precent_local < cen_max:
                    cent_label = cen_label
                    rescale_factor = cen_precent/(cen_max - cen_min)
                    n_hydro_rescaled = (max(
                        1, int(n_hydro_per_job*rescale_factor + 0.1)))
                    if cent_label != cent_label_pre:
                        cent_label_pre = cent_label
                    break
        event_id_offset = event_id
        generate_event_folders(initial_condition_database.format(cent_label),
                               initial_condition_type, code_package_path,
                               code_path, working_folder_name, cluster_name,
                               event_id, event_id_offset, n_hydro_rescaled,
                               n_urqmd_per_hydro, n_threads, parameter_dict,
                               afterburner_type, isobar_seed_file, EOSType,
                               EOSId, EOSFileName, debugFlag)
    sys.stdout.write("\n")
    sys.stdout.flush()

    # copy script to collect final results
    pwd = path.abspath(".")
    script_path = path.join(code_package_path, "utilities")
    shutil.copy(path.join(script_path, 'collect_events.sh'), pwd)
    shutil.copy(path.join(script_path, 'combine_multiple_hdf5.py'), pwd)
    script_path = (path.join(
        code_package_path,
        "codes/hadronic_afterburner_toolkit_code/ebe_scripts"))
    shutil.copy(path.join(script_path, 'average_event_spvn_h5.py'), pwd)

    walltime = '10:00:00'
    if "walltime" in parameter_dict.control_dict.keys():
        walltime = parameter_dict.control_dict["walltime"]
    if cluster_name == "nersc":
        shutil.copy(
            path.join(code_package_path,
                      'Cluster_supports/NERSC/job_MPI_wrapper.py'),
            working_folder_name)

        n_nodes = max(1, int(n_jobs*n_threads/64))
        if args.node_type.lower() == "knl":
            n_nodes = max(1, int(n_jobs*n_threads/272))
        generate_nersc_mpi_job_script(working_folder_name,
                                      args.node_type.lower(), n_nodes,
                                      n_threads, int(n_jobs/n_nodes), walltime)

    if cluster_name == "wsugrid":
        shutil.copy(
            path.join(code_package_path,
                      'Cluster_supports/WSUgrid/submit_all_jobs.sh'), pwd)

    if cluster_name == "stampede2":
        nThreadsPerNode = 1
        if args.node_type.lower() == "skx":
            nThreadsPerNode = 96
        elif args.node_type.lower() == "knl":
            nThreadsPerNode = 272
        elif args.node_type.lower() == "icx":
            nThreadsPerNode = 160
        shutil.copy(
            path.join(code_package_path,
                      'Cluster_supports/Stampede2/job_MPI_wrapper.py'),
            working_folder_name)
        n_nodes = max(1, int(n_jobs*n_threads/nThreadsPerNode))
        if n_nodes*nThreadsPerNode < n_jobs*n_threads:
            n_nodes += 1

        generate_Stampede2_mpi_job_script(working_folder_name,
                                          args.node_type.lower(), n_nodes,
                                          n_jobs, n_threads, walltime)
        script_path = path.join(code_package_path, "utilities")
        shutil.copy(path.join(script_path, 'collect_events.sh'),
                    working_folder_name)
        shutil.copy(path.join(script_path, 'combine_multiple_hdf5.py'),
                    working_folder_name)

    if cluster_name == "anvil":
        nThreadsPerNode = 128
        shutil.copy(
            path.join(code_package_path,
                      'Cluster_supports/Anvil/job_MPI_wrapper.py'),
            working_folder_name)
        n_nodes = max(1, int(n_jobs*n_threads/nThreadsPerNode))
        nTaskPerNode = int(nThreadsPerNode/n_threads)
        if n_nodes*nThreadsPerNode < n_jobs*n_threads:
            n_nodes += 1

        generate_Anvil_mpi_job_script(working_folder_name,
                                      args.node_type.lower(), n_nodes,
                                      nTaskPerNode, n_threads, walltime)
        script_path = path.join(code_package_path, "utilities")
        shutil.copy(path.join(script_path, 'collect_events.sh'),
                    working_folder_name)
        shutil.copy(path.join(script_path, 'combine_multiple_hdf5.py'),
                    working_folder_name)


if __name__ == "__main__":
    main()
