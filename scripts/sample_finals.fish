#!/usr/bin/env fish
# Copyright (C) 2025 David Pätzel <david.paetzel@posteo.de>
# SPDX-License-Identifier: GPL-3.0-only

# Parse flags.
argparse 'altprior' -- $argv
or exit 1

# Set up passthrough.
set -l altprior
if set -q _flag_altprior
    set altprior 1
else
    set altprior 0
end

if test (count $argv) -lt 1
    echo "Error: No argument provided" >&2
    echo "Expected: METRIC" >&2
    exit 1
end
set metric $argv[1]

set -l nodes oc222 oc226 oc-compute03

set -l timestamp (date '+%F %T')

set -l cmd_setup 'nix develop --impure --command julia --startup-file=no --project=. --eval "\
    using Pkg;\
    Pkg.resolve();\
    Pkg.instantiate();\
    "'
set -l jids_setup
for node in $nodes
    set jid (sbatch \
        --partition=cpu-prio \
        --nodelist=$node \
        --cpus-per-task=2 \
        --output="output/setup-%A_%a.txt" \
        --mem-per-cpu=5G \
        --time=00:20:00 \
        --job-name=setup-"$node" \
        --wrap "$cmd_setup")
    echo "Setup on $node got JobID $jid ."
    set jids_setup $jids_setup $jid
    sleep 0.5
end


# Turn JobIDs into a colon-separated dependency string.
set deps (string join ":" $jids_setup)


set -l logfile "$timestamp Sampling.csv"

# Expand "all" into a list of metrics.
set -l metrics_to_run $metric
if test $metric = "all"
    set metrics_to_run mae nrules d0
end

for metric in $metrics_to_run
    if test $metric = "mae"
        set -l randeffss none
        for randeffs in $randeffss
            set jobid (sbatch \
                --nodelist=(string join "," $nodes) \
                --nodes=1 \
                --dependency=afterok:$deps \
                --export=ALL,METRIC=$metric,NSAMPLE=2000,RANDEFFS=$randeffs,ALTPRIOR=$altprior \
                scripts/sample_finals.sbatch)
            echo "Started $metric $randeffs JOBID=$jobid."
            echo "$metric,gamma,$randeffs,$jobid" >> $logfile
            sleep 1
        end
    else if test $metric = "nrules"
        set -l randeffss none
        set -l lognormalmeans 1.9 3.0
        for randeffs in $randeffss
            for lognormalmean in $lognormalmeans
                set jobid (sbatch \
                    --nodelist=(string join "," $nodes) \
                    --nodes=1 \
                    --dependency=afterok:$deps \
                    --export=ALL,METRIC=$metric,NSAMPLE=2000,LOGNORMALMEAN=$lognormalmean,RANDEFFS=$randeffs,ALTPRIOR=$altprior \
                    scripts/sample_finals.sbatch)
                echo "Started $metric $randeffs $lognormalmean JOBID=$jobid."
                echo "$metric,$randeffs,$lognormalmean,$jobid" >> $logfile
                sleep 1
            end
        end
    else if test $metric = "d0"
        set -l randeffss none
        for randeffs in $randeffss
            set jobid (sbatch \
                --nodelist=(string join "," $nodes) \
                --nodes=1 \
                --dependency=afterok:$deps \
                --export=ALL,METRIC=$metric,NSAMPLE=2000,RANDEFFS=$randeffs,ALTPRIOR=$altprior \
                scripts/sample_finals.sbatch)
            echo "Started $metric $randeffs JOBID=$jobid."
            echo "$metric,$randeffs,$jobid" >> $logfile
            sleep 1
        end
    else
        set -l randeffss none
        for randeffs in $randeffss
            set jobid (sbatch \
                --nodelist=(string join "," $nodes) \
                --nodes=1 \
                --dependency=afterok:$deps \
                --export=ALL,METRIC=$metric,NSAMPLE=2000,RANDEFFS=$randeffs,ALTPRIOR=$altprior \
                scripts/sample_finals.sbatch)
            echo "Started $metric $randeffs JOBID=$jobid."
            echo "$metric,$randeffs,$jobid" >> $logfile
            sleep 1
        end
    end
end
