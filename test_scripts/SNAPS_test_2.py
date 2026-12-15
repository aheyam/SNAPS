#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Script to test SNAPS functionality
Run with a single argument, the path to the SNAPS directory
eg "python SNAPS_test.py /Users/aph516/GitHub/SNAPS/"

/anaconda3/bin/python3 SNAPS_test.py .. -p /anaconda3/bin/python3 --assign -t basic

@author: Alex Heyam
"""

#### Command line arguments
import numpy as np
import pandas as pd
from SNAPS_analyse import import_testset_metadata, check_assignment_accuracy, collect_assignment_results, summarise_results
from subprocess import run
from pathlib import Path
import argparse
from plotnine import *

# Set the path to the SNAPS directory
parser = argparse.ArgumentParser(
        description="Test script for SNAPS (NMR Assignments from Predicted Shifts)")
parser.add_argument("SNAPS_path", help="Path to the top-level SNAPS directory.")
parser.add_argument("-p", "--python_cmd", default="python")
parser.add_argument("--assign", action="store_true", help="Do SNAPS assignment for selected tests.")
parser.add_argument("--analyse", action="store_true", help="Analyse results for selected tests.")
parser.add_argument("-N", default=None, help="Limit to first N datasets.")
parser.add_argument("-t", "--test", nargs="+", default="all",
                    help="Specify a particular test(s) to run.")
parser.add_argument("-d", "--data", nargs="+", default="all",
                    help="Specify a particular dataset(s) to use.")
args = parser.parse_args()

path = Path(args.SNAPS_path)

#### Define datasets
# Need to say where data is, what the files are called, what file formats, which atoms to include
dataset_df = pd.read_csv(path/"data/all_testsets.csv", header=0)
dataset_df.index = dataset_df.ID
dataset_df.index.name = None

if args.data=="all":
    active_datasets = dataset_df.dataset.unique()
else:
    active_datasets = args.data

#### Define tests to run
# Need to say what config file to use,
test_df = pd.DataFrame({"test_name":["basic","triplet"],
                        "config_file":["config_basic.yaml","config_generic_triplet.yaml"],
                        "assignment_file":["assign_df.tsv","triplet_assign_df_iteration_1.tsv"]})
test_df.index = test_df.test_name
test_df.index.name = None

# breakpoint()

if args.test=="all":
    active_tests = test_df.test_name.unique()
else:
    active_tests = args.test


#### Run the tests
for dataset in active_datasets:
    for test in active_tests:
        if args.assign:
            for id in dataset_df.loc[(dataset_df.dataset==dataset) & dataset_df.include, "ID"]:
                cmd = [args.python_cmd, (path/"python/SNAPS.py").as_posix(),
                       path/dataset_df.obs_file[id], 
                       path/dataset_df.preds_file[id], 
                       path/"output/test_2"/dataset/test/dataset_df.out_name[id],
                       "--seq_file", path/dataset_df.seq_file[id], 
                       "-c", path/"config/test"/test_df.config_file[test],
                       "--shift_type", dataset_df.obs_format[id], "--pred_type", dataset_df.preds_format[id]]
                print(dataset+" - "+test+": "+id)
                run(cmd)

        if args.analyse:
            pass