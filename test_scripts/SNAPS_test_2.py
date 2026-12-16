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
parser.add_argument("--strip_plot", action="store_true", help="Make strip plots when doing SNAPS assignment.")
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
test_df = pd.DataFrame({"test_name":["basic","generic","triplet"],
                        "config_file":["config_basic.yaml","config_generic_preds.yaml", "config_generic_triplet.yaml"],
                        "assignment_file":["assign_df.tsv","assign_df.tsv","triplet_assign_df_iteration_5.tsv"]})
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
        id_list = list(dataset_df.loc[(dataset_df.dataset==dataset) & dataset_df.include, "ID"])
        if args.N is not None:
            id_list = id_list[0:int(args.N)]
        if args.assign:
            for id in id_list:
                if args.assign:
                    cmd = [args.python_cmd, (path/"python/SNAPS.py").as_posix(),
                        path/dataset_df.obs_file[id], 
                        path/dataset_df.preds_file[id], 
                        path/"output/test_2"/dataset/test/dataset_df.out_name[id],
                        "--seq_file", path/dataset_df.seq_file[id], 
                        "-c", path/"config/test"/test_df.config_file[test],
                        "--shift_type", dataset_df.obs_format[id], 
                        "--pred_type", dataset_df.preds_format[id],
                        "--atom_set", dataset_df.atom_set[id]]
                    if args.strip_plot:
                        cmd += ["--strip_plot"]
                    print(dataset+" - "+test+": "+id)
                    run(cmd)

        if args.analyse:
            try:
                assignment_results = collect_assignment_results(path/"output"/"test_2"/dataset/test, 
                                                                dataset_df, ID_list=id_list, 
                                                                assignment_file=test_df.assignment_file[test], 
                                                                output_file="assignment_results.tsv")
                assignment_summary = summarise_results(assignment_results)
                assignment_summary.to_csv(path/"output"/"test_2"/dataset/test/"assignment_summary.tsv", sep="\t", float_format="%.3f")
            except FileNotFoundError:
                print("File", (path/"output"/"test_2"/dataset/test/test_df.assignment_file[test]).as_posix(), "not found.")



#### Summarise all the results
if args.analyse:
    # Collect the summaries into a single dataframe
    summary_df = None
    for dataset in active_datasets:
        for test in active_tests:
            try:
                tmp = pd.read_table(path/"output"/"test_2"/dataset/test/"assignment_summary.tsv")
                tmp["Dataset"] = dataset
                tmp["Test"] = test

                if summary_df is None:
                    summary_df = tmp
                else:
                    summary_df = pd.concat([summary_df, tmp])
            except FileNotFoundError:
                print("File", (path/"output"/"test_2"/dataset/test/"assignment_summary.tsv").as_posix(), "not found.")
    
    # Summarise everything together
    plt = ggplot(data=summary_df[summary_df.ID!="Sum"], mapping=aes(x="Test", y="Pc_correct", group="ID")) 
    plt = plt + geom_bar(data=summary_df[summary_df.ID=="Sum"], mapping=aes(x="Test", y="Pc_correct", fill="Test"), stat="identity")
    plt = plt + geom_point(alpha=0.75, position=position_dodge(width=0.75))
    # plt = plt + geom_hline(data=summary_df[summary_df.ID=="Sum"], mapping=aes(x="Test", yintercept="Pc_correct"), stat="identity")
    try:
        plt = plt + facet_grid(rows="Dataset")
    except TypeError:
        plt = plt + facet_grid("Dataset ~ .")
        print("Type error when using facet_grid(rows='Dataset')")
    plt = plt + geom_text(data=summary_df[summary_df.ID=="Sum"], mapping=aes(x="Test", y=-10, label="Pc_correct"), va="bottom", size=8, format_string="{:.1f}%")
    plt = plt + scale_fill_brewer(type="qual", palette=6)
    plt = plt + theme_bw()
    plt.save(path/"output"/"test_2"/"summary_all.pdf", height=297, width=210, units="mm", verbose=False)