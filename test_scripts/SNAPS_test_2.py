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
parser.add_argument("-s", "--strategy", nargs="+", default="all",
                    help="Specify a particular strategy(s) to run.")
parser.add_argument("-d", "--data", nargs="+", default="all",
                    help="Specify a particular dataset(s) to use.")
parser.add_argument("--strip_plot", action="store_true", help="Make strip plots when doing SNAPS assignment.")
parser.add_argument("--hsqc_plot", action="store_true", help="Output an HSQC plot of the assignments.")
parser.add_argument("--probability_plot", action="store_true", help="Output a heatmap of the residue assignment probabilities.")
args = parser.parse_args()

path = Path(args.SNAPS_path)

#### Define datasets
# Need to say where data is, what the files are called, what file formats, which atoms to include
dataset_df = pd.read_csv(path/"data/all_testsets.csv", header=0, comment="#")
dataset_df.index = dataset_df.ID
dataset_df.index.name = None

if args.data=="all":
    active_datasets = dataset_df.dataset.unique()
else:
    active_datasets = args.data

#### Define strategies to run
# Need to say what config file to use,
strategy_df = pd.DataFrame({"strategy_name":["basic",
                                     "delta_corr",
                                     "generic",
                                     "generic_weighted",
                                     "est_pred_error",
                                     "triplet",
                                     "triplet_generic_01",
                                     "triplet_generic_05",
                                     "triplet_generic_10",
                                     "_perfect"],
                        "substrategy_of":["triplet",    # eg. basic assignment is carried out as part of triplet, so the assignment doesn't need to be run twice.
                                      "delta_corr",
                                      "triplet_generic_10",
                                      "generic_weighted",
                                      "est_pred_error",
                                      "triplet",
                                      "triplet_generic_10",
                                      "triplet_generic_10",
                                      "triplet_generic_10",
                                      "_perfect"],
                        "config_file":[None,
                                       "config_delta_corr.yaml",
                                       "config_generic_preds.yaml",
                                       "config_generic_weighted.yaml",
                                       "config_est_pred_error.yaml",
                                       "config_triplet.yaml",
                                       None,
                                       None,
                                       "config_generic_triplet_10.yaml",
                                       "config_assign_by_names.yaml"],
                        "assignment_file":["assign_df.tsv",
                                           "assign_df.tsv",
                                           "assign_df.tsv",
                                           "assign_df.tsv",
                                           "assign_df.tsv",
                                           "triplet_assign_df_iteration_5.tsv",
                                           "triplet_assign_df_iteration_1.tsv",
                                           "triplet_assign_df_iteration_5.tsv",
                                           "triplet_assign_df_iteration_10.tsv",
                                           "assign_df.tsv"],
                        "comment":["SNAPS using only given predictions and Hungarian algorithm.",
                                   "SNAPS/Hungarian, but accounting for correlated prediction errors in probability calculation.",
                                   "SNAPS/Hungarian, but any missing predictions are replaced with generic predictions.",
                                   "SNAPS/Hungarian with missing preds replaced with generic, and probability matrix weighted 20% towards generic predictions.",
                                   "SNAPS/Hungarian, but that prediction errors are estimated from a trial assignment.",
                                   "SNAPS with 5 iterations of triplet probability method.",
                                   "SNAPS with 1 iteration of triplet probability method, missing preds filled with generic.",
                                   "SNAPS with 5 iterations of triplet probability method, missing preds filled with generic.",
                                   "SNAPS with 10 iterations of triplet probability method, missing preds filled with generic.",
                                   "SNAPS/Hungarian, but Res_name encouraged to match SS_name - useful if spin systems already assigned."]})
strategy_df.index = strategy_df.strategy_name
strategy_df.index.name = None

# breakpoint()

if args.strategy=="all":
    active_strategies = strategy_df.strategy_name.unique()
else:
    active_strategies = args.strategy


#### Run the tests
assignments_df = None
summary_df = None

for dataset in active_datasets:
    for strategy in active_strategies:
        id_list = list(dataset_df.loc[(dataset_df.dataset==dataset) & dataset_df.include, "ID"])
        parent_strategy = strategy_df.substrategy_of[strategy]
        if args.N is not None:
            id_list = id_list[0:int(args.N)]
        if args.assign:
            if (strategy != parent_strategy) and (parent_strategy in active_strategies):
                print(strategy, "not assigned, as it is a substrategy of", parent_strategy)
                pass    # Don't run if the strategy is a subset of a different strategy, and the parent strategy is going to be run
            else:
                for id in id_list:
                    if args.assign:
                        
                        cmd = [args.python_cmd, (path/"python/SNAPS.py").as_posix(),
                            path/dataset_df.obs_file[id], 
                            path/dataset_df.preds_file[id], 
                            path/"output/test_2"/dataset/parent_strategy/dataset_df.out_name[id],
                            "--seq_file", path/dataset_df.seq_file[id], 
                            "-c", path/"config/test"/strategy_df.config_file[parent_strategy],
                            "--shift_type", dataset_df.obs_format[id], 
                            "--pred_type", dataset_df.preds_format[id],
                            "--atom_set", dataset_df.atom_set[id]]
                        if args.strip_plot:
                            cmd += ["--strip_plot"]
                        if args.hsqc_plot:
                            cmd += ["--hsqc_plot"]
                        if args.probability_plot:
                            cmd += ["--probability_plot"]
                        print(dataset+" - "+parent_strategy+": "+id)
                        run(cmd)

        if args.analyse:
            try:
                assignment_results = collect_assignment_results(path/"output"/"test_2"/dataset/parent_strategy, 
                                                                dataset_df, ID_list=id_list, 
                                                                assignment_file=strategy_df.assignment_file[strategy])
            except FileNotFoundError:
                print("File", (path/"output"/"test_2"/dataset/parent_strategy/strategy_df.assignment_file[strategy]).as_posix(), "not found.")
            except:
                print("Other error:", dataset, strategy) 
            else:
                (path/"output"/"test_2"/dataset/strategy).mkdir(parents=True, exist_ok=True)    # Create output directory, in case it doesn't already exist
                assignment_results.to_csv(path/"output"/"test_2"/dataset/strategy/"assignment_results.tsv", sep="\t", float_format="%.3f")
                assignment_summary = summarise_results(assignment_results)
                assignment_summary.to_csv(path/"output"/"test_2"/dataset/strategy/"assignment_summary.tsv", sep="\t", float_format="%.3f")

                # Combine all assignment results into a single dataframe
                assignment_results["Dataset"] = dataset
                assignment_results["Strategy"] = strategy
                if assignments_df is None:
                    assignments_df = assignment_results
                else:
                    assignments_df = pd.concat([assignments_df, assignment_results])

                # Combine all assignment summaries into a single dataframe
                assignment_summary["Dataset"] = dataset
                assignment_summary["Strategy"] = strategy
                assignment_summary.Pc_correct = assignment_summary.Pc_correct.astype(float)

                if summary_df is None:
                    summary_df = assignment_summary
                else:
                    summary_df = pd.concat([summary_df, assignment_summary])

            

#### Summarise all the results
if args.analyse:
    # Summarise everything together
    summary_df.Pc_correct = summary_df.Pc_correct.astype(float)
    summary_df.N_obs_shifts = summary_df.N_obs_shifts.astype(float)
    summary_df.N_pred_shifts = summary_df.N_pred_shifts.astype(float)
    
    plt = ggplot() 
    plt = plt + geom_bar(data=summary_df[summary_df.ID=="Sum"], mapping=aes(x="Strategy", y="Pc_correct"), stat="identity")
    plt = plt + geom_point(data=summary_df[summary_df.ID!="Sum"], mapping=aes(x="Strategy", y="Pc_correct", group="ID", fill="N_obs_shifts"), alpha=0.75, position=position_dodge(width=0.75))
    plt = plt + geom_label(data=summary_df[summary_df.ID=="Sum"], mapping=aes(x="Strategy", y=0, label="Pc_correct"), va="bottom", size=8, format_string="{:.1f}%")
    # plt = plt + scale_fill_brewer(type="qual", palette=6)
    plt = plt + scale_fill_continuous("gist_rainbow")
    plt = plt + scale_y_continuous(breaks=[0,20,40,60,80,100])
    plt = plt + theme_bw()
    plt = plt + theme(axis_text_x = element_text(angle=30))
    try:
        plt = plt + facet_grid(rows="Dataset")
    except TypeError:
        plt = plt + facet_grid("Dataset ~ .")
        print("Type error when using facet_grid(rows='Dataset')")

    plt.save(path/"output"/"test_2"/"summary_all.pdf", height=297, width=210, units="mm", verbose=False)

    # Make a plot showing the confidence of assignments
    # First define an ordering for the confidence levels
    conf_type = pd.api.types.CategoricalDtype(["High","Medium","Low",
                                                      "Unreliable","Undefined"],
                                                     ordered=True)
    assignments_df.Confidence = assignments_df.Confidence.astype(conf_type)

    # Helper functions to calculate percentages for each facet of a plot (written by Google Gemini)
    def pct_within_panel(count, panel):
        s = pd.Series(count)
        panel_totals = s.groupby(panel).transform("sum")
        return (s / panel_totals) * 100

    acc_df = assignments_df.groupby(["Dataset", "Strategy", "Confidence"], dropna=False)["Correct"].mean().mul(100).reset_index(name="acc_pct")
    # acc_df = assignments_df.groupby(["Confidence"], dropna=False)["Correct"].mean().mul(100).reset_index(name="acc_pct")

    acc_df["label"] = acc_df["acc_pct"].map(lambda v: f"{v:.0f}%")
    acc_df["y_pos"] = -4  # sit just below y = 0; adjust to match your y-scale

    plt = ggplot(data=assignments_df[~assignments_df.Dummy_SS]) # Exclude any dummy spin systems
    plt = plt + geom_bar(aes(x="Confidence", y=after_stat("pct_within_panel(count,PANEL)"), fill="Correct"))
    # plt = plt + geom_text(data=acc_df, mapping=aes(x="Confidence", y=0, label="label"), va="top", angle=90, size=6)
    plt = plt + geom_line(data=acc_df, mapping=aes(x="Confidence", y="acc_pct", group=1))
    plt = plt + geom_point(data=acc_df, mapping=aes(x="Confidence", y="acc_pct"))
    try:
            plt = plt + facet_grid(rows="Dataset", cols="Strategy")
    except TypeError:
        plt = plt + facet_grid("Dataset ~ Strategy")
        print("Type error when using facet_grid(rows='Dataset')")
    plt = plt + scale_fill_brewer(type="qual", palette=6)
    plt = plt + theme_bw()
    plt = plt + theme(axis_text_x = element_text(angle=90))
    plt = plt + scale_y_continuous(breaks=[0,20,40,60,80,100])
    plt = plt + ggtitle("Percentage of assignments (bars), and accuracy (points/lines) at each confidence level")
    plt = plt + ylab(r"% of assignments (bars), % correct (lines/points)")
    plt.save(path/"output"/"test_2"/"summary_confidence.pdf", height=297, width=210, units="mm", verbose=False)