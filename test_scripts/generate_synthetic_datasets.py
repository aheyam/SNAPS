"""
Script to generate synthetic observed and predicted shifts for testing SNAPS
"""
# TODO: add some noise to the sequential shifts so that eg CA and CA_m1 aren't identical
# Also add option to mix up carbon shifts between spin systems with similar H, N shifts.
# Maybe also a beter representation of secondary structure and unstructured regions?

import numpy as np
import pandas as pd
from scipy.stats import norm, multivariate_normal
from random import choices
# from Bio import SeqIO, Align
import logging
import yaml
import sys
from pathlib import Path

import argparse

#### Import arguments
parser = argparse.ArgumentParser(
        description="Generate synthetic observed and predicted shifts")

# Mandatory arguments
parser.add_argument("output_dir",
                    help="The directory the output of the script will be stored in")
parser.add_argument("config_file", 
                    help="Where to read information such as atom mean shifts, expected error etc.")

# Optional arguments
parser.add_argument("-N", default=1, type=int, help="The number of synthetic datasets to generate")
parser.add_argument("--seq_length", default=200, type=int, help="The number of amino acids in the sequence")
parser.add_argument("--seed", default=0, type=int, help="Random seed")

# Parameters controlling missing data

# Parameters controlling wrong predictions

args = parser.parse_args(sys.argv[1:])

#### Import config file
f = open(args.config_file, 'r')

pars = yaml.safe_load(f)

# Get the full paths of extra parameter files
par_dir = Path(args.config_file).parent
for par_name, par in pars.items():
    if par_name.endswith('_file'):
        pars[par_name] = str(par_dir / par)

# Load the mean and standard deviations of the observed shifts
obs_mean = pd.read_csv(pars["generic_shift_file"], index_col=0)
obs_stdev = pd.read_csv(pars["generic_shift_stdev_file"], index_col=0)

#breakpoint()

# Calculate stdev of predicted shifts
pred_stdev = obs_stdev.copy()
for atom in pars["atom_list"]:
    pred_stdev.loc[:,atom] = np.sqrt(obs_stdev.loc[:,atom]**2 - pars["atom_prediction_error"][atom]**2)
    pred_stdev[pred_stdev<0] = 0    # Set stdev to 0 if the calculated stdev is -ve

#### Generate the synthetic data
# Set up numpy random number generators
rng_seq = np.random.default_rng(seed=args.seed)   
rng_shift = np.random.default_rng(seed=args.seed+1)
rng_wrong = np.random.default_rng(seed=args.seed+2)
rng_missing = np.random.default_rng(seed=args.seed+3)
rng_missing_preds = np.random.default_rng(seed=args.seed+4)
rng_spurious = np.random.default_rng(seed=args.seed+5)

synthetic_datasets = []

# Amino acid probabilities from Shen et al (2006) doi: 10.1016/j.physa.2006.03.004
aa_list = list("ACDEFGHIKLMNPQRSTVWY")
aa_prob = [ 0.0777, 0.0157, 0.053, 0.0656, 0.0405,
            0.0691, 0.0227 ,0.0591, 0.0595, 0.096,
            0.0238, 0.0427, 0.0469, 0.0393, 0.0526,
            0.0694, 0.055, 0.0667, 0.0118, 0.0311]
aa_prob = [x/sum(aa_prob) for x in aa_prob]     # Scale probabilities so they equal 1

for x in range(args.N):
    # Generate the sequence
    sequence_list = [rng_seq.choice(aa_list, p=aa_prob) for i in range(args.seq_length)]

    df = pd.DataFrame({"Res_N":range(1,args.seq_length+1), "Res_type":sequence_list, "Spurious":False})
    df["Res_name"] = df.Res_N.astype(str) + df.Res_type
    df.Res_name = df.Res_name.str.rjust(5)
    df.index = df.Res_name
    df.index.name = None

    # Generate the predicted shifts
    # (this has to be done first to get a distribution of errors to match ShiftX2)
    for atom in pars["atom_list"]:
        df[atom+"_pred"] = np.nan
        for res in df.Res_type.unique():
            mask = df.Res_type == res
            df.loc[mask, atom+"_pred"] = rng_shift.normal(loc=obs_mean.loc[res, atom], scale=pred_stdev.loc[res, atom], size=mask.sum())
        df.loc[:, atom+"_pred"] = df.loc[:, atom+"_pred"].round(decimals=2)

    # Generate the observed shifts
    for atom in pars["atom_list"]:
        df[atom] = df[atom+"_pred"] + rng_shift.normal(loc=0, scale=pars["atom_prediction_error"][atom], size=len(df.index))
        
        df.loc[:, atom] = df.loc[:, atom].round(decimals=2)

    if pars["randomise_predictions"]: # Replace "real" predictions with unrelated randomly generated predictions
        for atom in pars["atom_list"]:
            df[atom+"_pred"] = np.nan
            for res in df.Res_type.unique():
                mask = df.Res_type == res
                df.loc[mask, atom+"_pred"] = rng_wrong.normal(loc=obs_mean.loc[res, atom], scale=pred_stdev.loc[res, atom], size=mask.sum())
            df.loc[:, atom+"_pred"] = df.loc[:, atom+"_pred"].round(decimals=2)

    # Get rid of proline H and glycine CB
    if "H" in pars["atom_list"]:
        df.loc[df.Res_type=="P", "H"] = np.nan
        df.loc[df.Res_type=="P", "H_pred"] = np.nan
    if "CB" in pars["atom_list"]:
        df.loc[df.Res_type=="G", "CB"] = np.nan
        df.loc[df.Res_type=="G", "CB_pred"] = np.nan

    # Generate i-1 and i+1 shifts
    df["Res_name_m1"] = df["Res_name"].shift(1)
    df["Res_name_p1"] = df["Res_name"].shift(-1)

    df_m1 = df[list({"C","CA","CB", "N", "C_pred", "CA_pred", "CB_pred", "N_pred", "Res_type","Res_name", "Res_name_p1"}.
                    intersection(df.columns))].copy()
    df_m1.index = df_m1.Res_name_p1   # Note _p1, because we need to transfer the chemical shift to the i+1 residue!
    df = pd.merge(df, df_m1[["C","CA","CB", "N", "C_pred", "CA_pred", "CB_pred", "N_pred"]], how="left",
                    left_index=True, right_index=True, suffixes=["", "_m1"])
    df = df.rename(columns={"C_pred_m1":"C_m1_pred", "CA_pred_m1":"CA_m1_pred", "CB_pred_m1":"CB_m1_pred", "N_pred_m1":"N_m1_pred"})

    df_p1 = df[list({"N", "N_pred", "Res_type","Res_name", "Res_name_m1"}.
                    intersection(df.columns))].copy()
    df_p1.index = df_p1.Res_name_m1   # Note _m1, because we need to transfer the chemical shift to the i-1 residue!
    df = pd.merge(df, df_p1[["N", "N_pred"]], how="left",
                    left_index=True, right_index=True, suffixes=["", "_p1"])
    df = df.rename(columns={"N_pred_p1":"N_p1_pred"})

    # Add spurious spin systems
    if "fraction_spurious" in pars.keys():
        N_spurious = int(args.seq_length * pars["fraction_spurious"])
        sequence_list = [rng_spurious.choice(aa_list, p=aa_prob) for i in range(N_spurious)]

        df2 = pd.DataFrame({"Res_N":range(1,N_spurious+1), "Res_type":sequence_list, "Spurious":True})
        df2["Res_name"] = "X" + df2.Res_N.astype(str) + df2.Res_type
        df2.Res_name = df2.Res_name.str.rjust(5)
        df2.index = df2.Res_name
        df2.index.name = None

        # Generate shifts for the spurious atoms
        for a in pars["spurious_atoms"]:
            atom = a.replace("_m1", "").replace("_p1", "")
            for res in df2.Res_type.unique():
                mask = (df2.Res_type == res)
                df2.loc[mask, atom] = rng_spurious.normal(loc=obs_mean.loc[res, atom], scale=obs_stdev.loc[res, atom], size=mask.sum())          
            df2.loc[:, atom] = df2.loc[:, atom].round(decimals=2)
            df2[a+"_pred"] = np.nan

        if "H" in pars["spurious_atoms"]:
            df2.loc[df2.Res_type=="P", "H"] = np.nan
            df2.loc[df2.Res_type=="P", "H_pred"] = np.nan
        if "CB" in pars["spurious_atoms"]:
            df2.loc[df2.Res_type=="G", "CB"] = np.nan
            df2.loc[df2.Res_type=="G", "CB_pred"] = np.nan

        df = pd.concat([df, df2])


    # breakpoint()
    atom_list_all = ["H","N","C","CA","CB","HA","C_m1","CA_m1","CB_m1","N_m1","N_p1"]
    atom_list_3d = ["C","CA","CB","HA","C_m1","CA_m1","CB_m1","N_m1","N_p1"]

    # Remove predictions from random residues
    row_mask = rng_missing_preds.random(size=len(df.index))<pars["fraction_missing_preds"]
    pred_cols = [atom+"_pred" for atom in atom_list_all]
    df.loc[row_mask, pred_cols] = np.nan

    # Remove random 3D shifts
    for atom in atom_list_3d:
        row_mask = rng_missing.random(size=len(df.index))<pars["fraction_missing_single_shifts"]
        df.loc[row_mask, atom] = np.nan

    # Remove all 3D shifts for missing loops
    row_mask = rng_missing.random(size=len(df.index))<pars["fraction_missing_loops"]
    for i in range(pars["missing_loop_length"]-1):
        row_mask = row_mask | np.roll(row_mask, 1)
    obs_cols = atom_list_3d
    df.loc[row_mask, obs_cols] = np.nan

    # Remove random spin systems
    row_mask = rng_missing.random(size=len(df.index))<pars["fraction_missing_SS"]
    obs_cols = atom_list_all
    df.loc[row_mask, obs_cols] = np.nan

    synthetic_datasets += [df.copy()]

#### Output the results
output_dir = Path(args.output_dir)
output_dir.mkdir(parents=True, exist_ok=True)

for i in range(args.N):
    target_dir = output_dir/str(i+1)
    target_dir.mkdir(parents=True, exist_ok=True)
    # Print sequence
    sequence = "".join(list(synthetic_datasets[i].loc[~synthetic_datasets[i].Spurious,"Res_type"]))
    with open(target_dir/"sequence.txt", 'w') as fp:
        print(sequence, file=fp)
    
    # Print observed data
    columns = ["Res_name"]+pars["atom_list"]+pars["seq_atom_list"]
    obs_df = synthetic_datasets[i].loc[synthetic_datasets[i].Res_type!="P", columns]    # remove prolines and unneeded columns
    obs_df = obs_df.rename(columns={"Res_name":"SS_name"})
    # Remove spin systems with 0 observed shifts
    obs_df["N_shifts"] = (~obs_df.loc[:, pars["atom_list"]+pars["seq_atom_list"]].isna()).sum(axis=1)   
    obs_df = obs_df[obs_df.N_shifts>0]
    obs_df.to_csv(target_dir/"observed_shifts.tsv", float_format="%.2f", index=False, sep="\t")

    # Print predictions
    columns = ["Res_N", "Res_type"] + [atom+"_pred" for atom in (pars["atom_list"]+pars["seq_atom_list"])]
    preds_df = synthetic_datasets[i].loc[~synthetic_datasets[i].Spurious, columns]
    preds_df.to_csv(target_dir/"predicted_shifts.csv", float_format="%.2f", index=False)

    # Print predictions in shiftx2 format
    shiftx2_df = pd.melt(preds_df, ["Res_N", "Res_type"], var_name="ATOMNAME", value_name="SHIFT")
    shiftx2_df.ATOMNAME = shiftx2_df.ATOMNAME.str.replace("_pred","")
    shiftx2_df = shiftx2_df[shiftx2_df.ATOMNAME.isin(pars["atom_list"])]
    shiftx2_df =  shiftx2_df.rename(columns={"Res_N":"NUM", "Res_type":"RES"})
    shiftx2_df = shiftx2_df.dropna()
    shiftx2_df.to_csv(target_dir/"predicted_shifts_shiftx2.cs", float_format="%.2f", index=False)




