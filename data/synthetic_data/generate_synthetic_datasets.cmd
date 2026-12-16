python test_scripts/generate_synthetic_datasets.py data/synthetic_data/1_200_perfect data/synthetic_data/1_200_perfect.yaml -N 20 --seq_length 200 --seed 1
python test_scripts/generate_synthetic_datasets.py data/synthetic_data/2_200_5pc_missing data/synthetic_data/2_200_5pc_missing.yaml -N 20 --seq_length 200 --seed 1
python test_scripts/generate_synthetic_datasets.py data/synthetic_data/3_200_10pc_missing data/synthetic_data/3_200_10pc_missing.yaml -N 20 --seq_length 200 --seed 1
python test_scripts/generate_synthetic_datasets.py data/synthetic_data/4_200_20pc_missing data/synthetic_data/4_200_20pc_missing.yaml -N 20 --seq_length 200 --seed 1
python test_scripts/generate_synthetic_datasets.py data/synthetic_data/5_200_wrong_predictions data/synthetic_data/5_200_wrong_predictions.yaml -N 20 --seq_length 200 --seed 1
python test_scripts/generate_synthetic_datasets.py data/synthetic_data/21_500_perfect data/synthetic_data/21_500_perfect.yaml -N 20 --seq_length 500 --seed 1
python test_scripts/generate_synthetic_datasets.py data/synthetic_data/23_500_10pc_missing data/synthetic_data/23_500_10pc_missing.yaml -N 20 --seq_length 500 --seed 1
python test_scripts/generate_synthetic_datasets.py data/synthetic_data/25_500_wrong_predictions data/synthetic_data/25_500_wrong_predictions.yaml -N 20 --seq_length 500 --seed 1