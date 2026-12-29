@echo off
setlocal

echo [1/5] Inspecting the included 900-row dataset...
python src\07_inspect_dataset.py
if errorlevel 1 goto :error

echo [2/5] Rebuilding normalized 4-mer and allele-pair features...
python src\05_extract_features.py --k 4
if errorlevel 1 goto :error

echo [3/5] Training k-mer baseline models...
python src\06_train_baseline.py --features kmer --k 4
if errorlevel 1 goto :error

echo [4/5] Running validation-based model comparison (allele_pair, k=4)...
python src\08_compare_models.py --features allele_pair --k 4
if errorlevel 1 goto :error

echo [5/5] Running sample FASTA prediction...
python src\09_predict_fasta.py sample.fasta --model models\best_allele_pair_k4.joblib
if errorlevel 1 goto :error

echo Demo complete. Check the results and models folders.
exit /b 0

:error
echo A step failed. Read the error above and confirm that the virtual environment is active.
exit /b 1
