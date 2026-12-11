#!/usr/bin/env bash
set -eu -o pipefail
cd "$(dirname "$0")"
project_dir=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
git clone -q https://github.com/srbPhy/class_twin "$work/donor"
git -C "$work/donor" checkout -q f9e9ffd698af97e112b4c2c5d40a08cccffdd4a3
make -C "$work/donor" -j4 class
cp "$work/donor/class" "$work/class-native"
git -C "$work/donor" apply "$project_dir/decay.patch"
make -C "$work/donor" -j4 class
export HORIZON_CLASS="$work/donor/class"
export NATIVE_CLASS="$work/class-native"
export OMP_NUM_THREADS=1
mkdir -p results/d4
g++ -O3 -std=c++17 d4.cpp -o "$work/enum"
"$work/enum" cyclic results/d4/history_counts.csv
gzip -nf results/d4/history_counts.csv
python3 scores.py --cyclic
python3 ledger.py
python3 controls.py
python3 match.py
python3 equal_field.py
python3 early.py
python3 compare.py
python3 field_check.py
python3 balance.py
python3 verify.py
python3 figure.py
python3 make_report.py
