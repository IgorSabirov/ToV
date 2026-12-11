#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
project_dir=$(pwd)
build_dir=$(mktemp -d)
trap 'rm -rf "$build_dir"' EXIT
git clone --quiet https://github.com/srbPhy/class_twin.git "$build_dir/class_twin"
git -C "$build_dir/class_twin" checkout --quiet f9e9ffd698af97e112b4c2c5d40a08cccffdd4a3
make -C "$build_dir/class_twin" -j4 class
cp "$build_dir/class_twin/class" "$build_dir/class-native"
git -C "$build_dir/class_twin" apply "$project_dir/class_split.patch"
make -C "$build_dir/class_twin" -j4 class
mkdir -p results/cyclic
g++ -O3 -std=c++17 histories.cpp -o "$build_dir/histories"
for scheme in word cyclic; do
    directory=results
    if [[ "$scheme" == cyclic ]]; then directory=results/cyclic; fi
    "$build_dir/histories" "$scheme" "$directory/history_counts.csv"
    gzip -nf "$directory/history_counts.csv"
done
python3 history_scores.py
python3 history_scores.py --cyclic
python3 transfer.py
python3 sensitivity.py
python3 diagnostics.py
python3 class_runs.py --native "$build_dir/class-native" --patched "$build_dir/class_twin/class" --jobs 3
python3 figure.py
python3 verify.py
