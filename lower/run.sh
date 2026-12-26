#!/usr/bin/env bash
set -euo pipefail
c++ -std=c++17 -O3 law.cpp -o law
mkdir -p data
for m in 338 337; do
    for w in 214 224 244 248; do
        ./law "$m" "$w" full | gzip -n -3 > "data/$m-$w.tsv.gz"
    done
done
