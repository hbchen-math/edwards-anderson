#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
if [[ "$1" == sample ]]; then
   mkdir -p graph ext data response_data dual_data rays_data oblique_data quant_data
   for i in cycles normal rays oblique quant dual response sector; do
       g++ -O3 -std=c++17 -march=native -o "$i" "$i.cpp"
   done
   python3 replay.py
elif [[ "$1" != summary ]]; then
   echo "Usage: bash rebuild.sh {sample|summary}" >&2
   exit 1
fi
python3 analyze.py
for i in oblique rays quant dual; do
   python3 "$i"_stats.py >"$i"_stats.txt
done
python3 response_stats.py
python3 tables.py
