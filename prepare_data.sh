#!/bin/bash

# 1. Define source folder and use a temporary test folder first
src_dir="/c/Users/Mansour/Downloads/sequences_by_outlet/sequences_by_outlet"
out_dir="out_test"

# Create output directory if it does not exist  
mkdir -p "$out_dir"

# 2. Loop over each outlet folder and extract its name
for outlet_path in "$src_dir"/outlet_*; do
    outlet_name=$(basename "$outlet_path")

    # 3. Loop over FASTA files one by one
    for fasta_file in "$outlet_path"/*.fasta; do
        [ -e "$fasta_file" ] || continue
        file_name=$(basename "$fasta_file")

        # 4. Add outlet name to sequence header (>) and save to test folder
        sed "s/^>\(.*\)/>\1_${outlet_name}/" "$fasta_file" > "$out_dir/${outlet_name}_${file_name}"
    done
done
