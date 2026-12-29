#!/bin/bash

gsd_filepath="$1"
outputfolder="$2"

NA="$3"
NB="$4"

L="$5"
Adiff="$6"

chi_AB="$7"
random_seed="$8"

resolution="$9"
convergence="${10:-0.00001}"
Iterator="${11:-"Iterator"}"
phi_correction="${12:-0.0}"
symmetry="${13:-"False"}"
crystal="${14:-"orthorhombic"}"
space_group="${15:-"P_1"}"

output_dir="$outputfolder/A_${NA}_B_${NB}_Nchi_${chi_AB}/L_${L}/AB_${NA}_${NB}_L_${L}_Adiff_${Adiff}_seed_${random_seed}"

# Check if the directory already exists
if [ -d "$output_dir" ]; then
    echo " Folder '$output_dir' already exists. "
else
    mkdir -p "$output_dir"
    echo "Created folder: $output_dir"
fi

#out_folder="$outputfolder/AB_${NA}_${NB}_L_${L}"

python3 dpd_to_scft_diblock_end_to_end.py --gsd_file_path "${gsd_filepath}" --output_dir "${output_dir}" \
    --N_A "${NA}" \
    --N_B "${NB}" \
    --L "${L}" --chi_AB "${chi_AB}" \
    --resolution "${resolution}" \
    --convergence "${convergence}" \
    --Iterator "${Iterator}"\
    --phi_correction "${phi_correction}" \
    --symmetry "${symmetry}" \
    --crystal "${crystal}" \
    --space_group "${space_group}" \

rf_file="$output_dir/AB_${NA}_${NB}_L_${L}.rf"

if [[ "$symmetry" == "True" ]]; then
    rf_file_sym="$output_dir/AB_${NA}_${NB}_L_${L}_sym.rf"
fi


param_file="$output_dir/param_AB${NA}_${NB}_L_${L}"
param_file0="$output_dir/param_0_iter_${NA}_${NB}_L_${L}"


if [[ "$symmetry" == "True" ]]; then
    param_file_sym="$output_dir/param_sym_${NA}_${NB}_L_${L}"
fi



# Validate input file
if [ ! -f "$rf_file" ]; then
    echo "Error: File '$rf_file' does not exist."
    exit 1
fi

# Extract the base name from the file path
base_name_AB=$(basename "AB_${NA}_${NB}_L_${L}" .rf)


#########################main scft simulation########################

# Define the command file
command_file="${output_dir}/command_${base_name_AB}"

command_file0="${output_dir}/command0_${base_name_AB}"


if [[ "$symmetry" == "True" ]]; then
    command_file_sym="${output_dir}/command_sym_${base_name_AB}"
fi


log_file="${output_dir}/log"
log_file_sym="${output_dir}/log_sym"

# Create the command file
cat > "$command_file" << EOF
RGRID_TO_BASIS       $rf_file ${output_dir}/c_${base_name_AB}.bf
ESTIMATE_W_BASIS    ${output_dir}/c_${base_name_AB}.bf  ${output_dir}/w_in.bf
READ_W_BASIS         ${output_dir}/w_in.bf
ITERATE
WRITE_C_RGRID        ${output_dir}/c_${base_name_AB}.rf
FINISH
EOF

################### 0 iteration ########################

# Create the command file for 0 iteration
cat > "$command_file0" << EOF
RGRID_TO_BASIS       $rf_file ${output_dir}/${base_name_AB}.bf
ESTIMATE_W_BASIS    ${output_dir}/${base_name_AB}.bf  ${output_dir}/w_in0.bf
READ_W_BASIS         ${output_dir}/w_in0.bf
COMPUTE 
WRITE_THERMO        ${output_dir}/thermo0
FINISH
EOF


#######symmetry run ###########
# Create the command file for symmetry run
if [[ "$symmetry" == "True" ]]; then
    cat > "$command_file_sym" << EOF
RGRID_TO_BASIS       $rf_file_sym ${output_dir}/c_sym.bf
ESTIMATE_W_BASIS    ${output_dir}/c_sym.bf  ${output_dir}/w_in.bf
READ_W_BASIS         ${output_dir}/w_sym.bf
ITERATE
WRITE_C_RGRID        ${output_dir}/${base_name_AB}_c_sym.rf
FINISH
EOF
fi

# Run the pscf_pc3 command for dpd and 1 iterations
# pscf_pc3 -e -p ${param_file0} -c "${command_file0}" >"$log_file0"
pscf_pc -d 3 -e -p ${param_file0} -c "$command_file0"
# Clean up the command file
#rm "$command_file"


# Run the pscf_pc3 command
#pscf_pc3 -e -p ${param_file} -c "$command_file" >"$log_file"
pscf_pc -d 3 -e -p ${param_file} -c "$command_file" >"$log_file"


# Run the pscf_pc3 command for symmetry run
#pscf_pc3 -e -p ${param_file_sym} -c "${command_file_sym}" >"$log_file_sym"
if [[ "$symmetry" == "True" ]]; then
    echo "Running pscf for symmetry based on $rf_file_sym ..."
    pscf_pc -d 3 -e -p ${param_file_sym} -c "$command_file_sym" >"$log_file_sym"
    #pscf_pc3 -e -p ${param_file_sym} -c "${command_file_sym}" >"$log_file_sym"
else
    echo "Skipping symmetry calculation "
fi
# pyth


# Clean up the command file
#rm "$command_file"
# pscf_pc -d 3 -e -p ${param_file0} -c "$command_file0"
#pscf_pc3 -e -p ${param_file0} -c "$command_file0"

echo "Processed: $rf_file"

# alidate output file
#out_rf_file="${output_dir}/c_${base_name_AB}.rf"
#swap_out_rf_file="${output_dir}/c_${base_name_BA}.rf"

python3 structure_identification.py \
  --output_folder "$output_dir" \
  --rfile "c_${base_name_AB}.rf" 

python3 plot_rf.py -o "$output_dir" -b "${base_name_AB}" -l "thermo0"  -f "png"
python3 plot_rf.py -o "$output_dir" -b "${base_name_AB}" -l "thermo0" -f "html"




# Run Python script and call the function correctly
python3 plot_rf.py -o "$output_dir" -b "c_$base_name_AB" -l "$log_file" -f "png"
python3 plot_rf.py -o "$output_dir" -b "c_$base_name_AB" -l "$log_file" -f "html"


if [[ "$symmetry" == "True" ]]; then
    echo "Running symmetry visualization for $base_name_AB ..."
    python3 plot_rf.py -o "$output_dir" -b "$c_{base_name_AB}_sym" -l "$log_file_sym" -f "png"
    python3 plot_rf.py -o "$output_dir" -b "$c_{base_name_AB}_sym" -l "$log_file_sym" -f "html"
else
    echo "Skipping symmetry visualization)"
fi
# python -c "
# from pscf_polymer_visual import individual_composition_from_rf as plot_individual
# plot_individual.plot_individual_profile('${output_dir}/c_${base_name_AB}.rf', savefile=True, savename='c_${base_name_AB}', 
# saveformat='html',save_folder_name='${output_dir}')
# plot_individual.plot_composite_profile('${output_dir}/c_${base_name_AB}.rf', savefile=True, savename='c_${base_name_AB}_composite', 
# saveformat='html',save_folder_name='${output_dir}')
# "
