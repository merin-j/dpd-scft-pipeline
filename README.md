# DPD-SCFT pipeline

This repository converts a DPD GSD trajectory into an initial SCFT input, runs
PSCF, identifies the resulting structure, and creates plots.

The repository assumes an existing ".gsd" file from simulation. 
An example script to produce simulations for diblock is provided with scripts.


## Requirements

The end-to-end workflow requires:

- Python 3 and `pip`
- VMD, available as the `vmd` command and built with support for reading GSD
  trajectories
- PSCF++, with the 3D executable `pscf_pc` available on `PATH`
- The Python packages listed below

The repository's `pyproject.toml` currently does not declare the runtime Python
dependencies, so install them explicitly. From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy scipy gsd matplotlib pyvista homcloud logistro
python -m pip install -e .
```

Check that the external programs are on `PATH`:

```bash
command -v vmd
command -v pscf_pc
```

The PSCF command-line options may vary by installation; the pipeline invokes
`pscf_pc -d 3`. Make sure the PSCF executable and its required runtime files are
configured for your system.
PSCF functions used ` diblock_dpd_scf_end_to_end.sh ' also is adapted in accordance to
PSCF++ upgrades.


VMD must be able to open the supplied `.gsd` file.

## Run the complete workflow

The following example uses the trajectory currently included in
`examples/dpd/A_5_B_15/`. Replace `chi_AB` and the input path as appropriate for
your simulation. Run the wrapper from `scripts/`, because it calls the Python
scripts by their local filenames:

```bash
cd scripts
bash diblock_dpd_scf_end_to_end.sh \
  "../examples/dpd/A_5_B_15/A_5_B_15_Adiff_45.0_lx_17.0_ly_17.0_lz_17.0_randomseed_40176FinalTrajectory.gsd" \
  "../results" \
  5 15 17.0 45.0 20.0 40176 0.5 \
  1e-5 Iterator 0.0 False orthorhombic P_1
```

Arguments, in order:

1. DPD trajectory (`.gsd`)
2. Output root directory
3. A block length (`N_A`)
4. B block length (`N_B`)
5. Cubic box length (`L`)
6. DPD A-B interaction parameter (`Adiff`)
7. SCFT `Nχ_AB` (`chi_AB`)
8. Random seed (used to label the output directory)
9. VMD volume-map grid resolution
10. SCFT convergence tolerance (optional; default `0.00001`)
11. PSCF iterator name (optional; default `Iterator`)
12. Volume-fraction correction (optional; default `0.0`)
13. Symmetry flag, `True` or `False` (optional; default `False`)
14. Crystal system (optional; default `orthorhombic`)
15. Space group (optional; default `P_1`)

The example uses `20.0` for `Nχ_AB`; it is a sample value, not inferred from the
trajectory. The wrapper creates an output directory under `../results/`, then
generates RF and parameter files, runs PSCF, runs structure identification on
the resulting `c_*.rf`, and saves PNG and HTML plots. The structure result and
prominent scattering information are appended to the output `log`.

## Run structure identification separately

After a successful SCFT run, you can rerun the structure-identification step
from `scripts/`. Use the output directory created by the wrapper and the
corresponding `c_*.rf` filename:

```bash
python structure_identification.py \
  --output_folder "../results/A_5_B_15_Nchi_20.0/L_17.0/AB_5_15_L_17.0_Adiff_45.0_seed_40176" \
  --rfile "c_AB_5_15_L_17.0.rf"
```

This script reads the A-component volume fraction from the output `log` and
selects the minority component for topology analysis.


### Output

All outputs are saved in ../results  folder. 'log' produced using PSCF++ file contains the final free energy value.
Log file is also updated with identified structural information.

## Optional: generate a DPD trajectory

The end-to-end wrapper above expects an existing GSD trajectory. To generate
one with `scripts/AB_diblock.py`, install a compatible HOOMD-blue 4 environment
and ensure the required GPU is available. That simulation runs a long
trajectory and is not required when using an existing `.gsd` file.



