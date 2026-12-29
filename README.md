# DPD-SCFT pipeline

A Python workflow for converting a dissipative particle dynamics (DPD) GSD
trajectory into a real-field (RF) representation, running PSCF, identifying
the resulting mesophase, and generating PNG or HTML plots.

The pipeline includes an example DPD trajectory and an optional HOOMD-blue
script for producing additional trajectories.

## Pipeline

The end-to-end workflow:

1. Reads a DPD trajectory in GSD format.
2. Generates a volume map with VMD.
3. Converts the volume map into an RF file.
4. Creates PSCF parameter and command files.
5. Runs PSCF in 3D.
6. Identifies the structure from scattering/reflection information.
7. Generates static and interactive plots.

## Requirements

- Python 3 and `pip`
- VMD available as `vmd`, with GSD trajectory support
- PSCF++ with `pscf_pc -d 3` available on `PATH`
- A working Python environment for the packages listed below

Some PSCF++ installations provide `pscf_rpc` instead of `pscf_pc`. In that
case, update the executable name in
[`scripts/diblock_dpd_scf_end_to_end.sh`](scripts/diblock_dpd_scf_end_to_end.sh).

The Python dependencies are not currently declared in `pyproject.toml`, so
install the runtime packages explicitly:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install \
  numpy scipy gsd matplotlib pyvista homcloud logistro \
  trame trame-vtk trame-vuetify vtk nest-asyncio2
python -m pip install -e .
```

Verify the external executables:

```bash
command -v vmd
command -v pscf_pc
```

VMD must be able to open the supplied GSD trajectory. The PSCF executable and
its runtime configuration must also match the installed PSCF++ version.

## Quick start

The following example uses the trajectory included in
`examples/dpd/A_5_B_15/`. Run the wrapper from `scripts/` because the wrapper
and its Python helpers use relative script names:

```bash
cd scripts
bash diblock_dpd_scf_end_to_end.sh \
  "../examples/dpd/A_5_B_15/A_5_B_15_Adiff_45.0_lx_17.0_ly_17.0_lz_17.0_randomseed_40176FinalTrajectory.gsd" \
  "../results" \
  5 15 17.0 45.0 20.0 40176 0.5 \
  1e-5 Iterator 0.0 False orthorhombic P_1
```

The arguments are positional and must be supplied in this order:

| Position | Argument | Description |
| --- | --- | --- |
| 1 | GSD trajectory | Input DPD trajectory |
| 2 | Output root | Parent directory for generated results |
| 3 | `N_A` | A-block length |
| 4 | `N_B` | B-block length |
| 5 | `L` | Cubic box length |
| 6 | `Adiff` | DPD A-B interaction parameter |
| 7 | `Nχ_AB` | SCFT interaction parameter |
| 8 | Random seed | Used in the output directory name |
| 9 | Resolution | VMD volume-map grid resolution |
| 10 | Convergence | PSCF tolerance; default `1e-5` |
| 11 | Iterator | PSCF iterator name; default `Iterator` |
| 12 | Phi correction | Volume-fraction correction; default `0.0` |
| 13 | Symmetry | `True` or `False`; default `False` |
| 14 | Crystal system | Default `orthorhombic` |
| 15 | Space group | Default `P_1` |

`20.0` in the example is a sample `Nχ_AB` value, not a value inferred from the
trajectory. Replace it with a parameter appropriate for the simulation.

The wrapper creates a run directory below the output root, for example:

```text
results/
└── A_5_B_15_Nchi_20.0/
    └── L_17.0/
        └── AB_5_15_L_17.0_Adiff_45.0_seed_40176/
```

Generated files include RF and PSCF parameter files, PSCF logs, scattering
and structure-identification results, and plots. The structure result and
prominent scattering information are appended to the PSCF `log`.

## Run structure identification separately

After an SCFT run, rerun structure identification from `scripts/`:

```bash
python3 structure_identification.py \
  --output_folder "../results/A_5_B_15_Nchi_20.0/L_17.0/AB_5_15_L_17.0_Adiff_45.0_seed_40176" \
  --rfile "c_AB_5_15_L_17.0.rf"
```

The script reads the A-component volume fraction from the run's `log` and
uses the selected RF file for topology/scattering analysis.

## Generate an additional DPD trajectory

The workflow expects an existing GSD trajectory. To create one with
[`scripts/AB_diblock.py`](scripts/AB_diblock.py), install a compatible
HOOMD-blue 4 environment and ensure that the required GPU or CPU resources are
available. DPD production runs can be long and are not required when using the
included example trajectory.

## Project layout

```text
examples/                Example GSD trajectories
main_paper_figures/      Reference data and figures
scripts/                 End-to-end and standalone workflow scripts
src/dpd_scft/            Pipeline modules
```

## Notes

- PSCF command-line options can differ between versions; confirm the selected
  executable and options for your PSCF++ installation.
- The workflow can take substantial disk space and runtime, especially for
  large trajectories and fine volume-map grids.
- Check the generated PSCF `log` for convergence and simulation errors before
  relying on downstream structure-identification results.
