#!/usr/bin/env python3
import argparse
from pathlib import Path
import pyvista as pv
from dpd_scft import PlotRFFiles as plot_individual
from dpd_scft import LogOutputs as log_outputs
from dpd_scft import LogOutputs as thermo_outputs    


def main():
    parser = argparse.ArgumentParser(
        description="Generate individual and composite PyVista plots from .rf files."
    )
    parser.add_argument(
        "-o", "--output_dir", required=True,
        help="Directory containing the .rf file and where results will be saved."
    )
    parser.add_argument(
        "-b", "--base_name", required=True,
        help="Base name of the .rf file (without extension)."
    )
    parser.add_argument(
        "-nx", "--x_repeat", type=int, default=1,
        help="Number of times to repeat the x-axis (default: 1)."
    )
    parser.add_argument(
        "-ny", "--y_repeat", type=int, default=1,
        help="Number of times to repeat the y-axis (default: 1)."
    )
    parser.add_argument(
        "-nz", "--z_repeat", type=int, default=1,
        help="Number of times to repeat the z-axis (default: 1)."
    )
    parser.add_argument(
        "-l", "--log_file", required=False,
        help="Log file name or thermofile."
    )
    parser.add_argument(
        "-t", "--thermo_file", required=False,
        help="Thermofile."
    )
    parser.add_argument(
        "--title",action="store_true",default=False, 
        help="Title for the plot."
    )

    parser.add_argument(
        "-f", "--saveformat", default="png",
        choices=["png", "jpg", "html"],
        help="Output format (default: png)."
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    rf_file = output_dir / f"{args.base_name}.rf"

    free_energy = None
    phi_a = None
    nchi = None
    title = args.title
    axis_labels = False  # Default axis labels

    if not rf_file.exists():
        raise FileNotFoundError(f"RF file not found: {rf_file}")
    
    log_path = None
    thermo_path = None
    if args.log_file is not None:
        if "log" in args.log_file:
            log_path = Path(args.log_file)
        elif "thermo" in args.log_file:
            thermo_path = Path(args.log_file)

# Handle absolute or relative path
    if title:

        if  log_path is not None and log_path.is_file():
            #log_path = output_dir / log_path

            log_data = log_outputs.return_log_outputs(log_path)
            free_energy = log_data["free_energy"]
            phi_a = log_data["phi_a"]
            nchi = log_data["NchiAB"]
            title = f'$F_H(KT)= {free_energy:.4f}$'
        
        elif thermo_path is not None and thermo_path.is_file():
            #thermo_path = output_dir / thermo_path
            thermo_data = thermo_outputs.return_thermo_outputs(thermo_path)
            free_energy = thermo_data["free_energy"]
            title = f'$F_H(KT)= {free_energy:.4f}$' 
    else:
        title = ''

    


    # Individual plots
    plot_individual.plot_individual_profile(
        str(rf_file),
        x_repeat=args.x_repeat, y_repeat=args.y_repeat, z_repeat=args.z_repeat,
        title=title,
        axis_labels=axis_labels,
        savefile=True,
        savename=f"{args.base_name}_ind",
        saveformat=args.saveformat,
        save_folder_name=str(output_dir),
    )

    # Composite plot
    plot_individual.plot_composite_profile(
        str(rf_file),
        x_repeat=args.x_repeat, y_repeat=args.y_repeat, z_repeat=args.z_repeat,
        title=title,
        savefile=True,
        savename=f"{args.base_name}_comp",
        saveformat=args.saveformat,
        save_folder_name=str(output_dir),
    )

    print(f"[INFO] All plots saved in {output_dir}")


if __name__ == "__main__":
    main()
