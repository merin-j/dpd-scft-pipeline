import os 
import argparse
import numpy as np
from dpd_scft import ReadRF as read_rf
from dpd_scft import ScatteringFromRF as scatter_rf
from dpd_scft import DetectTopology as DetectTopology
from dpd_scft import LogOutputs as log_outputs


def extract_q_ratios(rgridfile, threshold=1e-4):
    if rgridfile is None or not os.path.exists(rgridfile):
        print(f"Error: The file '{rgridfile}' does not exist.")
        return None, None
    else:

        hkl_list, q_values = scatter_rf.return_prominent_hkl(rgridfile,threshold)

        hkl_list = np.array(hkl_list)
        q_values = np.array(q_values)
        # Compute magnitudes (sqrt of h² + k² + l²)
        
        magnitudes = [np.sqrt(h**2 + k**2 + l**2) for h, k, l in hkl_list]
        
        # # Reference value is the first magnitude
       # ref = min(magnitudes)
        
        # # Compute q-ratios relative to the first
        # mag_ratio = [mag / ref for mag in magnitudes]
        mag_ratio = [mag  for mag in magnitudes]
       # reflections_present = mag_ratio.copy()

    # Assuming the first q-value corresponds to the first HKL set

        # print(f"Reference magnitude (q1): {q_values[0]:.4f}")
        # Compute q-ratios relative to the first
        
        q_ratios = [q_value / q_values[0] for q_value in q_values]
        
        return np.unique(q_ratios),hkl_list



def sort_q_ratios(q_ratios, tolerance):
    if q_ratios is None or len(q_ratios) == 0:
        print("Error: q_ratios is empty or None.")
        return np.array([])  # Return an empty array if q_ratios is invalid
    else:   

        q_range_rounded = np.unique([round(q, 2) for q in q_ratios])
        # print("Rounded q_ratios:", q_range_rounded)
        #   # Define a tolerance for grouping q-ratios

        q_ranges = []
        #tolerance = 0.01  # Define a tolerance for grouping q-ratios
        for q_value in q_range_rounded:
            q_range = (q_value - tolerance, q_value + tolerance)
            q_ranges.append(q_range)


        # print("q_ranges:",q_ranges)
        new_q_ratios = []
        
        q_classes = [[] for _ in range(len(q_ranges))]
        
        temp_q_ratios = q_ratios.copy()
        for i,range_bin in enumerate(q_ranges):
            
            for q_r in temp_q_ratios:
                if range_bin[0] <= q_r <= range_bin[1]:
                    q_classes[i].append(q_r)

                temp_q_ratios = [q for q in temp_q_ratios if q not in q_classes[i]]

                

        # print("q_classes:", q_classes)
        for q_class in q_classes:
            if len(q_class) > 0:
                new_q_ratios.append(np.mean(q_class))
        # print("New q_ratios:", new_q_ratios)
        #print("Sorted q-ratios:", np.unique(new_q_ratios))
        return np.unique(new_q_ratios)


def IdentifyTopology(outputfolder,rfile, phi_minority, monomer_type='A'):
    # table_name, _ = min(candidates, key=lambda x: x[1])
    # full_path = f"n_{repeating_units}/{stable_name[:-3]}/{stable_name[-2:]}/NchiAB_{nchi_bcc_AB[ia][ib]}/phi_a_{phi_bcc_AB[ia][ib]:.2f}/c_out.rf"
    # print(full_path)
    # q_ratios, reflections_present  = extract_q_ratios(scatter_rf.return_prominent_hkl(full_path,threshold=1e-4))
    rgridfile = os.path.join( outputfolder,rfile)
    if rgridfile is None or not os.path.exists(rgridfile):
        print(f"Error: The file '{rgridfile}' does not exist.")
        return None 
    else:
        stable_topology = DetectTopology.WhichTopology(
            rgridfile, phi_minority, monomer_type
        )
        return stable_topology



def edit_log_with_structure_info(output_folder,topology,stable_q_ratios,reflections_present):
    """
    Edit the log file to include structure information.

    Args:
        log_file_path (str): Path to the log file.
        structure_info (str): Structure information to be added.
    """
    
    

    log_file_path = os.path.join(output_folder, 'log')
        
        
        
    with open(log_file_path, 'a') as log_file:
        log_file.write(f"\nTopology \t {topology}\n")
        log_file.write(f"StableQRatios \t {stable_q_ratios}\n")
        log_file.write(f"Reflections \t {reflections_present}\n")



def main():

    parser = argparse.ArgumentParser(
        description="Identify topology from an RF file, such as a generated c_*.rf file."
    )
    parser.add_argument(
        "--output_folder", required=True, help="Directory containing the RF file and log."
    )
    parser.add_argument(
        "--rfile", required=True, help="RF filename inside output_folder (for example c_AB_5_15_L_15.0.rf)."
    )
    
    
    
    args = parser.parse_args()

    # Example usage
    output_folder = args.output_folder
    rfile = args.rfile
   

    filepath = os.path.join(output_folder, 'log')
    log_out = log_outputs.return_log_outputs(filepath)
    phi_minority = log_out['phi_a']

    monomer_type = 'A' if phi_minority < 0.5 else 'B'


    stable_topology = IdentifyTopology(output_folder, rfile, phi_minority, monomer_type)
    q_ratios, reflections_present = extract_q_ratios(os.path.join(output_folder, rfile), threshold=1e-4)
    stable_q_ratios = sort_q_ratios(q_ratios, tolerance=0.01)
    edit_log_with_structure_info(output_folder, topology=stable_topology, stable_q_ratios=stable_q_ratios, reflections_present=reflections_present)

if __name__ == "__main__":
    main()