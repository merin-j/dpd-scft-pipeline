
'''this script calculates the radius of gyration for a given gsd simulated file '''
import numpy as np
import gsd.hoomd


def radius_of_gyration(list_of_positions_one_chain):
    # Radius of gyration of A branch
    rg_list=[]            
    for bead_positions in list_of_positions_one_chain:
        center_of_mass = np.mean(bead_positions, axis=0) 
    # Compute squared distances from center of mass
        squared_distances = np.sum((bead_positions - center_of_mass) ** 2, axis=1)
    
    # # Calculate radius of gyration
        rg = np.sqrt(np.mean(squared_distances))
        
        rg_list.append(rg)
    
    mean_rg_single_frame = np.mean(rg_list)
    
    return mean_rg_single_frame


def unwrap_branched_chain(chain, box, branch_idx, arm_index_lists):
    """
    chain: positions for one molecule, ordered [branch, A-beads, B-beads, C-beads]
    branch_idx: index of the branch point bead (0)
    arm_index_lists: list of lists of consecutive indices for each arm, in bonded order
    """
    L = np.array(box[:3])
    unwrapped = chain.copy()
    for arm in arm_index_lists:
        prev = branch_idx
        for idx in arm:
            d = unwrapped[idx] - unwrapped[prev]
            d -= L * np.round(d / L)          # minimum image relative to true bonded neighbor
            unwrapped[idx] = unwrapped[prev] + d
            prev = idx
    return unwrapped

def unwrap_chain(positions, box):
    """
    Unwrap a single chain using the minimum image convention.
    Each bead is placed relative to the previous one to remove
    spurious box-crossing jumps.

    Parameters
    ----------
    positions : np.ndarray, shape (N, 3)
    box       : array-like [Lx, Ly, Lz, xy, xz, yz]

    Returns
    -------
    np.ndarray, shape (N, 3) — unwrapped positions
    """
    L = np.array(box[:3])  # orthorhombic; extend for triclinic if needed
    unwrapped = positions.copy()
    for i in range(1, len(unwrapped)):
        delta = unwrapped[i] - unwrapped[i - 1]
        delta -= L * np.round(delta / L)   # minimum image
        unwrapped[i] = unwrapped[i - 1] + delta
    return unwrapped
    

def calculate_radius_of_gyration(gsd_file,N_beads,polymer_type='diblock'):
    """
    Calculate the radius of gyration over all frames in a GSD file.
    
    Parameters:
        gsd_file (str): Path to the GSD file.
        
    Returns:
         Average  radius of gyration for a given molecule.
    """
    if (polymer_type == 'diblock') :

        beads_per_molecule = int(N_beads[-1])

        rg_each_frame = []

        with gsd.hoomd.open(name=gsd_file, mode='r') as traj:
            for frame in traj:
                positions = frame.particles.position          # (N_total, 3)
                box = frame.configuration.box                 # [Lx, Ly, Lz, ...]

                n_total = len(positions)
                if n_total % beads_per_molecule != 0:
                    raise ValueError(
                        f"Total beads ({n_total}) is not divisible by "
                        f"beads_per_molecule ({beads_per_molecule})."
                    )

                # --- PBC unwrap each chain ---
                chains = [
                    positions[i : i + beads_per_molecule]
                    for i in range(0, n_total, beads_per_molecule)
                ]
                unwrapped_chains = [unwrap_chain(chain, box) for chain in chains]

                rg_each_frame.append(radius_of_gyration(unwrapped_chains))

        return np.mean(rg_each_frame)

        
    elif (polymer_type == '3block'):

        NA = N_beads[0]
        NB = N_beads[1]
        NC = N_beads[2]
        
        total_beads_in_molecule = np.sum(N_beads)+1

        rg_each_frame = []

        with gsd.hoomd.open(name=gsd_file, mode='r') as traj:
            #rg_list = []
            
            for frame in traj:
                positions = frame.particles.position  # Get particle positions (Nx3 array)
                # center_of_mass = np.mean(positions, axis=0)  # Calculate center of mass
                box = frame.configuration.box  # Get box dimensions

                n_total = len(positions)
                if n_total % total_beads_in_molecule != 0:
                    raise ValueError(
                        f"Total beads ({n_total}) is not divisible by "
                        f"total_beads_in_molecule ({total_beads_in_molecule})."
                    )


                # --- PBC unwrap each chain ---
                chains = [
                    positions[i : i + total_beads_in_molecule]
                    for i in range(0, n_total, total_beads_in_molecule)
                ]
                unwrapped_chains = [unwrap_chain(chain, box) for chain in chains]


                rg_each_frame.append(radius_of_gyration(unwrapped_chains))

        return np.mean(rg_each_frame)

            #return rgA,rgB,rgC 
            #return rg_each_frame_list_A,rg_each_frame_list_B,rg_each_frame_list_C
            # return mean_rg_single_frame_A,mean_rg_single_frame_B,mean_rg_single_frame_C


def end_to_end_distance(list_of_positions_one_chain):
    # End-to-end distance of A branch
    end_to_end_list=[]            
    for bead_positions in list_of_positions_one_chain:
        end_to_end_distance = np.linalg.norm(bead_positions[-1] - bead_positions[0])
        end_to_end_list.append(end_to_end_distance)
    
    mean_end_to_end_single_frame = np.mean(end_to_end_list)
    
    return mean_end_to_end_single_frame


def star_end_to_end_distances(list_of_positions_one_chain, NA, NB, NC):
    """
    Computes all physically meaningful end-to-end distances for a 3-arm
    (miktoarm) star, per frame, averaged over chains.

    Bead layout per molecule assumed: [branch, A_1..A_NA, B_1..B_NB, C_1..C_NC]
    """
    idx_branch = 0
    idx_A_end  = NA
    idx_B_end  = NA + NB
    idx_C_end  = NA + NB + NC   # == -1, last index

    results = {'branch_A': [], 'branch_B': [], 'branch_C': [],
               'A_B': [], 'A_C': [], 'B_C': []}

    for bp in list_of_positions_one_chain:
        results['branch_A'].append(np.linalg.norm(bp[idx_A_end] - bp[idx_branch]))
        results['branch_B'].append(np.linalg.norm(bp[idx_B_end] - bp[idx_branch]))
        results['branch_C'].append(np.linalg.norm(bp[idx_C_end] - bp[idx_branch]))
        results['A_B'].append(np.linalg.norm(bp[idx_A_end] - bp[idx_B_end]))
        results['A_C'].append(np.linalg.norm(bp[idx_A_end] - bp[idx_C_end]))
        results['B_C'].append(np.linalg.norm(bp[idx_B_end] - bp[idx_C_end]))

    return {k: np.mean(v) for k, v in results.items()}

def calculate_end_to_end_distance(gsd_file,N_beads,polymer_type='diblock'):
    """
    Calculate the end-to-end distance over all frames in a GSD file.
    
    Parameters:
        gsd_file (str): Path to the GSD file.
    """
    if (polymer_type == 'diblock') :

        beads_per_molecule = int(N_beads[-1])

        end_to_end_each_frame = []

        with gsd.hoomd.open(name=gsd_file, mode='r') as traj:
            for frame in traj:
                positions = frame.particles.position          # (N_total, 3)
                box = frame.configuration.box                 # [Lx, Ly, Lz, ...]

                n_total = len(positions)
                if n_total % beads_per_molecule != 0:
                    raise ValueError(
                        f"Total beads ({n_total}) is not divisible by "
                        f"beads_per_molecule ({beads_per_molecule})."
                    )

                # --- PBC unwrap each chain ---
                chains = [
                    positions[i : i + beads_per_molecule]
                    for i in range(0, n_total, beads_per_molecule)
                ]
                unwrapped_chains = [unwrap_chain(chain, box) for chain in chains]

                end_to_end_each_frame.append(end_to_end_distance(unwrapped_chains))

        return np.mean(end_to_end_each_frame)

    elif (polymer_type == '3block'):
    
            NA = N_beads[0]
            NB = N_beads[1]
            NC = N_beads[2]
            
            total_beads_in_molecule = np.sum(N_beads)+1
    
            end_to_end_each_frame = []
    
            with gsd.hoomd.open(name=gsd_file, mode='r') as traj:
                #rg_list = []
                
                for frame in traj:
                    positions = frame.particles.position  # Get particle positions (Nx3 array)
                    # center_of_mass = np.mean(positions, axis=0)  # Calculate center of mass
                    box = frame.configuration.box  # Get box dimensions
    
                    n_total = len(positions)
                    if n_total % total_beads_in_molecule != 0:
                        raise ValueError(
                            f"Total beads ({n_total}) is not divisible by "
                            f"total_beads_in_molecule ({total_beads_in_molecule})."
                        )
    
    
                    # --- PBC unwrap each chain ---
                    chains = [
                        positions[i : i + total_beads_in_molecule]
                        for i in range(0, n_total, total_beads_in_molecule)
                    ]
                    unwrapped_chains = [unwrap_branched_chain(chain, box, 
                                                              branch_idx=0,
                                                               arm_index_lists=[list(range(1, NA+1)), 
                                                                                list(range(NA+1, NA+NB+1)), list(range(NA+NB+1, total_beads_in_molecule))]) for chain in chains]

                    result = star_end_to_end_distances(unwrapped_chains, NA, NB, NC)

                    longest_end_to_end = max(result['A_B'], result['A_C'], result['B_C'])
                    end_to_end_each_frame.append(longest_end_to_end)
                    #print(f"Frame {frame.configuration.step}: {end_to_end_each_frame[-1]}")
                    #print(f"Frame {frame.configuration.step} {longest_end_to_end}")
            return np.mean(end_to_end_each_frame)
    
