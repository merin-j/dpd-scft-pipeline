

#### Pipeline to convert the  vmd to rf and produce initial rf files



import os 
import argparse


from dpd_scft import VolmapToRFConvert as volmap_to_rf_convert
from dpd_scft import RadiusOfGyration as radius_of_gyration
from dpd_scft import GenerateVolmap  as generate_volmap
from dpd_scft import WriteParamTest as write_param 

from dpd_scft import PlotRFFiles as plot_individual




def main(args):

    gsd_file_path = args.gsd_file_path  # Replace with your GSD file path

    NA = args.N_A
    NB = args.N_B

    L =  args.L 

    chi_AB =args.chi_AB
    resolution= args.resolution
    convergence =args.convergence
    Iterator =args.Iterator
    symmetry = args.symmetry
    crystal = args.crystal
    space_group = args.space_group

    


    maxItr = 2000

    output_vol_A_filename = 'vol_A_'+str(NA)+'_'+str(NB)+'_L_'+str(L)+'.dx'

    output_vol_B_filename =  'vol_B_'+str(NA)+'_'+str(NB)+'_L_'+str(L)+'.dx'

    rf_filename = 'AB_'+str(NA)+'_'+str(NB)+'_L_'+str((L))+'.rf'
    rf_filename_sym = 'AB_'+str(NA)+'_'+str(NB)+'_L_'+str((L))+'_sym'+'.rf'


    param_filename_AB = 'param_AB'+str(NA)+'_'+str(NB)+'_L_'+str((L))
    #param_filename_BA = 'param_BA'+str(NA)+'_'+str(NB)+'_L_'+str(int(L))
    param_filename_0_iter = 'param_0_iter_'+str(NA)+'_'+str(NB)+'_L_'+str((L))
    param_filname_symmetry = 'param_sym_'+str(NA)+'_'+str(NB)+'_L_'+str((L))

    path_A = os.path.join(args.output_dir,output_vol_A_filename )
    path_B = os.path.join(args.output_dir,output_vol_B_filename )
    generate_volmap.generate_volmap(
        gsd_file_path,
        L,
        output_vol_filename =path_A,
            resolution=resolution, 
            selection="name A"
            )

    generate_volmap.generate_volmap(
        gsd_file_path,
        L,
        output_vol_filename = path_B,
            resolution=resolution, 
            selection="name B"
            )

    N_total =NA+NB

    A_vol_occupancy,grid_countsA,deltaA,originA= volmap_to_rf_convert.read_volume_occupancy(path_A)
    B_vol_occupancy,grid_countsB,deltaB,originB= volmap_to_rf_convert.read_volume_occupancy(path_B)

    #gsd_file_path = "SCFT_ABC/A_5_B_10_Adiff_45.0_lx_15.0_ly_15.0_lz_15.0FinalTrajectory.gsd"
    # Calculate the radius of gyration
    
    end_to_end_values= radius_of_gyration.calculate_end_to_end_distance(gsd_file_path,[N_total],polymer_type='diblock')
    
    print(end_to_end_values)
    #end_to_end_values =3.5

    volmap_diblock = [A_vol_occupancy, B_vol_occupancy]
    cell_param = [L/end_to_end_values,L/end_to_end_values,L/end_to_end_values]
    print("Cell parameters:", cell_param)


    path_rf_file = os.path.join(args.output_dir,rf_filename)
    path_rf_file_sym = os.path.join(args.output_dir,rf_filename_sym)

    volmap_to_rf_convert.write_rf_file(path_rf_file,volmap_diblock,grid_countsA,cell_param,crystal='orthorhombic',symmetry=False,space_group='P_1')
    if symmetry:
        volmap_to_rf_convert.write_rf_file(path_rf_file_sym,volmap_diblock,grid_countsA,cell_param,crystal=crystal,symmetry=True,space_group=space_group)
   
    idx = [0,1]

    phi_A = NA/(NA+NB) + args.phi_correction
    phi_B = 1 - phi_A
    phisAB = [phi_A,phi_B]
    phisBA = [phi_B,phi_A]


    path_paramAB = os.path.join(args.output_dir,param_filename_AB)
   # path_paramBA = os.path.join(args.output_dir,param_filename_BA)
    path_param0 = os.path.join(args.output_dir,param_filename_0_iter)
    path_param_symmetry = os.path.join(args.output_dir,param_filname_symmetry)  
    
    if symmetry:
        if crystal.lower() == 'cubic':
            cell_param = L/end_to_end_values
            write_param.write_system_file(path_param_symmetry,grid_countsA,idx,phisAB,chi_AB,[1,1],'linear',2,crystal,space_group,cell_param ,convergence,maxItr,Iterator)
        elif crystal.lower() == 'hexagonal':
            cell_param = [L/end_to_end_values,L/end_to_end_values]
            write_param.write_system_file(path_param_symmetry,grid_countsA,idx,phisAB,chi_AB,[1,1],'linear',2,crystal,space_group,cell_param ,convergence,maxItr,Iterator)
    
    write_param.write_system_file(path_paramAB,grid_countsA,idx,phisAB,chi_AB,[1,1],'linear',2,'orthorhombic','P_1',cell_param ,convergence,maxItr,Iterator)
    #write_param.write_system_file(path_paramBA,grid_countsA,idx,phisBA,chi_AB,[1,1],'linear',2,'orthorhombic','P_1',cell_param ,convergence,maxItr,Iterator)
    write_param.write_system_file(path_param0,grid_countsA,idx,phisAB,chi_AB,[1,1],'linear',2,'orthorhombic','P_1',cell_param ,1e1,1,Iterator)
        
    
    
    # plot the individual profiles
    # plot_individual.plot_composite_profile(path_rf_file, x_repeat=1,y_repeat=1,z_repeat=1,
     #                                       savefile= True,savename='AB_'+str(NA)+'_'+str(NB),saveformat='png',save_folder_name=args.output_dir)
    # fig[0].show()
    # fig[1].show()
   
if __name__=="__main__":
     
    parser =argparse.ArgumentParser(description= 'DPD to SCFT conversion for diblocks')
    parser.add_argument('--gsd_file_path', type=str, required=True, help='Gsd filename')
    parser.add_argument('--output_dir', default=os.getcwd(), help="Output directory.")
    parser.add_argument('--N_A', type=int, required=True, help='Number of A molecules in DPD simulation')
    parser.add_argument('--N_B', type=int, required=True, help='Number of B molecules in DPD simulation')
    parser.add_argument('--L', type=float, required=True, help='Box length of a cubic simulation box')
    parser.add_argument('--chi_AB', type=float, required=True, help='Value of Nchi_AB')
    parser.add_argument('--resolution', type=float, default =0.5, help='Grid resolution')
    parser.add_argument('--symmetry', type=bool, default =False, help='If the system has symmetry')
    parser.add_argument('--crystal', type=str, default ="orthorhombic", help='Crystal symmetry if applicable')
    parser.add_argument('--space_group', type=str, default ="P_1", help='Space group if applicable')    
    parser.add_argument('--convergence', type=float, default =1.0e-5, help='Pscf convergence')
    parser.add_argument('--Iterator', type=str, default ="Iterator", help='iterating method from pscf')
    parser.add_argument('--phi_correction', type=float, default =0.0, help='Correction to volume fraction if needed')


    args=parser.parse_args()
    main(args)


