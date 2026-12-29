

''' Function to read a dx file from volume map and get the details of box'''

from scipy.ndimage import gaussian_filter
import os 



def read_volume_occupancy(filename,wd=None,folder_name=None):

    if not wd: wd =os.getcwd()
    if not folder_name: folder_name = ''

    filename= os.path.join(
            folder_name, filename
            )
    #read the rgrid file  with format .rf
    with open(filename,'r') as file:
              lines= file.readlines()
   # line=0 #line counter
    delta=[] #grid spacing
    occupancy=[] #starting occupancy from origin

    #data_values = []
    #is_data_section = False

    for i,line in enumerate(lines):
                
                # Parse grid counts
                if line.startswith("object 1 class gridpositions counts"):
                    grid_counts = tuple(map(int, line.split()[-3:]))
                # Parse origin
                elif line.startswith("origin"):
                    origin = tuple(map(float, line.split()[1:]))
                # Parse deltas (grid spacing)
                elif line.startswith("delta"):
                    delta.append(tuple(map(float, line.split()[1:])))
                
                # Identify the start of the data section
                elif line.startswith("object 3 class array"):
                    #is_data_section = True
                    data_starts_here= i+1
    for i in range(data_starts_here,len(lines)):
        parts = lines[i].strip().split()

        # Skip lines that do not contain numeric data
        try:
            # Convert parts to floats and add them to the occupancy list
            row_values = list(map(float, parts))
            occupancy.extend(row_values)  # Add the values to the list
        except ValueError:
            # Stop if a non-numeric line is encountered (end of data section)
            break

    return occupancy,grid_counts,delta,origin
                

'''' Make rf file for a given volume map'''

def write_rf_file(filename,volmaps,grid_counts,cell_param,crystal,symmetry,space_group='P_1'):
    
    list_of_volmap = []
    print("Number of components:"+str(len(volmaps)))



    for i in range(len(volmaps)):
           
           list_of_volmap.append(gaussian_filter(volmaps[i],sigma=1,mode= "wrap"))
    
    # for element in list_of_volmap[0]:
    #     print(element)
    # A_vol_occupancy=gaussian_filter(A_vol_occupancy,sigma=1,mode= "wrap")
    # B_vol_occupancy=gaussian_filter(B_vol_occupancy,sigma=1,mode= "wrap")

    
    #density = np.hstack(list_of_volmap)
    scale_cell_param =1
    header = ('format   1   0\ndim\n        '+str(len(grid_counts))+'\ncrystal_system\n'
                    '              orthorhombic\nN_cell_param\n              3\n'
                    'cell_param    \n      '+str(scale_cell_param*cell_param[0])+'\t''\t'+str(scale_cell_param*cell_param[1])+'\t''\t'+str(scale_cell_param*cell_param[2])+' \n'
                    'group_name\n          P_1\nN_monomer\n \t'+str(len(list_of_volmap))+'\n'
                    'ngrid\n                   '+str(grid_counts[0])+'\t'+str(grid_counts[1])+'\t'+str(grid_counts[2])+'\n')
            # Write header and the tensor data to the file

    if symmetry:
        if crystal.lower() == 'cubic':
            
            header = ('format   1   0\ndim\n        '+str(len(grid_counts))+'\ncrystal_system\n'
              '              '+str(crystal)+'\nN_cell_param\n              1\n'
              'cell_param    \n      '+str(scale_cell_param*cell_param[0])+' \n'
              'group_name\n          '+str(space_group)+'\nN_monomer\n \t'+str(len(list_of_volmap))+'\n'
              'ngrid\n                   '+str(grid_counts[0])+'\t'+str(grid_counts[1])+'\t'+str(grid_counts[2])+'\n')
        elif crystal.lower() == 'hexagonal':
              # assuming cell_param has two elements for hexagonal
            header = ('format   1   0\ndim\n        '+str(len(grid_counts))+'\ncrystal_system\n'
              '              '+str(crystal)+'\nN_cell_param\n              2\n'
              'cell_param    \n      '+str(scale_cell_param*cell_param[0])+'\t''\t'+str(scale_cell_param*cell_param[1])+' \n'
              'group_name\n          '+str(space_group)+'\nN_monomer\n \t'+str(len(list_of_volmap))+'\n'
              'ngrid\n                   '+str(grid_counts[0])+'\t'+str(grid_counts[1])+'\t'+str(grid_counts[2])+'\n')


    
        
    
    if len(list_of_volmap)==2: # rf file for a diblock
        with open(filename, 'w') as output_file:
            #output_file.write('format   1   0 \n')         
            
            output_file.write(header) 
            for occupancyA,occupancyB in zip(list_of_volmap[0],list_of_volmap[1]):
                output_file.write((str("%0.6f" % occupancyA)+'\t''\t'+str("%0.6f" % occupancyB)+'\n'))
    elif len(list_of_volmap)==3:
        with open(filename, 'w') as output_file:
            output_file.write(header)
            for occupancyA,occupancyB,occupancyC in zip(list_of_volmap[0],list_of_volmap[1],list_of_volmap[2]):
                output_file.write((str("%0.6f" % occupancyA)+'\t''\t'+str("%0.6f" % occupancyB)+'\t''\t'+str("%0.6f" % occupancyC)+'\n'))
    else:
        print(" Block copolymer with more than 3 type: not included in the script yet ")
                


