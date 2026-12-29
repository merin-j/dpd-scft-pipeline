import os 
import numpy as np

# create the basis vectors for a given rf file and symmetry
def get_basis(cell_d, angles):
    if len(cell_d) == 3 and len(angles) == 3:  # 3D case
        # Extract cell parameters and angles
        a, b, c = cell_d[0],cell_d[1],cell_d[2]
        alpha, beta, gamma = angles[0],angles[1],angles[2]

        # Compute lattice basis vectors
        basis = np.zeros((3, 3))
        basis[0][0] = a
        basis[1][0] = b * np.cos(gamma)
        basis[1][1] = b * np.sin(gamma)
        basis[2][0] = c * np.cos(beta)
        basis[2][1] = c * (np.cos(alpha) - np.cos(beta) * np.cos(gamma)) / np.sin(gamma)
        basis[2][2] = c * np.sqrt(1 - np.cos(beta)**2 -
                                  ((np.cos(alpha) - np.cos(beta) * np.cos(gamma)) / np.sin(gamma))**2)
        basis = np.round(basis, 10)
       # print("Basis:",basis, np.shape(basis))
        # Compute reciprocal lattice basis vectors
        V = abs(np.dot(basis[0, :], np.cross(basis[1, :], basis[2, :])))
        kbasis = np.zeros((3, 3))
        kbasis[0, :] = np.cross(basis[1, :], basis[2, :]) / V
        kbasis[1, :] = np.cross(basis[2, :], basis[0, :]) / V
        kbasis[2, :] = np.cross(basis[0, :], basis[1, :]) / V
        kbasis = np.round(kbasis, 10)
        #print("KBasis:",kbasis)
    elif len(cell_d) == 2 and np.isscalar(angles):  # 2D case
        # Extract cell parameters and angle
        a, b = cell_d
        gamma = angles

        # Compute lattice basis vectors
        basis = np.zeros((2, 2))
        basis[0][ 0] = a
        basis[1][0] = b * np.cos(gamma)
        basis[1][1] = b * np.sin(gamma)

        # Compute reciprocal lattice basis vectors
        A = basis[0][0] * basis[1][1]
        kbasis = np.zeros((2, 2))
        kbasis[0, :] = (np.array([[0, 1], [-1, 0]]) @ basis[1, :].T / A).T
        kbasis[1, :] = -1 * (np.array([[0, 1], [-1, 0]]) @ basis[0, :].T / A).T
        kbasis = np.round(kbasis, 10)

    else:
        msg = ("cell_d and angles must correspond to a 2D or 3D unit cell.\n"
               "For 3D, both arrays must have length 3.\n"
               "For 2D, cell_d must have length 2, and angles must be scalar.")
        raise ValueError(msg)

    return basis, kbasis

'''Generate  x y z position in real space from rf file'''

def gen_xyz_crystal(lattype,param,grid):
    if lattype == 'hexagonal':
        angle=[np.pi/2,np.pi/2,(2*np.pi)/3]
        if len(param)==3:
            cell_d=[param[0],param[0],param[1]]
        else:
            cell_d=[param[0],param[0],param[0]]
    elif lattype == 'cubic':
        angle=[np.pi/2,np.pi/2,np.pi/2]
        cell_d=[param[0],param[0],param[0]]
    elif lattype == 'tetragonal':
        angle = [np.pi/2, np.pi/2, np.pi/2]
        cell_d = [param[0], param[0], param[1]]
    elif lattype == 'orthorhombic':
        angle = [np.pi/2, np.pi/2, np.pi/2]
        cell_d = [param[0], param[1], param[2]]
    elif lattype == 'triclinic':
        phi, theta, gamma = param[3], param[4], param[5]
        beta = np.arccos(np.sin(theta) * np.cos(phi))
        alpha = np.arccos(np.sin(theta) * np.sin(phi) - (np.cos(beta) * np.cos(gamma) / np.sin(gamma)))
        angle = [alpha, beta, gamma]
        cell_d = [param[0], param[1], param[2]]
    elif lattype == 'monoclinic':
        angle = [np.pi/2, param[3], np.pi/2]
        cell_d = [param[0], param[1], param[2]]
    elif lattype in ['trigonal', 'rhombohedral']:
        angle = [param[1], param[1], param[1]]
        cell_d = [param[0], param[0], param[0]]
    elif lattype == 'square':
        angle = [np.pi/2, np.pi/2, np.pi/2]
        cell_d = [param[0], param[0], param[0]]
    elif lattype == 'rectangular':
        angle = [np.pi/2, np.pi/2, np.pi/2]
        cell_d = [param[0], param[1], param[0]]
    elif lattype == 'oblique':
        angle = [np.pi/2, np.pi/2, param[2]]
        cell_d = [param[0], param[1], param[0]]
    elif lattype == 'rhombic':
        angle = [np.pi/2, np.pi/2, param[1]]
        cell_d = [param[0], param[0], param[0]]
    elif lattype == 'lamellar':
        angle = [np.pi/2, np.pi/2, np.pi/2]
        cell_d = [param[0], param[0], param[0]]
    else:
        raise ValueError("Unknown crystal system")

    # Extend 1D and 2D grids to a 3D grid
    if len(grid) == 1:
        grid = [grid[0], grid[0], grid[0]]
    elif len(grid) == 2:
        grid = [grid[0], grid[1], grid[0]]
    #grid=[int(grid[0]),int(grid[1]),int(grid[2])]
    [basis,kbasis] =get_basis(cell_d,angle)
    #print(basis)
    grid=np.array(grid)
    x = np.zeros(grid + 1)  # x coords on grid
    y = np.zeros(grid + 1)  # y coords on grid
    z = np.zeros(grid + 1)  # z coords on grid

    nround =10
   # print(basis,basis[0],len(grid),grid)
    for iz in range(int(grid[2])+1):
        for iy in range(int(grid[1])+1):
            for ix in range(int(grid[0])+1):
                
                xtemp = (basis[0][0] * (ix / grid[0]) +
                         basis[1][0] * (iy / grid[1]) +
                         basis[2][0] * (iz / grid[2]))
                #print("xtemp:",xtemp)
                ytemp = (basis[1][1] * (iy / grid[1]) +
                         basis[2][1] * (iz / grid[2]))
                ztemp = basis[2][2] * (iz / grid[2])

                x[ix][iy][iz]=round(xtemp, nround)
                y[ix][iy][iz]=round(ytemp, nround)
                z[ix][iy][iz]=round(ztemp, nround)


    
    # return basis
    return x,y,z,basis
    
'''Assign the field for A and B from rf file'''
def rearrange_pts(A, grid, dim):
    n_mnr = A.shape[1]  # Number of columns in A
    grid = list(grid)  # Convert grid to a list for easy manipulation
    #print(grid)
    # Extend grid to 3D if it has fewer than 3 dimensions
    if len(grid) == 1:
        grid.extend([1, 1])
    elif len(grid) == 2:
        grid.append(1)
    elif len(grid) > 3:
        raise ValueError("grid vector cannot contain more than 3 values")
    #grid=[int(grid[0]),int(grid[1]),int(grid[2])]
    # Initialize R with dimensions [grid+1, n_mnr] and set counter
    R = np.zeros(tuple([g + 1 for g in grid] + [n_mnr]))
    np.shape(R)
    counter = 0

    # Loop through the grid dimensions and apply periodic boundary conditions
    for iz in range(grid[2] + 1):
        for iy in range(grid[1] + 1):
            for ix in range(grid[0] + 1):
                counter += 1
                for in_mnr in range(n_mnr):
                    if ix == grid[0]:  # Apply periodic BC for x-axis
                        R[grid[0], :, :, in_mnr] = R[0, :, :, in_mnr]
                        counter -= 1 / n_mnr
                    elif iy == grid[1]:  # Apply periodic BC for y-axis
                        R[:, grid[1], :, in_mnr] = R[:, 0, :, in_mnr]
                        counter -= 1 / n_mnr
                    elif iz == grid[2]:  # Apply periodic BC for z-axis
                        R[:, :, grid[2], in_mnr] = R[:, :, 0, in_mnr]
                        counter -= 1 / n_mnr
                    else:  # Assign values from A to R
                        R[ix, iy, iz, in_mnr] = A[round(counter) - 1, in_mnr]  # Adjust for Python's 0-based index

            # Reset counter based on the dimension
            if dim == 1:
                counter = 0
        if dim == 2:
            counter = 0

    return R

def read_rgrid(filename,wd=None,folder_name=None):

    if not wd: wd =os.getcwd()
    if not folder_name: folder_name = ''

    filename= os.path.join(
            folder_name, filename
            )
    #read the rgrid file  with format .rf
    with open(filename,'r') as file:
              lines= file.readlines()
   # line=0 #line counter
    
    ic = 0
    start_row = 100
    #dim, lattype, param, n_mnr, grid = None, None, None, None, None  # Variables to store values
    rgrid_values=[]
    # Reading the Preamble of the File
    while ic <= start_row:
        line = lines[ic].strip()  # Remove leading/trailing whitespace
        ic += 1
        
        # This section reads in the preamble
        if line.replace(" ", "") == 'dim':
            # Reads the grid dimensions
            dim = int(lines[ic].strip())
        elif line.replace(" ", "") == 'crystal_system':
            # Reads the system type
            lattype = lines[ic].strip().replace("'", "")
        elif line.replace(" ", "") == 'cell_param':
            # Reads the cell parameters
            param = list(map(float, lines[ic].strip().split()))
        elif line.replace(" ", "") == 'N_monomer':
            # Reads the number of monomers
            n_mnr = int(lines[ic].strip())
        elif line.replace(" ", "") == 'ngrid' or line.replace(" ", "") == 'mesh':
            # Reads the grid size
            grid = list(map(int, lines[ic].strip().split()))
            start_row = ic + 1  # the row where volume fractions start, rgrid values
   # print(dim,lattype,param,n_mnr,grid,start_row)

    if len(grid)==1:
        grid[1]=3
        grid[2]=3
    elif len(grid)==2:
        grid[2]=3

    #extracting the volume fractions

    for i in range(start_row,len(lines)):
        each_row=list(map(float,lines[i].strip().split()))
        rgrid_values.append(each_row)
    rgrid_values=np.array(rgrid_values)
   # return rgrid_values
    x,y,z,_ =gen_xyz_crystal(lattype,param,grid)

    R=rearrange_pts(rgrid_values,grid,dim)
    # return rgrid_values,dim,lattype,param,n_mnr,grid
    return R,x,y,z,dim,lattype,param


def swap_AB_densities_in_rf(filename,wd=None,folder_name=None):

    if not wd: wd =os.getcwd()
    if not folder_name: folder_name = ''

    filename= os.path.join(
            folder_name, filename
            )
    #read the rgrid file  with format .rf
    with open(filename,'r') as file:
              lines= file.readlines()
   # line=0 #line counter
    
    ic = 0
    start_row = 100
    #dim, lattype, param, n_mnr, grid = None, None, None, None, None  # Variables to store values
    rgrid_values=[]
    # Reading the Preamble of the File
    while ic <= start_row:
        line = lines[ic].strip()  # Remove leading/trailing whitespace
        ic += 1
        
        # This section reads in the preamble
        if line.replace(" ", "") == 'dim':
            # Reads the grid dimensions
            dim = int(lines[ic].strip())
        elif line.replace(" ", "") == 'crystal_system':
            # Reads the system type
            lattype = lines[ic].strip().replace("'", "")
        elif line.replace(" ", "") == 'cell_param':
            # Reads the cell parameters
            param = list(map(float, lines[ic].strip().split()))
        elif line.replace(" ", "") == 'N_monomer':
            # Reads the number of monomers
            n_mnr = int(lines[ic].strip())
        elif line.replace(" ", "") == 'ngrid' or line.replace(" ", "") == 'mesh':
            # Reads the grid size
            grid = list(map(int, lines[ic].strip().split()))
            start_row = ic + 1  # the row where volume fractions start, rgrid values
   # print(dim,lattype,param,n_mnr,grid,start_row)

    if len(grid)==1:
        grid[1]=3
        grid[2]=3
    elif len(grid)==2:
        grid[2]=3

    #extracting the volume fractions

    for i in range(start_row,len(lines)):
        each_row=list(map(float,lines[i].strip().split()))
        rgrid_values.append(each_row)
    rgrid_values=np.array(rgrid_values)
    return rgrid_values,dim,lattype,param,grid

def write_density_swapped_rf(read_filename,write_filename,A_to_B=False, A_to_C=False,B_to_C=False, wd=None,folder_name=None):

    rf_arrays,dim,lattype,param,grid = swap_AB_densities_in_rf(read_filename,wd,folder_name)

 
    if len(rf_arrays[0])==2:
        A_init_rf = rf_arrays[:,0]
        B_init_rf = rf_arrays[:,1]
    
        # Define header
        header = ('format   1   0\ndim\n        '+str(len(grid))+'\ncrystal_system\n'
                  '              orthorhombic\nN_cell_param\n              3\n'
                  'cell_param    \n      '+str(param[0])+'\t''\t'+str(param[1])+'\t''\t'+str(param[2])+' \n'
                  'group_name\n          P_1\nN_monomer\n \t'+str(len(rf_arrays[0]))+'\n'
                  'ngrid\n                   '+str(grid[0])+'\t'+str(grid[1])+'\t'+str(grid[2])+'\n')
        # Write header and the tensor data to the file
        
         # rf file for a diblock
        with open(write_filename, 'w') as output_file:
            #output_file.write('format   1   0 \n')         
            
            output_file.write(header) 
            for occupancyA,occupancyB in zip(A_init_rf ,B_init_rf):
                output_file.write((str("%0.8f" % occupancyB)+'\t''\t'+str("%0.8f" % occupancyA)+'\n'))
    elif len(rf_arrays[0])==3:

        A_init_rf = rf_arrays[:,0]
        B_init_rf = rf_arrays[:,1]
        C_init_rf = rf_arrays[:,2]
        # Define header
        header = ('format   1   0\ndim\n        '+str(len(grid))+'\ncrystal_system\n'
                  '              orthorhombic\nN_cell_param\n              3\n'
                  'cell_param    \n      '+str(param[0])+'\t''\t'+str(param[1])+'\t''\t'+str(param[2])+' \n'
                  'group_name\n          P_1\nN_monomer\n \t'+str(len(rf_arrays[0]))+'\n'
                  'ngrid\n                   '+str(grid[0])+'\t'+str(grid[1])+'\t'+str(grid[2])+'\n')
        # Write header and the tensor data to the file
        
         # rf file for a diblock
        
        if A_to_B :
            
            with open(write_filename, 'w') as output_file:
                output_file.write(header)
                for occupancyA,occupancyB,occupancyC in zip(A_init_rf,B_init_rf,C_init_rf):
                    output_file.write((str("%0.8f" % occupancyB)+'\t''\t'+str("%0.8f" % occupancyA)+'\t''\t'+str("%0.8f" % occupancyC)+'\n'))
        if A_to_C :
            
            with open(write_filename, 'w') as output_file:
                output_file.write(header)
                for occupancyA,occupancyB,occupancyC in zip(A_init_rf,B_init_rf,C_init_rf):
                    output_file.write((str("%0.8f" % occupancyC)+'\t''\t'+str("%0.8f" % occupancyB)+'\t''\t'+str("%0.8f" % occupancyA)+'\n'))

        if B_to_C :
            
            with open(write_filename, 'w') as output_file:
                output_file.write(header)
                for occupancyA,occupancyB,occupancyC in zip(A_init_rf,B_init_rf,C_init_rf):
                    output_file.write((str("%0.8f" % occupancyA)+'\t''\t'+str("%0.8f" % occupancyC)+'\t''\t'+str("%0.8f" % occupancyB)+'\n'))


    else:
        print(" Block copolymer with more than 3 type: not included in the script yet ")
                


    


    
    
