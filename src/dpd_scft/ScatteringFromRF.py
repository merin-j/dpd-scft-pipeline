
from dpd_scft import ReadRF as read_rf
import numpy as np
import matplotlib.pyplot as plt
from itertools import permutations
import os 




def nfft(realspace,X,Fgrid):
    X = np.array(X)
    Fgrid=np.array(Fgrid)
    num_points = len(realspace)
       
    x_dot_k =np.dot(X.T,Fgrid.T)
    exp_part=np.exp(-2j*np.pi*x_dot_k)
    
    Y=np.dot(realspace,exp_part)
    Y_scale= Y/num_points

    
    return  Y_scale



def plot_scattering(ax,filename,q_max_plot=None,threshold=1e-10,
                    wd=None,folder_name=None,units="",
                    no_labels=False,fontsize=8,linewidth=0.7):

    if not wd: wd =os.getcwd()
    if not folder_name: folder_name = ''

    filename= os.path.join(
            folder_name, filename
            )

    
    R,x,y,z,dim,lattype,param=read_rf.read_rgrid(filename)




    R=np.array(R)
    x=np.array(x)

    #theta_plot=False
    
    # no_labels=False
    # fontsize=14

    basis = np.array([
            [x[-1, 0, 0], y[-1, 0, 0], z[-1, 0, 0]],
            [x[0, -1, 0], y[0, -1, 0], z[0, -1, 0]],
            [x[0, 0, -1], y[0, 0, -1], z[0, 0, -1]],
        ])
    # print(basis)
    Volume = np.abs(np.dot(basis[0],np.cross(basis[1],basis[2])))
    # print(Volume)
    kbasis = np.zeros((3, 3))

    # Compute reciprocal lattice basis vectors
    kbasis[0, :] = np.round(np.cross(basis[1, :], basis[2, :]) / Volume, 10)
    kbasis[1, :] = np.round(np.cross(basis[2, :], basis[0, :]) / Volume, 10)
    kbasis[2, :] = np.round(np.cross(basis[0, :], basis[1, :]) / Volume, 10)

    # Initialize the array for hkls
    #hkls = np.zeros((6**3, 3), dtype=int)  # Creates a (216, 3) array filled with zeros
    #count = 0
    #np.shape(hkls)
    hkls=[]
    for h in range(-6,7):
        for k in range(-6,7):
            for l in range(-6,7):
                if h!=0 or k!=0 or l!=0:
                    hkls.append([h,k,l])
                # count +=1
    hkls=np.array(hkls)
    #print(hkls)
    fgrid = []
    q = np.zeros(hkls.shape[0])

    # Loop through each row in hkls
    for row in range(hkls.shape[0]):
        fgrid.append(hkls[row][0] * kbasis[0] + 
                        hkls[row][1] * kbasis[1] + 
                        hkls[row][2] * kbasis[2])
        
        # Calculate the norm of the fgrid point
        q[row] = (2 * np.pi) * np.linalg.norm(fgrid[row])
    #print(q)
    #print(fgrid)

    D = np.zeros_like(x)

    # Sum over the specified scatterers in options.scatterers
    # Done when there are more than one component need to be treated.
    s=1
    D += R[:, :, :, s]
    #print(D)
    xf = np.reshape(x[:-1, :-1, :-1], -1)
    yf = np.reshape(y[:-1, :-1, :-1], -1)
    zf = np.reshape(z[:-1, :-1, :-1], -1)
    rf = np.reshape(D[:-1, :-1, :-1], -1)


    Y=nfft(rf,[xf,yf,zf],fgrid)
    #Y_shifted = np.fft.fftshift(Y)

    #Calculate the intensity
    I = np.abs(Y)**2

    sort_indices = np.argsort(q)

    q, I, hkls = q[sort_indices], I[sort_indices], hkls[sort_indices]

    #compress_q, compress_I, compress_hkls = [],[],[]
    # Filter negligible intensities


    I_min = np.max(I) * threshold

    mask = I >= I_min

    # Apply the mask to filter the arrays
    compress_q = q[mask]
    compress_I = I[mask]
    compress_hkls = hkls[mask]

    # I, hkls = q[valid_indices], I[valid_indices], hkls[valid_indices]

    q, I, hkls = np.array(compress_q), np.array(compress_I), np.array(compress_hkls)
    # Combine peaks with identical q values
    combined_q, combined_I, combined_hkls = [], [], []
    unique_q = np.unique(q)

    for uq in unique_q:
        matching_indices = np.isclose(q, uq, atol=1e-6)
        combined_q.append(uq)
    # print(I[matching_indices])
        combined_I.append(np.sum(I[matching_indices]))
        combined_hkls.append(hkls[matching_indices])
        

    combined_q, combined_I = np.array(combined_q), np.array(combined_I)
    # len(combined_q)

    #hkl_q = []
    hkls_family=[]

    for hkl in combined_hkls:
        row_hkl = np.array(hkl[0])
        #print(row_hkl)
        all_possible_permutations_hkl_fam = np.vstack([
                                                        np.array(list(permutations(row_hkl))),
                                                        np.array(list(permutations(row_hkl * [-1, 1, 1]))),
                                                        np.array(list(permutations(row_hkl * [1, -1, 1]))),
                                                        np.array(list(permutations(row_hkl * [1, 1, -1]))),
                                                        np.array(list(permutations(row_hkl * [-1, -1, 1]))),
                                                        np.array(list(permutations(row_hkl * [-1, 1, -1]))),
                                                        np.array(list(permutations(row_hkl * [1, -1, -1]))),
                                                        np.array(list(permutations(row_hkl * [-1, -1, -1]))),
                                                    ])
        
        if any(np.array_equal(row_hkl, perm) for perm in all_possible_permutations_hkl_fam):
            hkls_fam=np.abs(row_hkl)
        hkls_family.append(hkls_fam)
    


    ##########################################################
    ### Preparing the plot ###################################
    

    ax.set_yscale('log')
    ax.set_ylim(min(combined_I) * 0.5, max(combined_I) * 5)

    if q_max_plot == None:
        q_max=np.max(combined_q)
    else:
        q_max=q_max_plot



    x_vals = combined_q
    x_label = f"q [{units}⁻¹]" if units else "q"

    for i, (q_val, I_val, hkl_set) in enumerate(zip(combined_q, combined_I, hkls_family)):
        if q_val <=q_max:
            ax.plot([x_vals[i]] * 2, [I_min, I_val], 'k', lw=linewidth*1)
            if not no_labels:
                label = "("+str(hkl_set[0])+str(hkl_set[1])+str(hkl_set[2])+")" 
                ax.text(x_vals[i], I_val * 1.05, label, rotation=90, fontsize=fontsize * 0.8)
                ax.text(x_vals[i], min(combined_I), f"{q_val:.4f}", rotation=90, fontsize=fontsize * 0.6)

    ax.set_xlabel(x_label)
    ax.set_ylabel("I(q)")
    # plt.title("Scattering Intensities")
    # plt.grid(True)
    # plt.tight_layout()
    # plt.show()
    
    
    

def return_prominent_hkl(filename,threshold=1e-10,wd=None,folder_name=None,s=1):
    
    if not wd: wd =os.getcwd()
    if not folder_name: folder_name = ''

    filename= os.path.join(
            folder_name, filename
            )

    
    R,x,y,z,dim,lattype,param=read_rf.read_rgrid(filename)
    basis = np.array([
            [x[-1, 0, 0], y[-1, 0, 0], z[-1, 0, 0]],
            [x[0, -1, 0], y[0, -1, 0], z[0, -1, 0]],
            [x[0, 0, -1], y[0, 0, -1], z[0, 0, -1]],
        ])
    # print(basis)
    Volume = np.abs(np.dot(basis[0],np.cross(basis[1],basis[2])))
    # print(Volume)
    kbasis = np.zeros((3, 3))
    
    # Compute reciprocal lattice basis vectors
    kbasis[0, :] = np.round(np.cross(basis[1, :], basis[2, :]) / Volume, 10)
    kbasis[1, :] = np.round(np.cross(basis[2, :], basis[0, :]) / Volume, 10)
    kbasis[2, :] = np.round(np.cross(basis[0, :], basis[1, :]) / Volume, 10)
    
    # Initialize the array for hkls
    #hkls = np.zeros((6**3, 3), dtype=int)  # Creates a (216, 3) array filled with zeros
    #count = 0
    #np.shape(hkls)
    hkls=[]
    for h in range(-6,7):
        for k in range(-6,7):
            for l in range(-6,7):
                if h!=0 or k!=0 or l!=0:
                    hkls.append([h,k,l])
                # count +=1
    hkls=np.array(hkls)
    #print(hkls)
    fgrid = []
    q = np.zeros(hkls.shape[0])
    
    # Loop through each row in hkls
    for row in range(hkls.shape[0]):
        fgrid.append(hkls[row][0] * kbasis[0] + 
                        hkls[row][1] * kbasis[1] + 
                        hkls[row][2] * kbasis[2])
        
        # Calculate the norm of the fgrid point
        q[row] = (2 * np.pi) * np.linalg.norm(fgrid[row])
    #print(q)
    #print(fgrid)
    
    D = np.zeros_like(x)
    
    # Sum over the specified scatterers in options.scatterers
    # Done when there are more than one component need to be treated.
    
    D += R[:, :, :, s]
    #print(D)
    xf = np.reshape(x[:-1, :-1, :-1], -1)
    yf = np.reshape(y[:-1, :-1, :-1], -1)
    zf = np.reshape(z[:-1, :-1, :-1], -1)
    rf = np.reshape(D[:-1, :-1, :-1], -1)
    
    
    Y=nfft(rf,[xf,yf,zf],fgrid)
    #Y_shifted = np.fft.fftshift(Y)
    
    #Calculate the intensity
    I = np.abs(Y)**2

    sort_indices = np.argsort(q)

    q, I, hkls = q[sort_indices], I[sort_indices], hkls[sort_indices]

    #compress_q, compress_I, compress_hkls = [],[],[]
    # Filter negligible intensities


    I_min = np.max(I) * threshold

    mask = I >= I_min

    # Apply the mask to filter the arrays
    compress_q = q[mask]
    compress_I = I[mask]
    compress_hkls = hkls[mask]

    # I, hkls = q[valid_indices], I[valid_indices], hkls[valid_indices]

    q, I, hkls = np.array(compress_q), np.array(compress_I), np.array(compress_hkls)
    # Combine peaks with identical q values
    combined_q, combined_I, combined_hkls = [], [], []
    unique_q = np.unique(q)

    for uq in unique_q:
        matching_indices = np.isclose(q, uq, atol=1e-6)
        combined_q.append(uq)
    # print(I[matching_indices])
        combined_I.append(np.sum(I[matching_indices]))
        combined_hkls.append(hkls[matching_indices])
        

    combined_q, combined_I = np.array(combined_q), np.array(combined_I)

    #hkl_q = []
    hkls_family=[]

    for hkl in combined_hkls:
        row_hkl = np.array(hkl[0])
        #print(row_hkl)
        all_possible_permutations_hkl_fam = np.vstack([
                                                        np.array(list(permutations(row_hkl))),
                                                        np.array(list(permutations(row_hkl * [-1, 1, 1]))),
                                                        np.array(list(permutations(row_hkl * [1, -1, 1]))),
                                                        np.array(list(permutations(row_hkl * [1, 1, -1]))),
                                                        np.array(list(permutations(row_hkl * [-1, -1, 1]))),
                                                        np.array(list(permutations(row_hkl * [-1, 1, -1]))),
                                                        np.array(list(permutations(row_hkl * [1, -1, -1]))),
                                                        np.array(list(permutations(row_hkl * [-1, -1, -1]))),
                                                    ])
        
        if any(np.array_equal(row_hkl, perm) for perm in all_possible_permutations_hkl_fam):
            hkls_fam=np.abs(row_hkl)
        hkls_family.append(hkls_fam)

    return hkls_family, combined_q