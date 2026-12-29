
import numpy as np
import pyvista as pv
import numpy as np
import os
from dpd_scft import ReadRF as read_rf
import matplotlib.colors as mcolors
from pathlib import Path


def get_isovalues(R, dim, plot=False, colors=None, fontsize=14):
    # Default colors if not provided
    if colors is None:
        colors = np.array([
            [0, 0.7, 0.9],  # blue
            [0.9, 0, 0],    # red
            [1, 1, 0],      # yellow
            [0, 0.9, 0.2],  # green
            [0.5, 0, 1],    # purple
            [1, 0, 1],      # pink
            [1, 0.5, 0],    # orange
            [0.75, 0.75, 0.75]  # grey
        ])
    
    grid = np.array(R.shape[:3]) - 1
    #print(grid)
    n_mnr = R.shape[3]
    #print(n_mnr)
    
    weight = np.ones(n_mnr)
    # gap_close = True
    plot_grid = np.array([grid[i] + 1 for i in range(dim)])
    #print(plot_grid)
    # # Step 1: Finding range and limits
    polmaxa = R.max(axis=(0, 1, 2))
    polmin = R.min(axis=(0, 1, 2))
    l_length = polmaxa - polmin
    #print(polmaxa,polmin,l_length)
    # # Step 2: Creating the scaled matrix, S
    S = (R - polmin) / l_length  # Scale matrix for each 3D block
    # print(S)
    # # Step 3: Finding the location of the polmax points
    pmax_loc = [np.unravel_index(np.argmax(S[..., i]), S[..., i].shape) for i in range(n_mnr)]
    pmax_loc = np.array(pmax_loc)

    # # Step 4: Interleaving points for line construction
    point_series = pmax_loc.reshape(-1, 3)
    
    # # Step 5: Creating lines by interpolation
    dir_vec = np.diff(point_series, axis=0)
    step_lengths = np.max(np.abs(dir_vec), axis=1)
    counter = 0
    line_vals = []

    for ir, steps in enumerate(step_lengths):
        start_coord = point_series[ir]
        end_coord = point_series[ir + 1]
        for il in range(1, steps + 1):
            coord = start_coord + np.round((il - 1) * dir_vec[ir] / steps).astype(int)
            line_vals.append(R[tuple(coord)])
    #print(line_vals)
    line_vals = np.array(line_vals).T
    x_plot = np.linspace(1, len(line_vals[0]) + 1, len(line_vals[0]) + 1)
    #print(len(line_vals))
    # Step 6: The final point
    line_vals = np.hstack((line_vals, line_vals[:, -1][:, np.newaxis]))
    #print(line_vals)
    # Step 7: Rescaling line values
    line_new = (line_vals - polmin[:, np.newaxis]) / l_length[:, np.newaxis]
    #print(x_plot)
    #print(np.shape(line_new))
    # Step 8: Finding intersections and isovalues
     #Initialize variables
    n_intervalue = sum(range(1, n_mnr))
    x_inter_store = [None] * n_intervalue
    loop_round = 0
    k = 0
    involved = np.zeros((n_mnr, n_mnr - 1), dtype=int)

    # Finding intersections
    intervalue = []
    inter_point = {}

    while n_mnr - loop_round > 1:
        for j in range(1, n_mnr - loop_round):
            k += 1
            involved[loop_round, j - 1] = k
            involved[loop_round + j, n_mnr - j - 1] = k
            
            # Check if the lines intersect
            diff_signs = np.sign(line_new[loop_round + j, :] - line_new[loop_round, :])
            diff_changes = np.diff(diff_signs)
            intersections = np.where(diff_changes != 0)[0]
            
            if intersections.size > 0:
                x_inter_store[k - 1] = intersections
                for i, x_inter in enumerate(intersections):
                    p1 = [line_new[loop_round, x_inter], line_new[loop_round, x_inter + 1]]
                    p2 = [line_new[loop_round + j, x_inter], line_new[loop_round + j, x_inter + 1]]
                    
                    # Interpolating the intersection points
                    numerator = p1[0] * (p2[1] - p2[0]) - p2[0] * (p1[1] - p1[0])
                    denominator = (p2[1] - p2[0]) - (p1[1] - p1[0])
                    if denominator != 0:
                        inter_point_value = numerator / denominator
                    else:
                        inter_point_value = None
                    
                    if k not in inter_point:
                        inter_point[k] = []
                    inter_point[k].append(inter_point_value)
                
                # Filter intersections
                ipts = np.array(inter_point[k])
                valid_ipts = ipts[(ipts > 0.05) & (ipts < 0.95)]
                if valid_ipts.size > 0:
                    intervalue.append(np.max(valid_ipts))
                else:
                    intervalue.append(np.max(ipts))
        
        loop_round += 1

    # Convert intervalue into matrix form and calculate isovalue_s
    in_mat = np.zeros((n_mnr, n_mnr - 1))
    isovalue_s = np.zeros(n_mnr)

    for k in range(n_mnr - 1):
        for in_idx in range(n_mnr):
            in_mat[in_idx, k] = intervalue[involved[in_idx, k] - 1]
            max_val = np.max(in_mat[in_idx, :])
            if 1 - max_val > 1e-3:
                isovalue_s[in_idx] = max_val
            else:
                isovalue_s[in_idx] = np.min(in_mat[in_idx, :])

    isovalue = (isovalue_s * l_length) / weight + polmin
    # # Step 9: Plotting if required
    
    return isovalue


# Your custom RGB palette
colors = np.array([
    [149, 28, 28],     # red
    [0, 76, 153],      # blue
    [0, 102, 102],     # bluish-green
    [204, 121, 167],   # reddish-purple
    [240, 228, 66],    # yellow
    [86, 180, 233],    # sky-blue
    [213, 94, 0],      # vermilion
]) / 255.0

# Convert to Matplotlib colormaps for PyVista
colour_scales = [
    mcolors.ListedColormap([c]) for c in colors
]


def add_lattice_grid(
    plotter, lattice, shift,
    n_grid=5,
    color="lightgrey",
    line_width=1.0
):
    """
    Draw grid lines on all six faces of a lattice cell.

    lattice: 3x3 matrix, rows are lattice vectors
    shift: translation of the repeated cell
    n_grid: number of subdivisions per lattice direction
    """

    A, B, C = lattice

    for t in np.linspace(0, 1, n_grid + 1):

        # Faces parallel to A and B
        for z in [0, 1]:
            origin = shift + z*C

            plotter.add_mesh(
                pv.Line(origin + t*A, origin + t*A + B),
                color=color,
                line_width=line_width
            )

            plotter.add_mesh(
                pv.Line(origin + t*B, origin + t*B + A),
                color=color,
                line_width=line_width
            )

        # Faces parallel to A and C
        for y in [0, 1]:
            origin = shift + y*B

            plotter.add_mesh(
                pv.Line(origin + t*A, origin + t*A + C),
                color=color,
                line_width=line_width
            )

            plotter.add_mesh(
                pv.Line(origin + t*C, origin + t*C + A),
                color=color,
                line_width=line_width
            )

        # Faces parallel to B and C
        for x in [0, 1]:
            origin = shift + x*A

            plotter.add_mesh(
                pv.Line(origin + t*B, origin + t*B + C),
                color=color,
                line_width=line_width
            )

            plotter.add_mesh(
                pv.Line(origin + t*C, origin + t*C + B),
                color=color,
                line_width=line_width
            )


def Plot_The_Lattice(plotter,x_repeat,y_repeat,z_repeat, A,B,C, lattype,n_grid):
    A_big = x_repeat * A
    B_big = y_repeat * B
    C_big = z_repeat * C

    shift = np.zeros(3)

    if lattype.lower() == 'triclinic':

        # One large triclinic box with grid lines
        lattice_big = np.array([A_big, B_big, C_big])

        add_lattice_grid(
            plotter,
            lattice_big,
            shift,
            n_grid,
            color="black",
            line_width=1.0
        )

    else:

        # Keep original box construction
        corners = np.array([
            shift,
            shift + A_big,
            shift + A_big + B_big,
            shift + B_big,
            shift + C_big,
            shift + A_big + C_big,
            shift + A_big + B_big + C_big,
            shift + B_big + C_big
        ])

        # Six quadrilateral faces
        faces = np.array([
            4, 0, 1, 2, 3,
            4, 4, 5, 6, 7,
            4, 0, 1, 5, 4,
            4, 1, 2, 6, 5,
            4, 2, 3, 7, 6,
            4, 3, 0, 4, 7
        ])

        box = pv.PolyData(
            corners,
            faces=faces
        )
        plotter.add_mesh(
                box,
                color="white",
                opacity=0.01,
                smooth_shading=True,
                
            style="surface"
            )



def plot_individual_profile(filename, 
                                    x_repeat=1, y_repeat=1, z_repeat=1, isomin=None,isomax=None, title='',
                                    axis_labels=False,
                                    wd=None, folder_name=None, 
                                    savefile=False, savename='img', 
                                    saveformat='png', save_folder_name=None):
    """
    Visualize volumetric grid data with PyVista (replacing Plotly).
    """

    

    if not wd:
        wd = os.getcwd()
    if not folder_name:
        folder_name = ''

    filepath = os.path.join(folder_name, filename)

    # Read your data
    R, x, y, z, dim, lattype, param_rf = read_rf.read_rgrid(filepath)

    
    
    monomer_type = ['A','B','C','D','V']
    print(f"param_rf: {param_rf}, lattice type: {lattype}, dimensions: {dim}, shape of R: {R.shape}")
    # Handle lattice parameters
    
    if len(param_rf) == 1:
        a = b = c = param_rf[0]
        alpha, beta, gamma = np.deg2rad([90, 90, 90])

    elif len(param_rf) == 2:
        a, b, c = param_rf[0], param_rf[1], param_rf[0]
        alpha, beta, gamma = np.deg2rad([90, 90, 90])

    elif len(param_rf) == 3:
        a, b, c = param_rf[:3]
        alpha, beta, gamma = np.deg2rad([90, 90, 90])

    elif len(param_rf) >= 6:
        a, b, c = param_rf[:3]
        alpha, beta, gamma = np.deg2rad(param_rf[3:6])

    else:
        raise ValueError("Invalid lattice parameters")


    ax = a
    bx = b * np.cos(gamma)
    by = b * np.sin(gamma)

    cx = c * np.cos(beta)
    cy = c * (np.cos(alpha) - np.cos(beta)*np.cos(gamma)) / np.sin(gamma)
    cz = np.sqrt(c**2 - cx**2 - cy**2)
    
        # Lattice matrix (rows are lattice vectors)
    lattice = np.array([
        [ax, 0.0, 0.0],
        [bx, by,  0.0],
        [cx, cy,  cz]
    ])

    
    A, B, C = lattice

    
    # Extract number of components
    n_mnr = R.shape[3]

    # Compute isovalues (your custom function)
    isovalues = get_isovalues(R, dim, plot=False, colors=None, fontsize=14)

    # # Colors (PyVista uses matplotlib colormaps)
    # colour_maps = [
    #     "OrRd",
    #     "PuBu",
    #     "YlGn",       # 'Mint' approx
    #     "YlGnBu",     # 'Tealgrn' approx
    #     "cividis_r",
    # ]


    nx, ny, nz = R.shape[:3]
    
    if lattype == 'triclinic':

        u = np.linspace(0, 1, nx+1 )
        v = np.linspace(0, 1, ny+1 )
        w = np.linspace(0, 1, nz+1 )
    else:
        u = np.linspace(0, 1, nx )
        v = np.linspace(0, 1, ny )
        w = np.linspace(0, 1, nz )

    U, V, W = np.meshgrid(u, v, w, indexing='ij')

    # Cartesian coordinates of the original cell
    X = U*A[0] + V*B[0] + W*C[0]
    Y = U*A[1] + V*B[1] + W*C[1]
    Z = U*A[2] + V*B[2] + W*C[2]

   

    for in_idx in range(n_mnr):
        if lattype == 'triclinic':
            values = np.pad(
            R[:, :, :, in_idx],
            ((0, 1), (0, 1), (0, 1)),
            mode="wrap"
            )
        else:
            values = R[:, :, :, in_idx]
        
        plotter = pv.Plotter(off_screen=savefile, window_size=[800, 800])

        

        if isomin is None:
            isomin = float(isovalues[in_idx])
        if isomax is None:
            isomax = 1.0



         # Construct the periodic structured grid
        grid = pv.StructuredGrid(X, Y, Z)

        grid.point_data["values"] = values.flatten(order="F")

        # Generate contours once
        contours = grid.contour(
            isosurfaces=50,
            rng=[isomin, isomax],
            scalars="values"
        )


        # Repeat the lattice
        for i in range(x_repeat):
            for j in range(y_repeat):
                for k in range(z_repeat):

                    shift = i*A + j*B + k*C

                    X_new = X + shift[0]
                    Y_new = Y + shift[1]
                    Z_new = Z + shift[2]

                    # Repeat density isosurfaces
                    translated_contours = contours.translate(
                        shift, inplace=False
                    )

                    if translated_contours.n_points > 0:
                        plotter.add_mesh(
                            translated_contours,
                            color=colour_scales[
                                in_idx % len(colour_scales)
                            ].colors[0],
                            opacity=1.0,
                            smooth_shading=True,
                            show_scalar_bar=False,
                            specular=0.2,
                            specular_power=20
                        )

                    
                    
                
       

        plotter.add_title(
            title,
            font_size= 12,
            font="times",
            color="black",
            shadow=True
            )

        if axis_labels:
            if lattype =='triclinic':
                Plot_The_Lattice(plotter,x_repeat,y_repeat,z_repeat, A,B,C, lattype, n_grid=4)



        

            else:
                plotter.show_bounds(
                    grid='front',
                    location='outer',
                    all_edges=True,
                    ticks='both',
                    color="black",
                    font_size=14,

                    xtitle="X",
                    ytitle="Y",
                    ztitle="Z",

                    # Hide numeric coordinate labels
                    show_xlabels=False,
                    show_ylabels=False,
                    show_zlabels=False,

                    # Use 2D text instead of vtkVectorText
                    use_2d=True
                )


        if not axis_labels and lattype != 'triclinic':
            plotter.add_bounding_box(
                            color="black"
                        )
        elif lattype == 'triclinic':
            Plot_The_Lattice(plotter,x_repeat,y_repeat,z_repeat, A,B,C, lattype, n_grid=1)
            
        
        plotter.enable_anti_aliasing()       # smooth edges
        #plotter.enable_shadows()   
        plotter.view_isometric()
        plotter.camera.ParallelProjectionOn() # switch to orthographic
        #plotter.show_axes()
    #plotter.add_bounding_box() 
        #plotter.show(window_size=[800, 800])
    # Save if requested
        if savefile:
            save_path = Path(wd) / (save_folder_name or "") / f"{savename}_{monomer_type[in_idx]}.{saveformat}"
            save_path.parent.mkdir(parents=True, exist_ok=True)
            if saveformat.lower() == "html":
            # Save interactive 3D visualization
                plotter.export_html(str(save_path))  
            else:
                # Save static image
                plotter.screenshot(str(save_path))
            plotter.close()

        else:
            plotter.show(window_size=[800, 800])


    



#### Composite plotting function 


def plot_composite_profile(filename, 
                                    x_repeat=1, y_repeat=1, z_repeat=1, isomin=None,isomax=None, title='',
                                     axis_labels=False,
                                    wd=None, folder_name=None, 
                                    savefile=False, savename='img', 
                                    saveformat='png', save_folder_name=None):
    """
    Visualize volumetric grid data with PyVista (replacing Plotly).
    """

    
    plotter = pv.Plotter(off_screen=savefile, window_size=[800, 800])
    
    if not wd:
        wd = os.getcwd()
    if not folder_name:
        folder_name = ''

    filepath = os.path.join(folder_name, filename)

    # Read your data
    R, x, y, z, dim, lattype, param_rf = read_rf.read_rgrid(filepath)

    
    
    monomer_type = ['A','B','C','D','V']
    print(f"param_rf: {param_rf}, lattice type: {lattype}, dimensions: {dim}, shape of R: {R.shape}")
    # Handle lattice parameters
    
    if len(param_rf) == 1:
        a = b = c = param_rf[0]
        alpha, beta, gamma = np.deg2rad([90, 90, 90])

    elif len(param_rf) == 2:
        a, b, c = param_rf[0], param_rf[1], param_rf[0]
        alpha, beta, gamma = np.deg2rad([90, 90, 90])

    elif len(param_rf) == 3:
        a, b, c = param_rf[:3]
        alpha, beta, gamma = np.deg2rad([90, 90, 90])

    elif len(param_rf) >= 6:
        a, b, c = param_rf[:3]
        alpha, beta, gamma = np.deg2rad(param_rf[3:6])

    else:
        raise ValueError("Invalid lattice parameters")


    ax = a
    bx = b * np.cos(gamma)
    by = b * np.sin(gamma)

    cx = c * np.cos(beta)
    cy = c * (np.cos(alpha) - np.cos(beta)*np.cos(gamma)) / np.sin(gamma)
    cz = np.sqrt(c**2 - cx**2 - cy**2)
    
        # Lattice matrix (rows are lattice vectors)
    lattice = np.array([
        [ax, 0.0, 0.0],
        [bx, by,  0.0],
        [cx, cy,  cz]
    ])

    
    A, B, C = lattice

    
    # Extract number of components
    n_mnr = R.shape[3]

    # Compute isovalues (your custom function)
    isovalues = get_isovalues(R, dim, plot=False, colors=None, fontsize=14)

    # # Colors (PyVista uses matplotlib colormaps)
    # colour_maps = [
    #     "OrRd",
    #     "PuBu",
    #     "YlGn",       # 'Mint' approx
    #     "YlGnBu",     # 'Tealgrn' approx
    #     "cividis_r",
    # ]


    nx, ny, nz = R.shape[:3]

    u = np.linspace(0, 1, nx +  1)
    v = np.linspace(0, 1, ny+1 )
    w = np.linspace(0, 1, nz +1)

    U, V, W = np.meshgrid(u, v, w, indexing='ij')

    # Cartesian coordinates of the original cell
    X = U*A[0] + V*B[0] + W*C[0]
    Y = U*A[1] + V*B[1] + W*C[1]
    Z = U*A[2] + V*B[2] + W*C[2]

    
    for in_idx in range(n_mnr):
        values = np.pad(
        R[:, :, :, in_idx],
        ((0, 1), (0, 1), (0, 1)),
        mode="wrap"
        )
        
      
        
        if isomin is None:
            isomin = float(isovalues[in_idx])
        if isomax is None:
            isomax = 1.0



            # Construct the periodic structured grid
        grid = pv.StructuredGrid(X, Y, Z)

        grid.point_data["values"] = values.flatten(order="F")

        # Generate contours once
        contours = grid.contour(
            isosurfaces=50,
            rng=[isomin, isomax],
            scalars="values"
        )


        # Repeat the lattice
        for i in range(x_repeat):
            for j in range(y_repeat):
                for k in range(z_repeat):

                    shift = i*A + j*B + k*C

                    X_new = X + shift[0]
                    Y_new = Y + shift[1]
                    Z_new = Z + shift[2]

                    # Repeat density isosurfaces
                    translated_contours = contours.translate(
                        shift, inplace=False
                    )

                    if translated_contours.n_points > 0:
                        plotter.add_mesh(
                            translated_contours,
                            color=colour_scales[
                                in_idx % len(colour_scales)
                            ].colors[0],
                            opacity=1.0,
                            smooth_shading=True,
                            show_scalar_bar=False,
                            specular=0.2,
                            specular_power=20
                        )

                    
                    
                
        

    plotter.add_title(
        title,
        font_size= 12,
        font="times",
        color="black",
        shadow=True
        )
    
    if axis_labels:
        if lattype =='triclinic':
            Plot_The_Lattice(plotter,x_repeat,y_repeat,z_repeat, A,B,C, lattype, n_grid=4)



    

        else:
            plotter.show_bounds(
                grid='front',
                location='outer',
                all_edges=True,
                ticks='both',
                color="black",
                font_size=14,

                xtitle="X",
                ytitle="Y",
                ztitle="Z",

                # Hide numeric coordinate labels
                show_xlabels=False,
                show_ylabels=False,
                show_zlabels=False,

                # Use 2D text instead of vtkVectorText
                use_2d=True
            )


    if not axis_labels and lattype != 'triclinic':
        plotter.add_bounding_box(
                    color="black"
                )
    elif lattype == 'triclinic':
        Plot_The_Lattice(plotter,x_repeat,y_repeat,z_repeat, A,B,C, lattype, n_grid=1)
        
        
    
    
    plotter.enable_anti_aliasing()       # smooth edges
    #plotter.enable_shadows()   
    plotter.view_isometric()
    plotter.camera.ParallelProjectionOn() # switch to orthographic
    #plotter.show_axes()
#plotter.add_bounding_box() 
    #plotter.show(window_size=[800, 800])
    # Save if requested
    if savefile:
        save_path = Path(wd) / (save_folder_name or "") / f"{savename}_{monomer_type[in_idx]}.{saveformat}"
        save_path.parent.mkdir(parents=True, exist_ok=True)
        if saveformat.lower() == "html":
        # Save interactive 3D visualization
            plotter.export_html(str(save_path))  
        else:
            # Save static image
            plotter.screenshot(str(save_path))
        plotter.close()

    else:
        plotter.show(window_size=[800, 800])

    
