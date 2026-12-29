''' Generate the volume map for a given gsd simulated file over all the frames.
Average volumised map is determined and  it is generated without going to vmd'''




def generate_volmap(gsd_file,L, output_vol_filename,selection, resolution=1.0):
    
    import os 
    import subprocess

    # Create the VMD script
    with open("generate_volmap.vmd", "w") as file:
        file.write(
            'volmap occupancy [atomselect top "{}"] -minmax {{{{{} {} {}}} {{{} {} {}}}}} -res {} -allframes -combine avg -o {}\n'
            .format(selection,-0.5 * L, -0.5 * L, -0.5 * L, 0.5 * L, 0.5 * L, 0.5 * L, resolution,output_vol_filename))
        
        file.write("quit\n")
 
    try:
        # Run VMD with the TCL script
        with open("generate_volmap.vmd", "r") as script_file:
            subprocess.run(
                ["vmd", gsd_file, "-nt", "-dispdev", "text"],
                stdin=script_file,
                check=True
            )
        print(f"VolMap generated and saved to: {output_vol_filename}")
    except subprocess.CalledProcessError as e:
        print(f"Error running VMD: {e}")
    finally:
        # Clean up temporary TCL script
        if os.path.exists("generate_volmap.vmd"):
            os.remove("generate_volmap.vmd")
