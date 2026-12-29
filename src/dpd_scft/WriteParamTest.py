''' Save the required param file in the format of pscf package'''


import numpy as np



def write_system_file(filename,grid_counts,idx,phis,chis,epsilons,type,nblock,lattice,groupname,cellparam,convergence,maxItr,Iterator="Iterator"):

    blocks = np.arange(nblock+1)
    if int(nblock) >=1 and type=='linear' and len(epsilons)==2:

        content = f"""System{{
    Mixture{{
        nMonomer  {len(epsilons)}
        monomers[
                {epsilons[0]}  
                {epsilons[1]} 
        ]
        nPolymer  1
        Polymer{{
            type    {type}
            nBlock  {int(nblock)}
            blocks[
"""
        for id,phi in zip(idx, phis):
            content += f"                {id}   {phi}\n"                       
            
         
        content += f"""    ]
            phi     1.0
        }}
        ds   0.01
    }}
    Interaction{{
        chi(
            1   0   {chis}
        )
    }}
    Domain{{
        mesh        {grid_counts[0]}   {grid_counts[1]}   {grid_counts[2]}
        lattice     {lattice}   
        groupName   {groupname}
    }}
    {Iterator}{{
        epsilon {convergence}
        maxItr {maxItr}
        maxHist 10
        isFlexible   1
    }}
}}
unitCell  {cellparam} """
        with open(filename, "w") as f:
            f.write(content)
        print(f"File '{filename}' has been written successfully.")


    if (nblock>=2) and type=='branched' and len(epsilons)==2:

        content = f"""System{{
    Mixture{{
        nMonomer  {len(epsilons)}
        monomers[
                {epsilons[0]}  
                {epsilons[1]} 
        ]
        nPolymer  1
        Polymer{{
            type    {type}
            nBlock  {int(nblock)}
            blocks[
"""
        for id,phi in zip(idx, phis):
            content += f"                {id}   {phi}   {blocks[1]}   {blocks[0]}\n"                       
            
         
        content += f"""    ]
            phi     1.0
        }}
        ds   0.01
    }}
    Interaction{{
        chi(
            1   0   {chis}
        )
    }}
    Domain{{
        mesh        {grid_counts[0]}   {grid_counts[1]}   {grid_counts[2]}
        lattice     {lattice}   
        groupName   {groupname}
    }}
    {Iterator}{{
        epsilon {convergence}
        maxItr  {maxItr}
        maxHist 10
        isFlexible   1
    }}
}}
unitCell  {cellparam} """
        with open(filename, "w") as f:
            f.write(content)
        print(f"File '{filename}' has been written successfully.")


        

    
    if (nblock==3) and type=='branched' and len(epsilons)>2:

        

        content = f"""System{{
    Mixture{{
        nMonomer  {len(epsilons)}
        monomers[
                {epsilons[0]}  
                {epsilons[1]} 
                {epsilons[2]} 
        ]
        nPolymer  1
        Polymer{{
            type    {type}
            nBlock  {int(nblock)}
             blocks[
                    {idx[0]}   {phis[0]}   {blocks[0]}   {blocks[-1]}
                    {idx[1]}   {phis[1]}   {blocks[1]}   {blocks[-1]}
                    {idx[2]}   {1-(phis[0]+phis[1])}   {blocks[2]}   {blocks[-1]}
            ]
            phi     1.0
        }}
        ds   0.01
    }}
    Interaction{{
        chi(
            1   0   {chis[0]}
            2   0   {chis[1]}
            2   1   {chis[2]}
        )
    }}
    Domain{{
        mesh        {grid_counts[0]}   {grid_counts[1]}   {grid_counts[2]}
        lattice     {lattice}   
        groupName   {groupname}
    }}
    {Iterator}{{
        epsilon {convergence}
        maxItr {maxItr}
        maxHist 40
        isFlexible   1
    }}
}}
unitCell  {cellparam} """
        with open(filename, "w") as f:
            f.write(content)
        print(f"File '{filename}' has been written successfully.")


##############################################################################################


# def read_param(filename):
#     with open(filename, 'r') as file:
#         return file.readlines()

# def edit_param(lines, fA, chiN, epsilon):
#     lines[3] = "    {:<20} {:9.3f}\n".format(lines[3].split()[0], epsilon)
#     lines[9] = "      {:<15} {:<15}{:9.3f}\n".format(lines[9].split()[0], lines[9].split()[1], fA)
#     lines[10] = "                       {:<15}{:9.3f}\n".format(lines[10].split()[0], (1 - fA))
#     lines[17] = "                       {:<15} {:<15}{:9.1f}\n".format(lines[17].split()[0], lines[17].split()[1], chiN)
#     return lines


# def write_param(path, lines):
#     with open(path, 'w') as file:
#         file.writelines(lines)

# def modify_param_file(filename):

#     lines=read_param(filename)
#     where_is_blocks = [line for line in lines if 'blocks[' in line]

    
