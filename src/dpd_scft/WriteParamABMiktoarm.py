''' Save the required param file in the format of pscf package'''


import numpy as np


def write_system_file(filename,grid_counts,idx,phis,chis,epsilons,type,nblock,lattice,groupname,cellparam,convergence,maxItr,repeating_block =1,Iterator="Iterator"):

    block_nodes = np.arange(nblock+1)
    

    if (nblock>=2) and type=='branched':

        if repeating_block == 1:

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
                        {idx[0]}   {phis[0]}   {block_nodes[1]}   {block_nodes[0]}
                        {idx[1]}   {phis[1]}   {block_nodes[2]}   {block_nodes[0]}
                        {idx[2]}   {phis[2]}   {block_nodes[3]}   {block_nodes[0]}
                        {idx[3]}   {phis[3]}   {block_nodes[4]}   {block_nodes[3]}
                ]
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


                

    
        elif repeating_block == 2:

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
                        {idx[0]}   {phis[0]}   {block_nodes[1]}   {block_nodes[0]}
                        {idx[1]}   {phis[1]}   {block_nodes[2]}   {block_nodes[0]}
                        {idx[2]}   {phis[2]}   {block_nodes[3]}   {block_nodes[0]}
                        {idx[3]}   {phis[3]}   {block_nodes[4]}   {block_nodes[3]}
                        {idx[4]}   {phis[4]}   {block_nodes[5]}   {block_nodes[4]}
                        {idx[5]}   {phis[5]}   {block_nodes[6]}   {block_nodes[5]}
                ]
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


        elif repeating_block == 3:
                                            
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
                            {idx[0]}   {phis[0]}   {block_nodes[1]}   {block_nodes[0]}
                            {idx[1]}   {phis[1]}   {block_nodes[2]}   {block_nodes[0]}
                            {idx[2]}   {phis[2]}   {block_nodes[3]}   {block_nodes[0]}                                                  
                            {idx[3]}   {phis[3]}   {block_nodes[4]}   {block_nodes[3]}
                            {idx[4]}   {phis[4]}   {block_nodes[5]}   {block_nodes[4]}
                            {idx[5]}   {phis[5]}   {block_nodes[6]}   {block_nodes[5]}
                            {idx[6]}   {phis[6]}   {block_nodes[7]}   {block_nodes[6]}
                            {idx[7]}   {phis[7]}   {block_nodes[8]}   {block_nodes[7]}
                    ]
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
                
