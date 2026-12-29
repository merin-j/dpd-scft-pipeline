''' function to read the log file and get free energy value, phi value and nchi for a diblock'''
def return_log_outputs(filepath,search_string1='fHelmholtz',search_string2='blocks[',search_string3='chi(',
                        search_string4='fInter ',search_string5='fIdeal ',default_value=1000.0):

    log_outputs = {
        'free_energy': default_value,
        'free_inter': default_value,
        'free_entropy': default_value,
        'phi_a': 0.5,
        'NchiAB': 25
    }

    with open(filepath,'r') as file:
            lines =file.readlines()

        #found= False
    #line_free_energy= default_value
    for i,line in enumerate(lines):
        
        if search_string1 in line:
            try:
                if len(line.split()) > 1:
                    if line.split()[1] == 'nan':
                        log_outputs['free_energy']= default_value
                    else:
                        log_outputs['free_energy']= float(line.split()[1])  # Extract the second element as free energy
                else:
                    log_outputs['free_energy']= default_value
            except (IndexError, ValueError):
                #print(f"Error processing line in file {filepath}: {line.strip()}")
                log_outputs['free_energy']= default_value
                
        if search_string2 in line:
            try:
                log_outputs['phi_a'] = float(lines[i+1].split()[1])  # Extract the second element as free energy
            except (IndexError, ValueError):
                log_outputs['phi_a']= 0.5

        if search_string3 in line:
            try:
                log_outputs['NchiAB']= float(lines[i+2].split()[2])  # Extract the second element as free energy
            except (IndexError,ValueError):
                log_outputs['NchiAB'] =25
                
        if search_string4 in line:
            try:
                if len(line.split()) > 1:
                    if line.split()[1] == 'nan':
                        log_outputs['free_inter']= default_value
                    else:
                        log_outputs['free_inter']= float(line.split()[1])  # Extract the second element as free energy
                else:
                    log_outputs['free_inter']= default_value
            except (IndexError, ValueError):
                #print(f"Error processing line in file {filepath}: {line.strip()}")
                log_outputs['free_inter']= default_value
                
                
        if search_string5 in line:
            try:
                if len(line.split()) > 1:
                    if line.split()[1] == 'nan':
                        log_outputs['free_entropy']= default_value
                    else:
                        log_outputs['free_entropy']= float(line.split()[1])  # Extract the second element as free energy
                else:
                    log_outputs['free_entropy']= default_value
            except (IndexError, ValueError):
                #print(f"Error processing line in file {filepath}: {line.strip()}")
                log_outputs['free_entropy']= default_value


        
        
    return log_outputs



def return_thermo_outputs(filepath,search_string1='fHelmholtz',default_value=1000.0):

    thermo_outputs = {
        'free_energy': default_value,
    }

    with open(filepath,'r') as file:
            lines =file.readlines()

        #found= False
    #line_free_energy= default_value
    for i,line in enumerate(lines):
        
        if search_string1 in line:
            try:
                thermo_outputs['free_energy']= float(line.split()[1])  # Extract the second element as free energy
            except (IndexError, ValueError):
                #print(f"Error processing line in file {filepath}: {line.strip()}")
                thermo_outputs['free_energy']= default_value      
        
        
    return thermo_outputs
