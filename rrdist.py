# Compute pairwise distances between SELECTED residues only and write to JSON file
# for R analysis and AlphaFold PAE visualization

def rr_distance_map(session, structure, json_output_path):
    from chimerax.atomic import selected_residues
    
    # Get only selected residues
    selected_res = selected_residues(session)
    
    if len(selected_res) == 0:
        session.logger.error("No residues are selected. Please select residues first.")
        return
    
    session.logger.info(f"Computing distances for {len(selected_res)} selected residues")
    
    # Choose atom for each selected residue to measure distances
    atoms = []
    residue_info = []
    
    for r in selected_res:
        a = r.principal_atom  # This will be CA for amino acids
        if a is None:
            # Use the first atom if no principal atom
            a = r.atoms[0]
        atoms.append(a)
        
        # Collect comprehensive residue information including sequence
        residue_info.append({
            'chain': r.chain_id,
            'number': r.number,
            'name': r.name,
            'single_letter': r.name if len(r.name) == 1 else _three_to_one_letter(r.name),
            'full_name': f"{r.chain_id}:{r.number}:{r.name}",
            'index': len(residue_info)
        })

    # Compute distance matrix for selected residues only
    from chimerax.atomic import Atoms
    xyz = Atoms(atoms).scene_coords
    n = len(xyz)
    from numpy import empty, float32, sqrt
    dist = empty((n,n), float32)
    for i in range(n):
        row = xyz - xyz[i]
        dist[i,:] = sqrt((row*row).sum(axis = 1))

    # Convert distance matrix to nested list for JSON serialization
    distance_matrix = [[float(dist[i,j]) for j in range(n)] for i in range(n)]
    
    # Create R-compatible JSON structure
    output_data = {
        "distance_matrix": distance_matrix,
        "residue_info": residue_info,
        "chains": {},
        "sequences": {},
        "selection_info": {
            "total_selected": len(selected_res),
            "chains_involved": list(set(r.chain_id for r in selected_res))
        }
    }
    
    # Group residues by chain and create sequences
    chains = {}
    for i, res_info in enumerate(residue_info):
        chain_id = res_info['chain']
        if chain_id not in chains:
            chains[chain_id] = []
        chains[chain_id].append({
            'index': i,
            'number': res_info['number'],
            'name': res_info['name'],
            'single_letter': res_info['single_letter']
        })
    
    # Create sequence strings for each chain (only selected residues)
    sequences = {}
    for chain_id, chain_residues in chains.items():
        # Sort by residue number to get proper sequence order
        sorted_residues = sorted(chain_residues, key=lambda x: x['number'])
        sequence = ''.join([res['single_letter'] for res in sorted_residues])
        sequences[chain_id] = {
            'sequence': sequence,
            'selected_residues': [res['number'] for res in sorted_residues],
            'start_number': sorted_residues[0]['number'],
            'end_number': sorted_residues[-1]['number'],
            'length': len(sequence)
        }
    
    output_data["chains"] = chains
    output_data["sequences"] = sequences
    
    # Write R-compatible JSON file
    import json
    with open(json_output_path, 'w') as file:
        json.dump(output_data, file, indent=2)
    
    # Also create the original PAE format for ChimeraX visualization
    pae_json_path = json_output_path.replace('.json', '_pae.json')
    dists = ', '.join(('[ ' + ', '.join('%.2f' % dist[i,j] for j in range(n)) + ' ]')
                     for i in range(n))
    
    with open(pae_json_path, 'w') as file:
        file.write('{"pae": [')
        file.write(dists)
        file.write(']}')
    
    # Create CSV file for easy R import
    csv_output_path = json_output_path.replace('.json', '.csv')
    with open(csv_output_path, 'w') as csv_file:
        # Header row with residue names
        header = 'Residue,' + ','.join(r['full_name'] for r in residue_info) + '\n'
        csv_file.write(header)
        
        # Data rows
        for i in range(n):
            row = residue_info[i]['full_name'] + ',' + ','.join(f'{dist[i,j]:.2f}' for j in range(n)) + '\n'
            csv_file.write(row)
    
    session.logger.info(f"R-compatible JSON saved to {json_output_path}")
    session.logger.info(f"PAE format for ChimeraX saved to {pae_json_path}")
    session.logger.info(f"CSV format saved to {csv_output_path}")

    # Open PAE plot using the PAE-specific file
    from chimerax.core.commands import run, quote_if_necessary
    open_cmd = f'alphafold pae #{structure.id_string} file {quote_if_necessary(pae_json_path)}'
    run(session, open_cmd)

def _three_to_one_letter(three_letter):
    """Convert three-letter amino acid code to single letter"""
    aa_dict = {
        'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
        'GLU': 'E', 'GLN': 'Q', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
        'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
        'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
    }
    return aa_dict.get(three_letter.upper(), 'X')

def register_command(logger):
    from chimerax.core.commands import CmdDesc, register, SaveFileNameArg
    from chimerax.atomic import StructureArg
    desc = CmdDesc(
        required = [('structure', StructureArg),
                   ('json_output_path', SaveFileNameArg)],
        synopsis = 'Compute distance map between SELECTED residues only'
    )
    register('rrdist', desc, rr_distance_map, logger=logger)

register_command(session.logger)
