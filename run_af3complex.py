import json
import subprocess
import tempfile
import fcntl
import os
import shutil
import argparse
import sys

def parse_arguments():
    def str2bool(v):
        if isinstance(v, bool):
            return v
        if v.lower() in ('yes', 'true', 't', 'y', '1'):
            return True
        elif v.lower() in ('no', 'false', 'f', 'n', '0'):
        
            return False
        else:
            raise argparse.ArgumentTypeError('Boolean value expected.')
    
    parser = argparse.ArgumentParser(description="Run AF3Complex.")
    parser.add_argument("--json_file_path", required=True, help="Path to the JSON file containing input data.")
    parser.add_argument("--model_dir", required=True, help="Path to the model directory.")
    parser.add_argument("--db_dir", required=True, help="Path to the database directory.")
    parser.add_argument("--output_dir", required=True, help="Path to the output directory.")
    parser.add_argument("--input_json_type", choices=["af3", "server"], required=True, help="Specify the input JSON type: 'af3' or 'server'.")
    parser.add_argument("--run_inference", type=str2bool, default=True, help="Whether to run inference process.")
    parser.add_argument("--run_data_pipeline", type=str2bool, default=True, help="Whether to run MSA search process.")
    parser.add_argument("--mmseqs2_binary_path", required=True, help="MMseqs2 binary path, used for protein MSA search.")
    parser.add_argument("--mmseqs2_n_cpu", default=16, type=int, help="Number of CPUs to use for MMseqs2. Default to 16.")
    parser.add_argument("--template_search", type=str2bool, default=True, help="Whether to use template search or not. Default is True.")
    # Define the user-custom database path for MSA search.
    parser.add_argument("--custom_msa_database_path", default=None, help="User-custom database path, used for MSA search.")
    
    # Define the user-custom database path (.fasta file) for template search.
    parser.add_argument("--custom_template_fasta_path", default=None, help="User-custom database path (.fasta file), used for template search.")
    # Define the user-custom database structure repository (including .cif files) for template search.
    parser.add_argument("--custom_template_cif_dir", default=None, help="User-custom database structure repository (including all .cif files), used for template search.")
    # A new flag to represent which database will be used for MSA search.
    parser.add_argument("--default_msa_database", default=["sm", "ur", "up", "mg"], 
                        help='Comma-separated (no space allowed) list of default databases to use for MSA search.'
                             'sm: small_bfd, ur: uniref90, up: uniprot, mg: mgnify.'
                             'Default is "sm,ur,up,mg", which means all databases will be used.'
                             'If you set "sm,ur", it means only small_bfd and uniref90 will be used.'
                             'If you do not want to use any default databases, set this parameter as "na.'
                             'In that case, custom_msa_database_path must be set to guarantee MSA generation.')

    
    parser.add_argument("--num_diffusion_samples", default=5, type=int, help="The number of the output structures")
    print
    return parser.parse_args()

def get_processing_file_path(json_file_path):
    """loads the processing file path"""
    json_dir = os.path.dirname(json_file_path)
    return os.path.join(json_dir, "processing_file.txt")

def add_to_processing(processing_file, object_name):
    """adds a protein to the processing file and locks the file temporarily"""
    with open(processing_file, "a+") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        f.seek(0)
        current_objects = f.read().splitlines()
        if object_name not in current_objects:
            f.write(object_name + "\n")
        fcntl.flock(f, fcntl.LOCK_UN)  
        print(f"Processing {object_name}")

def remove_from_processing(processing_file, object_name):
    """removes a protein from the processing file once processing is complete"""
    try:
        with open(processing_file, "r+") as f:
            fcntl.flock(f, fcntl.LOCK_EX)  
            current_objects = f.read().splitlines()
            f.seek(0)
            f.truncate()  
            for obj in current_objects:
                if obj != object_name:
                    f.write(obj + "\n")
            fcntl.flock(f, fcntl.LOCK_UN) 
    except FileNotFoundError:
        pass  

def is_in_processing(processing_file, object_name):
    """checks if a protein is currently being processed, which is useful
    for parallel processing"""
    try:
        with open(processing_file, "r") as f:
            fcntl.flock(f, fcntl.LOCK_SH) 
            current_objects = f.read().splitlines()
            fcntl.flock(f, fcntl.LOCK_UN) 
            if object_name in current_objects:
                print(f"{object_name} already in processing. Skipping...")
            return object_name in current_objects
    except FileNotFoundError:
        return False  

def load_json_objects(file_path):
    """loads a json file"""
    with open(file_path, 'r') as file:
        data = json.load(file)
    return data if isinstance(data, list) else [data]

def main():
    args = parse_arguments()

    json_file_path = args.json_file_path
    model_dir = args.model_dir
    db_dir = args.db_dir
    output_dir = args.output_dir
    input_json_type = args.input_json_type
    run_data_pipeline = args.run_data_pipeline
    run_inference = args.run_inference
    mmseqs2_binary_path = args.mmseqs2_binary_path
    mmseqs2_n_cpu = args.mmseqs2_n_cpu
    template_search = args.template_search
    custom_msa_database_path = args.custom_msa_database_path
    custom_template_fasta_path = args.custom_template_fasta_path
    custom_template_cif_dir = args.custom_template_cif_dir
    default_msa_database = args.default_msa_database    
    new_temp_file_path = None
    num_diffusion_samples = args.num_diffusion_samples
    
    script_dir = os.path.dirname(os.path.abspath(__file__))
    intermediate_script = os.path.join(script_dir, 'run_intermediate.py')
    child_env = os.environ.copy()
    child_env['PYTHONPATH'] = script_dir + os.pathsep + child_env.get('PYTHONPATH', '')
    
    #locates the file containing the input proteins. 
    processing_file = get_processing_file_path(json_file_path)

    #iterates over every protein in the list in the input file. 
    for individual_json in load_json_objects(json_file_path):
        protein_id = individual_json['name']
        output_dir_check = os.path.join(output_dir, individual_json['name'])
        output_lower_dir_check = os.path.join(output_dir, individual_json['name'].lower())
        
        #checks if the protein has already been processed.
        if os.path.isdir(output_dir_check) or os.path.isdir(output_lower_dir_check) or is_in_processing(processing_file, individual_json['name']):
            print(f"A model has already been generated for {individual_json['name']}")
            continue
        
        sequences = individual_json.get('sequences', [])
        contains_ligand = any('ligand' in seq for seq in sequences)
        print(f"Contains ligands: {contains_ligand}")

        #creates a temporary json file containing the information for the protein
        with tempfile.NamedTemporaryFile(mode='w', suffix='.json', delete=False) as temp_file:
            if input_json_type == 'server': 
                json.dump([individual_json], temp_file)
            else:
                json.dump(individual_json, temp_file)

            temp_file_path = temp_file.name 
        command = [
            sys.executable, intermediate_script,
            f"--json_path={temp_file_path}",
            f"--model_dir={model_dir}",
            f"--db_dir={db_dir}",
            f"--output_dir={output_dir}",
            f"--run_data_pipeline={run_data_pipeline}",
            f"--run_inference={run_inference}",
            f"--mmseqs2_binary_path={mmseqs2_binary_path}",
            f"--mmseqs2_n_cpu={mmseqs2_n_cpu}",
            f"--template_search={template_search}",
            f"--default_msa_database={','.join(default_msa_database) if isinstance(default_msa_database, list) else default_msa_database}",
            f"--num_diffusion_samples={num_diffusion_samples}"    
        ]
        
        if custom_msa_database_path is not None:
            command.append(f"--custom_msa_database_path={custom_msa_database_path}")
        if custom_template_fasta_path is not None:
            command.append(f"--custom_template_fasta_path={custom_template_fasta_path}")
        if custom_template_cif_dir is not None:
            command.append(f"--custom_template_cif_dir={custom_template_cif_dir}")

        try:
            add_to_processing(processing_file, individual_json['name'])
            
            # runs the command to generate the protein structures. 
            subprocess.run(command, check=True, cwd=script_dir, env=child_env)
            print(f"First model successfully generated for {individual_json['name']}")

            if contains_ligand:
                # runs the protein again if there are ligands or ions in the input information. 
                protein_folder = os.path.join(output_dir, protein_id.lower())
                data_json_path = os.path.join(protein_folder, f"{protein_id.lower()}_data.json")
                if os.path.exists(data_json_path):
                    with open(data_json_path, 'r') as data_file:
                        new_json = json.load(data_file)

                    new_json['name'] = f"{new_json['name']}_without_ligands"
                    new_sequences = [seq for seq in new_json.get('sequences', []) if 'ligand' not in seq]
                    new_json['sequences'] = new_sequences

                    with tempfile.NamedTemporaryFile(mode='w', suffix='.json', delete=False) as new_temp_file:
                        json.dump(new_json, new_temp_file) 
                        new_temp_file_path = new_temp_file.name

                    print(f"Generating a secondary model for {individual_json['name']}")

                    second_command = [
                        sys.executable, intermediate_script,
                        f"--json_path={new_temp_file_path}",
                        f"--model_dir={model_dir}",
                        f"--db_dir={db_dir}",
                        f"--output_dir={output_dir}",
                        f"--run_data_pipeline={run_data_pipeline}",
                        f"--run_inference={run_inference}",
                        f"--mmseqs2_binary_path={mmseqs2_binary_path}",
                        f"--mmseqs2_n_cpu={mmseqs2_n_cpu}",
                        f"--template_search={template_search}",
                        f"--default_msa_database={','.join(default_msa_database) if isinstance(default_msa_database, list) else default_msa_database}",
                        f"--num_diffusion_samples={num_diffusion_samples}"
                    ]
                    
                    if custom_msa_database_path is not None:
                        second_command.append(f"--custom_msa_database_path={custom_msa_database_path}")
                    if custom_template_fasta_path is not None:
                        second_command.append(f"--custom_template_fasta_path={custom_template_fasta_path}")
                    if custom_template_cif_dir is not None:
                        second_command.append(f"--custom_template_cif_dir={custom_template_cif_dir}")
            
                    # generates a secondary model for the protein without ligands or ions. 
                    subprocess.run(second_command, check=True, cwd=script_dir, env=child_env)
                    print(f"Second model successfully generated for {individual_json['name']}")
                    os.remove(new_temp_file_path)
        except subprocess.CalledProcessError as e:
            print(f"Error running the AlphaFold intermediary script for {individual_json['name']}: {e}")
        finally:
            # deletes any temporary files. 
            os.remove(temp_file_path)
            remove_from_processing(processing_file, individual_json['name'])
            if new_temp_file_path and os.path.exists(new_temp_file_path):
                 os.remove(new_temp_file_path)
                 
        # Note that the confidence json files will only be generated after the inference process.
        if contains_ligand & run_inference: 
            try:
                protein_folder = os.path.join(output_dir, protein_id.lower())
                protein_summary_path = os.path.join(protein_folder, f"{protein_id.lower()}_summary_confidences.json")
                without_ligand_folder = os.path.join(output_dir, f"{protein_id.lower()}_without_ligands")
                without_ligand_summary_path = os.path.join(without_ligand_folder, f"{protein_id.lower()}_without_ligands_summary_confidences.json")
            
                with open(protein_summary_path, 'r') as f:
                    protein_summary = json.load(f)
                protein_ranking_score = protein_summary.get('ranking_score', -1)
                print(f"With ligands score: {protein_ranking_score}")
             
                with open(without_ligand_summary_path, 'r') as f:
                    without_ligand_summary = json.load(f)
                without_ligand_ranking_score = without_ligand_summary.get('ranking_score', -1)
                print(f"Without ligands score: {without_ligand_ranking_score}")
                
                # Reverse both two folders (with ligands or without ligands)
                with_ligand_folder = os.path.join(output_dir, f"{protein_id.lower()}_with_ligands")
                os.makedirs(with_ligand_folder, exist_ok=True)
                
                for file in os.listdir(protein_folder):
                    old_path = os.path.join(protein_folder, file)
                    if os.path.isfile(old_path):
                        if protein_id.lower() in file:
                            new_file = file.replace(protein_id.lower(), f"{protein_id.lower()}_with_ligands")
                        else:
                            new_file = file
                        new_path = os.path.join(with_ligand_folder, new_file)
                        shutil.copy2(old_path, new_path)
                        
                    elif os.path.isdir(old_path):
                        shutil.copytree(old_path, os.path.join(with_ligand_folder, os.path.basename(old_path)))
                shutil.rmtree(protein_folder)
                                    
            except (FileNotFoundError, json.JSONDecodeError, KeyError) as e:
                print(f"Error comparing ranking scores: {e}")

if __name__ == "__main__":
    main()
