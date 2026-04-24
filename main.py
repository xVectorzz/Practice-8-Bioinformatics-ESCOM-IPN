import os
import numpy as np
import matplotlib.pyplot as plt
import Bio.PDB
import math

# --- CONFIGURATION ---
# IMPORTANT: Change this to the name of your downloaded model file (e.g., 'modelo_c9jpk5.pdb')
PDB_FILE_NAME = "model_02.pdb" 
CONTACT_THRESHOLD = 8.0  # Distance in Angstroms for Contact Map (common value is 8.0 Å)
# ---------------------

def load_structure(file_name):
    """Loads the protein structure from the specified PDB file."""
    if not os.path.exists(file_name):
        print(f"Error: The file '{file_name}' was not found. Please check the file name and path.")
        return None
    
    # The structure ID is arbitrary, 'MODEL' is used here.
    return Bio.PDB.PDBParser(QUIET=True).get_structure("MODEL", file_name)

def create_ramachandran_plot(structure, output_filename="ramachandran_plot.png"):
    """
    Extracts Phi/Psi angles and creates a Ramachandran Plot.
    """
    phi_list = []
    psi_list = []
    
    for model in structure:
        for chain in model:
            polypeptides = Bio.PDB.PPBuilder().build_peptides(chain)
            
            for poly in polypeptides:
                phi_psi = poly.get_phi_psi_list()
                
                for phi, psi in phi_psi:
                    if phi is not None and psi is not None:
                        # Convert radians to degrees
                        phi_list.append(np.degrees(phi))
                        psi_list.append(np.degrees(psi))

    if not phi_list:
        print("No Phi/Psi angles found for plotting.")
        return

    plt.figure(figsize=(8, 8))
    # Plot the calculated angles
    plt.plot(phi_list, psi_list, 'o', markersize=4, alpha=0.7, color='navy')
    
    # Setting up the plot boundaries and labels
    plt.title("Ramachandran Plot for " + structure.get_id())
    plt.xlabel('$\Phi$ Angle (degrees)')
    plt.ylabel('$\Psi$ Angle (degrees)')
    plt.xlim(-180, 180)
    plt.ylim(-180, 180)
    plt.xticks(np.arange(-180, 181, 60))
    plt.yticks(np.arange(-180, 181, 60))
    plt.grid(True, linestyle='--', alpha=0.4)
    plt.axhline(0, color='gray', linewidth=0.5)
    plt.axvline(0, color='gray', linewidth=0.5)
    
    # Note: Drawing the standard regions (Allowed/Favored) requires complex logic 
    # or external data, so only the points are plotted here.
    
    plt.savefig(output_filename)
    plt.close()
    print(f"Ramachandran Plot saved to {output_filename}")


def create_contact_map(structure, threshold, output_filename="contact_map.png"):
    """
    Calculates C-alpha distances and creates a binary contact map.
    """
    ca_coords = []
    
    # Collect coordinates of all C-alpha atoms in order
    for model in structure:
        for chain in model:
            for residue in chain:
                if 'CA' in residue:
                    ca_coords.append(residue['CA'].get_coord())
    
    if len(ca_coords) < 2:
        print("Not enough CA atoms to create a contact map.")
        return
    
    coords_array = np.array(ca_coords)
    num_residues = coords_array.shape[0]
    
    # Calculate all-vs-all distances using NumPy broadcasting for speed
    diff = coords_array[:, np.newaxis, :] - coords_array[np.newaxis, :, :]
    distance_matrix = np.sqrt(np.sum(diff**2, axis=2))
    
    # Create the contact map (True if distance < threshold)
    contact_map = (distance_matrix < threshold)
    
    # Mask out the diagonal and nearest neighbors (e.g., residues i to i+3)
    # because they are always close due to backbone connectivity.
    for i in range(num_residues):
        for j in range(max(0, i-4), min(num_residues, i+5)): # Exclude |i-j| <= 4
            contact_map[i, j] = False

    plt.figure(figsize=(10, 10))
    plt.imshow(contact_map, cmap='binary', interpolation='none') # 'binary' is a good colormap for contact maps
    
    plt.title(f"C-alpha Contact Map (Threshold: {threshold} Å)")
    plt.xlabel("Residue Index")
    plt.ylabel("Residue Index")
    plt.colorbar(label=f'Contact (< {threshold} Å)')
    
    plt.savefig(output_filename)
    plt.close()
    print(f"Contact Map saved to {output_filename}")


if __name__ == "__main__":
    
    # 1. Load the structure
    myStructure = load_structure(PDB_FILE_NAME)

    if myStructure:
        print(f"Structure '{PDB_FILE_NAME}' loaded successfully.")
        
        # 2. Create Ramachandran Plot
        create_ramachandran_plot(myStructure, "ramachandran_plot2.png")
        
        # 3. Create Contact Map
        create_contact_map(myStructure, CONTACT_THRESHOLD, "contact_map2.png")