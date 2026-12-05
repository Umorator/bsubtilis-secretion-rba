# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Module: homopolypeptide_builder.py

Purpose: Build a homopolypeptide in proteins.xml by setting the stoichiometry
         of a specific amino acid to 320 and all others to 0, OR set custom
         composition with multiple amino acids.
"""

import os
import shutil
import xml.etree.ElementTree as ET
from typing import Optional, Dict
import re


class HomopolypeptideBuilder:
    """
    A class to modify the homopolypeptide composition in proteins.xml
    """
    
    AA_NAMES = {
        'A': 'Alanine', 'C': 'Cysteine', 'D': 'Aspartic Acid', 'E': 'Glutamic Acid',
        'F': 'Phenylalanine', 'G': 'Glycine', 'H': 'Histidine', 'I': 'Isoleucine',
        'K': 'Lysine', 'L': 'Leucine', 'M': 'Methionine', 'N': 'Asparagine',
        'P': 'Proline', 'Q': 'Glutamine', 'R': 'Arginine', 'S': 'Serine',
        'T': 'Threonine', 'V': 'Valine', 'W': 'Tryptophan', 'Y': 'Tyrosine'
    }
    
    ALL_AMINO_ACIDS = list(AA_NAMES.keys())
    
    def __init__(self, model_path: str, auto_backup: bool = True):
        self.model_path = model_path
        # Try both possible locations for proteins.xml
        self.proteins_file = os.path.join(model_path, 'proteins.xml')
        if not os.path.exists(self.proteins_file):
            self.proteins_file = os.path.join(model_path, 'model', 'proteins.xml')
        
        self.backup_file = self.proteins_file + '.original'
        self.auto_backup = auto_backup
        
        self.current_composition = {}
        self.current_amino_acid = None
        self.current_length = None
        self.current_compartment = None
        self.original_composition = {}
        self.original_compartment = None
        
        if not os.path.exists(self.proteins_file):
            raise FileNotFoundError(f"proteins.xml not found at: {self.proteins_file}")
        
        self._load_original_state()
        
        if auto_backup and not os.path.exists(self.backup_file):
            self._create_backup()
    
    def _load_original_state(self) -> None:
        """Load the original homopolypeptide composition from proteins.xml."""
        try:
            tree = ET.parse(self.proteins_file)
            root = tree.getroot()
            
            for macromolecule in root.findall('.//macromolecule'):
                if macromolecule.get('id') == 'homopolypeptide_loc_Cytoplasm':
                    self.original_compartment = macromolecule.get('compartment')
                    self.current_compartment = self.original_compartment
                    
                    # Find component references - they might be directly under macromolecule
                    # or wrapped in a <composition> element
                    comp_refs = macromolecule.findall('.//componentReference')
                    
                    for comp_ref in comp_refs:
                        comp_id = comp_ref.get('component')
                        stoich = float(comp_ref.get('stoichiometry'))
                        self.original_composition[comp_id] = stoich
                        self.current_composition[comp_id] = stoich
                    
                    for aa in self.ALL_AMINO_ACIDS:
                        if aa in self.current_composition and self.current_composition[aa] > 0:
                            self.current_amino_acid = aa
                            self.current_length = self.current_composition[aa]
                            break
                    return
            
            raise ValueError("Could not find homopolypeptide_loc_Cytoplasm")
        except ET.ParseError as e:
            raise ValueError(f"Error parsing proteins.xml: {e}")
    
    def _create_backup(self) -> None:
        shutil.copy2(self.proteins_file, self.backup_file)
        print(f"✓ Backup created: {self.backup_file}")
    
    def set_homopolypeptide(self, amino_acid: str, length: int = 320,
                           compartment: Optional[str] = None) -> Dict[str, float]:
        if amino_acid not in self.ALL_AMINO_ACIDS:
            raise ValueError(f"Invalid amino acid: {amino_acid}")
        if length <= 0:
            raise ValueError(f"Length must be positive. Got: {length}")
        
        new_composition = {aa: 0.0 for aa in self.ALL_AMINO_ACIDS}
        new_composition[amino_acid] = float(length)
        
        self.current_composition = new_composition
        self.current_amino_acid = amino_acid
        self.current_length = length
        
        if compartment is not None:
            self.current_compartment = compartment
        
        print(f"✓ Homopolypeptide set: {length}x {self.AA_NAMES[amino_acid]} ({amino_acid})")
        return self.current_composition
    
    def set_composition(self, composition: Dict[str, float], 
                       length: Optional[int] = None,
                       compartment: Optional[str] = None) -> Dict[str, float]:
        """
        Set a custom composition with multiple amino acids.
        
        Args:
            composition: Dictionary with amino acid one-letter codes as keys and fractions/counts as values
            length: Total length (if None, uses sum of composition values)
            compartment: Compartment name (if None, keeps current)
        
        Returns:
            The set composition with stoichiometry values
        """
        # Validate amino acids
        for aa in composition.keys():
            if aa not in self.ALL_AMINO_ACIDS:
                raise ValueError(f"Invalid amino acid: {aa}")
        
        # Convert fractions to stoichiometry
        stoich = {}
        total_fraction = sum(composition.values())
        
        if length is None:
            if self.current_length is not None:
                length = self.current_length
            else:
                length = 320  # Default length
        
        # If values look like fractions, convert to counts
        if all(v < 1 for v in composition.values()) and total_fraction > 0:
            remaining = length
            for aa, frac in sorted(composition.items(), key=lambda x: x[1], reverse=True):
                if frac > 0:
                    count = int(round((frac / total_fraction) * length))
                    if count > 0:
                        stoich[aa] = count
                        remaining -= count
            
            # Adjust for rounding errors
            if remaining != 0 and stoich:
                most_abundant = max(stoich.items(), key=lambda x: x[1])[0]
                stoich[most_abundant] += remaining
        else:
            # Values are already counts
            for aa, count in composition.items():
                if count > 0:
                    stoich[aa] = int(round(count))
        
        # Ensure all amino acids are represented
        for aa in self.ALL_AMINO_ACIDS:
            if aa not in stoich:
                stoich[aa] = 0
        
        self.current_composition = stoich
        self.current_length = sum(stoich.values())
        self.current_amino_acid = None
        
        if compartment is not None:
            self.current_compartment = compartment
        
        print(f"✓ Protein composition set: {self.current_length} residues total")
        print(f"  Composition:")
        for aa, count in sorted(stoich.items(), key=lambda x: x[1], reverse=True):
            if count > 0:
                frac = count / self.current_length
                print(f"    {aa} ({self.AA_NAMES[aa]}): {count} ({frac*100:.2f}%)")
        
        return self.current_composition
    
    def apply(self) -> bool:
        """Apply the current composition to proteins.xml."""
        if not self.current_composition:
            raise ValueError("Composition must be set before applying.")
        
        try:
            # Read the file as text to preserve formatting
            with open(self.proteins_file, 'r', encoding='utf-8') as f:
                content = f.read()
            
            # Pattern to find the homopolypeptide macromolecule
            # This handles both cases: with or without <composition> wrapper
            pattern = r'(<macromolecule id="homopolypeptide_loc_Cytoplasm".*?>)(.*?)(</macromolecule>)'
            
            def replace_composition(match):
                opening = match.group(1)
                body = match.group(2)
                closing = match.group(3)
                
                # Update compartment if needed
                if self.current_compartment is not None:
                    opening = re.sub(r'compartment="[^"]*"', 
                                   f'compartment="{self.current_compartment}"', 
                                   opening)
                
                # Check if there's a <composition> wrapper
                composition_match = re.search(r'<composition>.*?</composition>', body, re.DOTALL)
                
                if composition_match:
                    # There's a <composition> wrapper - update inside it
                    composition_content = composition_match.group(0)
                    
                    # For each amino acid, update the stoichiometry
                    for aa in self.ALL_AMINO_ACIDS:
                        aa_pattern = f'<componentReference component="{aa}" stoichiometry="[^"]*"'
                        replacement = f'<componentReference component="{aa}" stoichiometry="{self.current_composition[aa]}"'
                        composition_content = re.sub(aa_pattern, replacement, composition_content)
                    
                    # Replace the old composition content with the updated one
                    body = re.sub(r'<composition>.*?</composition>', composition_content, body, flags=re.DOTALL)
                else:
                    # No <composition> wrapper - update component references directly
                    for aa in self.ALL_AMINO_ACIDS:
                        aa_pattern = f'<componentReference component="{aa}" stoichiometry="[^"]*"'
                        replacement = f'<componentReference component="{aa}" stoichiometry="{self.current_composition[aa]}"'
                        body = re.sub(aa_pattern, replacement, body)
                
                return opening + body + closing
            
            # Apply the replacement
            new_content = re.sub(pattern, replace_composition, content, flags=re.DOTALL)
            
            # Write back
            with open(self.proteins_file, 'w', encoding='utf-8') as f:
                f.write(new_content)
            
            # Reload the state to verify
            self._load_original_state()
            
            return True
            
        except Exception as e:
            print(f"❌ Error applying composition: {e}")
            import traceback
            traceback.print_exc()
            return False
    
    def restore(self) -> bool:
        if os.path.exists(self.backup_file):
            shutil.copy2(self.backup_file, self.proteins_file)
            self._load_original_state()
            print("✓ Original composition restored")
            return True
        else:
            print("⚠️  No backup file found")
            return False
    
    def get_current_composition(self) -> dict:
        return self.current_composition.copy()
    
    def get_current_amino_acid(self) -> Optional[str]:
        return self.current_amino_acid
    
    def get_current_length(self) -> Optional[int]:
        return self.current_length
    
    def get_current_compartment(self) -> Optional[str]:
        return self.current_compartment
    
    def __enter__(self):
        return self
    
    def __exit__(self, exc_type, exc_val, exc_tb):
        if self.auto_backup:
            self.restore()