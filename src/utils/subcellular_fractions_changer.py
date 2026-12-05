# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Module: subcellular_fractions_changer

Purpose: Modify the subcellular protein fractions in parameters.xml
Inputs:
    - model_path: Path to the model directory
    - fraction_sec: Secretion fraction (e.g., 0.1 for 10%)
    - fraction_membrane: Membrane fraction (e.g., 0.2 for 20%)
    - fraction_cytoplasm: Cytoplasm fraction (e.g., 0.7 for 70%)

Note: The three fractions must sum to 1.0
"""

import os
import shutil
import xml.etree.ElementTree as ET
from typing import Optional, Tuple


class SubcellularFractionsChanger:
    """
    A class to modify subcellular protein fractions in RBA model parameters.xml
    
    Usage:
        changer = SubcellularFractionsChanger(model_path)
        changer.set_fractions(sec=0.1, membrane=0.2, cytoplasm=0.7)
        changer.apply()
        # ... run simulation ...
        changer.restore()  # Restore original values
    """
    
    def __init__(self, model_path: str, auto_backup: bool = True):
        """
        Initialize the fraction changer.
        
        Parameters:
        -----------
        model_path : str
            Path to the model directory (contains 'model/parameters.xml')
        auto_backup : bool
            Automatically create a backup of the original file
        """
        self.model_path = model_path
        self.params_file = os.path.join(model_path, 'model', 'parameters.xml')
        self.backup_file = os.path.join(model_path, 'model', 'parameters.xml.original')
        self.auto_backup = auto_backup
        
        # Store current fractions
        self.current_fractions = {
            'sec': None,
            'membrane': None,
            'cytoplasm': None
        }
        
        # Store original fractions (for restoration)
        self.original_fractions = {
            'sec': None,
            'membrane': None,
            'cytoplasm': None
        }
        
        # Check if parameters.xml exists
        if not os.path.exists(self.params_file):
            raise FileNotFoundError(f"parameters.xml not found at: {self.params_file}")
        
        # Load the original values
        self._load_original_values()
        
        # Create backup if requested and if it doesn't exist
        if auto_backup and not os.path.exists(self.backup_file):
            self._create_backup()
    
    def _load_original_values(self) -> None:
        """Load the original fraction values from parameters.xml."""
        tree = ET.parse(self.params_file)
        root = tree.getroot()
        
        for func in root.findall('.//function'):
            func_id = func.get('id')
            if func_id == 'fraction_protein_Secreted':
                for param in func.findall('.//parameter'):
                    if param.get('id') == 'CONSTANT':
                        self.original_fractions['sec'] = float(param.get('value'))
            elif func_id == 'fraction_protein_Cytoplasm':
                for param in func.findall('.//parameter'):
                    if param.get('id') == 'CONSTANT':
                        self.original_fractions['cytoplasm'] = float(param.get('value'))
    
    def _create_backup(self) -> None:
        """Create a backup of the original parameters.xml."""
        shutil.copy2(self.params_file, self.backup_file)
        print(f"✓ Backup created: {self.backup_file}")
    
    def set_fractions(self, 
                      sec: Optional[float] = None,
                      membrane: Optional[float] = None,
                      cytoplasm: Optional[float] = None) -> Tuple[float, float, float]:
        """
        Set the subcellular fractions.
        
        Parameters:
        -----------
        sec : float, optional
            Secretion fraction (0-1)
        membrane : float, optional
            Membrane fraction (0-1)
        cytoplasm : float, optional
            Cytoplasm fraction (0-1)
        
        Returns:
        --------
        tuple: (sec, membrane, cytoplasm) with the final values
        
        Raises:
        -------
        ValueError: If fractions sum to more than 1.0
        """
        # Store the requested values
        if sec is not None:
            self.current_fractions['sec'] = sec
        if membrane is not None:
            self.current_fractions['membrane'] = membrane
        if cytoplasm is not None:
            self.current_fractions['cytoplasm'] = cytoplasm
        
        # If some values are not provided, use original or calculate
        if self.current_fractions['sec'] is None:
            self.current_fractions['sec'] = self.original_fractions.get('sec', 0.1)
        if self.current_fractions['membrane'] is None:
            self.current_fractions['membrane'] = self.original_fractions.get('membrane', 0.2)
        if self.current_fractions['cytoplasm'] is None:
            # Calculate cytoplasm to make sum = 1
            self.current_fractions['cytoplasm'] = (
                1.0 
                - self.current_fractions['sec'] 
                - self.current_fractions['membrane']
            )
        
        # Check the sum
        total = (self.current_fractions['sec'] + 
                self.current_fractions['membrane'] + 
                self.current_fractions['cytoplasm'])
        
        # If sum > 1.0, raise error (cannot continue)
        if total > 1.0:
            raise ValueError(
                f"Fractions sum to {total:.4f}, which is greater than 1.0!\n"
                f"  sec={self.current_fractions['sec']:.4f}, "
                f"membrane={self.current_fractions['membrane']:.4f}, "
                f"cytoplasm={self.current_fractions['cytoplasm']:.4f}\n"
                f"  Please adjust fractions so they sum to exactly 1.0"
            )
        
        # If sum < 1.0, print warning
        if total < 1.0:
            print(f"⚠️  Warning: Fractions sum to {total:.4f}, which is less than 1.0")
            print(f"     sec={self.current_fractions['sec']:.4f}, "
                  f"membrane={self.current_fractions['membrane']:.4f}, "
                  f"cytoplasm={self.current_fractions['cytoplasm']:.4f}")
        
        return (self.current_fractions['sec'], 
                self.current_fractions['membrane'], 
                self.current_fractions['cytoplasm'])
    
    def apply(self) -> bool:
        """
        Apply the current fractions to parameters.xml.
        
        Returns:
        --------
        bool: True if successful, False otherwise
        """
        if any(v is None for v in self.current_fractions.values()):
            raise ValueError("All fractions must be set before applying.")
        
        # Final check before applying
        total = (self.current_fractions['sec'] + 
                self.current_fractions['membrane'] + 
                self.current_fractions['cytoplasm'])
        
        # If sum > 1.0, cannot apply
        if total > 1.0:
            raise ValueError(
                f"Cannot apply: fractions sum to {total:.4f} (> 1.0)\n"
                f"  sec={self.current_fractions['sec']:.4f}, "
                f"membrane={self.current_fractions['membrane']:.4f}, "
                f"cytoplasm={self.current_fractions['cytoplasm']:.4f}"
            )
        
        try:
            tree = ET.parse(self.params_file)
            root = tree.getroot()
            
            for func in root.findall('.//function'):
                func_id = func.get('id')
                
                if func_id == 'fraction_protein_Secreted':
                    for param in func.findall('.//parameter'):
                        if param.get('id') == 'CONSTANT':
                            param.set('value', str(self.current_fractions['sec']))
                
                elif func_id == 'fraction_protein_Cytoplasm':
                    for param in func.findall('.//parameter'):
                        if param.get('id') == 'CONSTANT':
                            param.set('value', str(self.current_fractions['cytoplasm']))
            
            tree.write(self.params_file, encoding='utf-8', xml_declaration=True)
            return True
            
        except Exception as e:
            print(f"❌ Error applying fractions: {e}")
            return False
    
    def restore(self) -> bool:
        """
        Restore the original fractions from backup.
        
        Returns:
        --------
        bool: True if successful, False otherwise
        """
        if os.path.exists(self.backup_file):
            shutil.copy2(self.backup_file, self.params_file)
            self._load_original_values()
            print("✓ Original fractions restored")
            return True
        else:
            print("⚠️  No backup file found")
            return False
    
    def get_current_fractions(self) -> dict:
        """Get the current fraction values."""
        return self.current_fractions.copy()
    
    def get_original_fractions(self) -> dict:
        """Get the original fraction values."""
        return self.original_fractions.copy()
    
    def __enter__(self):
        """Context manager entry."""
        return self
    
    def __exit__(self, exc_type, exc_val, exc_tb):
        """Context manager exit - restore original values."""
        if self.auto_backup:
            self.restore()
    
    def __repr__(self) -> str:
        return (f"SubcellularFractionsChanger(\n"
                f"  model_path='{self.model_path}',\n"
                f"  current: sec={self.current_fractions['sec']:.3f}, "
                f"membrane={self.current_fractions['membrane']:.3f}, "
                f"cytoplasm={self.current_fractions['cytoplasm']:.3f}\n"
                f")")


