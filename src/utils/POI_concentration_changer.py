# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Module: modify_POI_concentration

Purpose: Modify the homopolypeptide (POI) concentration in parameters.xml
Inputs:
    - model_path: Path to the model directory
    - poi_value: The new homopolypeptide concentration value (e.g., 0.001, 0.01)
    
Note: The homopolypeptide value is found under function id="homopolypeptide"
      as a CONSTANT parameter
"""

import os
import shutil
import xml.etree.ElementTree as ET
from typing import Optional, Tuple


class POIConcentrationChanger:
    """
    A class to modify the homopolypeptide (POI) concentration in RBA model parameters.xml
    
    Usage:
        changer = POIConcentrationChanger(model_path)
        changer.set_poi(0.01)
        changer.apply()
        # ... run simulation ...
        changer.restore()  # Restore original value
    """
    
    def __init__(self, model_path: str, auto_backup: bool = True):
        """
        Initialize the POI concentration changer.
        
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
        
        # Store current POI value
        self.current_poi = None
        
        # Store original POI value (for restoration)
        self.original_poi = None
        
        # Check if parameters.xml exists
        if not os.path.exists(self.params_file):
            raise FileNotFoundError(f"parameters.xml not found at: {self.params_file}")
        
        # Load the original value
        self._load_original_value()
        
        # Create backup if requested and if it doesn't exist
        if auto_backup and not os.path.exists(self.backup_file):
            self._create_backup()
    
    def _load_original_value(self) -> None:
        """Load the original homopolypeptide value from parameters.xml."""
        tree = ET.parse(self.params_file)
        root = tree.getroot()
        
        for func in root.findall('.//function'):
            func_id = func.get('id')
            if func_id == 'homopolypeptide':
                for param in func.findall('.//parameter'):
                    if param.get('id') == 'CONSTANT':
                        self.original_poi = float(param.get('value'))
                        break
        
        if self.original_poi is None:
            raise ValueError("Could not find homopolypeptide function in parameters.xml")
    
    def _create_backup(self) -> None:
        """Create a backup of the original parameters.xml."""
        shutil.copy2(self.params_file, self.backup_file)
        print(f"✓ Backup created: {self.backup_file}")
    
    def set_poi(self, poi_value: float, validate: bool = True) -> float:
        """
        Set the homopolypeptide concentration.
        
        Parameters:
        -----------
        poi_value : float
            The new homopolypeptide concentration value
        validate : bool
            If True, check that value is non-negative
        
        Returns:
        --------
        float: The new POI value
        
        Raises:
        -------
        ValueError: If poi_value is negative and validate is True
        """
        # Validate
        if validate and poi_value < 0:
            raise ValueError(
                f"POI concentration cannot be negative. Got: {poi_value}"
            )
        
        # Store the value
        self.current_poi = poi_value
        
        print(f"✓ POI set to: {poi_value:.6f}")
        
        return self.current_poi
    
    def apply(self) -> bool:
        """
        Apply the current POI value to parameters.xml.
        
        Returns:
        --------
        bool: True if successful, False otherwise
        """
        if self.current_poi is None:
            raise ValueError("POI value must be set before applying.")
        
        try:
            tree = ET.parse(self.params_file)
            root = tree.getroot()
            
            for func in root.findall('.//function'):
                func_id = func.get('id')
                if func_id == 'homopolypeptide':
                    for param in func.findall('.//parameter'):
                        if param.get('id') == 'CONSTANT':
                            param.set('value', str(self.current_poi))
                            break
                    break
            
            tree.write(self.params_file, encoding='utf-8', xml_declaration=True)
            return True
            
        except Exception as e:
            print(f"❌ Error applying POI concentration: {e}")
            return False
    
    def restore(self) -> bool:
        """
        Restore the original POI value from backup.
        
        Returns:
        --------
        bool: True if successful, False otherwise
        """
        if os.path.exists(self.backup_file):
            shutil.copy2(self.backup_file, self.params_file)
            self._load_original_value()
            print("✓ Original POI value restored")
            return True
        else:
            print("⚠️  No backup file found")
            return False
    
    def get_current_poi(self) -> Optional[float]:
        """Get the current POI value."""
        return self.current_poi
    
    def get_original_poi(self) -> Optional[float]:
        """Get the original POI value."""
        return self.original_poi
    
    def __enter__(self):
        """Context manager entry."""
        return self
    
    def __exit__(self, exc_type, exc_val, exc_tb):
        """Context manager exit - restore original values."""
        if self.auto_backup:
            self.restore()
    
    def __repr__(self) -> str:
        return (f"POIConcentrationChanger(\n"
                f"  model_path='{self.model_path}',\n"
                f"  current_poi={self.current_poi}\n"
                f"  original_poi={self.original_poi}\n"
                f")")


# ============================================
# EXAMPLE USAGE
# ============================================

if __name__ == "__main__":
    model_path = _rp(r"M_Lys")
    
    # Example 1: Basic usage
    print("="*80)
    print("EXAMPLE 1: Basic Usage")
    print("="*80)
    
    changer = POIConcentrationChanger(model_path)
    print(f"Original POI: {changer.original_poi}")
    
    # Set new POI value
    changer.set_poi(0.01)
    changer.apply()
    print(f"Applied POI: {changer.current_poi}")
    
    # Restore original
    changer.restore()
    
    # Example 2: Context manager (auto-restore)
    print("\n" + "="*80)
    print("EXAMPLE 2: Context Manager (Auto-Restore)")
    print("="*80)
    
    with POIConcentrationChanger(model_path) as changer:
        print(f"Before: {changer.original_poi}")
        changer.set_poi(0.02)
        changer.apply()
        print(f"Inside: {changer.current_poi}")
    
    # After context, should be restored
    restored_changer = POIConcentrationChanger(model_path)
    print(f"After context (should be original): {restored_changer.original_poi}")
    
    # Example 3: Sweep through POI values
    print("\n" + "="*80)
    print("EXAMPLE 3: Sweep Through POI Values")
    print("="*80)
    
    poi_values = [0.001, 0.005, 0.01, 0.02, 0.05]
    
    changer = POIConcentrationChanger(model_path)
    
    for poi in poi_values:
        changer.set_poi(poi)
        changer.apply()
        print(f"Testing POI = {poi}")
        # Run simulation here...
    
    changer.restore()