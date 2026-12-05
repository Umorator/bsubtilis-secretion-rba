# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Module: amino_acid_supplementation

Purpose: Modify the amino acid supplementation in medium.tsv
Inputs:
    - model_path: Path to the model directory
    - amino_acid: Amino acid to supplement (e.g., 'lys', 'gly', 'met')
    - concentration: Concentration to set (default: 10)
    
Note: All other amino acids are set to 0
"""

import os
import time
import pandas as pd
from typing import Optional


class AminoAcidSupplementation:
    """
    A class to modify amino acid supplementation in RBA model medium.tsv
    
    Usage:
        supp = AminoAcidSupplementation(model_path)
        supp.set_supplementation('lys', concentration=10)
        supp.apply()
        # ... run simulation ...
        supp.reset()  # Reset to no supplementation (all amino acids = 0)
    """
    
    # Amino acid to metabolite mapping
    AA_TO_METABOLITE = {
        'ala': 'M_ala', 'arg': 'M_arg', 'asn': 'M_asn', 'asp': 'M_asp',
        'cys': 'M_cys', 'gln': 'M_gln', 'glu': 'M_glu', 'gly': 'M_gly',
        'his': 'M_his', 'ile': 'M_ile', 'leu': 'M_leu', 'lys': 'M_lys',
        'met': 'M_met', 'phe': 'M_phe', 'pro': 'M_pro', 'ser': 'M_ser',
        'thr': 'M_thr', 'trp': 'M_trp', 'tyr': 'M_tyr', 'val': 'M_val'
    }
    
    ALL_AMINO_ACIDS = list(AA_TO_METABOLITE.keys())
    
    def __init__(self, model_path: str, auto_backup: bool = True):
        """
        Initialize the amino acid supplementation changer.
        
        Parameters:
        -----------
        model_path : str
            Path to the model directory (contains 'model/medium.tsv')
        auto_backup : bool
            Automatically create a backup of the original file
        """
        self.model_path = model_path
        self.medium_file = os.path.join(model_path, 'model', 'medium.tsv')
        self.backup_file = os.path.join(model_path, 'model', 'medium.tsv.original')
        self.auto_backup = auto_backup
        
        # Store current supplementation
        self.current_supplement = None
        self.current_concentration = None
        
        # Store original state
        self.original_state = None
        
        # Check if medium.tsv exists
        if not os.path.exists(self.medium_file):
            raise FileNotFoundError(f"medium.tsv not found at: {self.medium_file}")
        
        # Load the original state
        self._load_original_state()
        
        # Create backup if requested and if it doesn't exist
        if auto_backup and not os.path.exists(self.backup_file):
            self._create_backup()
    
    def _load_original_state(self) -> None:
        """Load the original medium.tsv state."""
        try:
            encodings = ['utf-8', 'latin-1', 'cp1252', 'iso-8859-1']
            df = None
            
            for encoding in encodings:
                try:
                    df = pd.read_csv(self.medium_file, sep='\t', encoding=encoding)
                    break
                except:
                    continue
            
            if df is None:
                raise ValueError("Could not read medium.tsv with any encoding")
            
            # Store the original DataFrame
            self.original_state = df.copy()
            
            # Store current supplementation (find any non-zero amino acid)
            for aa, metabolite in self.AA_TO_METABOLITE.items():
                if metabolite in df['Metabolite'].values:
                    conc = df.loc[df['Metabolite'] == metabolite, 'Concentration'].values[0]
                    if conc > 0:
                        self.current_supplement = aa
                        self.current_concentration = conc
                        break
            
        except Exception as e:
            raise ValueError(f"Error loading medium.tsv: {e}")
    
    def _create_backup(self) -> None:
        """Create a backup of the original medium.tsv."""
        import shutil
        shutil.copy2(self.medium_file, self.backup_file)
        print(f"✓ Backup created: {self.backup_file}")
    
    def set_supplementation(self, 
                           amino_acid: Optional[str] = None, 
                           concentration: float = 10.0) -> str:
        """
        Set the amino acid supplementation.
        
        Parameters:
        -----------
        amino_acid : str or None
            Amino acid to supplement (e.g., 'lys', 'gly', 'met')
            If None, set all amino acids to 0 (no supplementation)
        concentration : float
            Concentration to set for the supplemented amino acid (default: 10)
        
        Returns:
        --------
        str: The amino acid being supplemented (or 'None' for no supplementation)
        
        Raises:
        -------
        ValueError: If amino_acid is not a valid amino acid
        """
        # Validate amino acid
        if amino_acid is not None:
            if amino_acid not in self.AA_TO_METABOLITE:
                raise ValueError(
                    f"Invalid amino acid: {amino_acid}. "
                    f"Valid options: {', '.join(self.ALL_AMINO_ACIDS)}"
                )
        
        # Validate concentration
        if concentration < 0:
            raise ValueError(f"Concentration cannot be negative: {concentration}")
        
        # Store the supplementation
        self.current_supplement = amino_acid
        self.current_concentration = concentration if amino_acid is not None else 0
        
        if amino_acid:
            print(f"✓ Supplementation set: {amino_acid.upper()} at {concentration} mM")
        else:
            print(f"✓ Supplementation set: NONE (all amino acids = 0)")
        
        return self.current_supplement
    
    def apply(self) -> bool:
        """
        Apply the current supplementation to medium.tsv.
        
        Returns:
        --------
        bool: True if successful, False otherwise
        """
        try:
            # Start with original state
            df = self.original_state.copy()
            
            # Set all amino acids to 0
            for aa, metabolite in self.AA_TO_METABOLITE.items():
                if metabolite in df['Metabolite'].values:
                    df.loc[df['Metabolite'] == metabolite, 'Concentration'] = 0
            
            # If supplement is specified, set that amino acid
            if self.current_supplement is not None:
                metabolite = self.AA_TO_METABOLITE[self.current_supplement]
                if metabolite in df['Metabolite'].values:
                    df.loc[df['Metabolite'] == metabolite, 'Concentration'] = self.current_concentration
            
            # Write back to file
            df.to_csv(self.medium_file, sep='\t', index=False, encoding='utf-8')
            
            # Force file to be written to disk
            with open(self.medium_file, 'a') as f:
                f.flush()
                os.fsync(f.fileno())
            
            time.sleep(0.2)
            return True
            
        except Exception as e:
            print(f"❌ Error applying supplementation: {e}")
            return False
    
    def reset(self) -> bool:
        """
        Reset to no supplementation (all amino acids = 0).
        
        Returns:
        --------
        bool: True if successful, False otherwise
        """
        self.set_supplementation(None, 0)
        return self.apply()
    
    def restore(self) -> bool:
        """
        Restore the original medium.tsv from backup.
        
        Returns:
        --------
        bool: True if successful, False otherwise
        """
        import shutil
        
        if os.path.exists(self.backup_file):
            shutil.copy2(self.backup_file, self.medium_file)
            self._load_original_state()
            print("✓ Original medium.tsv restored")
            return True
        else:
            print("⚠️  No backup file found")
            return False
    
    def verify(self) -> bool:
        """
        Verify that the medium.tsv has the correct supplementation.
        
        Returns:
        --------
        bool: True if verified correctly, False otherwise
        """
        try:
            df = pd.read_csv(self.medium_file, sep='\t', encoding='latin-1')
            
            # Check all amino acids
            for aa, metabolite in self.AA_TO_METABOLITE.items():
                if metabolite in df['Metabolite'].values:
                    conc = df.loc[df['Metabolite'] == metabolite, 'Concentration'].values[0]
                    
                    if self.current_supplement and aa == self.current_supplement:
                        if abs(conc - self.current_concentration) > 1e-6:
                            return False
                    else:
                        if abs(conc - 0) > 1e-6:
                            return False
            return True
            
        except Exception:
            return False
    
    def get_current_supplementation(self) -> dict:
        """
        Get the current supplementation state.
        
        Returns:
        --------
        dict: {'amino_acid': str or None, 'concentration': float}
        """
        return {
            'amino_acid': self.current_supplement,
            'concentration': self.current_concentration
        }
    
    def get_original_state(self) -> dict:
        """Get the original state."""
        # Find original supplementation
        original_supplement = None
        original_concentration = 0
        
        if self.original_state is not None:
            for aa, metabolite in self.AA_TO_METABOLITE.items():
                if metabolite in self.original_state['Metabolite'].values:
                    conc = self.original_state.loc[
                        self.original_state['Metabolite'] == metabolite, 
                        'Concentration'
                    ].values[0]
                    if conc > 0:
                        original_supplement = aa
                        original_concentration = conc
                        break
        
        return {
            'amino_acid': original_supplement,
            'concentration': original_concentration
        }
    
    def __enter__(self):
        """Context manager entry."""
        return self
    
    def __exit__(self, exc_type, exc_val, exc_tb):
        """Context manager exit - restore original values."""
        if self.auto_backup:
            self.restore()
    
    def __repr__(self) -> str:
        return (f"AminoAcidSupplementation(\n"
                f"  model_path='{self.model_path}',\n"
                f"  current: {self.current_supplement.upper() if self.current_supplement else 'NONE'} "
                f"at {self.current_concentration} mM\n"
                f")")


# ============================================
# EXAMPLE USAGE
# ============================================

if __name__ == "__main__":
    model_path = _rp(r"M_Lys")
    
    # Example 1: Basic usage - supplement lysine
    print("="*80)
    print("EXAMPLE 1: Supplement Lysine")
    print("="*80)
    
    supp = AminoAcidSupplementation(model_path)
    print(f"Original: {supp.get_original_state()}")
    
    supp.set_supplementation('lys', concentration=10)
    supp.apply()
    print(f"Current: {supp.get_current_supplementation()}")
    
    # Verify
    if supp.verify():
        print("✓ Verification passed")
    else:
        print("✗ Verification failed")
    
    # Reset
    supp.reset()
    print(f"Reset to: {supp.get_current_supplementation()}")
    
    # Example 2: Context manager (auto-restore)
    print("\n" + "="*80)
    print("EXAMPLE 2: Context Manager (Auto-Restore)")
    print("="*80)
    
    with AminoAcidSupplementation(model_path) as supp:
        supp.set_supplementation('gly', concentration=5)
        supp.apply()
        print(f"Inside context: {supp.get_current_supplementation()}")
    
    # After context, should be restored
    restored = AminoAcidSupplementation(model_path)
    print(f"After context: {restored.get_current_supplementation()}")
    
    # Example 3: No supplementation
    print("\n" + "="*80)
    print("EXAMPLE 3: No Supplementation")
    print("="*80)
    
    supp = AminoAcidSupplementation(model_path)
    supp.set_supplementation(None)
    supp.apply()
    print(f"Set to: {supp.get_current_supplementation()}")
    supp.restore()
    
    # Example 4: Invalid amino acid (should raise error)
    print("\n" + "="*80)
    print("EXAMPLE 4: Invalid Amino Acid (Should Raise Error)")
    print("="*80)
    
    try:
        supp.set_supplementation('invalid_aa')
        print("❌ Should have raised an error but didn't!")
    except ValueError as e:
        print(f"✓ Correctly caught error: {e}")