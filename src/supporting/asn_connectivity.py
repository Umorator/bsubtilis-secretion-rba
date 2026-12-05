# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

import rba
import numpy as np
import pandas as pd
from scipy.sparse import lil_matrix
import os

# ============================================
# 0. PATHS
# ============================================
model_path = _rp(r"data\M_base")
output_dir = _rp(r"outputs\aminoacid_connectivity")

os.makedirs(output_dir, exist_ok=True)

# ============================================
# 1. LOAD MODEL & EXTRACT DATA
# ============================================
print("Loading RBA model...")
model = rba.RbaModel.from_xml(model_path) 
mets = [s.id for s in model.metabolism.species]
rxns = [r.id for r in model.metabolism.reactions]
n_mets = len(mets)
n_rxns = len(rxns)

print(f"Metabolites: {n_mets}, Reactions: {n_rxns}")

# Find ALL metabolites with 'asn' in the ID
asn_metabolites = [m for m in mets if 'asn' in m.lower()]
print(f"\nAll asparagine-related metabolites:")
for m in asn_metabolites:
    print(f"  {m}")

# ============================================
# 2. BUILD STOICHIOMETRIC MATRIX
# ============================================
def build_stoichiometric_matrix(metabolites, reactions):
    """Build stoichiometry matrix from metabolites and reactions."""
    m_index = {m: i for i, m in enumerate(metabolites)}
    S = lil_matrix((len(metabolites), len(reactions)))

    for r_index, reaction in enumerate(reactions):
        for reactant in reaction.reactants:
            if reactant.species in m_index:
                S[m_index[reactant.species], r_index] -= reactant.stoichiometry
        for product in reaction.products:
            if product.species in m_index:
                S[m_index[product.species], r_index] += product.stoichiometry
            
    return S

S_sparse = build_stoichiometric_matrix(mets, model.metabolism.reactions)
S = S_sparse.toarray()
print(f"\nStoichiometric matrix shape: {S.shape}")

# ============================================
# 3. FIND ALL REACTIONS INVOLVING ANY ASN METABOLITE
# ============================================
met_idx = {m: i for i, m in enumerate(mets)}

print(f"\n{'='*100}")
print(f"ALL REACTIONS INVOLVING ASPARAGINE (ANY FORM)")
print(f"{'='*100}\n")

asn_reactions = []

for rxn_idx, rxn_id in enumerate(rxns):
    stoich_col = S[:, rxn_idx]
    
    # Check if ANY asparagine-related metabolite is in this reaction
    asn_in_reaction = []
    for asn_met in asn_metabolites:
        if asn_met in met_idx and abs(stoich_col[met_idx[asn_met]]) > 1e-12:
            asn_in_reaction.append((asn_met, stoich_col[met_idx[asn_met]]))
    
    if asn_in_reaction:  # Asn participates in this reaction
        # Get all reactants and products
        reactants = []
        products = []
        
        for met_i in range(n_mets):
            if abs(stoich_col[met_i]) > 1e-12:
                coef = stoich_col[met_i]
                met_id = mets[met_i]
                
                if coef < 0:
                    reactants.append((met_id, -coef))
                else:
                    products.append((met_id, coef))
        
        # Get reaction information
        rxn = model.metabolism.reactions[rxn_idx]
        rxn_name = rxn.name if hasattr(rxn, 'name') else ''
        
        # Get EC number if available
        rxn_ec = ''
        if hasattr(rxn, 'ec_number'):
            rxn_ec = rxn.ec_number
        elif hasattr(rxn, 'ec'):
            rxn_ec = rxn.ec
        
        # Get genes
        genes = []
        if hasattr(rxn, 'genes'):
            genes = rxn.genes if rxn.genes else []
        elif hasattr(rxn, 'gene_association'):
            genes = [rxn.gene_association] if rxn.gene_association else []
        elif hasattr(rxn, 'gene_associations'):
            genes = rxn.gene_associations if rxn.gene_associations else []
        
        gene_str = ', '.join(str(g) for g in genes) if genes else 'None'
        
        # Determine Asn role
        asn_roles = []
        for asn_met, coef in asn_in_reaction:
            if coef < 0:
                asn_roles.append(f"{asn_met} (SUBSTRATE, coef={coef:g})")
            else:
                asn_roles.append(f"{asn_met} (PRODUCT, coef={coef:g})")
        
        # Format stoichiometry
        reactant_str = ' + '.join([f"{coef:g} {met}" for met, coef in reactants])
        product_str = ' + '.join([f"{coef:g} {met}" for met, coef in products])
        
        asn_reactions.append({
            'rxn_id': rxn_id,
            'rxn_name': rxn_name,
            'ec_number': rxn_ec,
            'genes': gene_str,
            'asn_roles': '; '.join(asn_roles),
            'equation': f"{reactant_str} → {product_str}"
        })
        
        # Print nicely
        print(f"Reaction ID: {rxn_id}")
        print(f"Name: {rxn_name}")
        if rxn_ec:
            print(f"EC Number: {rxn_ec}")
        print(f"Genes: {gene_str}")
        print(f"Asn roles: {'; '.join(asn_roles)}")
        print(f"Equation: {reactant_str} → {product_str}")
        
        # Check if reversible
        if hasattr(rxn, 'reversible') and rxn.reversible:
            print(f"Reversible: YES")
        elif hasattr(rxn, 'is_reversible') and rxn.is_reversible:
            print(f"Reversible: YES")
        
        print(f"{'-'*100}\n")

print(f"\nTotal reactions involving Asn: {len(asn_reactions)}")

# ============================================
# 4. SAVE TO CSV
# ============================================
if asn_reactions:
    df_asn = pd.DataFrame(asn_reactions)
    csv_path = os.path.join(output_dir, 'ASN_all_reactions.csv')
    df_asn.to_csv(csv_path, index=False)
    print(f"\nSaved to: {csv_path}")

# ============================================
# 5. CLASSIFY REACTIONS
# ============================================
print("\n" + "="*100)
print("CLASSIFICATION OF ASN REACTIONS")
print("="*100 + "\n")

synthesis_rxns = []  # Asn produced
degradation_rxns = []  # Asn consumed
transport_rxns = []  # Involves external metabolites
reversible_rxns = []  # Potentially reversible

for rxn in asn_reactions:
    rxn_id = rxn['rxn_id']
    equation = rxn['equation']
    asn_roles = rxn['asn_roles']
    
    # Check for transport (external metabolites)
    has_external = '_e' in equation
    
    # Check if Asn is both substrate and product (reversible)
    is_substrate = 'SUBSTRATE' in asn_roles
    is_product = 'PRODUCT' in asn_roles
    
    if has_external:
        transport_rxns.append(rxn)
        category = 'TRANSPORT'
    elif is_substrate and not is_product:
        degradation_rxns.append(rxn)
        category = 'DEGRADATION (Asn consumed)'
    elif is_product and not is_substrate:
        synthesis_rxns.append(rxn)
        category = 'SYNTHESIS (Asn produced)'
    elif is_substrate and is_product:
        reversible_rxns.append(rxn)
        category = 'REVERSIBLE/AMBIGUOUS'
    else:
        category = 'OTHER'
    
    print(f"{category}: {rxn_id}")
    print(f"  {rxn['equation']}")
    print()

print(f"\nSummary:")
print(f"  Synthesis reactions (Asn produced): {len(synthesis_rxns)}")
print(f"  Degradation reactions (Asn consumed): {len(degradation_rxns)}")
print(f"  Transport reactions: {len(transport_rxns)}")
print(f"  Reversible reactions: {len(reversible_rxns)}")

# ============================================
# 6. IDENTIFY KEY ENZYMES
# ============================================
print("\n" + "="*100)
print("KEY ENZYMES FOR ASPARAGINE METABOLISM")
print("="*100 + "\n")

for rxn in asn_reactions:
    rxn_name_lower = rxn['rxn_name'].lower()
    rxn_id_lower = rxn['rxn_id'].lower()
    genes_lower = rxn['genes'].lower()
    
    is_asparaginase = any(kw in rxn_name_lower or kw in rxn_id_lower or kw in genes_lower
                         for kw in ['asparaginase', 'ansa', 'ansb'])
    is_asn_synthase = any(kw in rxn_name_lower or kw in rxn_id_lower or kw in genes_lower
                         for kw in ['asparagine synthetase', 'asns', 'asn synthetase', 'asn_synth'])
    is_transaminase = any(kw in rxn_name_lower or kw in rxn_id_lower or kw in genes_lower
                         for kw in ['transaminase', 'aminotransferase'])
    
    if is_asparaginase:
        print(f"ASPARAGINASE: {rxn['rxn_id']}")
        print(f"  Name: {rxn['rxn_name']}")
        print(f"  Genes: {rxn['genes']}")
        print(f"  Equation: {rxn['equation']}")
        print()
    
    if is_asn_synthase:
        print(f"ASPARAGINE SYNTHETASE: {rxn['rxn_id']}")
        print(f"  Name: {rxn['rxn_name']}")
        print(f"  Genes: {rxn['genes']}")
        print(f"  Equation: {rxn['equation']}")
        print()
    
    if is_transaminase:
        print(f"TRANSAMINASE (Asn-related): {rxn['rxn_id']}")
        print(f"  Name: {rxn['rxn_name']}")
        print(f"  Genes: {rxn['genes']}")
        print(f"  Equation: {rxn['equation']}")
        print()

print("\n" + "="*100)
print("ANALYSIS COMPLETE!")
print("="*100)