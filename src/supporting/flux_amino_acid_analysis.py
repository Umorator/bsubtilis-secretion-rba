# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

import json
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle, FancyArrowPatch, PathPatch
from matplotlib.path import Path
import os
from scipy.sparse import lil_matrix
import rba
from collections import defaultdict

# ============================================
# 0. PATHS
# ============================================
model_path = _rp(r"data\M_base")
flux_path = _rp(r"data\M_base\outputs\flux_distribution_predicted.json")
output_dir = _rp(r"outputs\aminoacid_connectivity")

os.makedirs(output_dir, exist_ok=True)

# ============================================
# 1. LOAD MODEL AND FLUX DATA
# ============================================
print("Loading model and flux data...")

# Load model
model = rba.RbaModel.from_xml(model_path)
mets = [s.id for s in model.metabolism.species]
rxns = [r.id for r in model.metabolism.reactions]

# Load flux distribution
with open(flux_path, 'r') as f:
    flux_data = json.load(f)

print(f"Loaded {len(flux_data)} total fluxes")

# ============================================
# 2. DEFINE AMINO ACIDS AND THEIR METABOLITE IDs
# ============================================
AMINO_ACIDS = {
    'ALA': 'M_ala_c', 'ARG': 'M_arg_c', 'ASN': 'M_asn_c', 'ASP': 'M_asp_c',
    'CYS': 'M_cys_c', 'GLN': 'M_gln_c', 'GLU': 'M_glu_c', 'GLY': 'M_gly_c',
    'HIS': 'M_his_c', 'ILE': 'M_ile_c', 'LEU': 'M_leu_c', 'LYS': 'M_lys_c',
    'MET': 'M_met_c', 'PHE': 'M_phe_c', 'PRO': 'M_pro_c', 'SER': 'M_ser_c',
    'THR': 'M_thr_c', 'TRP': 'M_trp_c', 'TYR': 'M_tyr_c', 'VAL': 'M_val_c'
}
AA_MET_IDS = set(AMINO_ACIDS.values())

# Reverse mapping for metabolite ID to amino acid name
MET_TO_AA = {v: k for k, v in AMINO_ACIDS.items()}

# ============================================
# 3. HELPER FUNCTIONS
# ============================================
def get_metabolite_display_name(met_id):
    """Get a display name for a metabolite"""
    if met_id in MET_TO_AA:
        return MET_TO_AA[met_id]
    else:
        # Clean up the metabolite ID for display
        return met_id.replace('M_', '').replace('_c', '').upper()

def get_reaction_equation(rxn_id):
    """Get the full reaction equation with reactants and products"""
    for rxn in model.metabolism.reactions:
        if rxn.id == rxn_id:
            reactants = []
            products = []
            
            for reactant in rxn.reactants:
                met_name = get_metabolite_display_name(reactant.species)
                if reactant.stoichiometry != 1:
                    reactants.append(f"{reactant.stoichiometry} {met_name}")
                else:
                    reactants.append(met_name)
            
            for product in rxn.products:
                met_name = get_metabolite_display_name(product.species)
                if product.stoichiometry != 1:
                    products.append(f"{product.stoichiometry} {met_name}")
                else:
                    products.append(met_name)
            
            return f"{' + '.join(reactants)} → {' + '.join(products)}"
    return ""

# ============================================
# 4. BUILD FLUX EDGES
# ============================================
print("\nBuilding flux edges...")

FLUX_EDGES = []
reaction_to_metabolites = defaultdict(set)
reaction_details = {}

for rxn in model.metabolism.reactions:
    rxn_id = rxn.id
    if rxn_id not in flux_data or abs(flux_data[rxn_id]) < 1e-8:
        continue
    
    reactants = [r.species for r in rxn.reactants]
    products = [p.species for p in rxn.products]
    
    all_mets = set(reactants + products)
    if not any(m in AA_MET_IDS for m in all_mets):
        continue
    
    for m in all_mets:
        reaction_to_metabolites[rxn_id].add(m)
    
    # Store detailed reaction info
    reaction_details[rxn_id] = {
        'reactants': [r.species for r in rxn.reactants],
        'products': [p.species for p in rxn.products],
        'reactant_stoich': {r.species: r.stoichiometry for r in rxn.reactants},
        'product_stoich': {p.species: p.stoichiometry for p in rxn.products},
        'flux': abs(flux_data[rxn_id])
    }
    
    for r in reactants:
        for p in products:
            FLUX_EDGES.append((rxn_id, r, p, abs(flux_data[rxn_id])))

print(f"Built {len(FLUX_EDGES)} flux edges involving amino acids")

# ============================================
# 5. IDENTIFY TOP REACTIONS
# ============================================
print("\nIdentifying top amino acid reactions...")

reaction_fluxes = defaultdict(float)
for rxn_id, r, p, flux in FLUX_EDGES:
    reaction_fluxes[rxn_id] = max(reaction_fluxes[rxn_id], flux)

top_reactions = sorted(reaction_fluxes.items(), key=lambda x: x[1], reverse=True)[:15]
top_rxn_ids = {rxn_id for rxn_id, _ in top_reactions}

# Display top reactions with inputs AND outputs
print(f"\nTop 15 Amino Acid Reactions:")
print("-" * 100)
for i, (rxn_id, flux) in enumerate(top_reactions, 1):
    # Get amino acids involved (both input and output)
    aa_reactants = []
    aa_products = []
    other_reactants = []
    other_products = []
    
    if rxn_id in reaction_details:
        details = reaction_details[rxn_id]
        
        # Separate amino acids from other metabolites
        for met in details['reactants']:
            if met in AA_MET_IDS:
                aa_reactants.append(MET_TO_AA[met])
            else:
                other_reactants.append(get_metabolite_display_name(met))
        
        for met in details['products']:
            if met in AA_MET_IDS:
                aa_products.append(MET_TO_AA[met])
            else:
                other_products.append(get_metabolite_display_name(met))
    
    # Format the reaction for display
    reactants_str = ' + '.join(aa_reactants + other_reactants[:2])
    products_str = ' + '.join(aa_products + other_products[:2])
    
    if len(aa_reactants) + len(other_reactants) > 3:
        reactants_str += ' + ...'
    if len(aa_products) + len(other_products) > 3:
        products_str += ' + ...'
    
    print(f"  {i:2d}. {rxn_id:10s} {flux:8.4f}  {reactants_str:20s} → {products_str}")

print("-" * 100)

top_edges = [(rxn, r, p, flux) for rxn, r, p, flux in FLUX_EDGES if rxn in top_rxn_ids]

# ============================================
# 6. COLLECT ACTIVE METABOLITES
# ============================================
print("\nCollecting active metabolites...")

active_metabolites = set()
for rxn, r, p, flux in top_edges:
    active_metabolites.add(r)
    active_metabolites.add(p)

# Add essential central metabolites
central_metabolites = [
    'M_glc_c', 'M_g6p_c', 'M_fdp_c', 'M_gap_c', 'M_pep_c', 'M_pyr_c', 'M_3pg_c',
    'M_accoa_c', 'M_cit_c', 'M_akg_c', 'M_oaa_c', 'M_mal_c', 'M_r5p_c',
    'M_atp_c', 'M_nadh_c', 'M_nadph_c', 'M_nh3_c', 'M_co2_c', 'M_glu_c', 'M_asp_c'
]

for met in central_metabolites:
    if met in active_metabolites:
        active_metabolites.add(met)

# ============================================
# 7. IMPROVED LAYOUT - MORE SPACING AND BETTER ORGANIZATION
# ============================================
print("Setting up improved layout...")

POSITIONS = {
    # === GLYCOLYSIS (top left to right) ===
    'M_glc_c': (1.0, 10.5),
    'M_g6p_c': (2.5, 10.5),
    'M_fdp_c': (4.0, 10.5),
    'M_gap_c': (5.5, 10.0),
    'M_3pg_c': (5.5, 9.0),
    'M_pep_c': (7.0, 9.0),
    'M_pyr_c': (8.5, 8.5),
    
    # === PENTOSE PHOSPHATE ===
    'M_r5p_c': (2.5, 8.5),
    
    # === TCA CYCLE (middle right) ===
    'M_accoa_c': (10.0, 9.0),
    'M_cit_c': (11.0, 9.5),
    'M_akg_c': (11.0, 7.5),
    'M_oaa_c': (9.0, 6.5),
    'M_mal_c': (7.5, 6.5),
    
    # === GLUTAMATE FAMILY (bottom left) ===
    'M_glu_c': (3.5, 5.0),
    'M_gln_c': (2.0, 4.5),
    'M_arg_c': (3.5, 3.5),
    'M_pro_c': (5.0, 4.5),
    
    # === ASPARTATE FAMILY (far left) ===
    'M_asp_c': (1.0, 5.0),
    'M_asn_c': (0.0, 4.0),
    'M_lys_c': (1.0, 3.5),
    'M_met_c': (0.0, 3.0),
    'M_thr_c': (2.0, 3.0),
    
    # === PYRUVATE FAMILY (middle bottom) ===
    'M_ala_c': (7.0, 5.0),
    'M_val_c': (8.0, 4.5),
    'M_leu_c': (9.5, 5.0),
    
    # === SERINE FAMILY (middle) ===
    'M_ser_c': (5.5, 6.0),
    'M_gly_c': (6.5, 5.5),
    'M_cys_c': (4.5, 5.5),
    
    # === AROMATIC FAMILY (right) ===
    'M_phe_c': (10.5, 4.5),
    'M_tyr_c': (11.5, 4.0),
    'M_trp_c': (12.5, 3.5),
    
    # === BRANCHED CHAIN (middle right) ===
    'M_ile_c': (9.5, 3.5),
    
    # === HISTIDINE ===
    'M_his_c': (6.0, 3.0),
    
    # === ENERGY/COFACTORS (far right) ===
    'M_atp_c': (13.5, 10.0),
    'M_nadh_c': (13.5, 9.0),
    'M_nadph_c': (13.5, 8.0),
    'M_nh3_c': (13.5, 7.0),
    'M_co2_c': (13.5, 6.0),
}

# ============================================
# 8. CREATE IMPROVED VISUALIZATION
# ============================================
print("\nCreating improved flux map visualization...")

fig, ax = plt.subplots(figsize=(24, 18))
ax.set_xlim(-1.5, 16)
ax.set_ylim(-1, 13)
ax.axis('off')

max_flux = max([flux for _, _, _, flux in top_edges], default=1.0)

# ============================================
# DRAW EDGES
# ============================================
print("Drawing edges...")

for rxn_id, met1, met2, flux in top_edges:
    if met1 in POSITIONS and met2 in POSITIONS:
        x1, y1 = POSITIONS[met1]
        x2, y2 = POSITIONS[met2]
        
        if x1 == x2 and y1 == y2:
            continue
        
        distance = np.sqrt((x2-x1)**2 + (y2-y1)**2)
        if distance > 4.0:
            continue
        
        normalized_flux = flux / max_flux
        width = max(0.3, min(6, normalized_flux * 5))
        
        if met1 in AA_MET_IDS or met2 in AA_MET_IDS:
            color = '#F18F01'
            alpha = 0.8
        elif any(kw in met1.lower() or kw in met2.lower() for kw in ['atp', 'nadh', 'nadph', 'nh3', 'co2']):
            color = '#2ECC71'
            alpha = 0.7
        else:
            color = '#2E86AB'
            alpha = 0.7
        
        mid_x = (x1 + x2) / 2
        mid_y = (y1 + y2) / 2
        
        dx = x2 - x1
        dy = y2 - y1
        length = np.sqrt(dx**2 + dy**2)
        if length > 0:
            px = -dy / length
            py = dx / length
            curve_amount = min(0.3, length * 0.15)
            cx = mid_x + px * curve_amount
            cy = mid_y + py * curve_amount
            
            path = Path([(x1, y1), (cx, cy), (x2, y2)],
                       [Path.MOVETO, Path.CURVE3, Path.CURVE3])
            
            patch = PathPatch(path, facecolor='none', edgecolor=color,
                            linewidth=width, alpha=alpha, zorder=1)
            ax.add_patch(patch)
            
            t = 0.8
            arrow_x = (1-t)**2 * x1 + 2*(1-t)*t * cx + t**2 * x2
            arrow_y = (1-t)**2 * y1 + 2*(1-t)*t * cy + t**2 * y2
            
            tangent_x = 2*(1-t)*(cx-x1) + 2*t*(x2-cx)
            tangent_y = 2*(1-t)*(cy-y1) + 2*t*(y2-cy)
            tangent_length = np.sqrt(tangent_x**2 + tangent_y**2)
            
            if tangent_length > 0:
                tangent_x /= tangent_length
                tangent_y /= tangent_length
                
                arrow_size = 0.15 + width * 0.05
                ax.annotate('', xy=(arrow_x + tangent_x * arrow_size, 
                                   arrow_y + tangent_y * arrow_size),
                           xytext=(arrow_x, arrow_y),
                           arrowprops=dict(arrowstyle='-|>',
                                         color=color,
                                         lw=width,
                                         alpha=alpha,
                                         mutation_scale=15 + width * 2),
                           zorder=2)
        
        # Add reaction labels with input → output format
        if flux > max_flux * 0.15:
            t = 0.5
            label_x = (1-t)**2 * x1 + 2*(1-t)*t * cx + t**2 * x2
            label_y = (1-t)**2 * y1 + 2*(1-t)*t * cy + t**2 * y2
            
            short_name = rxn_id.replace('R_', '')
            if len(short_name) > 12:
                short_name = short_name[:12] + '...'
            
            # Only show reaction name if not too cluttered
            if flux > max_flux * 0.3:
                ax.text(label_x, label_y + 0.1, short_name, fontsize=7,
                       ha='center', va='bottom', alpha=0.9,
                       bbox=dict(boxstyle='round,pad=0.06', facecolor='white', 
                                alpha=0.9, edgecolor='gray', linewidth=0.3),
                       zorder=3)

# ============================================
# DRAW NODES
# ============================================
print("Drawing nodes...")

# Draw amino acid nodes
for aa_name, met_id in AMINO_ACIDS.items():
    if met_id in POSITIONS and met_id in active_metabolites:
        x, y = POSITIONS[met_id]
        rect = FancyBboxPatch((x-0.35, y-0.22), 0.7, 0.44,
                             boxstyle='round,pad=0.03',
                             facecolor='#FDEBD0', edgecolor='#E67E22',
                             linewidth=2, alpha=0.95,
                             zorder=5)
        ax.add_patch(rect)
        ax.text(x, y, aa_name, ha='center', va='center', 
                fontsize=10, fontweight='bold', zorder=6)

# Draw central metabolite nodes
for met_id in active_metabolites:
    if met_id in POSITIONS and met_id not in AA_MET_IDS:
        if met_id not in ['M_atp_c', 'M_nadh_c', 'M_nadph_c', 'M_nh3_c', 'M_co2_c']:
            x, y = POSITIONS[met_id]
            circle = Circle((x, y), 0.25, facecolor='#D4E6F1', 
                          edgecolor='#2E86AB', linewidth=2,
                          zorder=5)
            ax.add_patch(circle)
            label = get_metabolite_display_name(met_id)
            if len(label) > 8:
                label = label[:8]
            ax.text(x, y, label, ha='center', va='center', 
                   fontsize=7, fontweight='bold', zorder=6)

# Draw energy/cofactor nodes
for met_id in ['M_atp_c', 'M_nadh_c', 'M_nadph_c', 'M_nh3_c', 'M_co2_c']:
    if met_id in POSITIONS and met_id in active_metabolites:
        x, y = POSITIONS[met_id]
        ax.plot(x, y, 'D', markersize=15, color='#2ECC71', 
                markeredgecolor='black', markeredgewidth=2,
                zorder=5)
        label = met_id.replace('M_', '').replace('_c', '').upper()
        ax.text(x, y, label, ha='center', va='center', 
                fontsize=8, fontweight='bold', zorder=6)

# ============================================
# ADD FAMILY LABELS
# ============================================
print("Adding family labels...")

family_regions = [
    (-0.8, 2.5, 4.0, 3.5, 'Aspartate\nFamily', '#E8F8F5'),
    (1.5, 3.0, 4.0, 3.0, 'Glutamate\nFamily', '#FEF9E7'),
    (4.0, 2.5, 3.0, 4.0, 'Serine &\nCysteine', '#F5EEF8'),
    (6.5, 2.5, 4.0, 3.5, 'Pyruvate\nFamily', '#EBF5FB'),
    (9.5, 2.5, 4.0, 3.5, 'Aromatic &\nBranched', '#FDEDEC'),
]

for x, y, w, h, label, color in family_regions:
    rect = FancyBboxPatch((x, y), w, h,
                         boxstyle='round,pad=0.1',
                         facecolor=color, edgecolor='gray',
                         linewidth=1, alpha=0.3,
                         zorder=0)
    ax.add_patch(rect)
    ax.text(x + w/2, y + h + 0.1, label, ha='center', va='bottom',
           fontsize=8, style='italic', color='gray', zorder=1)

# ============================================
# ADD LEGEND
# ============================================
legend_elements = [
    plt.Line2D([0], [0], color='#2E86AB', lw=3, label='Central Metabolism'),
    plt.Line2D([0], [0], color='#F18F01', lw=3, label='Amino Acid Metabolism'),
    plt.Line2D([0], [0], color='#2ECC71', lw=3, label='Energy/Cofactor'),
    plt.Rectangle((0,0), 1, 1, facecolor='#FDEBD0', edgecolor='#E67E22', label='Amino Acids'),
    plt.Circle((0,0), 0.5, facecolor='#D4E6F1', edgecolor='#2E86AB', label='Central Metabolites'),
    plt.Line2D([0], [0], marker='D', color='#2ECC71', markersize=10, 
               linestyle='None', label='Energy/Cofactors'),
]
ax.legend(handles=legend_elements, loc='upper left', fontsize=10, 
         framealpha=0.95, bbox_to_anchor=(0.02, 0.98))

# ============================================
# ADD TITLE
# ============================================
ax.text(7, 12.5, 'Top 15 Amino Acid Metabolic Fluxes',
       fontsize=18, fontweight='bold', ha='center', zorder=10)
ax.text(7, 12.0, f'Flux values in mmol gDW⁻¹ h⁻¹ | {len(top_rxn_ids)} reactions | {len(active_metabolites)} metabolites',
       fontsize=11, ha='center', style='italic', zorder=10)

# ============================================
# SAVE FIGURE
# ============================================
plt.tight_layout()
output_path = os.path.join(output_dir, 'amino_acid_flux_top15_improved.png')
plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
plt.show()
print(f"\nFlux map saved to: {output_path}")

# ============================================
# SAVE NETWORK DATA WITH INPUT/OUTPUT
# ============================================
print("\nSaving network data...")

# Save detailed reaction information
reaction_data = []
for i, (rxn_id, flux) in enumerate(top_reactions, 1):
    if rxn_id in reaction_details:
        details = reaction_details[rxn_id]
        
        reactants = []
        products = []
        
        for met, stoich in details['reactant_stoich'].items():
            met_name = get_metabolite_display_name(met)
            if stoich != 1:
                reactants.append(f"{stoich} {met_name}")
            else:
                reactants.append(met_name)
        
        for met, stoich in details['product_stoich'].items():
            met_name = get_metabolite_display_name(met)
            if stoich != 1:
                products.append(f"{stoich} {met_name}")
            else:
                products.append(met_name)
        
        reaction_data.append({
            'rank': i,
            'reaction': rxn_id,
            'flux': flux,
            'reactants': ' + '.join(reactants),
            'products': ' + '.join(products),
            'equation': f"{' + '.join(reactants)} → {' + '.join(products)}",
            'amino_acid_reactants': ', '.join([MET_TO_AA[m] for m in details['reactants'] if m in AA_MET_IDS]),
            'amino_acid_products': ', '.join([MET_TO_AA[m] for m in details['products'] if m in AA_MET_IDS]),
        })

df_reactions = pd.DataFrame(reaction_data)
reactions_csv = os.path.join(output_dir, 'top15_reactions_detailed.csv')
df_reactions.to_csv(reactions_csv, index=False)

# Save edges
edges_data = []
for rxn_id, met1, met2, flux in top_edges:
    edges_data.append({
        'reaction': rxn_id,
        'reactant': met1,
        'reactant_name': get_metabolite_display_name(met1),
        'product': met2,
        'product_name': get_metabolite_display_name(met2),
        'flux': flux
    })

df_edges = pd.DataFrame(edges_data)
df_edges = df_edges.sort_values('flux', ascending=False)
edges_csv = os.path.join(output_dir, 'network_edges_top15_improved.csv')
df_edges.to_csv(edges_csv, index=False)

print(f"Network data saved:")
print(f"  - Detailed reactions: {reactions_csv}")
print(f"  - Edges: {edges_csv}")

# ============================================
# PRINT FINAL SUMMARY WITH INPUTS AND OUTPUTS
# ============================================
print("\n" + "="*100)
print("DETAILED REACTION SUMMARY")
print("="*100)

for i, (rxn_id, flux) in enumerate(top_reactions, 1):
    if rxn_id in reaction_details:
        details = reaction_details[rxn_id]
        
        # Format reactants
        reactants = []
        for met, stoich in details['reactant_stoich'].items():
            met_name = get_metabolite_display_name(met)
            if stoich != 1:
                reactants.append(f"{stoich} {met_name}")
            else:
                reactants.append(met_name)
        
        # Format products
        products = []
        for met, stoich in details['product_stoich'].items():
            met_name = get_metabolite_display_name(met)
            if stoich != 1:
                products.append(f"{stoich} {met_name}")
            else:
                products.append(met_name)
        
        print(f"\n{i:2d}. {rxn_id} (flux: {flux:.4f})")
        print(f"    {' + '.join(reactants)}")
        print(f"    {' ' * (len(rxn_id) + 5)}↓")
        print(f"    {' + '.join(products)}")

print("\n" + "="*100)
print("ANALYSIS COMPLETE!")
print("="*100)