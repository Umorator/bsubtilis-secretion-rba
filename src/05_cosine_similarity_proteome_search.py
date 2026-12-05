# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

import pandas as pd
import numpy as np
from sklearn.metrics.pairwise import cosine_similarity
import os
import re

# Your target amino acid frequencies
target_freq = {
    'A': 0.068801667,
    'C': 0.004201465,
    'D': 0.049725928,
    'E': 0.0668671,
    'F': 0.043575347,
    'G': 0.066106033,
    'H': 0.015674165,
    'I': 0.069757469,
    'K': 0.130989049,
    'L': 0.086760696,
    'M': 0.032042001,
    'N': 0.039257058,
    'P': 0.026490615,
    'Q': 0.040629764,
    'R': 0.044815279,
    'S': 0.044951822,
    'T': 0.056481488,
    'V': 0.078014216,
    'W': 0.008002415,
    'Y': 0.026856425
}

aa_order = ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 
            'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']

def sanitize_filename(filename):
    """Remove invalid characters from filename for Windows"""
    invalid_chars = r'[<>:"/\\|?*]'
    sanitized = re.sub(invalid_chars, '_', filename)
    sanitized = re.sub(r'[^\w\-_. ]', '_', sanitized)
    return sanitized

def parse_fasta(fasta_path):
    """
    Simple FASTA parser that doesn't require Biopython
    Returns list of (id, sequence, description) tuples
    """
    sequences = []
    current_id = None
    current_seq = []
    current_desc = ""
    
    with open(fasta_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                # Save previous sequence
                if current_id is not None:
                    sequences.append((current_id, ''.join(current_seq), current_desc))
                # Start new sequence
                header = line[1:].split(maxsplit=1)
                current_id = header[0]
                current_desc = header[1] if len(header) > 1 else ""
                current_seq = []
            else:
                current_seq.append(line)
        
        # Save last sequence
        if current_id is not None:
            sequences.append((current_id, ''.join(current_seq), current_desc))
    
    return sequences

def calculate_frequencies(sequence):
    """Calculate amino acid frequencies for a given protein sequence"""
    seq_len = len(sequence)
    if seq_len == 0:
        return None
    
    freq_dict = {aa: 0 for aa in aa_order}
    for aa in sequence:
        if aa in aa_order:
            freq_dict[aa] += 1
    
    for aa in freq_dict:
        freq_dict[aa] /= seq_len
    
    return freq_dict

def calculate_cosine_similarity(sequence):
    """
    Calculate cosine similarity for a single sequence
    Returns: cosine similarity (raw value, can be negative)
    """
    seq_len = len(sequence)
    if seq_len == 0:
        return None
    
    # Calculate frequencies
    freq_dict = {aa: 0 for aa in aa_order}
    for aa in sequence:
        if aa in aa_order:
            freq_dict[aa] += 1
    
    for aa in freq_dict:
        freq_dict[aa] /= seq_len
    
    # Get vectors
    target_vec = np.array([target_freq[aa] for aa in aa_order]).reshape(1, -1)
    prot_vec = np.array([freq_dict[aa] for aa in aa_order]).reshape(1, -1)
    
    # Calculate cosine similarity (raw, unclamped)
    cosine_sim = cosine_similarity(target_vec, prot_vec)[0][0]
    
    # Calculate cosine distance (1 - similarity)
    cosine_distance = 1 - cosine_sim
    
    return cosine_distance, cosine_sim, freq_dict

def analyze_all_proteins(fasta_path):
    """
    Analyze ALL proteins in the proteome without any filtering.
    This creates the complete all_proteins_cosine_similarity.csv
    """
    print(f"🔍 Analyzing ALL proteins in: {fasta_path}")
    print("This may take a few minutes...")
    
    all_results = []
    total_count = 0
    failed_count = 0
    # For proteome average calculation
    all_frequencies = {aa: 0 for aa in aa_order}
    total_valid_sequences = 0
    # For average cosine similarity calculation
    all_cosine_similarities = []
    
    # Parse FASTA file
    sequences = parse_fasta(fasta_path)
    
    for protein_id, sequence, description in sequences:
        total_count += 1
        sequence = sequence.upper()
        seq_len = len(sequence)
        
        # Calculate cosine similarity
        try:
            result = calculate_cosine_similarity(sequence)
            if result is not None:
                cosine_dist, cosine_sim, freq_dict = result
                all_results.append({
                    'protein_id': protein_id,
                    'description': description[:200],
                    'length': seq_len,
                    'cosine_distance': cosine_dist,
                    'cosine_similarity': cosine_sim,
                    'has_ambiguous_aa': any(aa not in aa_order for aa in sequence),
                    'is_short': seq_len < 100
                })
                # Accumulate frequencies for proteome average
                total_valid_sequences += 1
                for aa in aa_order:
                    all_frequencies[aa] += freq_dict[aa]
                # Store cosine similarity for averaging
                all_cosine_similarities.append(cosine_sim)
            else:
                failed_count += 1
        except Exception as e:
            failed_count += 1
            all_results.append({
                'protein_id': protein_id,
                'description': description[:200],
                'length': seq_len,
                'cosine_distance': None,
                'cosine_similarity': None,
                'has_ambiguous_aa': True,
                'is_short': seq_len < 100,
                'error': str(e)
            })
    
    # Calculate proteome average frequencies
    proteome_freq = {}
    for aa in aa_order:
        proteome_freq[aa] = all_frequencies[aa] / total_valid_sequences if total_valid_sequences > 0 else 0
    
    # Calculate AVERAGE cosine similarity of all proteins to TARGET
    # This is the correct proteome cosine similarity
    if all_cosine_similarities:
        proteome_cosine_sim = np.mean(all_cosine_similarities)
        proteome_cosine_distance = 1 - proteome_cosine_sim
        proteome_cosine_std = np.std(all_cosine_similarities)
        proteome_cosine_median = np.median(all_cosine_similarities)
    else:
        proteome_cosine_sim = 0
        proteome_cosine_distance = 1
        proteome_cosine_std = 0
        proteome_cosine_median = 0
    
    # Also calculate the cosine similarity of the AVERAGE FREQUENCIES to target (for comparison)
    target_vec = np.array([target_freq[aa] for aa in aa_order]).reshape(1, -1)
    proteome_vec = np.array([proteome_freq[aa] for aa in aa_order]).reshape(1, -1)
    proteome_avg_freq_cosine = cosine_similarity(target_vec, proteome_vec)[0][0]
    proteome_avg_freq_distance = 1 - proteome_avg_freq_cosine
    
    print(f"\n📊 ALL PROTEINS SUMMARY:")
    print(f"  Total proteins processed: {total_count:,}")
    print(f"  Successfully analyzed: {len([r for r in all_results if r['cosine_similarity'] is not None]):,}")
    print(f"  Failed/ambiguous: {failed_count:,}")
    
    print(f"\n📊 PROTEOME COSINE SIMILARITY TO TARGET:")
    print(f"  Average of all protein cosine similarities: {proteome_cosine_sim:.6f} ± {proteome_cosine_std:.6f}")
    print(f"  Median of all protein cosine similarities: {proteome_cosine_median:.6f}")
    print(f"  Cosine similarity of average frequencies: {proteome_avg_freq_cosine:.6f}")
    print(f"  NOTE: The proteome average frequencies cosine similarity is different from")
    print(f"        the average of individual cosine similarities due to the non-linearity")
    print(f"        of cosine similarity (it's not a linear function).")
    
    return all_results, proteome_freq, proteome_cosine_sim, proteome_cosine_distance

def analyze_proteome_filtered(fasta_path, proteome_freq, min_length=100):
    """
    Analyze proteome with size filter for SELECTED proteins only.
    Finds: max similarity, min similarity, subtilisin P04189
    Also creates a CSV with all protein frequencies
    """
    results = []
    sequences = {}
    filtered_out_short = 0
    filtered_out_ambiguous = 0
    subtilisin_found = None
    
    print(f"\n🔍 Analyzing proteome with filters (length >= {min_length} aa)...")
    
    # Parse FASTA file
    fasta_sequences = parse_fasta(fasta_path)
    
    for protein_id, sequence, description in fasta_sequences:
        sequence = sequence.upper()
        seq_len = len(sequence)
        
        # Check if this is subtilisin P04189
        if 'P04189' in protein_id:
            print(f"  ✓ Found subtilisin (P04189): {protein_id}")
        
        # FILTER 1: Minimum length
        if seq_len < min_length:
            filtered_out_short += 1
            continue
        
        # FILTER 2: Check for ambiguous amino acids
        if any(aa not in aa_order for aa in sequence):
            filtered_out_ambiguous += 1
            continue
        
        # Calculate frequencies and cosine similarity to target
        prot_freq = calculate_frequencies(sequence)
        if prot_freq is None:
            continue
        
        # Calculate cosine similarity to TARGET
        target_vec = np.array([target_freq[aa] for aa in aa_order]).reshape(1, -1)
        prot_vec = np.array([prot_freq[aa] for aa in aa_order]).reshape(1, -1)
        cosine_sim_target = cosine_similarity(target_vec, prot_vec)[0][0]
        cosine_distance_target = 1 - cosine_sim_target
        
        # Calculate cosine similarity to PROTEOME AVERAGE
        proteome_vec = np.array([proteome_freq[aa] for aa in aa_order]).reshape(1, -1)
        cosine_sim_proteome = cosine_similarity(proteome_vec, prot_vec)[0][0]
        cosine_distance_proteome = 1 - cosine_sim_proteome
        
        # Store results
        result_entry = {
            'protein_id': protein_id,
            'description': description,
            'length': seq_len,
            'cosine_distance_target': cosine_distance_target,
            'cosine_similarity_target': cosine_sim_target,
            'cosine_distance_proteome': cosine_distance_proteome,
            'cosine_similarity_proteome': cosine_sim_proteome,
            'frequencies': prot_freq
        }
        results.append(result_entry)
        sequences[protein_id] = sequence
        
        # Check for subtilisin
        if 'P04189' in protein_id:
            subtilisin_found = result_entry
    
    if len(results) == 0:
        print("No proteins passed the filters!")
        return None
    
    # Sort by cosine similarity to TARGET (descending)
    results_sorted = sorted(results, key=lambda x: x['cosine_similarity_target'], reverse=True)
    
    # Most similar to TARGET (highest cosine similarity)
    most_similar_target = results_sorted[0]
    print(f"    ✓ MAX similarity to TARGET: {most_similar_target['protein_id']} "
          f"(Cosine sim: {most_similar_target['cosine_similarity_target']:.4f}, length: {most_similar_target['length']} aa)")
    
    # Least similar to TARGET (lowest cosine similarity)
    least_similar_target = results_sorted[-1]
    print(f"    ✓ MIN similarity to TARGET: {least_similar_target['protein_id']} "
          f"(Cosine sim: {least_similar_target['cosine_similarity_target']:.4f}, length: {least_similar_target['length']} aa)")
    
    # Statistics
    all_similarities_target = [r['cosine_similarity_target'] for r in results]
    all_similarities_proteome = [r['cosine_similarity_proteome'] for r in results]
    all_lengths = [r['length'] for r in results]
    
    stats = {
        'total_processed': filtered_out_short + filtered_out_ambiguous + len(results),
        'filtered_short': filtered_out_short,
        'filtered_ambiguous': filtered_out_ambiguous,
        'total_passed': len(results),
        'target_similarity_max': max(all_similarities_target),
        'target_similarity_min': min(all_similarities_target),
        'target_similarity_mean': np.mean(all_similarities_target),
        'target_similarity_median': np.median(all_similarities_target),
        'target_similarity_std': np.std(all_similarities_target),
        'proteome_similarity_max': max(all_similarities_proteome),
        'proteome_similarity_min': min(all_similarities_proteome),
        'proteome_similarity_mean': np.mean(all_similarities_proteome),
        'proteome_similarity_std': np.std(all_similarities_proteome),
        'length_mean': np.mean(all_lengths),
        'length_median': np.median(all_lengths)
    }
    
    print("\n" + "="*80)
    print("📊 FILTERED PROTEINS STATISTICS (length >= 100 aa, no ambiguous aa)")
    print("="*80)
    print(f"  Total proteins in FASTA: {stats['total_processed']:,}")
    print(f"  Filtered out (short < {min_length} aa): {stats['filtered_short']:,}")
    print(f"  Filtered out (ambiguous amino acids): {stats['filtered_ambiguous']:,}")
    print(f"  Proteins analyzed: {stats['total_passed']:,}")
    
    print(f"\n  COSINE SIMILARITY TO TARGET:")
    print(f"    Mean: {stats['target_similarity_mean']:.4f} ± {stats['target_similarity_std']:.4f}")
    print(f"    Median: {stats['target_similarity_median']:.4f}")
    print(f"    Min: {stats['target_similarity_min']:.4f}")
    print(f"    Max: {stats['target_similarity_max']:.4f}")
    
    print(f"\n  COSINE SIMILARITY TO PROTEOME AVERAGE:")
    print(f"    Mean: {stats['proteome_similarity_mean']:.4f} ± {stats['proteome_similarity_std']:.4f}")
    print(f"    Min: {stats['proteome_similarity_min']:.4f}")
    print(f"    Max: {stats['proteome_similarity_max']:.4f}")
    
    return {
        'most_similar_target': most_similar_target,
        'least_similar_target': least_similar_target,
        'subtilisin': subtilisin_found,
        'all_results': results,
        'sequences': sequences,
        'stats': stats
    }

# Path to your FASTA file
fasta_path = _rp(r"data\proteome\uniprotkb_proteome_UP000001570_AND_prot_2026_08_08.fasta")

# Get the output directory
output_dir = os.path.dirname(fasta_path)

# =============================================
# STEP 1: Analyze ALL proteins for the complete CSV
# =============================================
print("="*80)
print("📊 STEP 1: Analyzing ALL proteins for complete dataset")
print("="*80)

all_proteins, proteome_freq, proteome_cosine_sim, proteome_cosine_distance = analyze_all_proteins(fasta_path)

# Display proteome average frequencies
print("\n📊 PROTEOME AVERAGE FREQUENCIES:")
proteome_freq_df_display = pd.DataFrame([proteome_freq])
print(proteome_freq_df_display.to_string(index=False))

# Save ALL proteins to CSV
df_all = pd.DataFrame(all_proteins)
all_csv_path = os.path.join(output_dir, 'all_proteins_cosine_similarity.csv')
df_all.to_csv(all_csv_path, index=False)
print(f"\n✅ COMPLETE dataset saved to: {all_csv_path}")
print(f"   Total proteins: {len(df_all):,}")
print(f"   Valid Cosine scores: {df_all['cosine_similarity'].notna().sum():,}")

# Show statistics for ALL proteins
valid_scores = df_all[df_all['cosine_similarity'].notna()]
if len(valid_scores) > 0:
    print(f"\n📊 ALL PROTEINS Cosine Similarity Statistics:")
    print(f"  Cosine Similarity (raw, can be negative):")
    print(f"    Mean: {valid_scores['cosine_similarity'].mean():.4f}")
    print(f"    Median: {valid_scores['cosine_similarity'].median():.4f}")
    print(f"    Min: {valid_scores['cosine_similarity'].min():.4f}")
    print(f"    Max: {valid_scores['cosine_similarity'].max():.4f}")
    print(f"    Std: {valid_scores['cosine_similarity'].std():.4f}")

# =============================================
# STEP 2: Analyze FILTERED proteins
# =============================================
print("\n" + "="*80)
print("📊 STEP 2: Analyzing FILTERED proteins")
print("="*80)

results = analyze_proteome_filtered(fasta_path, proteome_freq, min_length=100)

if results:
    print("\n" + "="*80)
    print("📋 SELECTED PROTEINS")
    print("="*80)
    
    # Most similar to TARGET
    ms = results['most_similar_target']
    print(f"\n🔵 MAX SIMILARITY TO TARGET:")
    print(f"  ID: {ms['protein_id']}")
    print(f"  Description: {ms['description'][:80]}...")
    print(f"  Length: {ms['length']} aa")
    print(f"  Cosine Similarity (Target): {ms['cosine_similarity_target']:.4f}")
    print(f"  Cosine Similarity (Proteome): {ms['cosine_similarity_proteome']:.4f}")
    
    # Least similar to TARGET
    ls = results['least_similar_target']
    print(f"\n🔴 MIN SIMILARITY TO TARGET:")
    print(f"  ID: {ls['protein_id']}")
    print(f"  Description: {ls['description'][:80]}...")
    print(f"  Length: {ls['length']} aa")
    print(f"  Cosine Similarity (Target): {ls['cosine_similarity_target']:.4f}")
    print(f"  Cosine Similarity (Proteome): {ls['cosine_similarity_proteome']:.4f}")
    
    # Subtilisin
    if results['subtilisin']:
        sub = results['subtilisin']
        print(f"\n🔬 SUBTILISIN P04189:")
        print(f"  ID: {sub['protein_id']}")
        print(f"  Description: {sub['description'][:80]}...")
        print(f"  Length: {sub['length']} aa")
        print(f"  Cosine Similarity (Target): {sub['cosine_similarity_target']:.4f}")
        print(f"  Cosine Similarity (Proteome): {sub['cosine_similarity_proteome']:.4f}")
    else:
        print(f"\n⚠️ Subtilisin P04189 NOT found in filtered proteins")
        # Search in all proteins
        print("  Searching for P04189 in all proteins...")
        fasta_sequences = parse_fasta(fasta_path)
        for protein_id, sequence, description in fasta_sequences:
            if 'P04189' in protein_id:
                seq_len = len(sequence)
                print(f"    Found P04189 but filtered out (length: {seq_len} aa)")
                break
    
    # =============================================
    # STEP 3: Create CSV with protein frequencies
    # =============================================
    print("\n" + "="*80)
    print("📊 STEP 3: Creating protein frequency CSV")
    print("="*80)
    
    # Create frequency dataframe
    freq_data = []
    for result in results['all_results']:
        row = {
            'protein_id': result['protein_id'],
            'description': result['description'][:200],
            'length': result['length'],
            'cosine_similarity_target': result['cosine_similarity_target'],
            'cosine_similarity_proteome': result['cosine_similarity_proteome']
        }
        # Add frequencies for each amino acid
        for aa in aa_order:
            row[f'freq_{aa}'] = result['frequencies'][aa]
        freq_data.append(row)
    
    df_freq = pd.DataFrame(freq_data)
    freq_csv_path = os.path.join(output_dir, 'protein_frequencies.csv')
    df_freq.to_csv(freq_csv_path, index=False)
    print(f"✅ Protein frequencies saved to: {freq_csv_path}")
    print(f"   Total proteins: {len(df_freq):,}")
    print(f"   Columns: protein_id, description, length, cosine_similarity_target, cosine_similarity_proteome, freq_A, freq_C, ...")
    
    # =============================================
    # STEP 4: Save selected proteins
    # =============================================
    print("\n" + "="*80)
    print("📊 STEP 4: Saving selected proteins")
    print("="*80)
    
    # Save selected proteins summary
    selected_proteins = []
    
    # Add max similarity
    ms = results['most_similar_target']
    selected_proteins.append({
        'Category': 'Max_Similarity_Target',
        'Protein_ID': ms['protein_id'],
        'Description': ms['description'][:150],
        'Length': ms['length'],
        'Cosine_Similarity_Target': ms['cosine_similarity_target'],
        'Cosine_Distance_Target': ms['cosine_distance_target'],
        'Cosine_Similarity_Proteome': ms['cosine_similarity_proteome'],
        'Cosine_Distance_Proteome': ms['cosine_distance_proteome'],
        'Sequence': results['sequences'][ms['protein_id']]
    })
    
    # Add min similarity
    ls = results['least_similar_target']
    selected_proteins.append({
        'Category': 'Min_Similarity_Target',
        'Protein_ID': ls['protein_id'],
        'Description': ls['description'][:150],
        'Length': ls['length'],
        'Cosine_Similarity_Target': ls['cosine_similarity_target'],
        'Cosine_Distance_Target': ls['cosine_distance_target'],
        'Cosine_Similarity_Proteome': ls['cosine_similarity_proteome'],
        'Cosine_Distance_Proteome': ls['cosine_distance_proteome'],
        'Sequence': results['sequences'][ls['protein_id']]
    })
    
    # Add subtilisin if found
    if results['subtilisin']:
        sub = results['subtilisin']
        selected_proteins.append({
            'Category': 'Subtilisin_P04189',
            'Protein_ID': sub['protein_id'],
            'Description': sub['description'][:150],
            'Length': sub['length'],
            'Cosine_Similarity_Target': sub['cosine_similarity_target'],
            'Cosine_Distance_Target': sub['cosine_distance_target'],
            'Cosine_Similarity_Proteome': sub['cosine_similarity_proteome'],
            'Cosine_Distance_Proteome': sub['cosine_distance_proteome'],
            'Sequence': results['sequences'][sub['protein_id']]
        })
    
    df_selected = pd.DataFrame(selected_proteins)
    csv_path = os.path.join(output_dir, 'selected_proteins_cosine.csv')
    df_selected.to_csv(csv_path, index=False)
    print(f"✅ Selected proteins saved to: {csv_path}")
    print(f"   Selected proteins: {len(df_selected)}")
    
    # Save individual FASTA files for each selected protein
    fasta_dir = os.path.join(output_dir, 'selected_proteins_cosine_fasta')
    os.makedirs(fasta_dir, exist_ok=True)
    
    print(f"\n  Saving FASTA files...")
    for idx, row in df_selected.iterrows():
        protein_id_clean = sanitize_filename(row['Protein_ID'])
        category_clean = sanitize_filename(row['Category'])
        
        filename = f"{category_clean}_{protein_id_clean}.fasta"
        
        if len(filename) > 200:
            name_parts = filename.split('_')
            if len(name_parts) > 3:
                filename = '_'.join(name_parts[:3]) + '.fasta'
        
        fasta_path_out = os.path.join(fasta_dir, filename)
        
        try:
            with open(fasta_path_out, 'w') as f:
                f.write(f">{row['Protein_ID']} | {row['Category']} | "
                       f"Target Sim: {row['Cosine_Similarity_Target']:.4f} | "
                       f"Proteome Sim: {row['Cosine_Similarity_Proteome']:.4f} | "
                       f"Length: {row['Length']} aa\n")
                seq = row['Sequence']
                for i in range(0, len(seq), 60):
                    f.write(f"{seq[i:i+60]}\n")
            print(f"    ✓ Saved: {filename}")
        except Exception as e:
            print(f"    ✗ Error saving {filename}: {e}")
            simple_name = f"protein_{idx}_{row['Cosine_Similarity_Target']:.4f}.fasta"
            fasta_path_out = os.path.join(fasta_dir, simple_name)
            with open(fasta_path_out, 'w') as f:
                f.write(f">{row['Protein_ID']} | {row['Category']} | "
                       f"Target Sim: {row['Cosine_Similarity_Target']:.4f} | "
                       f"Proteome Sim: {row['Cosine_Similarity_Proteome']:.4f} | "
                       f"Length: {row['Length']} aa\n")
                seq = row['Sequence']
                for i in range(0, len(seq), 60):
                    f.write(f"{seq[i:i+60]}\n")
            print(f"    ✓ Saved as: {simple_name}")
    
    print(f"\n✅ Individual FASTA files saved to: {fasta_dir}/")
    
    # =============================================
    # STEP 5: Create combined frequencies CSV with selected proteins and proteome average
    # =============================================
    print("\n" + "="*80)
    print("📊 STEP 5: Creating combined frequencies CSV with selected proteins and proteome average")
    print("="*80)
    
    # Get the selected proteins data with their frequencies
    combined_freq_data = []
    
    # Add proteome average
    proteome_row = {
        'Category': 'Proteome_Average',
        'Protein_ID': 'Proteome_Average',
        'Description': 'Average frequencies of all proteins in the proteome',
        'Length': 'N/A',
        'Cosine_Similarity_Target': proteome_cosine_sim,
        'Cosine_Distance_Target': proteome_cosine_distance,
        'Cosine_Similarity_Proteome': 'N/A (reference)',
        'Cosine_Distance_Proteome': 'N/A'
    }
    for aa in aa_order:
        proteome_row[f'freq_{aa}'] = proteome_freq[aa]
    combined_freq_data.append(proteome_row)
    
    # Helper function to add selected protein
    def add_selected_protein(protein_data, category):
        row = {
            'Category': category,
            'Protein_ID': protein_data['protein_id'],
            'Description': protein_data['description'][:200],
            'Length': protein_data['length'],
            'Cosine_Similarity_Target': protein_data['cosine_similarity_target'],
            'Cosine_Distance_Target': protein_data['cosine_distance_target'],
            'Cosine_Similarity_Proteome': protein_data['cosine_similarity_proteome'],
            'Cosine_Distance_Proteome': protein_data['cosine_distance_proteome']
        }
        for aa in aa_order:
            row[f'freq_{aa}'] = protein_data['frequencies'][aa]
        combined_freq_data.append(row)
    
    # Add selected proteins
    add_selected_protein(results['most_similar_target'], 'Max_Similarity_Target')
    add_selected_protein(results['least_similar_target'], 'Min_Similarity_Target')
    
    if results['subtilisin']:
        add_selected_protein(results['subtilisin'], 'Subtilisin_P04189')
    
    # Create DataFrame and save
    df_combined_freq = pd.DataFrame(combined_freq_data)
    combined_freq_path = os.path.join(output_dir, 'selected_proteins_frequencies.csv')
    df_combined_freq.to_csv(combined_freq_path, index=False)
    print(f"✅ Combined frequencies saved to: {combined_freq_path}")
    print(f"   Contains: Proteome_Average, Max_Similarity_Target, Min_Similarity_Target")
    if results['subtilisin']:
        print(f"             Subtilisin_P04189")
    print(f"\n📊 PROTEOME COSINE SIMILARITY TO TARGET (AVERAGE OF ALL PROTEINS):")
    print(f"   Average Cosine Similarity: {proteome_cosine_sim:.6f}")
    print(f"   Average Cosine Distance: {proteome_cosine_distance:.6f}")
    print(f"\n   Columns: Category, Protein_ID, Description, Length, Cosine_Similarity_Target, Cosine_Distance_Target, Cosine_Similarity_Proteome, Cosine_Distance_Proteome, freq_A, freq_C, ...")
    
    # =============================================
    # FINAL SUMMARY
    # =============================================
    print("\n" + "="*80)
    print("📊 FINAL SUMMARY")
    print("="*80)
    
    print(f"\n🔵 ALL PROTEINS ({len(valid_scores):,} proteins with valid scores):")
    print(f"  • Max cosine similarity: {valid_scores['cosine_similarity'].max():.4f}")
    print(f"  • Min cosine similarity: {valid_scores['cosine_similarity'].min():.4f}")
    print(f"  • Mean cosine similarity: {valid_scores['cosine_similarity'].mean():.4f}")
    
    print(f"\n🟣 PROTEOME AVERAGE (AVERAGE OF ALL PROTEIN COSINE SIMILARITIES):")
    print(f"  • Average cosine similarity to target: {proteome_cosine_sim:.6f}")
    print(f"  • Average cosine distance to target: {proteome_cosine_distance:.6f}")
    print(f"  • Note: This is the average of individual protein cosine similarities, not the")
    print(f"    cosine similarity of the average frequency vector.")
    
    print(f"\n🟢 FILTERED PROTEINS ({results['stats']['total_passed']:,} proteins, length >= 100 aa, no ambiguous aa):")
    print(f"  TARGET similarity:")
    print(f"    • Max: {results['stats']['target_similarity_max']:.4f}")
    print(f"    • Min: {results['stats']['target_similarity_min']:.4f}")
    print(f"    • Mean: {results['stats']['target_similarity_mean']:.4f}")
    print(f"  PROTEOME similarity:")
    print(f"    • Max: {results['stats']['proteome_similarity_max']:.4f}")
    print(f"    • Min: {results['stats']['proteome_similarity_min']:.4f}")
    print(f"    • Mean: {results['stats']['proteome_similarity_mean']:.4f}")
    
    print("\n" + "="*80)
    print("✅ ANALYSIS COMPLETE!")
    print("="*80)
    print(f"\n📁 Files created:")
    print(f"  1. ALL proteins: {all_csv_path} ({len(df_all):,} proteins)")
    print(f"  2. All protein frequencies: {freq_csv_path} ({len(df_freq):,} proteins with amino acid frequencies)")
    print(f"  3. Selected proteins frequencies: {combined_freq_path} (Proteome average + selected proteins)")
    print(f"  4. Selected proteins summary: {csv_path} ({len(df_selected)} proteins)")
    print(f"  5. Individual FASTA files: {fasta_dir}/")
    print(f"\n📊 The selected_proteins_frequencies.csv file contains:")
    print(f"  • Category: Proteome_Average, Max_Similarity_Target, Min_Similarity_Target, Subtilisin_P04189")
    print(f"  • Protein_ID: Protein identifier")
    print(f"  • Description: Protein description")
    print(f"  • Length: Protein length (aa)")
    print(f"  • Cosine_Similarity_Target: Cosine similarity to target")
    print(f"  • Cosine_Distance_Target: Cosine distance to target")
    print(f"  • Cosine_Similarity_Proteome: Cosine similarity to proteome average")
    print(f"  • Cosine_Distance_Proteome: Cosine distance to proteome average")
    print(f"  • freq_A, freq_C, freq_D, ... freq_Y: Amino acid frequencies")