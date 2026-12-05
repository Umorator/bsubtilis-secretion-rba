"""
sweep_config.py — Shared configuration for the Chapter 3 sensitivity sweep.

The two load-bearing RBA parameters under test:

1. Secretion capacity: function "secretion_efficiency_CM" in parameters.xml
   (CONSTANT = 144000.0 aa/h = 40 aa/s per translocon machinery unit).
2. Secretion ATP cost: stoichiometry of M_atp_c / M_h2o_c (reactants) and
   M_adp_c / M_p_c (products) inside <processingMap id="secretion"> in
   processes.xml. Nominal = 7.0 ATP per secreted residue.

NOTE: the thesis text (Sec. 3.2.x) states 6 ATP/aa; the model uses 7.0.
7.0 is used here as the nominal because it is what the model actually
implements (and it sits inside the literature range of ~4-10 ATP/aa).

Sweep grid: full 3x3 (each parameter at 0.5x / 1.0x / 1.5x of nominal).
"""

import os

# ---------------------------------------------------------------------------
# Paths (relative to this file, so the pipeline works both in the workspace
# copy and in the real project folder, as long as it sits at
# <repo>/sensitivity/)
# ---------------------------------------------------------------------------

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(THIS_DIR)                       # Chapter_3_MetabolicEng
RBA_SCRIPTS_DIR = os.path.join(PROJECT_ROOT, "src")   # for sys.path (utils/)

DATA_DIR = os.path.join(PROJECT_ROOT, "runtime", "data")
OUTPUTS_DIR = os.path.join(PROJECT_ROOT, "runtime", "outputs")

BASE_MODEL = os.path.join(DATA_DIR, "M_base")
FREQUENCIES_CSV = os.path.join(
    DATA_DIR,
    "proteome",
    "selected_proteins_frequencies.csv",
)

# Sensitivity variants live here (created by 01_make_variants.py)
VARIANT_MODELS_DIR = os.path.join(DATA_DIR, "sensitivity_models")
# Sweep results live here
SWEEP_OUTPUT_DIR = os.path.join(OUTPUTS_DIR, "sensitivity_sweep")
# Analysis outputs (tables, figures) live here
ANALYSIS_DIR = os.path.join(THIS_DIR, "results")

# ---------------------------------------------------------------------------
# Nominal parameter values (as found in M_base/model/*.xml)
# ---------------------------------------------------------------------------

NOMINAL_CAPACITY = 144000.0   # aa/h, function secretion_efficiency_CM
NOMINAL_ATP = 7.0             # ATP per secreted residue, processingMap "secretion"

# ---------------------------------------------------------------------------
# Sweep grid
# ---------------------------------------------------------------------------

FACTORS = [0.5, 1.0, 1.5]

def variant_id(cap_factor, atp_factor):
    def fmt(f):
        return str(f).rstrip("0").rstrip(".") if f != int(f) else str(int(f))
    return f"cap{fmt(cap_factor)}x_atp{fmt(atp_factor)}x"

NOMINAL_VARIANT = variant_id(1.0, 1.0)   # "cap1x_atp1x"

def all_variants():
    """Yield (variant_id, cap_factor, atp_factor) for the full grid."""
    for cap in FACTORS:
        for atp in FACTORS:
            yield variant_id(cap, atp), cap, atp

def non_nominal_variants():
    for vid, cap, atp in all_variants():
        if vid != NOMINAL_VARIANT:
            yield vid, cap, atp

def variant_model_path(cap_factor, atp_factor):
    """Model directory for a variant. Nominal points at M_base itself."""
    vid = variant_id(cap_factor, atp_factor)
    if vid == NOMINAL_VARIANT:
        return BASE_MODEL
    return os.path.join(VARIANT_MODELS_DIR, vid)

# ---------------------------------------------------------------------------
# Fixed experimental settings (mirrors the Chapter 3 scripts)
# ---------------------------------------------------------------------------

SECRETION_FRACTION = 0.1
MEMBRANE_FRACTION = 0.2
CYTOPLASM_FRACTION = 0.7
SUPPLEMENT_CONCENTRATION = 10
MAX_RETRIES = 2

POI_T1 = 0.01    # natural proteins (simulate_POIs_cosine_similarity)
POI_T2 = 0.0     # control, no synthetic protein (single_0_protein)
POI_T3 = 0.01    # homopolypeptide matrix (amino_acid_supplementation_heatmaps)
POI_T4_HIGH = 0.01   # subtilisin + Asn
POI_T4_LOW = 0.001

HOMOPOLYMER_LENGTH = 320

# ---------------------------------------------------------------------------
# Amino acid orders and maps (identical to the original scripts)
# ---------------------------------------------------------------------------

AA_ONE_LETTER = ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L',
                 'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']

AA_THREE_LETTER = ['ala', 'arg', 'asn', 'asp', 'cys', 'gln', 'glu', 'gly',
                   'his', 'ile', 'leu', 'lys', 'met', 'phe', 'pro', 'ser',
                   'thr', 'trp', 'tyr', 'val']

AA_MAP = {
    'A': 'ala', 'C': 'cys', 'D': 'asp', 'E': 'glu', 'F': 'phe',
    'G': 'gly', 'H': 'his', 'I': 'ile', 'K': 'lys', 'L': 'leu',
    'M': 'met', 'N': 'asn', 'P': 'pro', 'Q': 'gln', 'R': 'arg',
    'S': 'ser', 'T': 'thr', 'V': 'val', 'W': 'trp', 'Y': 'tyr'
}

AA_NAMES = {
    'A': 'Ala', 'C': 'Cys', 'D': 'Asp', 'E': 'Glu', 'F': 'Phe',
    'G': 'Gly', 'H': 'His', 'I': 'Ile', 'K': 'Lys', 'L': 'Leu',
    'M': 'Met', 'N': 'Asn', 'P': 'Pro', 'Q': 'Gln', 'R': 'Arg',
    'S': 'Ser', 'T': 'Thr', 'V': 'Val', 'W': 'Trp', 'Y': 'Tyr'
}

# T1 categories: (key used in outputs, Category value in frequencies CSV)
T1_CATEGORIES = {
    'Most_Similar': 'Max_Similarity_Target',
    'Least_Similar': 'Min_Similarity_Target',
    'Subtilisin': 'Subtilisin_P04189',
    'Proteome_Average': 'Proteome_Average',
}
