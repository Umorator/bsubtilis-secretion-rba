"""
01_make_variants.py — Create the 8 non-nominal sensitivity model variants.

Each variant is a full copy of M_base with two patches:

  parameters.xml : function "secretion_efficiency_CM" CONSTANT scaled by cap_factor
  processes.xml  : inside <processingMap id="secretion">, the stoichiometry of
                   M_atp_c / M_h2o_c / M_adp_c / M_p_c scaled by atp_factor
                   (20 componentProcessing entries x 4 species = 80 edits)

Patching is regex-based and scoped to the relevant XML block, so every other
byte of the model files is preserved. After writing, each file is re-read and
the patched values are asserted.

Usage:
    python 01_make_variants.py            # create all missing variants
    python 01_make_variants.py --force    # recreate even if they exist
"""

import argparse
import datetime
import json
import os
import re
import shutil
import sys

import sweep_config as cfg

SECRETION_SPECIES = ["M_atp_c", "M_h2o_c", "M_adp_c", "M_p_c"]
N_COMPONENTS = 20  # one componentProcessing per amino acid


def patch_parameters_xml(path, capacity_value):
    """Set secretion_efficiency_CM CONSTANT. Returns old value."""
    with open(path, "r", encoding="utf-8") as fh:
        text = fh.read()

    block_re = re.compile(
        r'(<function id="secretion_efficiency_CM".*?</function>)', re.DOTALL)
    m = block_re.search(text)
    if not m:
        raise RuntimeError(f"secretion_efficiency_CM not found in {path}")
    block = m.group(1)

    param_re = re.compile(r'(<parameter id="CONSTANT" value=")([^"]*)(")')
    pm = param_re.search(block)
    if not pm:
        raise RuntimeError(f"CONSTANT parameter not found in {path}")
    old_value = float(pm.group(2))

    new_block = param_re.sub(rf'\g<1>{capacity_value}\g<3>', block, count=1)
    text = text[:m.start(1)] + new_block + text[m.end(1):]

    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    return old_value


def patch_processes_xml(path, atp_value):
    """Set secretion ATP/H2O/ADP/P stoichiometries. Returns (old_value, n_edits)."""
    with open(path, "r", encoding="utf-8") as fh:
        text = fh.read()

    block_re = re.compile(
        r'(<processingMap id="secretion">.*?</processingMap>)', re.DOTALL)
    m = block_re.search(text)
    if not m:
        raise RuntimeError(f'processingMap "secretion" not found in {path}')
    block = m.group(1)

    old_values = set()
    n_edits = 0
    for species in SECRETION_SPECIES:
        sp_re = re.compile(
            rf'(<speciesReference species="{species}" stoichiometry=")([^"]*)(")')
        matches = list(sp_re.finditer(block))
        old_values.update(float(mm.group(2)) for mm in matches)
        n_edits += len(matches)
        block = sp_re.sub(rf'\g<1>{atp_value}\g<3>', block)

    expected = N_COMPONENTS  # each species appears once per component
    if n_edits != expected * len(SECRETION_SPECIES):
        raise RuntimeError(
            f"Expected {expected * len(SECRETION_SPECIES)} stoichiometry edits "
            f"in secretion map, found {n_edits}")

    text = text[:m.start(1)] + block + text[m.end(1):]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)

    if len(old_values) != 1:
        raise RuntimeError(f"Inconsistent old ATP values: {old_values}")
    return old_values.pop(), n_edits


def verify_variant(model_path, expected_capacity, expected_atp):
    """Re-read patched files and assert the values landed."""
    params = os.path.join(model_path, "model", "parameters.xml")
    procs = os.path.join(model_path, "model", "processes.xml")

    with open(params, "r", encoding="utf-8") as fh:
        text = fh.read()
    m = re.search(
        r'<function id="secretion_efficiency_CM".*?'
        r'<parameter id="CONSTANT" value="([^"]*)"', text, re.DOTALL)
    cap = float(m.group(1))
    assert abs(cap - expected_capacity) < 1e-9, \
        f"capacity readback {cap} != {expected_capacity}"

    with open(procs, "r", encoding="utf-8") as fh:
        text = fh.read()
    bm = re.search(r'<processingMap id="secretion">(.*?)</processingMap>',
                   text, re.DOTALL)
    block = bm.group(1)
    for species in SECRETION_SPECIES:
        vals = re.findall(
            rf'<speciesReference species="{species}" stoichiometry="([^"]*)"',
            block)
        assert len(vals) == N_COMPONENTS, \
            f"{species}: {len(vals)} entries, expected {N_COMPONENTS}"
        for v in vals:
            assert abs(float(v) - expected_atp) < 1e-9, \
                f"{species} readback {v} != {expected_atp}"


def make_variant(vid, cap_factor, atp_factor, force=False):
    dest = os.path.join(cfg.VARIANT_MODELS_DIR, vid)
    if os.path.exists(dest):
        if not force:
            print(f"  [skip] {vid} already exists (use --force to rebuild)")
            return False
        shutil.rmtree(dest)

    shutil.copytree(cfg.BASE_MODEL, dest)

    capacity = cfg.NOMINAL_CAPACITY * cap_factor
    atp = cfg.NOMINAL_ATP * atp_factor

    params = os.path.join(dest, "model", "parameters.xml")
    procs = os.path.join(dest, "model", "processes.xml")

    old_cap = patch_parameters_xml(params, capacity)
    old_atp, n_edits = patch_processes_xml(procs, atp)

    assert abs(old_cap - cfg.NOMINAL_CAPACITY) < 1e-9, \
        f"M_base capacity was {old_cap}, expected {cfg.NOMINAL_CAPACITY}"
    assert abs(old_atp - cfg.NOMINAL_ATP) < 1e-9, \
        f"M_base ATP cost was {old_atp}, expected {cfg.NOMINAL_ATP}"

    verify_variant(dest, capacity, atp)

    manifest = {
        "variant_id": vid,
        "capacity_factor": cap_factor,
        "atp_factor": atp_factor,
        "secretion_efficiency_CM": capacity,
        "secretion_atp_per_residue": atp,
        "nominal_capacity": cfg.NOMINAL_CAPACITY,
        "nominal_atp": cfg.NOMINAL_ATP,
        "stoichiometry_edits": n_edits,
        "created": datetime.datetime.now().isoformat(timespec="seconds"),
        "source_model": cfg.BASE_MODEL,
    }
    with open(os.path.join(dest, "sensitivity_manifest.json"), "w",
              encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)

    print(f"  [ok] {vid}: capacity {old_cap} -> {capacity} aa/h, "
          f"ATP {old_atp} -> {atp} per residue ({n_edits} edits, verified)")
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true",
                        help="rebuild variants even if they already exist")
    args = parser.parse_args()

    if not os.path.isdir(cfg.BASE_MODEL):
        sys.exit(f"Base model not found: {cfg.BASE_MODEL}")

    os.makedirs(cfg.VARIANT_MODELS_DIR, exist_ok=True)

    print("=" * 70)
    print("CREATING SENSITIVITY MODEL VARIANTS")
    print(f"Base model: {cfg.BASE_MODEL}")
    print(f"Destination: {cfg.VARIANT_MODELS_DIR}")
    print(f"Nominal variant {cfg.NOMINAL_VARIANT} uses M_base directly (no copy)")
    print("=" * 70)

    n_new = 0
    for vid, cap, atp in cfg.non_nominal_variants():
        if make_variant(vid, cap, atp, force=args.force):
            n_new += 1

    print("=" * 70)
    print(f"Done. {n_new} variant(s) created, "
          f"{len(list(cfg.non_nominal_variants()))} expected in total.")


if __name__ == "__main__":
    main()
