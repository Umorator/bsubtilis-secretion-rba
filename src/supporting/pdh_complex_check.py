# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

import json, os
from collections import defaultdict

BASE = RUNTIME
MODEL = os.path.join(BASE, r"data\M_Subtilisin_BestSupp_ASN_POI0.01\ModelStructure.json")
model = json.load(open(MODEL))

enzymes   = model["Enzyme"]
proteins  = model["Protein"]
reactions = model.get("Reaction", {})

# reverse map: subunit (BSU) -> list of (enzyme_id, reaction_id)
subunit_to_enzymes = defaultdict(list)
for eid, e in enzymes.items():
    rid = e.get("Reaction")
    for bsu in (e.get("Subunits") or {}):
        subunit_to_enzymes[bsu].append((eid, rid))

# ------------------------------------------------------------
# Part 1: check E3 (BSU14610) and BCKDH E3 (BSU24060)
# ------------------------------------------------------------
print("=" * 80)
print("E3 (BSU14610) — which enzymes and reactions use it?")
print("=" * 80)
for eid, rid in subunit_to_enzymes.get("BSU14610", []):
    e = enzymes[eid]
    print(f"  {eid:25s}  reaction={rid:15s}  "
          f"subunits={list((e.get('Subunits') or {}).keys())}")

print("\n" + "=" * 80)
print("BCKDH E3 (BSU24060) — which enzymes and reactions use it?")
print("=" * 80)
uses_24060 = subunit_to_enzymes.get("BSU24060", [])
if not uses_24060:
    print("  BSU24060 is NOT a subunit of any enzyme in the model.")
else:
    for eid, rid in uses_24060:
        e = enzymes[eid]
        print(f"  {eid:25s}  reaction={rid:15s}  "
              f"subunits={list((e.get('Subunits') or {}).keys())}")

# ------------------------------------------------------------
# Part 2: list every subunit of PDH and ODH, and where else it appears
# ------------------------------------------------------------
PDH_ODH_ENZYMES = ["Epdh_enzyme", "Eodh_enzyme"]

print("\n" + "=" * 80)
print("All subunits of PDH and ODH, and where else they appear")
print("=" * 80)

for eid in PDH_ODH_ENZYMES:
    e = enzymes.get(eid)
    if not e:
        print(f"\n{eid} not in model")
        continue
    rid = e.get("Reaction")
    subs = list((e.get("Subunits") or {}).keys())
    print(f"\n{eid}  (reaction={rid})")
    for bsu in subs:
        others = [(x, r) for (x, r) in subunit_to_enzymes[bsu] if x != eid]
        name = proteins.get(bsu, {}).get("Name") or ""
        label = (proteins.get(bsu, {}).get("ID") or bsu)
        print(f"  {bsu}  ({label})")
        if others:
            for (oeid, orid) in others:
                print(f"      -> also used by {oeid}  (reaction={orid})")
        else:
            print(f"      -> unique to this enzyme")

# ------------------------------------------------------------
# Part 3: global — every subunit used by more than one enzyme
# ------------------------------------------------------------
print("\n" + "=" * 80)
print("All subunits shared across two or more enzymes (whole model)")
print("=" * 80)
shared_any = False
for bsu, uses in sorted(subunit_to_enzymes.items()):
    if len(uses) > 1:
        shared_any = True
        rids = [rid for (_, rid) in uses]
        print(f"  {bsu}  shared by: {rids}")

if not shared_any:
    print("  (no subunit is shared across multiple enzymes in this model)")

# ------------------------------------------------------------
# Part 4: search for BCKDH-related enzymes under any name
# ------------------------------------------------------------
print("\n" + "=" * 80)
print("Search for BCKDH or branched-chain ketoacid dehydrogenase enzymes")
print("=" * 80)

BCKDH_TERMS = ["bkd", "branched", "ketoacid", "keto acid",
               "2-oxoisovalerate", "oxoisovalerate",
               "branched-chain"]

def matches(s):
    if not isinstance(s, str):
        return False
    s_low = s.lower()
    return any(t in s_low for t in BCKDH_TERMS)

hits = []
for eid, e in enzymes.items():
    name = e.get("Name", "") or ""
    rid  = e.get("Reaction", "") or ""
    rname = ""
    if rid in reactions:
        rname = reactions[rid].get("Name", "") or ""
    if matches(eid) or matches(name) or matches(rid) or matches(rname):
        subs = list((e.get("Subunits") or {}).keys())
        hits.append((eid, rid, name, rname, subs))

if not hits:
    print("  No BCKDH-related enzyme found by name.")
else:
    for eid, rid, name, rname, subs in hits:
        print(f"\n  {eid}")
        print(f"    enzyme name : {name}")
        print(f"    reaction    : {rid}")
        print(f"    reaction name: {rname}")
        print(f"    subunits    : {subs}")

# ------------------------------------------------------------
# Part 5: search for any reaction whose name or ID involves BCKDH
# ------------------------------------------------------------
print("\n" + "=" * 80)
print("Search reactions for BCKDH-related terms")
print("=" * 80)

react_hits = []
for rid, r in reactions.items():
    rname = r.get("Name", "") or ""
    if matches(rid) or matches(rname):
        react_hits.append((rid, rname, r.get("Stoichiometry", {})))

if not react_hits:
    print("  No BCKDH-related reaction found.")
else:
    for rid, rname, stoich in react_hits:
        print(f"\n  {rid}  {rname}")
        for mid, coeff in (stoich or {}).items():
            print(f"    {coeff:+g}  {mid}")

# ------------------------------------------------------------
# Part 6: dump full details for BSU24060 and BSU14610
# ------------------------------------------------------------
print("\n" + "=" * 80)
print("Full protein records for BSU14610 and BSU24060")
print("=" * 80)
for bsu in ["BSU14610", "BSU24060"]:
    p = proteins.get(bsu)
    if p is None:
        print(f"\n{bsu}: not in model Protein dict")
    else:
        print(f"\n{bsu}")
        for k, v in p.items():
            print(f"  {k}: {v}")

print("\nDone.")