# Resource-based metabolic engineering of protein secretion in *Bacillus subtilis*

- **Author:** [Rafael Moran](https://github.com/Umorator)
- **Affiliation:** Humboldt-Universität zu Berlin (HU Berlin)
- **Year:** 2026
- **Status:** Code accompanying the dissertation, **under examination**.

> **Please cite:** this repository using `CITATION.cff` or GitHub's “Cite this
> repository” button, together with the upstream RBA publications listed under
> [Citation](#citation).

Genome-scale **RBA (Resource Balance Analysis)** study of how heterologous
protein secretion reshapes metabolism and proteome allocation in
*B. subtilis* 168, and how amino-acid supplementation can relieve the
secretory burden. This repository reproduces every figure and table of the
corresponding thesis chapter (Chapter 3).

**Key findings**

- A dedicated secretory machinery (SecYEG translocon + targeting,
  translocation and processing components) was added to the
  *B. subtilis* RBA model of Goelzer et al. (2015); secretion costs
  **7 ATP per translocated residue** with a machinery capacity of
  **144 000 aa h⁻¹** (40 aa s⁻¹ per translocon unit).
- At high product load (0.01 mmol gDW⁻¹), the best supplement for most
  secreted proteins is **not** the product's own dominant amino acid but the
  **nitrogen-hub amino acids** (Asn, Gln, Glu, Asp) — supplementation benefit
  is governed by nitrogen metabolic connectivity, not compositional matching.
- Increasing subtilisin production ten-fold triggers a coordinated proteome
  and flux response: upregulation of the **pyruvate dehydrogenase complex and
  the acetate overflow pathway** (Pta/AckA), broad downshift of biosynthetic
  machinery, and induction of the **respiratory chain** (cytochrome *c*
  oxidase + menaquinol–cytochrome *c* reductase) only at high load.
- All headline conclusions are robust to a ±50 % sweep of the two
  load-bearing model parameters (secretion capacity, secretion ATP cost)
  and to the choice of significance thresholds (see `sensitivity/` and
  `src/10_threshold_sensitivity.py`).

---

## Repository layout

```
├── README.md
├── LICENSE                  # MIT license for original analysis code
├── CITATION.cff             # machine-readable citation metadata
├── THIRD_PARTY_NOTICES.md   # upstream model and data attribution/licenses
├── environment.yml          # conda environment (rba 3.0 + gurobipy + analysis stack)
├── figures/                 # the final chapter figures (Fig 0-8)
├── results/                 # key result tables behind the chapter numbers
│   ├── supplementation/         # 20x20 heatmaps, relative benefits (Fig 1, 2, 4)
│   ├── cost_analysis/           # AA frequencies vs metabolic cost (Fig 3)
│   ├── cosine_similarity/       # natural-POI supplementation + POI sweep (Fig 5)
│   ├── pathway_analysis/        # protein/pathway dual classification (Fig 7, 8, Table 3.1)
│   ├── nitrogen_connectivity/   # nitrogen-connectivity metrics (Sec. 3.2.4)
│   └── threshold_sensitivity/   # 3x3 threshold robustness grid
├── runtime/
│   ├── data/
│   │   ├── M_base/              # base RBA model (secretory machinery included)
│   │   └── proteome/            # UniProt UP000001570 proteome + cosine-similarity tables
│   └── outputs/                 # created at run time (git-ignored)
├── src/                     # numbered reproduction pipeline (run order = chapter order)
│   ├── 01_build_subtilisin_models.py
│   ├── 02_homopolypeptide_supplementation_sweep.py
│   ├── 03_plot_supplementation_heatmaps.py
│   ├── 04a_homopolypeptide_relative_cost.py
│   ├── 04b_amino_acid_cost_analysis.py
│   ├── 05_cosine_similarity_proteome_search.py
│   ├── 06_relative_benefit_control.py
│   ├── 07_natural_protein_simulations.py
│   ├── 08_flux_proteome_match.py
│   ├── 09_pathway_changefold_analysis.py
│   ├── 10_threshold_sensitivity.py
│   ├── run_rba_model.py         # solve any model dir, write outputs/ (rba 3.0 API)
│   ├── _runtime.py              # repo-relative path anchor (imported by all scripts)
│   ├── supporting/              # supporting / supplementary analyses
│   └── utils/                   # model-editing helper classes
└── sensitivity/             # +/-50 % sweep of secretion capacity x ATP cost
    ├── sweep_config.py
    ├── 01_make_variants.py
    ├── 02_run_sweep.py
    ├── 03_ingest_nominal.py
    ├── 04_analyze_sweep.py
    ├── 05_plot_claims_grid.py
    └── README.md
```

## Requirements and setup

### Gurobi — required for simulations

A working **Gurobi Optimizer installation and valid license** are required for
every RBA solve. Installing the `gurobipy` Python package alone is not enough.
Free licenses are available to eligible academic users through the
[Gurobi academic program](https://www.gurobi.com/academia/academic-program-and-licenses/).
Follow Gurobi's installation and license-activation instructions before running
the simulation scripts.

All RBA solves use `lp_solver="gurobi"` with `mu_min=0, mu_max=2.5` and
`bissection_tol=1e-4`, matching the analysis pipeline.

### Conda environment

From the repository root:

```bash
conda env create -f environment.yml
conda activate rba_gurobi
```

The environment pins Python 3.11 and `rba` 3.0 and installs the remaining
analysis dependencies. No GPU is used. A desktop-class CPU is sufficient, but
a minimum RAM requirement has not been benchmarked.

### Runtime expectations

The main rebuild requires hundreds of RBA solves and should be expected to take
**several hours**, not minutes. The optional sensitivity sweep adds roughly
4,200 solves and can take substantially longer. Individual scripts and their
approximate costs are described below; generated models and outputs are cached
under paths ignored by Git.

## Reproducing the chapter

| Chapter element | Script(s) | Main outputs (in `runtime/outputs/`) |
|---|---|---|
| Methods: 4 subtilisin models (0.001 / 0.01 mmol gDW⁻¹, ± 10 mM Asn) | `src/01_build_subtilisin_models.py` | `runtime/data/M_Subtilisin_*/` |
| Fig 3.2 + 3.3 — 20×20 homopolypeptide × supplement heatmaps | `src/02_homopolypeptide_supplementation_sweep.py`, then `src/03_plot_supplementation_heatmaps.py` | `aa_supplementation/` |
| Fig 3.4 — relative cost vs phosphate content (R² = 0.24 / 0.60) | `src/04a_homopolypeptide_relative_cost.py`, then `src/04b_amino_acid_cost_analysis.py` | `aa_frequencies_SMU/` |
| Sec. 3.2.3 — proteome-wide cosine similarity to the secretory machinery | `src/05_cosine_similarity_proteome_search.py` | `runtime/data/proteome/*.csv` |
| Fig 3.5 — intrinsic supplement benefit, no POI (Asn +12 %) | `src/06_relative_benefit_control.py` | `aa_supplementation/relative_benefit_values.csv` |
| Fig 3.6 — natural proteins (P42305, O31510, subtilisin E, proteome average) | `src/07_natural_protein_simulations.py` | `POIs_simulations_cosine_similarity/` |
| Fig 3.7 — proteomaps at low / high subtilisin load | `src/run_rba_model.py` on the two `M_Subtilisin_BestSupp_ASN_*` models, then `src/supporting/export_proteomap.py` + `proteomap_bionicvis_tsv.py`; render at [bionic-vis](https://bionic-vis.biologie.uni-greifswald.de/) | model `outputs/` |
| Fig 3.8 + 3.9, Table 3.1 — pathway & protein dual-threshold analysis | `src/08_flux_proteome_match.py` (KEGG mapping + flux bridge; needs internet for KEGG), then `src/09_pathway_changefold_analysis.py` | `pathway_changefold_analysis/` |
| Threshold robustness (3×3 grid) | `src/10_threshold_sensitivity.py` | `results/threshold_sensitivity/` |
| Parameter robustness (±50 % capacity × ATP cost) | `sensitivity/` pipeline (see its README) | `sensitivity/results/` |

**Run order for a full rebuild from scratch**

```bash
conda activate rba_gurobi
python src/05_cosine_similarity_proteome_search.py     # proteome tables (input of 01)
python src/01_build_subtilisin_models.py               # 4 subtilisin models
python src/run_rba_model.py runtime/data/M_Subtilisin_BestSupp_ASN_POI0.001
python src/run_rba_model.py runtime/data/M_Subtilisin_BestSupp_ASN_POI0.01
python src/02_homopolypeptide_supplementation_sweep.py # ~800 solves, a few hours
python src/03_plot_supplementation_heatmaps.py
python src/04a_homopolypeptide_relative_cost.py && python src/04b_amino_acid_cost_analysis.py
python src/06_relative_benefit_control.py
python src/07_natural_protein_simulations.py
python src/08_flux_proteome_match.py                   # needs internet (KEGG REST)
python src/09_pathway_changefold_analysis.py
python src/10_threshold_sensitivity.py
```

Scripts 01, 03, 04, 05 and 08–10 generally take seconds to minutes on a
desktop; 02, 06 and 07 each perform many RBA solves. Run times depend strongly
on the CPU and Gurobi configuration.

For a quick installation check that uses the shipped results and does **not**
require a solver license:

```bash
python src/10_threshold_sensitivity.py
```

## Model facts a reader should know

- Secretion ATP cost implemented in `runtime/data/M_base/model/processes.xml`
  (`<processingMap id="secretion">`) is **7.0 ATP/aa**; the capacity is the
  `secretion_efficiency_CM` function in `parameters.xml`
  (**144 000 aa h⁻¹**).
- Flux fold changes in `src/09_pathway_changefold_analysis.py` are
  **growth-rate normalised** (`flux_fc_norm = FC_raw / (µ_high/µ_low)`,
  µ_low = 0.612 h⁻¹, µ_high = 0.329 h⁻¹) to separate enzyme-level regulation
  from the global growth-rate scaling of all fluxes.
- Dual-threshold classification: |Δ proteome fraction| ≥ 0.5 percentage
  points **and** normalised flux FC ≥ 1.5 (or ≤ 1/1.5). Robustness of both
  choices is quantified by `src/10_threshold_sensitivity.py`.

## Citation

If you use this repository, please cite the software and the upstream work:

- **This repository:** Moran, R. (2026). *Resource-based metabolic engineering
  of protein secretion in Bacillus subtilis* [Computer software]. Code
  accompanying a dissertation under examination at Humboldt-Universität zu
  Berlin. https://github.com/Umorator/bsubtilis-secretion-rba
- **RBApy and the base model:** Bulović, A. et al. (2019). Automated generation
  of bacterial resource allocation models. *Metabolic Engineering*, 55, 12–22.
  [doi:10.1016/j.ymben.2019.06.001](https://doi.org/10.1016/j.ymben.2019.06.001).
- **Original RBA model:** Goelzer, A. et al. (2015). Quantitative prediction of
  genome-wide resource allocation in bacteria. *Metabolic Engineering*, 32,
  232–243.
  [doi:10.1016/j.ymben.2015.10.003](https://doi.org/10.1016/j.ymben.2015.10.003).

Machine-readable metadata are provided in `CITATION.cff`. Once a release is
archived on Zenodo, its DOI can be added here and to `CITATION.cff`.

## License and third-party components

The original analysis code is available under the [MIT License](LICENSE).
The adapted base RBA model in `runtime/data/M_base/` remains under
**CC BY-NC 4.0**, and the bundled UniProt data are under **CC BY 4.0**.
These licenses must be retained when redistributing the relevant files. See
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for attribution, upstream
sources, and the base-model license.
