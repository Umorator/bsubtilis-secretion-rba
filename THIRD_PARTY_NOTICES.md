# Third-party notices

The MIT License in `LICENSE` applies to the original analysis code and
documentation created for this repository. It does not replace the licenses of
third-party models and data included here.

## *Bacillus subtilis* 168 base RBA model

- **Location:** `runtime/data/M_base/`
- **Upstream source:** [RBAgroup/RBA-models — Bacillus subtilis 168 WT](https://github.com/RBAgroup/RBA-models/tree/master/Bacillus-subtilis-168-WT)
- **Original author:** Anne Goelzer (INRAE)
- **Upstream copyright:** Copyright (c) 2019
- **License:** [Creative Commons Attribution–NonCommercial 4.0 International (CC BY-NC 4.0)](https://creativecommons.org/licenses/by-nc/4.0/)
- **Changes in this repository:** update for RBA 3.0 and addition of the
  secretory machinery and associated model constraints used in this study.

The base model was generated with RBApy from a manually curated metabolic
reconstruction and experimentally estimated parameters. When using the model,
cite:

1. Bulović, A. et al. (2019). Automated generation of bacterial resource
   allocation models. *Metabolic Engineering*, 55, 12–22.
   [doi:10.1016/j.ymben.2019.06.001](https://doi.org/10.1016/j.ymben.2019.06.001).
2. Goelzer, A. et al. (2015). Quantitative prediction of genome-wide resource
   allocation in bacteria. *Metabolic Engineering*, 32, 232–243.
   [doi:10.1016/j.ymben.2015.10.003](https://doi.org/10.1016/j.ymben.2015.10.003).
3. Goelzer, A. et al. (2008). Reconstruction and analysis of the genetic and
   metabolic regulatory networks of the central metabolism of *Bacillus
   subtilis*. *BMC Systems Biology*, 2, 20.
   [doi:10.1186/1752-0509-2-20](https://doi.org/10.1186/1752-0509-2-20).

## UniProt data

- **Locations:** `runtime/data/M_base/data/uniprot.csv`,
  `runtime/data/M_base/data/old-uniprot-version/`, and UniProt-derived files
  under `runtime/data/proteome/`.
- **Provider:** [UniProt Consortium](https://www.uniprot.org/)
- **Reference proteome:** `UP000001570` (*Bacillus subtilis* 168)
- **License:** [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/),
  as described in the [UniProt license and disclaimer](https://www.uniprot.org/help/license).

## RBA software

The pipeline uses the separately installed `rba` 3.0 package (RBApy). RBApy is
developed by the RBA authors and distributed under GNU GPL version 3; its
source and documentation are available from the
[RBApy project](https://github.com/SysBioInra/RBApy). The package is a runtime
dependency and is not relicensed by this repository.
