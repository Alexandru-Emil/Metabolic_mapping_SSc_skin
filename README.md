# Metabolic mapping of SSc skin

Analysis code for **Single cell mapping of the metabolic landscape of skin fibrosis in systemic sclerosis**, by Devakumar, Li, Filla, Rius Rigau, Györfi, Zhi, Zhu, Qi, Tümerdem, Neelagar, Wang, Liang, Bergmann, Schett, Distler and Matei.

The latest code release, **v1.0.7**, aligns the statistical comparisons for Figure 2C and Supplementary Figures S5B, S7C-J, S11A, S12, S22C and S23B-C with the reported analyses. The source tables are unchanged. [GitHub release](https://github.com/Alexandru-Emil/Metabolic_mapping_SSc_skin/releases/tag/v1.0.7) · [Zenodo archive for v1.0.7](https://doi.org/10.5281/zenodo.25566869) · [Code DOI for all versions](https://doi.org/10.5281/zenodo.23107218)

**Study data**

- **Xenium spatial transcriptomics** for six skin samples, including transcript coordinates, morphology images and the gene panel. Files are available by access request. [Zenodo dataset](https://doi.org/10.5281/zenodo.24680417)
- **Bulk RNA-seq gene counts and sample metadata** are available by access request. [Zenodo dataset](https://doi.org/10.5281/zenodo.23118953)
- **Figure source data** are publicly available. [Latest dataset](https://doi.org/10.5281/zenodo.23107365) · [Version 1.0.2 used for this release](https://doi.org/10.5281/zenodo.25565933)

Preprint: Devakumar, V., Li, Y.-N., Filla, T. et al. **Single cell mapping of the metabolic landscape of skin fibrosis in systemic sclerosis.** *bioRxiv* (2025). [10.1101/2025.04.14.648761](https://doi.org/10.1101/2025.04.14.648761).

## Organization

- [`data_preprocessing`](data_preprocessing/README.md): original IMC, Xenium, shared-modality, bulk RNA-seq, functional and MintFlow workflows, organized by purpose. [Source index](data_preprocessing/SOURCE_INDEX.md).
- [`figure_regeneration`](figure_regeneration/README.md): one script for each figure panel, named to match its source-data table. [Panel index](figure_regeneration/PANEL_INDEX.md).

## Regenerate numerical panels

Use R 4.4.1 and the package versions in [`figure_regeneration/environment.lock`](figure_regeneration/environment.lock). 

Unzip `Source_data_repository_20261223_corrected.zip` into an external directory. Its SHA-256 is:

```text
0bb699d45bd60d1925b06d743db743cffdd478ac041118b0667e1b480c5819f8
```

From the repository root, run:

```sh
Rscript --vanilla figure_regeneration/verify_source_data.R /path/to/source_data
Rscript --vanilla figure_regeneration/render_all.R /path/to/source_data /path/to/rendered_panels
```

For one panel:

```sh
Rscript --vanilla figure_regeneration/Figure_5/Panel_E.R /path/to/source_data /path/to/rendered_panels
```

## Acknowledgements

We thank Nils Eling and the Bodenmiller Group for the [Imaging Workshop 2023](https://github.com/BodenmillerGroup/ImagingWorkshop2023) and [IMCDataAnalysis](https://github.com/BodenmillerGroup/IMCDataAnalysis) resources, which informed our IMC analysis workflows. We also acknowledge the developers of [Seurat](https://github.com/satijalab/seurat), [steinbock](https://github.com/BodenmillerGroup/steinbock), [imcRtools](https://github.com/BodenmillerGroup/imcRtools), [ResolVI](https://docs.scvi-tools.org/en/stable/user_guide/models/resolvi.html), [MintFlow](https://github.com/Lotfollahi-lab/mintflow) and the other open-source packages used in these analyses.

## Licence and citation

This repository's code and accompanying documentation are available under the [MIT licence](LICENSE). Copyright notices and complete licences for adapted Bodenmiller Group material are preserved in [third-party notices](THIRD_PARTY_NOTICES.md). External dependencies and separately deposited data retain their own licences and access conditions.
When using these resources, please cite the manuscript, archived code and source data using the DOIs above. Software citation metadata are provided in `CITATION.cff`.
