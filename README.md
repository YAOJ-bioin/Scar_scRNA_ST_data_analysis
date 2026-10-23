# Scar scRNA-seq + spatial transcriptomics analysis

R scripts for the integrated single-cell and spatial transcriptomic analysis of human skin scars (keloid and hypertrophic scar): cell-type annotation, fibroblast / pericyte / endothelial sub-clustering, scRNA–ST integration, cell–cell communication, and co-expression network analysis.

> 人类瘢痕（瘢痕疙瘩与增生性瘢痕）单细胞 + 空间转录组联合分析脚本：细胞注释、FIB/PC/ENDO 亚群细分、单细胞-空间整合、细胞通讯与共表达网络分析。

## Scripts

Numbering follows the order of the original analysis workflow; not every intermediate step is included.

| Script | Analysis | Main packages |
|---|---|---|
| `1_Seurat_basic_analysis_sc_keloid_1.R` | QC, normalisation, clustering and annotation of keloid scRNA-seq | Seurat |
| `6_SpaTalk_hypertrophic_scar.R` | Spatial cell–cell communication in hypertrophic scar ST | SpaTalk, Seurat |
| `8_cellchat_FIB-NEU_subset.R` | Fibroblast–neuron communication on the FIB/NEU subset | CellChat |
| `12_FigS1.R` | Cell-type proportion comparisons across scar types | ggplot2, ggsignif |
| `13_Fig2_sub_analysis.R` | Sub-clustering of FIB, PC and ENDO and scar-type differences | Seurat |
| `14_ST_sc_inte_CARD.R` | scRNA-seq–ST deconvolution and integration (keloid) | CARD |
| `15_ST_sc_hyper_CARD.R` | scRNA-seq–ST deconvolution and integration (hypertrophic scar) | CARD |
| `16_cellChat_all.R` | Global cell–cell communication across all cell types | CellChat |
| `17_hdWGCNA_analysis.R` | High-dimensional WGCNA co-expression modules | hdWGCNA |
| `18_CellChat_FIB_NEU.R` | Refined FIB–NEU communication analysis | CellChat, Seurat 5 |

## Requirements

R ≥ 4.2 with `Seurat` (v5), `dplyr`, `ggplot2`, `ggsignif`, `patchwork`, `CARD`, `CellChat`, `SpaTalk`, `hdWGCNA`. Install paths and data locations are set at the top of each script; raw data are not included in this repository.

## Related resources

- Scar cell-marker database: Zheng Y†, **Yao J†**, et al. *A manually curated database and analysis platform of cell markers of scars.* **J Invest Dermatol** (2022). [doi:10.1016/j.jid.2022.10.008](https://doi.org/10.1016/j.jid.2022.10.008)

## Citation

Manuscript in preparation — citation will be added on publication.

## Contact

Jie Yao · JieYao@uga.edu
