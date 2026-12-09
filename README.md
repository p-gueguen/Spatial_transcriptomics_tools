# 🌌 Spatial Transcriptomics Tools

**Other resource** → [awesome_spatial_omics](https://github.com/crazyhottommy/awesome_spatial_omics)
- [Spatial-omic SIB tutorial](https://elixir-europe-training.github.io/ELIXIR-SCO-spatial-omics/presentations.html)

## Table of Contents

- [General Tools](#general-tools)
  - [Nextflow Pipelines](#nextflow--pipelines)
- [Viewers & Interactive Annotation](#viewers--interactive-annotation)
- [Probe & Panel Design](#probe--panel-design)
  - [Panel Selection](#panel-selection)
  - [Probe Sequence Design (Visium / Visium HD / FFPE)](#probe-sequence-design-visium--visium-hd--ffpe)
  - [Off-target QC](#off-target-qc)
- [Analysis Pipeline Steps](#analysis-pipeline-steps)
  - [ROI Selection](#roi-selection)
  - [QC](#qc)
  - [Normalization](#normalization)
  - [Gene Imputation & Denoising](#gene-imputation--denoising)
  - [Bias Correction](#bias-correction)
  - [Cell Segmentation](#cell-segmentation)
  - [Cell Annotation](#cell-annotation)
  - [Cell Deconvolution](#cell-deconvolution)
  - [Differential Expression](#differential-expression)
  - [Spatially Variable Genes](#spatially-variable-genes)
  - [Integration](#integration)
  - [Cell Niches & Tissue Domains](#cell-niches--tissue-domains)
  - [Cell Distances & Neighborhood](#cell-distances--neighborhood)
  - [Spatial Trajectories](#spatial-trajectories)
  - [Cell-Cell Communication](#cell-cell-communication)
  - [Metacells & Scalability](#metacells--scalability)
  - [Subcellular Analysis](#subcellular-analysis)
  - [Copy Number Variations](#copy-number-variations)
  - [Isoform Analysis](#isoform-analysis)
  - [Transcription Factors & Gene Regulatory Networks](#transcription-factors--gene-regulatory-networks)
- [Technical Enhancements](#technical-enhancements)
  - [Slide Alignment](#slide-alignment)
  - [Super Resolution](#super-resolution)
  - [Transcripts + Histology](#transcripts--histology)
- [Benchmarks](#benchmarks)
  - [Simulators & Ground Truth](#simulators--ground-truth)
- [Datasets & Foundation Models](#datasets--foundation-models)
  - [Datasets](#datasets)
  - [Foundation Models](#foundation-models)


## General Tools

- [Best practices Bioconductor](https://lmweber.org/OSTA/) - [R] - Principles for statistical analysis of spatial transcriptomics data | [Preprint](https://doi.org/10.1101/2025.11.20.688607)
- [squidpy](https://github.com/scverse/squidpy) - [Python] - Spatial single cell analysis toolkit from scverse | [Paper](https://doi.org/10.1038/s41592-021-01358-2)
- [Giotto](https://github.com/giotto-suite/Giotto) - [Python/R] - Comprehensive spatial data analysis suite | [Paper](https://doi.org/10.1038/s41592-025-02817-w)
- [Vitessce](https://github.com/vitessce/vitessce) - [JavaScript] - Visual integration tool for exploration of spatial single cell experiments | [Paper](https://doi.org/10.1038/s41592-024-02436-x)
- [Voyager](https://github.com/pachterlab/voyager) - [R] - Spatial transcriptomics visualization from Pachter lab | [Preprint](https://doi.org/10.1101/2023.07.20.549945)
- [BASS](https://github.com/zhengli09/BASS) - [R] - Multiple sample analysis | [Paper](https://doi.org/10.1186/s13059-022-02734-7)
- [SpaVAE](https://github.com/ttgump/spaVAE) - [Python] - All-purpose tool for dimension reduction, visualization, clustering, batch integration, denoising, differential expression, spatial interpolation, and resolution enhancement | [Awesome list](https://github.com/hrlblab/computer_vision_spatial_omics)
- [sopa](https://github.com/prism-oncology/sopa) - [Python] - Spatial omics processing and analysis | [Paper](https://doi.org/10.1038/s41467-024-48981-z)
- [SpatialAgent](https://github.com/Genentech/SpatialAgent) - [Python] - An autonomous AI agent for spatial biology | [Preprint](https://doi.org/10.1101/2025.04.03.646459)
- [ChatSpatial](https://github.com/cafferychen777/ChatSpatial) - [Python] - MCP server enabling spatial transcriptomics analysis via natural language, integrating 60+ methods including SpaGCN, Cell2location, LIANA+, CellRank for Visium, Xenium, MERFISH | [Paper](https://doi.org/10.64898/2026.02.26.708361) | [Docs](https://cafferychen777.github.io/ChatSpatial/) | [PyPI](https://pypi.org/project/chatspatial/)
- [STAgent](https://github.com/LiuLab-Bioelectronics-Harvard/STAgent) - [Python] - Autonomous multimodal LLM agent (Claude/GPT) for end-to-end ST analysis of .h5ad data, with code generation, visual reasoning over tissue images, literature retrieval, and report synthesis via a Streamlit interface | [Preprint](https://doi.org/10.1101/2025.04.01.646731)
- [LazySlide](https://github.com/rendeirolab/LazySlide) - [Python] - Framework for whole slide image (WSI) analysis | [Paper](https://doi.org/10.1038/s41592-026-03044-7)
- [pasta](https://robinsonlabuzh.github.io/pasta/00-home.html) - [R] - Point pattern and lattice data analysis from Robinson lab | [Paper](https://doi.org/10.1093/nar/gkaf870)
- [rakaia](https://github.com/camlab-bioml/rakaia) - [Python] - Scalable interactive visualization and analysis of spatial omics including spatial transcriptomics, in the browser ([Website](https://rakaia.io/)) | [Preprint](https://doi.org/10.1101/2025.08.15.670550)
- [semla](https://github.com/spatial-research/semla) - [R] - Useful tools for Spatially Resolved Transcriptomics data analysis and visualization | [Docs](https://spatial-research.github.io/semla/) | [Paper](https://doi.org/10.1093/bioinformatics/btad626)
- [sosta](https://github.com/sgunz/sosta) - [R] - Spatial Omic Structure Analysis | [Paper](https://doi.org/10.1371/journal.pcbi.1014551)
- [SPATA2](https://themilolab.github.io/SPATA2/index.html) - [R] - Spatial transcriptomics analysis toolkit
- [spatial-omics-tutorials](https://github.com/pnucolab/spatial-omics-tutorials) - [Python/R] - Tutorials and best-practices for spatial omics data analysis from BIML 2025
- [MGC-BioSB-Spatial-Omics-Analysis-2025](https://github.com/mahfouzlab/MGC-BioSB-Spatial-Omics-Analysis-2025) - [Python] - Workshop materials for spatial omics analysis
- [SMINT](https://github.com/JurgenKriel/SMINT) - [Python] - Spatial Multi-Omics Integration Toolkit for transcriptomics and metabolomics | [Docs](https://jurgenkriel.github.io/SMINT/) | [Paper](https://doi.org/10.1016/j.crmeth.2026.101306)
- [Thor](https://github.com/GuangyuWangLab2021/Thor) - [Python] - Comprehensive platform for cell-level analysis with anti-shrinking Markov diffusion and 10 modular tools paired with Mjolnir web interface | [Paper](https://doi.org/10.1038/s41467-025-62593-1)
- [VR-Omics](https://doi.org/10.1186/s13059-025-03630-6) - [GUI] - Free platform-agnostic software with end-to-end automated processing of multi-slice spatial transcriptomics data through biologist-friendly GUI | [Windows](https://doi.org/10.6084/m9.figshare.28259834.v3) | [MacOS](https://doi.org/10.6084/m9.figshare.28340495.v4) | [GitHub](https://github.com/Ramialison-Lab/VR-Omics)
- [CosMx-Analysis-Scratch-Space](https://nanostring-biostats.github.io/CosMx-Analysis-Scratch-Space/) - [Python/R] - Analysis resources and tools for CosMx SMI spatial transcriptomics | [GitHub](https://github.com/Nanostring-Biostats/CosMx-Analysis-Scratch-Space)
- [SpaceSequest](https://github.com/interactivereport/SpaceSequest) - [R] - Unified pipeline for analysis, visualization, and publication of spatial transcriptomics data from Visium, Visium HD, Xenium, GeoMx, and CosMx | [Tutorial](https://interactivereport.github.io/SpaceSequest/tutorial/docs/index.html) | [Preprint](https://doi.org/10.1101/2025.09.15.676389)
- [VST-DAVis](https://github.com/GudaLab/VST-DAVis) - [R Shiny] - Browser-based GUI for end-to-end Visium HD spatial transcriptomics analysis including QC, clustering, cell annotation, pathway enrichment, CellChat, and trajectory analysis | [Paper](https://doi.org/10.1093/bioadv/vbag007)
- [BrainConnect](https://github.com/CPenglab/BrainConnect) - [Python] - Integrative analysis of mouse brain connectivity and whole-brain spatial transcriptomics using LSTM networks to predict connectivity strength from regional gene expression | [Paper](https://doi.org/10.1093/bioinformatics/btag120)
- [stLearn](https://github.com/BiomedicalMachineLearning/stLearn) - [Python] - Combines expression, spatial distance and tissue morphology for clustering, pseudo-time-space trajectories and cell-cell interaction | [Paper](https://doi.org/10.1038/s41467-023-43120-6)
- [gsMap](https://github.com/JianYang-Lab/gsMap) - [Python] - Integrates GWAS summary statistics with spatial transcriptomics to map cells and spatial regions associated with human complex traits | [Paper](https://doi.org/10.1038/s41586-025-08757-x)
- [VoltRon](https://github.com/BIMSBbioinfo/VoltRon) - [R] - Multi-resolution, multi-omic spatial toolbox with built-in image registration across assays and resolutions | [Preprint](https://doi.org/10.1101/2023.12.15.571667)
- [spatialLIBD](https://github.com/LieberInstitute/spatialLIBD) - [R] - Bioconductor package and Shiny app for interactive visualization of Visium and spot-based spatial data | [Paper](https://doi.org/10.1186/s12864-022-08601-w)
- [SOAPy](https://github.com/LiHongCSBLab/SOAPy) - [Python] - Modular toolkit to dissect spatial tissue architecture, spatial dynamics, and cell-cell communication in spatial omics | [Paper](https://doi.org/10.1186/s13059-025-03550-5)


### Nextflow / Pipelines

- [nf-core/spatialaxe](https://nf-co.re/spatialaxe/) - [Nextflow] - Nextflow pipeline for Xenium and Artera spatial transcriptomics analysis (renamed from spatialxe)
- [nf-core/sopa](https://nf-co.re/sopa/dev/) - [Nextflow] - Spatial Omics Pipeline Analysis (SOPA) for processing spatial transcriptomics data
- [Allen Immunology Xenium Pipeline](https://apps.allenimmunology.org/user-documentation/data-ingest/use-the-xenium-pipeline/) - [Web] - HISE platform pipeline for Xenium data processing
- [SCALPEL](https://github.com/AllenInstitute/Spatial-Transcriptomics-Processing-Pipeline) - [Nextflow] - Allen Institute pipeline for large-scale ST atlas construction with 3D segmentation, doublet detection (SOLO), MapMyCells label transfer, and CCF registration | [Preprint](https://doi.org/10.64898/2026.01.09.698732)
- [NNclinSSOAP](https://github.com/NovoNordisk-OpenSource/nnclinssoap) - [Nextflow/R] - GxP-ready clinical pipeline for 10x Xenium spatial transcriptomics and scRNA-seq analysis with Docker/Apptainer containerization | [Paper](https://doi.org/10.34133/csbj.0164)
- [nf-core/spatialvi](https://github.com/nf-core/spatialvi) - [Nextflow] - nf-core pipeline for Visium data: spot counts, spatial coordinates and image data through QC, normalization and clustering
- [WebAtlas](https://github.com/haniffalab/webatlas-pipeline) - [Python/Nextflow] - Converts h5ad, SpaceRanger, Xenium and MERSCOPE output into AnnData-Zarr and OME-Zarr for browser-based Vitessce atlases | [Paper](https://doi.org/10.1038/s41592-024-02371-x)


## Viewers & Interactive Annotation

- [QuPath](https://github.com/qupath/qupath) - [Java] - De-facto open-source whole-slide image viewer and annotator: ROI drawing, cell detection, stain deconvolution, scripting, Xenium/Visium image overlays | [Paper](https://doi.org/10.1038/s41598-017-17204-5)
- [InstanSeg](https://github.com/instanseg/InstanSeg) - [Python] - Embedding-based nucleus and cell segmentation, shipped as the official QuPath extension; faster and more accurate than Cellpose/StarDist on six public datasets | [Paper](https://arxiv.org/abs/2408.15954)
- [napari-spatialdata](https://github.com/scverse/napari-spatialdata) - [Python] - Desktop napari viewer and annotator for spatial data: multi-scale images, transcripts and polygons with a live scanpy round-trip | [Paper](https://doi.org/10.1038/s41592-024-02212-x)
- [TissUUmaps](https://github.com/TissUUmaps/TissUUmaps) - [JavaScript/Python] - GPU-accelerated browser viewer for 10^7+ transcripts over multi-resolution tissue images; Jupyter-embeddable, with in-situ decoding QC modules | [Paper](https://doi.org/10.1016/j.heliyon.2023.e15306)

## Probe & Panel Design

### Panel Selection

- [Spapros](https://github.com/theislab/spapros) - [Python] - Gene panel selection for targeted spatial transcriptomics (Visium HD, Xenium, MERFISH, etc.) from an scRNA-seq reference, optimizing for cell-type ID and within-cell-type variation | [Paper](https://doi.org/10.1038/s41592-024-02496-z)
- [scGPD](https://github.com/TinaGuo/scGPD) - [Python] - Deep-learning gene panel design for targeted ST; a two-stage, gene-gene correlation-aware binary gating mechanism selects compact, nonredundant marker panels from an scRNA-seq reference | [Paper](https://doi.org/10.1093/bib/bbag160)
- [ReconST](https://github.com/haoranlustat/ReconST) - [Python] - Gated-autoencoder panel design that selects the gene subset best reconstructing the whole transcriptome (rather than relying on known markers) for MERFISH/seqFISH/Xenium/MERSCOPE | [Paper](https://doi.org/10.1093/nar/gkag621)

### Probe Sequence Design (Visium / Visium HD / FFPE)

- [gene2probe](https://github.com/Teichlab/gene2probe) - [Python] - Pipeline for designing custom probes against human genes, tuned to VisiumHD / Visium FFPE constraints
- [ProbeST](https://github.com/giacomellolab/ProbeST) - [Snakemake] - Custom Visium-compatible probe design pipeline for any species (including prokaryotes and host–pathogen) | [Paper](https://doi.org/10.1186/s12864-026-13077-z)

### Off-target QC

- [Off-Target Probe Tracker](https://github.com/JEFworks-Lab/off-target-probe-tracker) - [Python] - Pipeline to predict off-target binding from probe sequences, useful for auditing Xenium and other targeted ST panels | [Paper](https://doi.org/10.7554/eLife.107070)

## Analysis Pipeline Steps

### ROI Selection

- [S2Omics](https://github.com/ddb-qiwang/S2Omics) - [Python] - Designing smart spatial omics experiments with S2Omics | [Paper](https://doi.org/10.1038/s41556-025-01811-w)
- [SOFisher](https://github.com/Heathcliff-Ng/SOFisher) - [Python] - Reinforcement-learning agent that chooses the next field-of-view position from previously sampled FOVs, cutting the acquisition needed to reach regions of interest | [Paper](https://doi.org/10.1038/s41467-026-73404-6)

### QC

- [SpaceTrooper](https://github.com/drighelli/SpaceTrooper) - [R] - Quality control for spatial transcriptomics | [Preprint](https://doi.org/10.64898/2025.12.24.696336)
- [GrandQC](https://github.com/cpath-ukk/grandqc) - [Python] - Comprehensive solution for quality control in digital pathology | [Paper](https://doi.org/10.1038/s41467-024-54769-y)
- [SpotSweeper](https://github.com/MicTott/SpotSweeper) - [R] - Spatially aware quality control for spatial transcriptomics
- [MerQuaCo](https://github.com/AllenInstitute/merquaco) - [Python] - A computational tool for quality control in image-based spatial transcriptomics | [Preprint](https://doi.org/10.1101/2024.12.04.626766)
- [SpatialQM](https://github.com/Center-for-Spatial-OMICs/SpatialQM) - [R] - Standardized QC-metric suite for imaging-based ST (Xenium/CosMx/MERSCOPE): transcripts/cell, global FDR, signal-to-noise, Moran's I and more; the software arm of the Spatial Touchstone reproducibility framework | [Paper](https://doi.org/10.1038/s41587-025-02811-9)
- [SpatialArtifacts](https://bioconductor.org/packages/SpatialArtifacts) - [R] - Identification and classification of spatial artifacts (edge and interior) in Visium and Visium HD data via a two-step outlier-detection plus image-processing workflow | [GitHub](https://github.com/CambridgeCat13/SpatialArtifacts)
- [destriping-GLM](https://github.com/paolamalsot/destriping-GLM) - [Python] - Removes Visium HD stripe artifacts by GLM modelling of per-bin nuclear counts | [Paper](https://doi.org/10.1093/bioinformatics/btag306)
- [SpotSweeper_py](https://github.com/danielchen05/SpotSweeper_py) - [Python] - Spatially-aware quality control metrics for spatial omics data in the Python/Scanpy ecosystem | [Paper](https://doi.org/10.12688/f1000research.175162.2)

### Normalization

- [Cell volume normalization](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03303-w#Fig7) - [R] - Recommended for imaging-based techniques, especially with small probe lists
- [SpaNorm](https://github.com/BhuvaLab/SpaNorm) - [R] - First spatially-aware normalization method that concurrently models library size effects and underlying biology | [Bioconductor](https://doi.org/10.18129/B9.bioc.SpaNorm)
- [TranspaceR](https://github.com/BOSTLAB/TranspaceR) - [R] - Statistical framework for imaging-based (Xenium/CosMx) and Visium HD ST: novel QC, scalable spatially-variable-gene selection, and data-driven optimal normalization plus low-dimensional embedding | [Paper](https://doi.org/10.1186/s44330-026-00055-w)

### Gene Imputation & Denoising

- **Note:** Gene imputation is [not recommended](https://github.com/BayraktarLab/cell2location/issues/379) for deconvolution tasks
- [SpaGE](https://github.com/tabdelaal/SpaGE) - [Python] - Spatial gene expression prediction with best overall performance | [Paper](https://doi.org/10.1093/nar/gkaa740)
- [Tangram](https://github.com/broadinstitute/Tangram) - [Python] - Transcript distribution prediction and spatial mapping | [Paper](https://doi.org/10.1038/s41592-021-01264-7)
- [SpaOTsc](https://github.com/zcang/SpaOTsc) - [Python] - Spatial imputation via optimal transport
- [Seurat integration workflow](https://satijalab.org/seurat/articles/integration_mapping.html) - [R] - Transfer gene expression from scRNA-seq reference
- [Sprod](https://github.com/yunguan-wang/SPROD) - [Python] - Spatial denoising method | [Paper](https://doi.org/10.1038/s41592-022-01560-w)
- [TISSUE](https://github.com/sunericd/TISSUE) - [Python] - Transcript imputation with spatial single-cell uncertainty estimation | [Paper](https://doi.org/10.1038/s41592-024-02184-y)
- [SpaIM](https://github.com/QSong-github/SpaIM) - [Python] - Single-cell Spatial Transcriptomics Imputation via Style Transfer | [Paper](https://doi.org/10.1038/s41467-025-63185-9)
- [Cellpin](https://github.com/Saur-Lab/cellpin) - [Python] - Lightweight probabilistic model for reference-based imputation and denoising of spatial transcriptomes from an scRNA-seq reference, enabling transcriptome-wide imputation and atlas-to-spatial label transfer for targeted-panel and full-transcriptome data | [Paper](https://doi.org/10.64898/2026.06.02.729566)
- [ENVI](https://github.com/dpeerlab/ENVI) - [Python] - Conditional variational autoencoder jointly embedding scRNA-seq and spatial transcriptomics to impute unmeasured genes and infer cellular niche covariance matrices (COVET) | [Paper](https://doi.org/10.1038/s41587-024-02193-4)
- [gimVI](https://github.com/scverse/scvi-tools) - [Python] - Joint deep generative model in scvi-tools integrating unpaired scRNA-seq and spatial transcriptomics for missing-gene imputation | [Paper](https://arxiv.org/abs/1905.02269)
- [SPRITE](https://github.com/sunericd/SPRITE) - [Python] - Meta-algorithm improving spatial gene expression imputation via gene-correlation residual propagation and spatial-neighborhood expression smoothing | [Paper](https://doi.org/10.1093/bioinformatics/btae253)
- [stDiff](https://github.com/fdu-wangfeilab/stDiff) - [Python] - Diffusion-based generative model imputing unmeasured spatial gene expression conditioned on scRNA-seq references | [Paper](https://doi.org/10.1093/bib/bbae171)
- [stPainter](https://github.com/yyh030806/stPainter) - [Python] - Reference-free latent diffusion model predicting transcriptome-wide spatial gene expression from targeted panels without matched scRNA-seq references | [Paper](https://doi.org/10.1038/s41467-026-76552-x)
- [scConcept](https://github.com/theislab/scConcept) - [Python] - Contrastive pretrained transformer producing panel-invariant single-cell and spatial representations for cross-panel alignment and gene reconstruction | [Preprint](https://doi.org/10.1101/2025.10.14.682419)

### Bias Correction

- [ResolVI](https://github.com/scverse/scvi-tools) - [Python] - Bias correction method | [Paper](https://doi.org/10.1038/s41592-026-03212-9)
- [Statial](https://sydneybiox.github.io/Statial/) - [R] - Correction of spill-over effects
- [ovrl.py](https://github.com/HiDiHlabs/ovrl.py) - [Python] - A python tool to investigate vertical signal properties of imaging-based spatial transcriptomics data
- [SPLIT](https://github.com/bdsc-tds/SPLIT) - [R] - SPLIT effectively resolves mixed signals and enhances cell-type purity | [Paper](https://doi.org/10.1038/s41592-026-03089-8)
- [cellAdmix](https://github.com/kharchenkolab/cellAdmix) - [R] - From Kharchenko lab - Evaluating and correcting cell admixtures in imaging-based spatial transcriptomics data. | [Paper](https://doi.org/10.1038/s41588-025-02497-4)
- [DenoIST](https://github.com/aaronkwc/DenoIST) - [R] - Denoising Image-based Spatial Transcriptomics data | [Preprint](https://doi.org/10.1101/2025.11.13.688387)
- [MisTIC](https://github.com/yunguan-wang/MisTic-Wanglab) - [Python] - A probabilistic model for correcting mis-assigned transcripts due to cell segmentation errors | [Preprint](https://doi.org/10.64898/2025.12.11.693759)
- [TRACER](https://github.com/imlong4real/TRACER) - [Python] - Tissue Reconstruction via Associative Clique Extraction and Relation-mapping | [Preprint](https://doi.org/10.64898/2026.03.08.710395)
- [RESCUE](https://github.com/brunoyjlee/RESCUE) - [R] - Negative-selection method that partitions ST expression into reference-explained "canonical" and sparse "idiosyncratic" components, recovering biological signal (fragile cell types, neurites, extracellular transcripts) lost by reference-based deconvolution/segmentation | [Paper](https://doi.org/10.1038/s41467-026-71720-5)
- [XeniumClean](https://github.com/rachael-z/XeniumClean) - [R] - Spatial neighbour-aware transcript cleanup for imaging-based ST (Xenium, MERSCOPE, CosMx, Atera): removes biologically implausible transcripts by combining a single-cell RNA-seq reference with spatial neighbourhood information to erase genes that cannot plausibly originate from a cell's own type
- [SPARKLE](https://github.com/WangShuai-3/SPARKLE) - [Python] - Evidence-constrained kernel estimator that removes local ambient RNA leakage in cell-resolved, sequencing-based ST | [Preprint](https://doi.org/10.64898/2026.08.12.744394)
- [CLEAR-ST](https://github.com/holab-hku/CLEAR-ST) - [Python] - Physics-informed probabilistic decontamination modelling mRNA lateral diffusion between neighbouring cells | [Preprint](https://doi.org/10.64898/2026.08.13.744615)
- [DeSpotX](https://github.com/Gentles-lab/DeSpotX) - [Python] - Identifiability-based deep generative decontamination of single-cell-resolution ST | [Preprint](https://doi.org/10.64898/2026.05.12.724704)

### Cell Segmentation

#### Imaging-based Segmentation

- [Baysor](https://github.com/kharchenkolab/Baysor) - [C++/Julia] - Bayesian segmentation of spatial transcriptomics data (native C++ release; legacy Julia v0.7.1 archived) | [Paper](https://doi.org/10.1038/s41587-021-01044-w)
- [Cellpose](https://github.com/MouseLand/cellpose) - [Python] - Generalist algorithm for cellular segmentation | [Paper](https://doi.org/10.1038/s41592-020-01018-x)
  - [Cellpose 3](https://github.com/MouseLand/cellpose) - With supersampling/restoration capabilities | [Paper](https://doi.org/10.1038/s41592-025-02595-5)
  - [Cellpose-SAM](https://github.com/MouseLand/cellpose) - Cell and nucleus segmentation with superhuman generalization, works in 3D with various image conditions | [Preprint](https://doi.org/10.1101/2025.04.28.651001)
- [DeepCell](https://github.com/vanvalenlab/deepcell-tf) - [Python] - Deep learning library for single cell analysis | [Paper](https://doi.org/10.1038/s41592-020-01023-0)
- [Multimodality cell segmentation challenge](https://www.nature.com/articles/s41592-024-02233-6) - [Python] - NeurIPS challenge benchmark and the winning universal segmentation approach (Bo Wang lab, Nature Methods 2024)
- [Proseg](https://github.com/dcjones/proseg) - [Rust] - Probabilistic segmentation method | [Paper](https://doi.org/10.1038/s41592-025-02697-0)
- [ComSeg](https://github.com/fish-quant/ComSeg) - [Python] - Transcript-based point cloud segmentation | [Paper](https://doi.org/10.1038/s42003-024-06480-3)
- [Xenium cell boundary](https://kb.10xgenomics.com/hc/en-us/articles/30205122555917-Boundary-stain-shows-cell-morphology-better-than-the-interior-stain) - [Web] - Alternative when interior staining fails
- [Bioimage.io](https://bioimage.io/#/) - [Web] - Repository of AI models for segmentation
- [ST-cellseg](https://github.com/xjtulyc/ST-Cellseg) - [Python] - Segmentation for spatial transcriptomics
- [CelloType](https://github.com/maxpmx/CelloType) - [Python] - Cell type detection and segmentation | [Paper](https://doi.org/10.1038/s41592-024-02513-1)
- [BIDCell](https://github.com/SydneyBioX/BIDCell) - [Python] - Biologically-informed deep learning for subcellular spatial transcriptomics segmentation | [Paper](https://doi.org/10.1038/s41467-023-44560-w)
- [FastReseg](https://github.com/Nanostring-Biostats/FastReseg) - [R] - Using transcript locations to refine image-based cell segmentation results | [Paper](https://doi.org/10.1038/s41598-025-08733-5)
- [Segger](https://github.com/dpeerlab/segger) - [Python] - Fast and accurate cell segmentation of imaging-based spatial transcriptomics data | [Preprint](https://doi.org/10.1101/2025.03.14.643160)
- [Bering](https://github.com/jian-shu-lab/Bering) - [Python] - Graph deep learning for joint noise-aware cell segmentation and molecular annotation in 2D and 3D spatial transcriptomics | [Paper](https://doi.org/10.1038/s41467-025-60898-9)
- [STP](https://github.com/leihouyeung/STP) - [Python] - Single-cell Partition for subcellular spatially-resolved transcriptomics integrating data with nuclei-stained images | [Paper](https://doi.org/10.1038/s41467-025-59782-3)
- [CellSAM](https://github.com/vanvalenlab/cellSAM) - [Python] - Foundation model for cell segmentation achieving state-of-the-art performance across cellular targets (bacteria, tissue, yeast, cell culture) and imaging modalities (brightfield, fluorescence, phase, multiplexed) | [Paper](https://www.nature.com/articles/s41592-025-02879-w) | [Web App](https://cellsam.deepcell.org)
- [DISSECT](https://github.com/zenglab-pku/DISSECT) - [Python] - Diffusion-based cell segmentation combining cytological image segmentation with transcriptome-guided boundary refinement for Xenium, CosMx, and Stereo-seq | [PyPI](https://pypi.org/project/dissect-st/) | [Paper](https://doi.org/10.1038/s43588-026-01020-x)
- [Cellist](https://github.com/wanglabtongji/Cellist) - [Python] - Multi-modal segmentation combining image and expression signal, benchmarked across Stereo-seq, Seq-Scope, seqFISH+, STARmap and Xenium | [Paper](https://doi.org/10.1038/s41588-026-02610-1)
- [RNA2seg](https://github.com/fish-quant/rna2seg) - [Python] - Generalist segmentation model trained on 4M MERFISH/CosMx cells, fusing RNA point clouds with membrane and nuclear stains; zero-shot capable | [Paper](https://doi.org/10.1186/s13059-025-03908-9)
- [CellART](https://github.com/YangLabHKUST/CellART) - [Python] - Joint cell segmentation and cell type annotation for high-resolution ST (Xenium, Visium HD), combining transcripts, staining images and scRNA-seq references | [Docs](https://cellart.readthedocs.io/en/latest/) | [Paper](https://doi.org/10.1038/s43588-026-01054-1)

**Segmentation-free methods:**
- [SSAM](https://github.com/HiDiHlabs/ssam) - [Python] - Subcellular segmentation-free analysis by multidimensional mRNA density (repo archived 2024-10, reference implementation) | [Paper](https://doi.org/10.1038/s41467-021-23807-4)
- [Points2Regions](https://github.com/wahlby-lab/Points2Regions) - [Python] - Transcript-based region identification without segmentation | [Paper](https://doi.org/10.1002/cyto.a.24884)
- [FICTURE](https://github.com/seqscope/ficture) - [Python] - Scalable segmentation-free analysis of sub-micron resolution ST (superseded in 2026-05 by [punkst](https://github.com/Yichen-Si/punkst)) | [Paper](https://doi.org/10.1038/s41592-024-02415-2)
- [SAINSC](https://github.com/HiDiHlabs/sainsc) - [Python] - Segmentation-free analysis of in situ capture (sequencing-based) data | [Paper](https://doi.org/10.1002/smtd.202401123)

#### VisiumHD Segmentation

- [Bin2Cell](https://github.com/Teichlab/bin2cell) - [Python] - Segmentation for VisiumHD data | [Paper](https://doi.org/10.1093/bioinformatics/btae546)
- [ENACT](https://github.com/Sanofi-Public/enact-pipeline) - [Python] - Enhanced accuracy for VisiumHD segmentation | [Paper](https://doi.org/10.1093/bioinformatics/btaf094)
- [Segmentation and annotation pipeline for VisiumHD with Proseg and Novae](https://rafael-silva-oliveira.github.io/blog/2026/segmentation-and-annotation/) - [Python] - Tutorial with a proposed VisiumHD pipeline using Proseg and Novae
- [SMURF](https://github.com/The-Mitra-Lab/SMURF) - [Python] - Soft-segmentation and manifold-unrolling framework that assigns 2 µm Visium HD bins to StarDist/Cellpose nuclei (fractionally distributing transcripts to optimize per-cell cluster similarity) and "unrolls" cells onto Cartesian coordinates | [Paper](https://doi.org/10.1038/s41467-026-74464-4) | [PyPI](https://pypi.org/project/pysmurf/)

### Cell Annotation

- [STEM](https://github.com/WhirlFirst/STEM) - [Python] - Maps scRNA-seq onto ST with transfer learning to build single-cell spatial landscapes | [Paper](https://doi.org/10.1038/s42003-023-05640-1)
- [TACIT](https://github.com/huynhkl953/TACIT) - [Python] - Automated cell type identification | [Paper](https://doi.org/10.1038/s41467-025-58874-4)
- [moscot](https://github.com/theislab/moscot) - [Python] - Optimal transport-based cell mapping | [Paper](https://doi.org/10.1038/s41586-024-08453-2)
- [CELLama](https://github.com/portrai-io/CELLama) - [Python] - Language-model cell embedding, dataset- and modality-agnostic, used for annotation | [Paper](https://doi.org/10.1002/advs.202513210)
- [STHD](https://github.com/yi-zhang/STHD) - [Python] - Probabilistic cell typing of single 2 um spots in VisiumHD data | [Paper](https://doi.org/10.1186/s13059-025-03608-4)
- [TACCO](https://github.com/simonwm/tacco) - [Python] - Transfer of annotations between single-cell datasets | [Paper](https://doi.org/10.1038/s41587-023-01657-3)
- [Tangram](https://github.com/broadinstitute/Tangram) - [Python] - Label transfer by mapping an scRNA-seq reference onto spatial coordinates (also listed under Gene Imputation for its expression-prediction use) | [Paper](https://doi.org/10.1038/s41592-021-01264-7)
- [MMoCHi](https://github.com/donnafarberlab/MMoCHi) - [Python] - Cell annotation method | [Paper](https://doi.org/10.1016/j.crmeth.2024.100938)
- [CytoSPACE](https://github.com/digitalcytometry/cytospace) - [Python] - High-resolution alignment of single-cell and spatial transcriptomes | [Paper](https://doi.org/10.1038/s41587-023-01697-9)
- [ABCT](https://github.com/ercsb-sp/ABCT) - [R] - Anchor-based Cell Typer | [Paper](https://doi.org/10.1093/gpbjnl/qzag117)
- [STELLAR](https://github.com/snap-stanford/stellar) - [Python] - Annotation of spatially resolved single-cell data with STELLAR | [Paper](https://doi.org/10.1038/s41592-022-01651-8)
- [Vesalius](https://github.com/WonLab-CS/Vesalius) - [R] - Multi-scale and multi-context interpretable mapping of cell states across heterogeneous spatial samples | [Paper](https://doi.org/10.15252/msb.202211080)
- [STALocator](https://github.com/zhanglabtools/STALocator) - [Python] - ST-Aided Locator using deep learning to localize cells from single-cell RNA-seq data onto tissue slices
- [CMAP](https://github.com/SuoLab-GZLab/CMAP) - [Python] - Cellular Mapping of Attributes with Position, maps large-scale individual cells to precise spatial locations using divide-and-conquer strategy
- [TransST](https://doi.org/10.1186/s12859-025-06099-z) - [R] - Transfer learning framework leveraging cell-labeled information from external sources for cell-level heterogeneity inference | [GitHub](https://github.com/shuoshuoliu/TransST)
- [InSituType](https://github.com/Nanostring-Biostats/InSituType) - [R] - Cell typing for CosMx SMI spatial transcriptomics | [Preprint](https://doi.org/10.1101/2022.10.19.512902)
- [HieraType](https://github.com/Nanostring-Biostats/CosMx-Analysis-Scratch-Space/tree/Main/_code/HieraType) - [R] - Hierarchical cell typing using RNA + protein for CosMx SMI
- [CosMx-Cell-Profiles](https://github.com/Nanostring-Biostats/CosMx-Cell-Profiles) - [R] - Collection of reference datasets for CosMx SMI
- [GARDEN](https://github.com/Briskzxm/GARDEN) - [Python] - Graph-based dynamic attention framework for identifying rare pathogenic cell populations (disease-driving cells often missed by standard methods), enables 3D tissue reconstruction | [Paper](https://doi.org/10.1038/s41467-026-68500-6)
- [Spatial-ID](https://github.com/TencentAILabHealthcare/spatialID) - [Python] - Supervision-based cell typing for high-throughput cell-level SRT via transfer learning from scRNA-seq + spatial embedding | [Paper](https://doi.org/10.1038/s41467-022-35288-0)
- [HiCAT](https://github.com/jinghuang-stats/HiCAT) - [Python] - Hierarchical atlas-guided annotation transfer for cohort-scale spatial omics | [Preprint](https://doi.org/10.64898/2026.05.27.728266)

### Cell Deconvolution

- [RCTD](https://github.com/dmcable/spacexr) - [R] - Robust cell type decomposition | [Paper](https://doi.org/10.1038/s41587-021-00830-w)
- [rctd-py](https://github.com/p-gueguen/rctd-py) - [Python] - Python reimplementation of the RCTD algorithm with GPU acceleration 
- [Cell2location](https://github.com/BayraktarLab/cell2location) - [Python] - Mapping scRNA-seq to spatial data | [Paper](https://doi.org/10.1038/s41587-021-01139-4)
- [SPOTlight](https://github.com/MarcElosua/SPOTlight) - [R] - Seeded NMF regression to deconvolute spatial spots | [Paper](https://doi.org/10.1093/nar/gkab043)
- [CARD](https://github.com/YMa-lab/CARD) - [R] - Spatially informed cell-type deconvolution | [Paper](https://doi.org/10.1038/s41587-022-01273-7)
- [FlashDeconv](https://github.com/cafferychen777/flashdeconv) - [Python] - Atlas-scale spatial deconvolution via structure-preserving sketching with linear O(N) scalability | [Paper](https://doi.org/10.64898/2025.12.22.696108) | [PyPI](https://pypi.org/project/flashdeconv/)
- [UCASpatial](https://github.com/BIGHanLab/UCASpatial) - [R] - Ultra-precision spatial deconvolution using entropy-based weighting of cell-identity genes to robustly map low-abundance and transcriptionally heterogeneous cell subpopulations | [Paper](https://doi.org/10.1038/s41467-026-70645-3) | [Docs](https://bighanlab.github.io/UCASpatial/)
- [RETROFIT](https://github.com/qunhualilab/retrofit) - [R] - Bayesian reference-free deconvolution requiring no single-cell reference or marker genes; effective down to Visium HD near-single-cell resolution | [Paper](https://doi.org/10.1038/s41467-026-74928-7) | [Bioconductor](https://bioconductor.org/packages/retrofit)
- [SpaCET](https://github.com/data2intelligence/SpaCET) - [R] - Tumour-aware deconvolution that infers malignant cell fractions from CNV/TCGA signatures without a matched scRNA-seq reference (uses built-in immune/stromal dictionary for non-malignant lineages) | [Paper](https://doi.org/10.1038/s41467-023-36062-6)
- [spacedeconv](https://github.com/omnideconv/spacedeconv) - [R] - Unified interface to 30+ spatial deconvolution tools behind one input/output contract | [Preprint](https://doi.org/10.21203/rs.3.rs-5102166/v1)

### Differential Expression

- [C-SIDE](https://github.com/dmcable/spacexr) - [R] - Cell type-Specific Inference of Differential Expression in spatial transcriptomics | [Paper](https://doi.org/10.1038/s41592-022-01575-3)
- [Niche-DE](https://github.com/kaishumason/NicheDE) - [R] - Niche-differential gene expression analysis identifying context-dependent cell-cell interactions | [Paper](https://doi.org/10.1186/s13059-023-03159-6)
- [smiDE](https://doi.org/10.1186/s13059-025-03867-1) - [R] - Spatial differential expression method | [GitHub](https://github.com/Nanostring-Biostats/CosMx-Analysis-Scratch-Space/tree/Main/_code/smiDE)
- [spatialGE](https://github.com/FridleyLab/spatialGE) - [R] - Spatial gene expression analysis | [Paper](https://doi.org/10.1093/bioinformatics/btac145)
- [Vespucci](https://github.com/neurorestore/Vespucci) - [R] - Prioritize spatial regions involved in the response to an experimental perturbation in spatial transcriptomics
- [CSDE](https://github.com/YosefLab/CSDE) - [Python] - Corrected Spatial Differential Expression using Prediction-Powered Inference to account for preprocessing uncertainties (segmentation, quantification, cell typing) | [Paper](https://doi.org/10.1186/s13059-026-04302-9)
- [SpNeigh](https://github.com/jinming-cheng/SpNeigh) - [R] - Boundary- and gradient-aware spatial differential expression for high-resolution ST (Xenium, MERFISH, Visium HD): neighborhood extraction, distance-weighted/spline DE, and spatial enrichment scoring | [Paper](https://doi.org/10.1093/nargab/lqag039)
- [SpaceMarkers](https://github.com/DeshpandeLab/SpaceMarkers) - [R] - Infers interaction-driven molecular changes from overlapping latent-space patterns: genes that change because two cell populations are adjacent | [Paper](https://doi.org/10.1016/j.cels.2023.03.004)
- [VIMA](https://github.com/immunogenomics/vima) - [Python] - Variational inference-based microniche analysis for well-powered multi-sample case-control testing in spatial molecular data | [Paper](https://doi.org/10.1038/s41592-026-03236-1)

### Spatially Variable Genes

- [PROST](https://github.com/Tang-Lab-super/PROST) - [Python] - Detection of spatially variable genes | [Paper](https://doi.org/10.1038/s41467-024-44835-w)
- [SpatialDE](https://github.com/Teichlab/SpatialDE) - [Python] - Spatial differential expression analysis | [Paper](https://doi.org/10.1038/nmeth.4636)
- [SPARK-X](https://github.com/xzhoulab/SPARK) - [R] - Detection of spatially variable genes, best performing | [Paper](https://doi.org/10.1186/s13059-021-02404-0)
- [Hotspot](https://github.com/YosefLab/Hotspot) - [Python] - Identify informative gene modules with lowest false positive rate | [Paper](https://doi.org/10.1016/j.cels.2021.04.005)
- [SOMDE](https://github.com/XuegongLab/somde) - [Python] - Self-organizing map for spatially variable gene detection with optimization | [Paper](https://doi.org/10.1093/bioinformatics/btab471)
- [trendsceek](https://github.com/edsgard/trendsceek) - [R] - Identification of spatial expression trends | [Paper](https://doi.org/10.1038/nmeth.4634)
- [nnSVG](https://github.com/lmweber/nnSVG) - [R] - Scalable identification of spatially variable genes using nearest-neighbor Gaussian processes | [Paper](https://doi.org/10.1038/s41467-023-39748-z)
- [SLOPER](https://github.com/chitra-lab/SLOPER) - [Python] - Score-based learning of Poisson-modeled expression rates for spatial gene modules and tissue organization patterns
- [FlashS](https://github.com/cafferychen777/FlashS) - [Python] - Frequency-domain Gaussian kernel testing for SVG detection, where expression sparsity accelerates rather than hinders computation | [PyPI](https://pypi.org/project/flashs/)
- [MERINGUE](https://github.com/JEFworks-Lab/MERINGUE) - [R] - Spatial autocorrelation and cross-correlation analysis robust to non-uniform cell density | [Paper](https://doi.org/10.1101/gr.271288.120)

### Integration

- [PRECAST](https://github.com/feiyoung/PRECAST) - [R] - Probabilistic embedding, clustering, and alignment for integrating spatial transcriptomics data | [Paper](https://doi.org/10.1038/s41467-023-35947-w)
- [MISO](https://github.com/kpcoleman/miso) - [Python] - MultI-modal Spatial Omics for versatile feature extraction and clustering (Coleman Lab) | [Paper](https://doi.org/10.1038/s41592-024-02574-2)
- [SpatialMETA](https://github.com/WanluLiuLab/SpatialMETA) - [Python] - Joint analysis of spatial transcriptomics and metabolomics via CVAE | [Docs](https://spatialmeta.readthedocs.io/)
- [pyWNN](https://github.com/dylkot/pyWNN) - [Python] - Weighted Nearest Neighbors (WNN) implementation for Scanpy
- [MOFA-FLEX](https://github.com/bioFAM/mofaflex) - [Python] - Factor model framework for integrating omics data with prior knowledge | [Docs](https://mofaflex.readthedocs.io/) | [Preprint](https://doi.org/10.1101/2025.11.03.686250)
- [SIMO](https://github.com/ZJUFanLab/SIMO) - [Python] - Spatial Integration of Multi-Omics through probabilistic alignment integrating spatial transcriptomics with multiple single-cell modalities | [Paper](https://doi.org/10.1038/s41467-025-56523-4)
- [GSI](https://doi.org/10.1093/bioinformatics/btaf350) - [Python] - Gene Spatial Integration using deep learning with representation learning to extract spatial distribution of genes | [GitHub](https://github.com/Riandanis/Spatial_Integration_GSI) | [Zenodo](https://doi.org/10.5281/zenodo.15165223)
- [SPACE-seq](https://doi.org/10.1073/pnas.2424070122) - [Paper] - Unified molecular approach for spatial multiomics enabling simultaneous analysis of chromatin accessibility, mitochondrial DNA mutations, and gene expression on standard 10× Genomics Visium CytAssist platform
- [LLOKI](https://github.com/ma-compbio/LLOKI) - [Python] - Cross-platform spatial transcriptomics integration using optimal transport and scGPT foundation models for unified features across different gene panels (RECOMB 2025) | [Paper](https://doi.org/10.1101/gr.280803.125)
- [LYNX](https://github.com/azizilab/Lynx) - [Python] - Deep generative model integrating paired spatial multi-modal data (RNA, protein, metabolomics, H&E) from adjacent sections to infer microenvironmental gradients and cell-state transitions | [Docs](https://lynx-spatial.readthedocs.io) | [Preprint](https://doi.org/10.64898/2026.07.09.737574)
- [INSPIRE](https://github.com/jiazhao97/INSPIRE) - [Python] - Adversarial GNN plus NMF integration of many ST datasets, yielding interpretable spatial factors and gene programs; scales to Stereo-seq | [Paper](https://doi.org/10.1038/s41588-026-02579-x)
- [SpaMosaic](https://github.com/JinmiaoChenLab/SpaMosaic) - [Python] - Mosaic integration of spatial multi-omics with only partially overlapping modalities, with missing-modality imputation | [Paper](https://doi.org/10.1038/s41588-026-02573-3)
- [DIRAC](https://github.com/boxiangliulab/DIRAC) - [Python] - Graph neural network with adversarial calibration for vertical and horizontal integration of spatial multi-omics into a domain-invariant embedding, with label transfer from spatial or single-cell references | [Docs](https://dirac-tutorial.readthedocs.io/en/latest/) | [Paper](https://doi.org/10.1038/s41592-026-03282-9)
- [CORAL](https://github.com/zou-group/CORAL) - [Python] - Graph-based deep generative model integrating unmatched spatial omics of different resolutions (transcriptomics, proteomics, metabolomics, ATAC); joint single-cell embeddings, deconvolution of the lower-resolution modality, cell-cell interactions and niches (Zou Lab) | [Docs](https://coral-omics.readthedocs.io/en/latest/) | [Paper](https://doi.org/10.1038/s41588-026-02821-6)

### Cell Niches & Tissue Domains

> (**Smaller**) Cell types → Cell modules/neighborhoods → Niches/tissue domains (**Larger**)

- [BANKSY](https://github.com/prabhakarlab/Banksy) - [Python/R] - Unified cell typing and tissue domain segmentation | [Paper](https://doi.org/10.1038/s41588-024-01664-3)
- [CellCharter](https://github.com/CSOgroup/cellcharter) - [Python] - Hierarchical niche detection | [Paper](https://doi.org/10.1038/s41588-023-01588-4)
- [SpatialGLUE](https://github.com/JinmiaoChenLab/SpatialGlue) - [Python] - Multi-omics cell niche identification | [Paper](https://doi.org/10.1038/s41592-024-02316-4)
- [smoothclust](https://github.com/lmweber/smoothclust) - [R] - Spatial clustering | [Preprint](https://doi.org/10.64898/2026.10.26.761912)
- [SpaTopic](https://github.com/compbioNJU/SpaTopic) - [R] - Spatial topic modeling | [Paper](https://doi.org/10.1126/sciadv.adp4942)
- [hdWGCNA](https://smorabit.github.io/hdWGCNA/articles/ST_basics.html) - [R] - Weighted gene correlation network analysis | [Paper](https://doi.org/10.1016/j.crmeth.2023.100498)
- [GASTON](https://github.com/raphael-group/GASTON) - [Python] - Graph-based spatial domain detection | [Paper](https://doi.org/10.1038/s41592-024-02503-3)
- [PAST](https://github.com/lizhen18THU/PAST) - [Python] - Prior-based self-attention method for spatial transcriptomics tissue domain identification | [Paper](https://doi.org/10.1101/gr.277891.123)
- [SpatialMNN](https://github.com/Pixel-Dream/spatialMNN) - [R] - Identification of shared niches between slides | [Paper](https://doi.org/10.1093/bioinformatics/btaf403)
- [NicheCompass](https://github.com/Lotfollahi-lab/nichecompass) - [Python] - End-to-end analysis of spatial multi-omics data | [Paper](https://doi.org/10.1038/s41588-025-02120-6)
- [Proust](https://github.com/JianingYao/proust) - [Python] - Spatial domain detection using contrastive self-supervised learning for spatial multi-omics technologies (multi-modal domains) | [Paper](https://doi.org/10.1101/gr.279380.124)
- [SpaGCN](https://github.com/jianhuupenn/SpaGCN) - [Python] - Graph convolutional network integrating gene expression, spatial location and histology to identify spatial domains and spatially variable genes | [Paper](https://doi.org/10.1038/s41592-021-01255-8)
- [STAMP](https://github.com/JinmiaoChenLab/scTM) - [Python] - Spatial Transcriptomics Analysis with topic Modeling, provides interpretable dimension reduction through deep generative modeling discovering tissue domains and cellular communication patterns | [Paper](https://doi.org/10.1038/s41592-024-02463-8)
- [DeepGFT](https://doi.org/10.1186/s13059-025-03631-5) - [Python] - Combines deep learning with graph Fourier transform for spatial domain identification | [GitHub](https://github.com/jxLiu-bio/DeepGFT) | [Zenodo](https://doi.org/10.5281/zenodo.15073243)
- [SpatialFusion](https://github.com/uhlerlab/spatialfusion) - [Python] - A lightweight multimodal foundation model for pathway-informed spatial niche mapping | [Preprint](https://doi.org/10.64898/2026.03.16.712056)
- [SpaHDmap](https://github.com/sldyns/SpaHDmap) - [Python] - High-definition spatial embedding integrating expression NMF with histology image encoder-decoder for spatial domain detection at enhanced resolution | [Paper](https://doi.org/10.1038/s41556-025-01838-z)
- [SpatialEcoTyper](https://github.com/digitalcytometry/spatialecotyper) - [R] - Discovers and recovers spatially distinct multicellular communities from ST, scRNA-seq, and bulk data | [Paper](https://doi.org/10.1038/s41586-026-10452-4) | [Docs](https://digitalcytometry.github.io/spatialecotyper)
- [STAGATE](https://github.com/zhanglabtools/STAGATE) - [Python] - Graph-attention autoencoder for spatial domain identification; standard benchmark comparator (upstream inactive since 2022) | [Paper](https://doi.org/10.1038/s41467-022-29439-6)
- [GraphST](https://github.com/JinmiaoChenLab/GraphST) - [Python] - Graph self-supervised contrastive learning for spatial domains, vertical/horizontal integration and deconvolution | [Paper](https://doi.org/10.1038/s41467-023-36796-3)
- [lisaClust](https://github.com/SydneyBioX/lisaClust) - [R] - Clusters tissue into spatial regions using local indicators of spatial association between cell types | [Paper](https://doi.org/10.1002/cyto.a.24729)
- [SpaNiche](https://github.com/SiyuanHuang1/SpaNiche) - [R] - Graph-regularized joint NMF over cell abundance and ligand-receptor expression to call colocalization patterns and multi-sample ecotypes | [Paper](https://doi.org/10.1186/s13059-026-04069-z)
- [SpatialRNA](https://github.com/ruqianl/spatialrna) - [Python] - Framework for applying Graph Neural Network models to single-molecule spatial transcriptomics data for spatial domain identification | [Paper](https://doi.org/10.1093/bioinformatics/btaf659)
- [STEAM](https://github.com/fanzhanglab/STEAM) - [Python] - Spatial Transcriptomics Evaluation Algorithm and Metric for assessing spatial clustering consistency and reproducibility | [Paper](https://doi.org/10.1093/bib/bbaf570)

### Cell Distances & Neighborhood

- [CRAWDAD](https://github.com/JEFworks-Lab/CRAWDAD) - [R] - Cell relationship analysis with directional adjacency distributions | [Paper](https://doi.org/10.1038/s41467-024-55700-1)
- [HoodscanR](https://github.com/DavisLaboratory/hoodscanR) - [R] - Neighborhood analysis | [Paper](https://doi.org/10.1093/bioinformatics/btag609)
- [SpicyR](https://sydneybiox.github.io/spicyR/) - [R] - Spatial analysis in R | [Paper](https://doi.org/10.1093/bioinformatics/btac268)
- [MISTy](https://github.com/saezlab/mistyR) - [R] - Explainable multiview framework for dissecting spatial relationships from highly multiplexed data | [Paper](https://doi.org/10.1186/s13059-022-02663-5)
- [SpatialCorr](https://github.com/mbernste/SpatialCorr) - [Python] - Identifying gene sets with spatially varying correlation structure | [Paper](https://doi.org/10.1016/j.crmeth.2022.100369)
- [CatsCradle](https://github.com/AnnaLaddach/CatsCradle) - [R] - Spatial analysis framework for tissue neighbourhoods
- [RIPPLE](https://github.com/Maier-Lab/RIPPLE) - [R] - Replicate-aware detection of cell-type-anchored proximity gradients, with GPU permutation testing | [Preprint](https://doi.org/10.64898/2026.07.23.740288)

### Spatial Trajectories

- [spaTrack](https://github.com/yzf072/spaTrack) - [Python] - Spatial trajectory analysis | [Paper](https://doi.org/10.1016/j.cels.2025.101194)
- [scSpace](https://github.com/ZJUFanLab/scSpace) - [Python] - Reconstruction of cell pseudo-space from single-cell RNA sequencing data | [Paper](https://doi.org/10.1038/s41467-023-38121-4)
- [SOCS](https://github.com/algo-bio-lab/SOCS) - [Python] - Accurate trajectory inference in time-series spatial transcriptomics with structurally-constrained optimal transport
- [STORIES](https://github.com/cantinilab/stories) - [Python] - Spatiotemporal Reconstruction Using Optimal Transport for cell trajectory inference from spatial transcriptomics profiled at multiple time points | [Paper](https://doi.org/10.1038/s41592-025-02855-4)
- [ONTraC](https://github.com/gyuanlab/ONTraC) - [Python] - Ordered Niche Trajectory Construction | [Paper](https://doi.org/10.1186/s13059-025-03588-5)

### Cell-Cell Communication

- [Spacia](https://github.com/yunguan-wang/Spacia) - [Python] - Spatial cell-cell interaction analysis
- [CellAgentChat](https://github.com/mcgilldinglab/CellAgentChat) - [Python] - Agent-based cell communication modeling | [Paper](https://doi.org/10.1101/gr.279771.124)
- [SpaTalk](https://github.com/ZJUFanLab/SpaTalk) - [R] - Knowledge-graph-based cell-cell communication inference | [Paper](https://doi.org/10.1038/s41467-022-32111-8)
- [SpaOTsc](https://github.com/zcang/SpaOTsc) - [Python] - Infers signalling relationships between cells via optimal transport (also listed under Gene Imputation for its spatial-mapping use)
- [MISTy](https://github.com/saezlab/mistyR) - [R] - Multi-view modelling of ligand-receptor and pathway views to attribute expression to intercellular signalling (also listed under Cell Distances for its neighbourhood views) | [Paper](https://doi.org/10.1186/s13059-022-02663-5)
- [DeepLinc](https://github.com/xryanglab/DeepLinc) - [Python] - De novo reconstruction of cell interaction landscapes | [Paper](https://doi.org/10.1186/s13059-022-02692-0)
- [CellChat](https://github.com/jinworks/CellChat?tab=readme-ov-file) - [R] - Inference of cell-cell communication from multiple spatially resolved transcriptomics datasets | [Paper](https://doi.org/10.1038/s41596-024-01045-4)
- [COMMOT](https://github.com/zcang/COMMOT) - [Python] - Screening cell-cell communication in spatial transcriptomics via collective optimal transport | [Paper](https://doi.org/10.1038/s41592-022-01728-4)
- [NicheNet](https://github.com/saeyslab/nichenetr) - [R] - Linking ligands to downstream target gene regulation | [Paper](https://doi.org/10.1038/s41592-019-0667-5)
- [DeepTalk](https://github.com/JiangBioLab/DeepTalk) - [Python] - Single-cell resolution cell-cell communication using deep learning
- [CellNEST](https://github.com/schwartzlab-methods/CellNEST) - [Python] - Cell–cell relay networks using attention mechanisms on spatial transcriptomics | [Paper](https://doi.org/10.1038/s41592-025-02721-3)
- [FlowSig](https://github.com/axelalmet/flowsig) - [Python] - Inferring pattern-driving intercellular flows from single-cell and spatial transcriptomics | [Paper](https://doi.org/10.1038/s41592-024-02480-7)
- [CytoSignal](https://github.com/welch-lab/cytosignal) - [R] - Detects locations and dynamics of ligand-receptor signaling at single-cell resolution from spatial transcriptomic data (VeloCytoSignal captures temporal signaling velocity) | [Paper](https://doi.org/10.1038/s41588-026-02624-9)
- [LIANA+](https://github.com/scverse/liana) - [Python] - All-in-one CCC framework: 8 ligand-receptor methods with consensus ranking, spatially-aware bivariate scores and MOFA-based multi-condition analysis | [Paper](https://doi.org/10.1038/s41556-024-01469-w)
- [SpatialDM](https://github.com/StatBiomed/SpatialDM) - [Python] - Bivariate Moran's I on ligand-receptor pairs with an analytical null, giving per-spot interaction calls | [Paper](https://doi.org/10.1038/s41467-023-39608-w)
- [FineST](https://github.com/StatBiomed/FineST) - [Python] - Fuses histology foundation-model features with ST for nuclei-resolved imputation and ligand-receptor interaction discovery | [Paper](https://doi.org/10.1038/s41467-026-70528-7)
- [MaskTalk](https://github.com/JiaPP1994/MaskTalk) - [Python] - Cell-identity-gated spatial lag model for target-aware cell-cell communication at single-cell resolution | [Preprint](https://doi.org/10.64898/2026.08.02.741948)

### Metacells & Scalability

- [SuperSpot](https://github.com/GfellerLab/SuperSpot) - [R] - Metacell analysis for spatial data | [Paper](https://doi.org/10.1093/bioinformatics/btae734)
- [SEraster](https://github.com/JEFworks-Lab/SEraster) - [R] - Rasterization method for spatial data processing | [Paper](https://doi.org/10.1093/bioinformatics/btae412)

### Subcellular Analysis

- [Sprawl](https://github.com/salzman-lab/SPRAWL) - [Python] - Subcellular transcript localization | [Paper](https://doi.org/10.7554/elife.87517)
- [Bento](https://github.com/YeoLab/bento-tools) - [Python] - Python toolkit for subcellular analysis of spatial transcriptomics data | [Paper](https://doi.org/10.1186/s13059-024-03217-7)
- [FISHfactor](https://github.com/bioFAM/FISHFactor) - [Python] - Analysis of subcellular transcript patterns | [Paper](https://doi.org/10.1093/bioinformatics/btad183)
- [InSTAnT](https://github.com/bhavaygg/InSTAnT) - [Python] - Intracellular spatial transcript analysis | [Paper](https://doi.org/10.1038/s41467-024-49457-w)
- [troutpy](https://github.com/theislab/troutpy) - [Python] - Analysis of transcripts outside segmented cells in spatial transcriptomics data
- [smoppix](https://github.com/sthawinke/smoppix) - [R] - Nonparametric probabilistic-index tests for uni- and bivariate single-molecule localization patterns, avoiding segmentation and density estimation | [Paper](https://doi.org/10.1186/s13059-026-03976-5)
- [pyTrance](https://github.com/rajewsky-lab/pytrance) - [Python] - Finds co-localizing RNAs in subcellular imaging-based ST via latent embeddings | [Preprint](https://doi.org/10.64898/2026.05.07.723470)

### Copy Number Variations

- [CalicoST](https://github.com/raphael-group/CalicoST) - [Python] - CNV detection in spatial data | [Paper](https://doi.org/10.1038/s41592-024-02511-3)
- [inSituCNV](https://github.com/Moldia/InSituCNV) - [Python] - Inference of Copy Number Variations in Image-Based Spatial Transcriptomics | [Preprint](https://doi.org/10.1101/2025.07.02.662761)
- [SpaCNA](https://github.com/XiDsLab/SpaCNA) - [R] - Spatially aware CNA detection using morphology-matched neighbour aggregation and a hidden Markov random field; supports 3D | [Paper](https://doi.org/10.1038/s41467-026-72284-0)
- [fastCNV](https://github.com/bioinfo-MUST/fastCNV) - [R] - Fast putative CNV detection in single-cell and spatial transcriptomics data | [Paper](https://doi.org/10.1186/s13073-026-01731-w)
- [SpatialInferCNV](https://github.com/aerickso/SpatialInferCNV) - [R] - Clone calling from Visium in cancer; underpins Erickson et al., Nature 608:360 (reference implementation, inactive since 2022)
- [SPICE](https://github.com/kzb193/SPICE) - [R] - Calls somatic copy-number events from spatially resolved transcriptomics | [Preprint](https://doi.org/10.64898/2026.06.30.735508)

### Isoform Analysis

- [SPLISOSM](https://github.com/JiayuSuPKU/SPLISOSM) - [Python] - Spatial isoform statistical modeling for detecting isoform-resolution patterns (alternative splicing, polyadenylation) from spatial transcriptomics data | [Paper](https://www.nature.com/articles/s41587-025-02965-6) | [Docs](https://splisosm.readthedocs.io/)
- [Sicelore-2.1](https://github.com/ucagenomix/sicelore-2.1) - [Java] - Barcode and UMI assignment plus isoform quantification for Nanopore long-read Visium; produces the isoform-level spatial counts that downstream tests consume | [Paper](https://doi.org/10.1093/nar/gkad169)

### Transcription Factors & Gene Regulatory Networks

- [STAN](https://github.com/osmanbeyoglulab/STAN) - [Python] - Spatial transcription factor analysis | [Paper](https://doi.org/10.1093/nar/gkaf1473)
- [SpaGRN](https://github.com/BGI-Qingdao/SpaGRN) - [Python] - Spatially aware GRN inference using ligand-receptor-mediated spatial co-expression (bivariate Moran/Geary) on Stereo-seq and imaging ST | [Paper](https://doi.org/10.1016/j.cels.2025.101243)

## Technical Enhancements

### Slide Alignment

- [PASTE](https://github.com/raphael-group/paste)/[PASTE2](https://github.com/raphael-group/paste2) - [Python] - Probabilistic alignment of spatial transcriptomics experiments | [Paper](https://doi.org/10.1038/s41592-022-01459-6)
- [SPIRAL](https://github.com/guott15/SPIRAL) - [Python] - Integrating and aligning spatially resolved transcriptomics data across different experiments, conditions, and technologies
- [TOAST](https://github.com/cecca46/TOAST) - [Python] - Topography Aware Optimal Transport for Alignment of Spatial Omics Data | [Paper](https://doi.org/10.1016/j.crmeth.2026.101373)
- [STalign](https://github.com/JEFworks-Lab/STalign) - [Python] - Alignment of spatial transcriptomics data using diffeomorphic metric mapping (JEFworks Lab) | [Paper](https://doi.org/10.1038/s41467-023-43915-7)
- [SPCoral](https://github.com/LiHongCSBLab/SPCoral) - [Python] - Spatial multi-modal alignment and integration | [Preprint](https://doi.org/10.64898/2026.02.02.703207)
- [SPOmiAlign](https://github.com/wangyiyuyang/SPOmiAlign) - [Python] - Multi-modal spatial alignment and integration for transcriptomics and metabolomics | [Paper](https://doi.org/10.1093/bib/bbag331)
- [MALDI-MSI Overlay](https://github.com/M4i-Imaging-Mass-Spectrometry/MALDI-MSI---Spatial-Transcriptomics-Overlay) - [Python] - Script for co-registration of MALDI-MSI and spatial transcriptomics from One Slide Two Worlds | [Paper](https://doi.org/10.1038/s41598-025-26735-1)
- [SpaMTP](https://github.com/GenomicsMachineLearning/SpaMTP) - [R] - Integrative analysis and visualization of spatial metabolomics and transcriptomics, including MSI-ST co-registration (Cardinal + Seurat) | [Paper](https://doi.org/10.1038/s41592-026-03140-8)
- [SANTO](https://github.com/leihouyeung/SANTO) - [Python] - A coarse-to-fine alignment and stitching method for spatial omics
- [3d-OT](https://github.com/dbjzs/3d-OT) - [Python] - Geometry-aware heterogeneous slice alignment of spatial multi-omics via soft-correspondence optimal transport, handling nonrigid deformation | [Paper](https://doi.org/10.1038/s41592-026-03034-9)
- [VALIS](https://github.com/MathOnco/valis) - [Python] - Automated rigid and non-rigid registration of brightfield/IF whole-slide image series and 3D serial-section reconstruction; registers the images rather than the coordinates | [Paper](https://doi.org/10.1038/s41467-023-40218-9)
- [Space-map](https://github.com/czhu/space-map) - [Python] - 3D single-cell spatial atlas reconstruction from serial tissue sections | [Paper](https://doi.org/10.1038/s41592-026-03310-8)

### Super Resolution

- [TESLA](https://github.com/jianhuupenn/TESLA) - [Python] - Super resolution for 10X Visium | [Paper](https://doi.org/10.1016/j.cels.2023.03.008)
- [istar](https://github.com/daviddaiweizhang/istar) - [Python] - Super resolution for Visium | [Paper](https://doi.org/10.1038/s41587-023-02019-9)
- [BayesSPACE](https://github.com/edward130603/BayesSpace) - [R] - Subspot resolution | [Paper](https://doi.org/10.1038/s41587-021-00935-2)
- [Spotiphy](https://github.com/jyyulab/Spotiphy) - [Python] - Super resolution tool for spatial data | [Paper](https://doi.org/10.1038/s41592-025-02622-5)
- [iSCALE](https://github.com/amesch441/iSCALE) - [Python] - Integrates sparse ST captures with whole-slide histology to reconstruct cellular-level super-resolution expression across large tissues | [Paper](https://doi.org/10.1038/s41592-025-02770-8)

### Transcripts + Histology

- [ST-Net](https://github.com/bryanhe/ST-Net) - [Python] - Integrating spatial gene expression and tumor morphology via deep learning
- [SpatialDIVA](https://github.com/hsmaan/SpatialDIVA) - [Python] - Multi-modal disentanglement of spatial transcriptomics and histopathology imaging data | [Preprint](https://doi.org/10.1101/2025.02.19.638201)
- [HEST](https://github.com/mahmoodlab/HEST) - [Python] - Dataset for Spatial Transcriptomics and Histology Image Analysis
- [CellLENS](https://github.com/sggao/celllens/) - [Python] - Cell Local Environment Neighborhood Scan | [Paper](https://doi.org/10.1038/s41590-025-02163-1)
- [DeepSpot](https://github.com/ratschlab/DeepSpot) - [Python] - Leveraging Spatial Context for Enhanced Spatial Transcriptomics Prediction from H&E Images | [Paper](https://www.medrxiv.org/content/10.1101/2025.02.09.25321567v3)
- [SpatialWhisperer](https://github.com/zinagoodlab/spatialwhisperer) - [Python] - Trimodal contrastive foundation model embedding H&E images, spatial transcriptomes, and text into a shared 512-D space for zero-shot histopathology annotation and cross-modal retrieval (ICML 2026) | [HuggingFace](https://huggingface.co/Good-Lab/spatialwhisperer)
- [DeepSpotM](https://github.com/ratschlab/DeepSpotM) - [Python] - Multimodal foundation model predicting transcriptome-wide (~19k genes) virtual ST from H&E tiles via a LoRA-adapted pathology backbone with a cross-attention gene decoder and a gene router hypernetwork that draws frozen embeddings from DNA/RNA/protein/single-cell/text FMs (Evo2, Orthrus, ProtT5, scGPT, Apertus), enabling zero-shot prediction of unseen genes | [Paper](https://doi.org/10.64898/2026.06.19.26356060) | [HuggingFace](https://huggingface.co/ratschlab/DeepSpotM)
- [DeepSpot-M kidney (KPMP)](https://github.com/ratschlab/projects2026-kidney-kpmp-analysis) - [Python] - Applies DeepSpot-M to KPMP kidney biopsies: transcriptome-wide virtual ST from H&E linked to molecular programs of kidney injury, repair, fibrosis and kidney function | [Paper](https://www.medrxiv.org/content/10.64898/2026.11.17.26368273v1)
- [DeepSpot2Cell](https://github.com/ratschlab/DeepSpot2Cell) - [Python] - Predicting virtual single-cell spatial transcriptomics from H&E images using spot-level supervision (NeurIPS 2025 Imageomics) | [Paper](https://openreview.net/forum?id=ofCkwXQKaz)
- [SpotWhisperer](https://medical-epigenomics.org/papers/spotwhisperer/) - [Python] - Molecularly informed analysis of histopathology images using natural language | [Paper](https://doi.org/10.1101/2025.07.14.664402) | [Viewer](https://github.com/epigen/cellxgene)
- [STPath](https://github.com/Graph-and-Geometric-Learning/STPath) - [Python] - A Generative Foundation Model for Integrating Spatial Transcriptomics and Whole Slide Images | [Paper](https://doi.org/10.1038/s41746-025-02020-3)
- [STFlow](https://github.com/Graph-and-Geometric-Learning/STFlow) - [Python] - Scalable generation of spatial transcriptomics from histology images via whole-slide flow matching | [Preprint](https://arxiv.org/abs/2506.05361)
- [AESTETIK](https://github.com/ratschlab/aestetik) - [Python] - Representation learning for multi-modal spatially resolved transcriptomics data (Bioinformatics) | [Paper](https://doi.org/10.1093/bioinformatics/btag316)
- [Spatial-Continuum-Oncology](https://github.com/Lukecele/spatial-continuum-oncology) - [Python] - Biophysical reaction-diffusion transport theory of pharmacological sanctuaries and in silico resistance prediction in NSCLC (RUO) | [Paper](https://doi.org/10.21203/rs.3.rs-11530312/v1)
- [BLEEP](https://github.com/bowang-lab/BLEEP) - [Python] - Bi-modal contrastive learning pairing H&E image patches and spatial transcriptomics for retrieval-based gene expression prediction (NeurIPS 2023) | [Paper](https://arxiv.org/abs/2306.01859)
- [TRIPLEX](https://github.com/NEXGEM/TRIPLEX) - [Python] - Multi-resolution transformer fusing target spot, local context, and global WSI morphology for spatial gene expression prediction from histology (CVPR 2024) | [Paper](https://doi.org/10.1109/cvpr52733.2024.01101)
- [GHIST](https://github.com/SydneyBioX/GHIST) - [Python] - Deep learning framework predicting spatially resolved single-cell gene expression directly from H&E histology images | [Paper](https://doi.org/10.1038/s41592-025-02795-z)
- [Morph2Mol](https://github.com/zchxhcz1/Morph2Mol) - [Python] - Morphology-to-molecular framework predicting transcriptome-wide single-cell spatial gene expression from H&E histology via SE(2)-equivariant encoding and retrieval (paper revised as VOICE) | [Preprint](https://arxiv.org/abs/2608.08366)
- [HistoCell](https://github.com/recolyce/HistoCell) - [Python] - Weakly-supervised deep learning framework inferring super-resolution single-cell spatial profiles directly from H&E histology | [Paper](https://doi.org/10.1038/s41467-025-57072-6)

## Benchmarks

- [ST technology comparison (tumor cryosections)](https://doi.org/10.1186/s13059-025-03624-4) - [Paper] - RNAscope HiPlex, Molecular Cartography, MERFISH, Xenium and Visium compared on the same medulloblastoma cryosections
- [RCTD and Cell2location benchmark](https://doi.org/10.7554/elife.88431.3) - [Paper] - Spotless reproducible deconvolution benchmark; RCTD and Cell2location among top performers
- [Spatial clustering benchmark](https://www.nature.com/articles/s41592-024-02215-8) - [Paper] - Comparison of clustering methods
- [Spatialbench](https://github.com/latchbio/spatialbench) - [Python] - Benchmark for evaluating AI agents on spatial biology analysis tasks
- [Nature Communications review](https://www.nature.com/articles/s41467-023-37168-7#Fig2) - [Paper] - Confirms Cell2location performance
- [Open problems benchmark](https://openproblems.bio/results/spatial_decomposition/) - [Web] - Cell2location is top performer
- [Neighborhood benchmark](https://doi.org/10.1038/s41467-026-71699-z) - [Paper] - Compares cellular neighbor preference methods; introduces top-performing COZI method
- [Kaiko.ai FM benchmark EVA](https://kaiko-ai.github.io/eva/main/leaderboards/) - [Python] - WSI benchmark
- [Benchmarking of spatial transcriptomics platforms across six cancer types](https://doi.org/10.1186/s13059-026-03937-y) - [Paper] - Comprehensive platform comparison
- [PathBench](https://birkhoffkiki.github.io/PathBench/) - [Python] - Pathology benchmark
- [SPATCH Benchmark - 2025](https://www.nature.com/articles/s41467-025-64292-3) - [Paper] - High-throughput ST platform benchmark; Xenium 5K led shared-panel sensitivity and cell typing while sequencing platforms led transcriptome-wide coverage
- [Thunder](https://github.com/MICS-Lab/thunder) - [Python] - Pathology benchmark | [Preprint](https://arxiv.org/abs/2507.07860)
- [Histoboard](https://wearewaiv.github.io/histoboard/) - [Web] - Pathology leaderboards
- [Xenium_benchmarking](https://github.com/Moldia/Xenium_benchmarking) - [Python] - Independent benchmark and best-practice analysis workflows for Xenium across 25 datasets: QC, segmentation (Baysor+Cellpose), preprocessing, SVG selection, gene imputation, and domain identification (Nature Methods 2025) | [Paper](https://doi.org/10.1038/s41592-025-02617-2)
- [SACCELERATOR](https://github.com/SpatialHackathon/SACCELERATOR) - [Python] - Community benchmarking and consensus framework for spatially aware clustering across 22 methods, >170 samples and 8 platforms; argues manual anatomical labels are biased and unsuitable as ground truth | [Paper](https://doi.org/10.1038/s41592-026-03194-8)
- [spDDB](https://github.com/Zafar-Lab/spDDB) - [Python] - Benchmarks 21 deconvolution and 18 domain-detection methods across 37 datasets and 5 platforms | [Preprint](https://doi.org/10.64898/2026.05.11.724248)
- [Benchmarking-CCI](https://github.com/LitingKu/Benchmarking-CCI) - [R] - Nine spatial cell-cell interaction methods over simulations and nine datasets (Visium, Stereo-seq, Xenium); no method is optimal across resolutions, and rankings flip with the ligand-receptor database | [Paper](https://doi.org/10.1186/s13059-026-04063-5)
- [Cross-platform deconvolution benchmark](https://github.com/AGImkeller/crossplatform_deconvolution) - [Python] - Deconvolution under cross-platform technological bias; SpatialDecon and cell2location come out ahead | [Paper](https://doi.org/10.1186/s13059-026-04222-8)
- [ctSVGbench](https://github.com/FangZY-Lab/ctSVGbench) - [R] - Six cell-type-specific SVG methods over 46 real and 666 simulated datasets, with rotation and null controls; Celina leads spot-level AUC and rotation robustness while ctSVG is recommended for single-cell or large datasets | [Paper](https://doi.org/10.1093/bib/bbag190)
- [BEASTsim](https://doi.org/10.1093/bib/bbag144) - [Paper] - Benchmarks four ST simulators across five datasets; SRTsim best reference-based, scDesign3 and reference-free SRTsim comparable
- [Imputation benchmark](https://doi.org/10.1093/bib/bbag027) - [Paper] - Seven imputation methods over 23 datasets and five platforms; the winner is platform-dependent (gimVI on Visium, MAGIC on Stereo-seq, Tangram on Slide-seqV2)
- [Segmentation error impact](https://doi.org/10.1038/s41588-025-02497-4) - [Paper] - Shows segmentation error confounds differential expression, neighbour influence and ligand-receptor inference, frequently dominating the result; introduces NMF+CRF admixture correction (cellAdmix)
- [STP-Bench](https://github.com/NEXGEM/STP-Bench) - [Python] - Standardized benchmark evaluating histology-to-spatial-transcriptomics prediction methods across biological conservation, spatial structure, and clinical generalization | [Preprint](https://arxiv.org/abs/2609.05956)
- [Mean-expression mirage in H&E-to-ST prediction](https://doi.org/10.64898/2026.09.15.751768) - [Paper] - Shows across 171 sections that pooled MSE and per-cell correlation in H&E-to-ST foundation models are dominated (>90%) by slide-level gene-mean transfer rather than spatial variation
- [Segmentation benchmark (Martinez-de-Morentin et al.)](https://github.com/TranslationalBioinformaticsUnit/Benchmarking-SegmentationMethods-ST) - [Python] - Systematic benchmark of cell segmentation methods across spatial transcriptomics platforms | [Paper](https://doi.org/10.1038/s41592-026-03272-x)
- [Batch effect correction benchmark](https://doi.org/10.1186/s13059-026-04281-x) - [Paper] - Systematic benchmark of batch effect correction methods for spatial transcriptomics across intra-slice, inter-sample, and cross-platform settings
- [CNA inference benchmark](https://github.com/CZang409/highSpaClone) - [Python] - Benchmarks copy number alteration inference methods across simulated and real spatial transcriptomics datasets | [Paper](https://doi.org/10.1038/s41467-026-77500-5)
- [FFPE imaging ST platforms benchmark](https://doi.org/10.1038/s41467-025-64990-y) - [Paper] - Systematic benchmarking of commercial imaging spatial transcriptomics platforms (Xenium, CosMx, MERSCOPE) in FFPE tissues
- [Xenium cell type annotation benchmark](https://doi.org/10.1186/s12859-025-06044-0) - [Paper] - Benchmarks five reference-based cell type annotation methods on 10x Xenium data
- [Xenium 5K vs Visium HD comparison](https://doi.org/10.1186/s13046-025-03479-4) - [Paper] - Same-slide pathological comparison of 10x Xenium 5K and Visium HD

### Simulators & Ground Truth

- [scDesign3](https://github.com/SONGDONGYUAN1994/scDesign3) - [R] - Unified simulator for single-cell and spatial omics with interpretable parameters; best reference-free simulator in the BEASTsim benchmark | [Paper](https://doi.org/10.1038/s41587-023-01772-1)
- [scCube](https://github.com/ZJUFanLab/scCube) - [Python] - De-novo simulation of spatial transcriptomes with controllable spatial patterns and resolutions | [Paper](https://doi.org/10.1038/s41467-024-49445-0)
- [SRTsim](https://github.com/xzhoulab/SRTsim) - [R] - Reference-based spatially resolved transcriptomics simulator; top reference-based performer in the BEASTsim benchmark
- [Spider](https://github.com/YANG-ERA/Spider) - [Python] - Reference-free unified simulator for spatial transcriptomics modeling cell type proportions and spatial transitions | [Paper](https://doi.org/10.1093/bioinformatics/btaf562)

## Datasets & Foundation Models

### Datasets

- [HISSTA](https://github.com/ercsb-sp/HISSTA/tree/v1.0) - [Python/R] - Human In Situ Single-cell Transcriptome Atlas (imaging-based ST) with a web portal for cell typing, colocalization and CCC | [Web](https://kbds.re.kr/hissta/) | [Paper](https://doi.org/10.1093/bioinformatics/btaf142)
- [STOmicsDB](https://db.cngb.org/stomics/) - [Web] - Spatial transcriptomics database | [Paper](https://doi.org/10.1093/nar/gkad933)
- [STHELAR](https://github.com/MICS-Lab/STHELAR) - [Python] - Multi-tissue dataset linking spatial transcriptomics (Xenium) and histology for cell-type annotation | [Paper](https://doi.org/10.1038/s41597-026-06937-6)
- [DeepSpaceDB 2.0](https://deepspacedb.com/) - [Web] - Interactive web database for large-scale Xenium exploration (628 public datasets, ~1,045 samples / 129M cells) plus Visium, stored in gene- and coordinate-chunked Zarr for sub-second browser-based expression and ROI queries | [Paper](https://doi.org/10.64898/2026.01.15.699623)
- [TCGA virtual spatial transcriptomics atlas](https://huggingface.co/datasets/ratschlab/TCGA_virtual_spatial_transcriptomics_atlas) - [Python] - DeepSpot-M predicted transcriptome-wide ST for TCGA H&E (FF + FFPE); ~28.7k slides / 32 cancer types / ~296M spots (gated) | [Paper](https://www.medrxiv.org/content/10.64898/2026.06.19.26356060v1)
- [HEST Xenium virtual spatial transcriptomics](https://huggingface.co/datasets/ratschlab/HEST_Xenium_virtual_spatial_transcriptomics) - [Python] - DeepSpot-M predicted transcriptome-wide ST for 59 HEST-1k 10x Xenium H&E slides (~13.3M cells; gated) | [Paper](https://www.medrxiv.org/content/10.64898/2026.06.19.26356060v1)
- [KPMP virtual spatial transcriptomics atlas](https://huggingface.co/datasets/ratschlab/KPMP_virtual_spatial_transcriptomics_atlas) - [Python] - DeepSpot-M predicted transcriptome-wide ST (19,338 genes) for 1,534 KPMP kidney biopsy H&E slides from 476 participants; ~5.46M spots, linked clinical and histopathological annotations (gated) | [Paper](https://www.medrxiv.org/content/10.64898/2026.11.17.26368273v1)
- [KPMP Xenium virtual spatial transcriptomics](https://huggingface.co/datasets/ratschlab/KPMP_Xenium_virtual_spatial_transcriptomics) - [Python] - DeepSpot-M predicted transcriptome-wide ST (19,338 genes) for 49 KPMP 10x Xenium kidney biopsy H&E sections (~1.64M cells; includes the measured Xenium panel; gated) | [Paper](https://www.medrxiv.org/content/10.64898/2026.11.17.26368273v1)

### Foundation Models

#### Expression-Centric (Transcriptomics)

- [novae](https://github.com/prism-oncology/novae) - [Python] - Deep learning foundation model for spatial domain assignments and tissue organization analysis | [Paper](https://doi.org/10.1038/s41592-025-02899-6) | [Docs](https://prism-oncology.github.io/novae/)
- [scGPT-spatial](https://github.com/bowang-lab/scGPT-spatial) - [Python] - Spatial-omic foundation model pretrained on 30M spatial profiles (SpatialHuman30M) across 821 slides | [Preprint](https://doi.org/10.1101/2025.02.05.636714)
- [Nicheformer](https://doi.org/10.1038/s41592-025-02814-z) - [Python] - Transformer-based foundation model pretrained on SpatialCorpus-110M containing over 110 million cells for spatial composition and label prediction | [GitHub](https://github.com/theislab/nicheformer)
- [stFormer](https://github.com/csh3/stFormer) - [Python] - Foundation model generating contextual gene representations within spatial niches with ligand–receptor aware attention | [Paper](https://doi.org/10.1016/j.crmeth.2026.101612)
- [TERRA](https://github.com/Lotfollahi-lab/terra) - [Python] - Self-supervised foundation model producing cell- and neighborhood-level embeddings via a Graph Transformer + JEPA on masked gene tokens, reusable across downstream tasks without retraining | [Docs](https://terra-st.readthedocs.io)

#### Visual-Omics & Multimodal (H&E + ST)

- [Loki / OmiCLIP](https://github.com/GuangyuWangLab2021/Loki) - [Python] - Visual–omics foundation model and platform bridging H&E with ST | [Docs](https://guangyuwanglab2021.github.io/Loki/) | [Paper](https://doi.org/10.1038/s41592-025-02707-1)
- [SpaFoundation](https://github.com/NingZhangCSUBio/SpaFoundation) - [Python] - Visual foundation model for spatial transcriptomics using histology images alone for gene expression inference and super-resolution | [Preprint](https://doi.org/10.1101/2025.08.07.669202)
- [ST-Align](https://github.com/dumbgoos/ST-Align) - [Python] - Multimodal foundation model for image–gene alignment in spatial transcriptomics
- [spEMO](https://github.com/HelloWorldLTY/spEMO) - [Python] - Framework unifying embeddings from pathology foundation models and LLMs for spatial multi-omic analysis | [Paper](https://doi.org/10.1038/s41551-025-01602-6)
- [FOCUS](https://github.com/LHY1007/FOCUS) - [Python] - Foundational generative model for cross-platform unified ST enhancement conditioned on H&E images, scRNA-seq references, and spatial co-expression priors (trained on 1.7M H&E-ST pairs, 10 platforms)
- [TITAN](https://github.com/mahmoodlab/TITAN) - [Python] - A multimodal whole-slide foundation model for pathology | [Paper](https://doi.org/10.1038/s41591-025-03982-3)
- [SEAL](https://github.com/mahmoodlab/SEAL) - [Python] - Spatial Expression-Aligned Learning that fine-tunes pathology foundation models (UNI, CONCH) using spatial transcriptomics data for gene expression-image alignment (Mahmood Lab) | [Preprint](https://arxiv.org/abs/2602.14177)
- [Phoenix](https://github.com/peng-lab/phoenix) - [Python] - Pan-cancer virtual spatial transcriptomics from routine histology via latent flow matching generative model predicting single-cell gene expression directly from H&E images, generalizing across cohorts, donors, organs, and tissues | [Preprint](https://doi.org/10.64898/2026.04.25.720812)

#### Pathology & Histology

- [Virchow](https://huggingface.co/paige-ai/Virchow) - [Python] - Foundation model for computational pathology
- [UNI](https://github.com/mahmoodlab/UNI) and [UNI2](https://huggingface.co/MahmoodLab/UNI2-h) - [Python] - Universal pathology foundation models (Mahmood Lab) | [Paper](https://doi.org/10.1038/s41591-024-02857-3)
- [Google Path Foundation](https://huggingface.co/google/path-foundation) - [Python] - Self-supervised embedding model for H&E histopathology
- [CONCH](https://github.com/mahmoodlab/CONCH) - [Python] - Contrastive learning for histopathology | [Paper](https://doi.org/10.1038/s41591-024-02856-4)
- [GIGApath](https://github.com/prov-gigapath/prov-gigapath) - [Python] - Large-scale pathology foundation model | [Paper](https://doi.org/10.1038/s41586-024-07441-w)
- [CHIEF](https://github.com/hms-dbmi/CHIEF) - [Python] - Clinical Histopathology Imaging Evaluation Foundation Model for cancer detection and prognosis | [Paper](https://doi.org/10.1038/s41586-024-07894-z)
- [Phikon-v2](https://huggingface.co/owkin/phikon-v2) - [Python] - Pathology foundation model (ViT-L, DINOv2; Owkin) trained on 450M histology tiles
- [Bioptimus H-optimus-1](https://www.bioptimus.com/news/bioptimus-launches-h-optimus-1) - [Python] - Latest biology-focused foundation model from Bioptimus
- [Atlas 2](https://arxiv.org/abs/2601.05148) - [Paper] - Pathology foundation models for clinical deployment (Aignostics, Charité, LMU, Mayo Clinic; no public weights)
- [DeepCell dataset](https://exploredata.deepcell.com/cell-visualizations/9/versions/1) - [Web] - CNN + human features embeddings
- [NuSPIRe](https://github.com/TongjiZhanglab/NuSPIRe) - [Python] - Self-supervised nuclear-morphology model pretrained on 15.5M DAPI nuclei, for cell typing, perturbation detection and ROI/FOV selection | [Paper](https://doi.org/10.1186/s13059-026-03987-2)

#### Proteomics

- [KRONOS](https://github.com/mahmoodlab/KRONOS) - [Python] - Foundation Model for Multiplex Spatial Proteomic Images
