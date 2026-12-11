# shellcheck shell=bash
# =============================================================================
# config.sh — the ONE file to edit per run / per species
# Every .sbatch script sources this; R/Python steps read these as env vars.
# =============================================================================

# ---- who/where -------------------------------------------------------------
export PIRG=nereus                      # your PIRG (sbatch --account)
export WORK=/projects/${PIRG}/${USER}/scrnaseq_daphnia_run1   # run directory
export SEED=20260101                       # one random seed for every step (UMAP, clustering,
                                           # doublets, downsampling, permutations, GSEA)
export WF=${WORK}/workflow                 # where this folder lives on Talapas
export SLURM_MAIL=""                       # e-mail for job FAILURE notices ("" = none);
                                           # passed by the submit scripts as --mail-user
export SPECIES_PRESET=""                   # name of a file in config/presets/ (without .sh)
                                           # sourced at the END of this file, so a preset
                                           # overrides the species/QC/annotation values below;
                                           # e.g. daphnia_lumholtzi | stickleback | pipefish
export LAB_SHARED=/projects/${PIRG}/shared # the lab's shared area (references, eggNOG db,
                                           # orthologs, marker sets, motifs, containers);
                                           # layout in config/shared_layout.md. Presets use
                                           # ${LAB_SHARED}/refs/<species>/ when it exists.
export SCRATCH=/scratch/${PIRG}/${USER}    # Talapas scratch (20 TB per PIRG, purged after
                                           # 90 days without access; files must be group-owned
                                           # by is.racs.pirg.${PIRG}, see handbook learn/data_management)
export COUNTS_ON_SCRATCH=0                 # 1 = put Cell Ranger output (the BAMs) on
                                           # ${SCRATCH}/<run>/counts instead of ${WORK}/counts
export KEEP_BAM=1                          # 0 = delete each sample's possorted_genome_bam.bam
                                           # once velocyto (11) has written its loom; the BAM
                                           # is the largest file a run makes and only 11 reads it

# ---- SLURM partitions (Talapas2 limits: compute 1 day, computelong 14 days,
#      memory up to 4 TB RAM, gpu/gpulong A100, interactive 12 h) --------------
export SLURM_PARTITION=compute             # default partition for every job
# Per-step overrides, used by the submit scripts when set (empty = SLURM_PARTITION):
export PART_01=""                          # mkref: computelong for a large or fragmented genome
export PART_02=""                          # cellranger count: computelong above ~1e9 reads/sample
export PART_R=""                           # run_R_steps: memory for >100k cells or WGCNA_MODE=cells
export PART_11=""                          # velocyto: computelong for deep samples
export PART_16=""                          # SAMap BLAST: computelong
export PART_ATAC=""                        # run_ATAC_steps: memory when ATAC_PEAKS=macs3 on many clusters
export PART_BULK=""                        # bulk tracks (B/BA)
export PART_GPU=gpu                        # 03a CellBender (AMBIENT=cellbender); scVI by hand
export PART_TOOLS=""                       # tools/run_tool.sh and the stage-check checksum job

# ---- species / reference ---------------------------------------------------
# Non-model species: build the Cell Ranger reference once from FASTA + GTF
# (script 01). For a new species, change these four lines and rerun script 01.
export SPECIES=daphnia_lumholtzi
export REF_DIR=${WORK}/ref                 # where references live for this run; a preset
                                           # switches this to ${LAB_SHARED}/refs/<species>
                                           # when that folder exists (built once, shared)
export GENOME_FASTA=${REF_DIR}/${SPECIES}.genome.fa
export GENOME_GTF=${REF_DIR}/${SPECIES}.genes.gtf
export CR_REF=${REF_DIR}/cellranger_${SPECIES}
export MITO_FASTA=""                       # mitochondrial genome FASTA to APPEND to the
                                           # reference when the assembly lacks it (pipefish:
                                           # NC_065499.1); 01/A01 concatenate it and name the
                                           # contig after its FASTA header (set ATAC_NON_NUCLEAR
                                           # to the same name). "" = assembly already has mt.
export MITO_GTF=""                         # matching GTF/GFF3 of the mito genes (appended too);
                                           # 03 then counts percent.mt from MITO_GENES_FILE or
                                           # MITO_PATTERN as usual
export COUNTER=cellranger                  # cellranger | starsolo  (02 vs 02b). STARsolo is the
                                           # fallback for draft assemblies with thousands of
                                           # scaffolds, where mkref/count struggle; it writes the
                                           # same filtered_feature_bc_matrix layout
export STAR_INDEX=${REF_DIR}/star_${SPECIES}   # built by 01b when COUNTER=starsolo
export STARSOLO_WHITELIST=""               # 02b: 10x barcode whitelist for the chemistry (inside
                                           # Cell Ranger: lib/python/cellranger/barcodes/3M-february-2018.txt.gz
                                           # for 3' v3/v3.1; 3M-3pgex-may-2023.txt.gz v4; 737K-august-2016.txt v2/5')
export STARSOLO_UMI_LEN=12                 # 02b: 12 for 3' v3+/5' v2+, 10 for 3' v2

# ---- raw data (GC3F delivery) ----------------------------------------------
export FASTQ_DIR=${WORK}/fastq             # folder holding the GC3F FASTQs
export SAMPLES_TSV=${WF}/config/samples.tsv
export EXPECT_CELLS=8000                   # per-sample 10x loading estimate
export MULTIPLEX=none                      # none | cellplex (CMO) | ocm (GEM-X on-chip
                                           # multiplexing) | hto (antibody hashtags): tagged
                                           # samples sharing a well go through cellranger multi
                                           # (02m) and need multiplex_library + cmo_id columns
export HTO_FEATURE_REF=""                  #   hto: 10x feature reference CSV of the hashtags
export SAMPLE_TYPE=cells                   # cells | nuclei  (documented in the run
                                           # report; nuclei => keep CR_INCLUDE_INTRONS=true)
export CR_CHEMISTRY=auto                   # cellranger --chemistry; auto detects. Set
                                           # e.g. SC3Pv3, SC3Pv4, SC5P-R2 if auto fails
export CR_INCLUDE_INTRONS=true             # cellranger --include-introns (default true
                                           # since Cell Ranger 7; counts intronic reads,
                                           # essential for nuclei). false = exons only

# ---- software --------------------------------------------------------------
# NOTE: the submit scripts pass --account=${PIRG} (and the mail options) on the
# sbatch command line through SB_OPTS below, which overrides the fallback
# `#SBATCH --account=` line in each script header. Submitting a script by hand:
#   source ../config/config.sh && sbatch ${SB_OPTS} join_rna_atac.sbatch
export CONDA_MODULE=miniconda3/20260319
export R_ENV=scrnaseq-wf-r-20261207        # built from envs/environment_r.yml
export PY_ENV=scrnaseq-wf-py-20261207      # built from envs/environment_python.yml
export PY_ENV_PATH=${HOME}/.conda/envs/${PY_ENV}   # change if built with --prefix
export ENV_PREFIX_DIR=""                   # where the envs live when built with envs/build_envs.sh
                                           # --prefix DIR or --shared (${LAB_SHARED}/envs): every
                                           # *_ENV name above becomes DIR/<name> (end of this file)
export CELLRANGER=/projects/${PIRG}/${USER}/software/cellranger-9.0.0/cellranger
export EGGNOG_ENV=scrnaseq-wf-eggnog       # built from envs/environment_eggnog.yml (script 13 only)

# ---- QC parameters (loose defaults for a NEW species: inspect the QC plots
#      from 03, then tighten and rerun) ----------------------------------
export QC_MIN_FEATURES=300                 # min genes/cell
export QC_MAX_FEATURES=0                   # max genes/cell (0 = no cap)
export QC_MAX_COUNTS=0                     # max UMIs/cell (0 = no cap). The lab's fish atlases
                                           # used 1e5 (Healey 2024, 2026); doublet-rich tails
export QC_MAX_MT=0                         # max %mito (0 = skip mito filter)
export STRESS_GENES_TSV=""                 # optional: gene list (one id per line, this species)
                                           # of dissociation-stress genes (immediate-early + heat
                                           # shock, van den Brink 2017) -> stress score per cell,
                                           # summarised per sample in 03 and per cluster in 06.
                                           # tools/make_stress_genes.R builds it from ORTHOLOG_TABLE
export CONTAM_SCREEN=0                     # 1 = tools/contamination_screen.sbatch is submitted
                                           # before 02 by submit_all.sh (reads vs food algae,
                                           # bacteria, the genome; FastQ Screen or Kraken2)
export CONTAM_DB=${LAB_SHARED}/contamination   # fastq_screen.conf and/or kraken2/ db live here
export CONTAM_READS=1000000                # reads per sample screened (subsample of R2)
export SEX_GENES_TSV=""                    # optional: sex<TAB>gene (this species) -> per-sample
                                           # sex check in 03 (a sample-swap and mixed-pool guard)
# Mito QC for non-model species: EITHER a gene-name regex (if your GTF names
# mito genes consistently) OR a file of mito gene IDs, one per line.
export MITO_PATTERN=""                     # e.g. "^MT-" or "^mt-" or "^COX|^ND"
export MITO_GENES_FILE=""                  # e.g. ${WORK}/ref/mito_genes.txt
                                           # (tools/find_mito_genes.sh builds one)
export RIBO_PATTERN="^RP[SL]\\d"            # ribosomal-protein gene regex (percent.ribo);
                                           # "" to skip. Non-model GTFs may need e.g. "^rp[sl]"
export QC_MODE=fixed                       # fixed = the QC_* thresholds above;
                                           # mad   = per-sample adaptive thresholds
                                           #         (median +/- QC_MADS MADs, scuttle::isOutlier)
                                           # both  = a cell must pass fixed AND mad
export QC_MADS=3                           # number of MADs for QC_MODE=mad
export CELL_CALLING=cellranger             # cellranger = trust filtered_feature_bc_matrix;
                                           # emptydrops = re-call cells from the raw matrix
                                           #   with DropletUtils::emptyDrops (FDR<=EMPTYDROPS_FDR)
export EMPTYDROPS_FDR=0.01
export EMPTYDROPS_LOWER=100                # UMI count below which droplets are "ambient"

# ---- ambient RNA + doublets -------------------------------------------------
export AMBIENT=none                        # ambient-RNA removal: none | soupx (inside 03,
                                           # CPU) | cellbender (03a_cellbender.sbatch on
                                           # PART_GPU, then 03 reads its matrix). SOUPX=1
                                           # below still means soupx (older configs)
export CELLBENDER_ENV=scrnaseq-wf-cellbender-20261210   # envs/environment_cellbender.yml
export CELLBENDER_FPR=0.01                 # cellbender --fpr (false positive rate of removal)
export CELLBENDER_EPOCHS=150               # cellbender --epochs
export SOUPX=0                             # 1 = SoupX ambient-RNA correction in
                                           # 03 (uses each sample's raw matrix
                                           # + cellranger clusters); 0 = off
export SOUPX_CONTAMINATION=""              # manual contamination fraction (e.g. 0.1)
                                           # used when autoEstCont fails, or always
                                           # when SOUPX_FORCE_MANUAL=1. "" = fall back
                                           # to uncorrected counts with a warning.
export SOUPX_FORCE_MANUAL=0
                                           # Alternatives (not run by the pipeline):
                                           # CellBender (GPU) and DecontX; see the
                                           # step 03 guide.
export DOUBLETS_REMOVE=1                   # 04: 1 = drop called doublets; 0 = annotate only
export DOUBLET_METHOD=scdblfinder          # scdblfinder | scrublet | both  (04). scrublet runs
                                           # through reticulate from PY_ENV (the lab's published
                                           # atlases used it); both = a cell is a doublet when
                                           # either caller says so (consensus flag kept as well)

# ---- analysis parameters ---------------------------------------------------
export N_PCS=30                            # PCs for harmony/UMAP/clustering
export CLUSTER_RES=0.5                     # Seurat clustering resolution
export RES_SWEEP="0.2,0.4,0.6,0.8,1.0,1.2" # resolutions tried in the sweep (05:
                                           # clustree + silhouette); "" = skip
export NORM_METHOD=lognorm                 # lognorm (NormalizeData/ScaleData) |
                                           # sct (SCTransform v2, needs glmGamPoi) |
                                           # scran (pooling size factors, for low-count nuclei
                                           # or small invertebrate cells; needs scran)
export INTEGRATION_METHOD=harmony          # harmony | cca | rpca | none  (05, Seurat 5
                                           # IntegrateLayers). cca/rpca = the Seurat anchor
                                           # methods the lab's published atlases used; none =
                                           # no correction (one sample, or a pilot)
export INTEGRATION_GROUP=sample            # the sample-sheet column integration corrects for.
                                           # NEVER the factor you test (05 refuses when it
                                           # equals DE_FACTOR, see learn/design#integrate)
export PC_SWEEP=""                         # e.g. "10,20,30,40,50": cluster at each number of
                                           # PCs and report clusters + silhouette (05); "" = skip
export HVG_METHOD=vst                      # 05 variable genes: vst (Seurat) | deviance (scry
                                           # binomial deviance, Townes 2019: good for sparse
                                           # non-model data) | pearson (sctransform residuals)
export SKETCH_N=0                          # 05: > 0 = Seurat v5 sketching: PCA, integration and
                                           # clustering on SKETCH_N leverage-score cells, then
                                           # projected to all (atlases > ~300k cells; see the
                                           # memory table on the SC Steps page)
export N_VARIABLE=2000                     # variable genes (3000-5000 for very
                                           # heterogeneous tissue)
export HARMONY_THETA=2                     # Harmony diversity penalty (raise 4-6 for
                                           # stubborn batches; 1 if conditions over-mix)
export INTEGRATION_METRIC=1                # 1 = kNN sample-mixing entropy (+ LISI if the
                                           # lisi package is installed) before/after Harmony
export ORTHOLOG_TABLE=""                   # ${WORK}/ref/orthologs/${SPECIES}_orthologs.tsv
                                           # from tools/make_ortholog_table.R; used by the
                                           # cell-cycle (05), LIANA (15), SAMap (16) and
                                           # CIS-BP (A08) options
export CC_GENES_TSV=""                     # phase<TAB>gene for THIS species, made by
                                           # tools/make_cc_genes.R from ORTHOLOG_TABLE.
                                           # When set, 05 scores S/G2M and plots phase.
export CC_REGRESS=0                        # 1 = regress S.Score/G2M.Score out in ScaleData
                                           # (only if cycling cells form their own cluster
                                           # AND proliferation is not your biology)
export CELLTYPE_MAP=""                     # optional tsv: cluster<TAB>celltype
                                           # (fill after reviewing 06 markers). The
                                           # annotation log (config/annotation_log_
                                           # template.tsv) works directly: its first
                                           # two columns are cluster and celltype.
export MARKER_SETS_TSV=""                  # optional tsv: celltype<TAB>gene (one
                                           # gene/row) -> marker-set scores assist
                                           # annotation (fish: zebrafish-atlas sets from
                                           # tools/make_atlas_markers.R; see learn/species)
export ANNOTATION_METHOD=markers           # 06: markers (you name clusters from the tables) |
                                           # transfer (Seurat label transfer from
                                           # ANNOTATION_REFERENCE) | celltypist (CELLTYPIST_MODEL)
export ANNOTATION_REFERENCE=""             #   an annotated .rds (06_annotated.rds of a lab atlas;
                                           #   rename genes to shared orthologs first when the
                                           #   species differ: tools/rename_matrix.R)
export ANNOTATION_REFERENCE_COL=celltype   #   its label column
export CELLTYPIST_MODEL=""                 #   a CellTypist model name or .pkl (gene names must match)
export ANNOTATION_MIN_FRACTION=0.5         #   a cluster is labelled automatically when this
                                           #   fraction of its cells agree and the median score >= 0.5
export MARKER_SCORING=modulescore          # modulescore (Seurat AddModuleScore) | ucell
                                           # (UCell rank scores, robust to depth). Either way
                                           # 06 writes annotation_suggestions.tsv (ranked)
export MARKER_SPECIFIC_IN=60               # 06 "specific marker" rule (Healey 2024): expressed
export MARKER_SPECIFIC_OUT=10              #   in > IN % of the cluster and < OUT % of every
                                           #   other cluster -> markers_specific.tsv and
                                           #   best_marker_per_cluster.tsv (in situ candidates)
export CONSERVED_MARKERS_BY=""             # sample-sheet/metadata column (e.g. species) ->
                                           # FindConservedMarkers per cluster across its levels
                                           # (06, markers_conserved.tsv); "" = skip
export TRAJ_START_CLUSTER=""               # optional slingshot start cluster id
export TRAJECTORY_METHOD=slingshot         # slingshot (10, always run) | cellrank (12 also runs
                                           # CellRank 2 on the velocity graph: terminal states
                                           # and fate probabilities; compare with slingshot)
export CELLRANK_N_STATES=0                 #   macrostates (0 = chosen from the Schur eigengap)
export CYTOTRACE=0                         # 10: 1 = CytoTRACE differentiation scores per cell,
                                           # violin per cluster and per CYTOTRACE_GROUPS
export CYTOTRACE_LINEAGES=""               # optional: "neural:0,3,7;muscle:2,10" cluster groups
                                           # scored separately (as in Healey 2024); "" = all cells
export CYTOTRACE_BY=""                     # optional metadata column (e.g. species) compared
                                           # within each cluster with CYTOTRACE_N cells each
export CYTOTRACE_N=125

# ---- differential testing design (07 DE, 08 abundance, A07 accessibility) ---
export DE_FACTOR=condition                 # samples.tsv column being tested
export DE_DESIGN="~ condition"             # DESeq2/miloR formula; extra terms must be
                                           # samples.tsv columns, e.g. "~ batch + condition"
                                           # or "~ pair + condition" for paired samples
export DE_REFERENCE=""                     # reference level ("" = alphabetically first)
export DE_CONTRASTS=""                     # "alt_vs_ref;alt2_vs_ref" ("" = every other
                                           # level vs the reference; >2 groups are fine).
                                           # "alt_vs_ref@sex=F" tests inside one level
                                           # of another sample-sheet column
export DE_ALPHA=0.05                       # FDR cutoff behind every "n significant" count,
                                           # enrichment input list, motif set and plot
export DE_FILTER=cpm                       # genes/peaks kept before testing: cpm (CPM >=
                                           # DE_MIN_CPM in >= DE_MIN_SAMPLES samples; 0 =
                                           # the smallest group) | filterbyexpr (edgeR) |
                                           # total (row sum >= 10). Small 2017: CPM>=2 in 12/84
export DE_MIN_CPM=2
export DE_MIN_SAMPLES=0
export DE_BLOCK=""                         # sample-sheet column of a grouping that is not a
                                           # fixed effect (flask, tank, family, animal):
                                           # limma fits it as a random effect
                                           # (duplicateCorrelation); DESeq2/edgeR add it as
                                           # a fixed effect when it is not nested in DE_FACTOR
export DE_INTERACTIONS=""                  # "colA:colB;..." interaction terms to test, e.g.
                                           # "treatment:population" (both must be columns)
export DE_INTERACTION_RESIDUALS=0          # 1 = also run the main contrasts inside every level
                                           # of the other column and screen fold-change
                                           # residuals (outer DE_INTERACTION_TAIL each side)
export DE_INTERACTION_TAIL=0.0125
export DE_PERMANOVA=0                      # 1 = nMDS (Bray-Curtis on TMM CPM) + vegan adonis2
                                           # per design term + dispersion test (variance_partition.tsv)
export DE_SVA=0                            # k > 0 = add k surrogate variables (sva::svaseq);
                                           # stops when one tracks DE_FACTOR (R2 > DE_SVA_MAX_R2)
export DE_SVA_MAX_R2=0.5
export SEX_CHROM=""                        # chromosome name of the sex chromosome in GENOME_GTF
                                           # (stickleback: groupXIX); with a `sex` column the
                                           # sheet is checked against clustering on its genes
                                           # and sex-biased genes are listed (B04, 07)
export PB_MIN_CELLS=10                     # pseudobulk samples built from fewer cells
                                           # (per cell type x sample) are dropped
export LFC_SHRINK=1                        # 1 = add apeglm-shrunken log2FC (lfcShrink)
export DE_METHOD=deseq2                    # deseq2 | edger (quasi-likelihood) | limma (voom)
                                           # for 07, B04 and BA04; same design_spec(), same
                                           # tables. A07 stays DESeq2. See guides/07 "Which test"
export CROSS_SPECIES_DE=0                  # 17: per-cluster DE between the levels of
                                           # CROSS_SPECIES_COL (default species) on an object
                                           # with several species (tools/cross_species_integrate.R):
                                           # CROSS_SPECIES_N cells per level, pairwise
                                           # FindMarkers, padj<0.05 & |logFC|>1, 1:1 orthologs
export CROSS_SPECIES_COL=species
export CROSS_SPECIES_N=100
export CROSS_SPECIES_OBJECT=""             # the integrated object (default ${DATA}/06_annotated.rds)
export PROPELLER=1                         # 1 = propeller (speckle) cell-type
                                           # composition test in 08, next to miloR

# ---- optional downstream steps (0/1; each needs its own packages, see envs/) --
export WGCNA_MODE=samples                  # 09: samples (pseudobulk per sample, the default
                                           # for condition questions) | cells (single-cell WGCNA
                                           # as in Healey 2024/2026: bicor on variable genes,
                                           # module eigengene per cell, module-cluster tests)
export WGCNA_N_GENES=3000                  #   cells mode: variable genes used (2000-3000 in the papers)
export WGCNA_POWER=""                      #   soft threshold; "" = where the scale-free fit levels
                                           #   off (papers: 2-5). samples mode uses powerEstimate
export WGCNA_MIN_MODULE=15                 #   cutreeDynamic minClusterSize (papers: 15)
export WGCNA_DEEP_SPLIT=2                  #   cutreeDynamic deepSplit (papers: 2)
export WGCNA_MERGE_CUT=0.3                 #   merge modules whose eigengene dissimilarity < this
export WGCNA_MAX_CELLS=20000               #   cells mode: cells subsampled above this (memory)
export WGCNA_BY=""                         #   cells mode: metadata column (e.g. species) ->
                                           #   one extra network per level, as well as the whole atlas
export WGCNA_PERMUTATIONS=1000             #   module-cluster permutation test (09) and the
                                           #   connectivity drop-out (09c)
export WGCNA_CONNECTIVITY=0                # 09c: hub drop-out per module (cells mode; slow)
export WGCNA_DROPOUT_N=20                  #   hub genes per module tested in 09c
export WGCNA_DROPOUT_MAX_GENES=500         #   09c recomputes adjacency per module; larger modules are cut to the top genes by kME
export HDWGCNA=0                           # 09b hdWGCNA metacell modules (GitHub pkg)
export HDWGCNA_MIN_CELLS=500               #     cell types with fewer cells are skipped
export HDWGCNA_GROUPS=""                   #     comma-separated cell types to restrict to ("" = all)
export TRADESEQ=0                          # 10b tradeSeq genes along slingshot lineages
export TRADESEQ_GENES=2000                 # variable genes tested by tradeSeq
export TRADESEQ_MAX_CELLS=10000            # cells subsampled above this before fitGAM
export VELOCITY_MODE=stochastic            # 12 scVelo: stochastic | dynamical (slow, final)
export LIANA=0                             # 15 LIANA cell-cell communication (needs
                                           # ORTHOLOG_TABLE with a 'human' column)
export LIANA_RESOURCE=consensus            #     ligand-receptor resource (consensus |
                                           #     cellphonedb | cellchatdb | ...)
# 16 SAMap cross-species mapping (optional, own env; see guides/16_samap)
export SAMAP_ENV=scrnaseq-wf-samap-20261208
export SAMAP_H5AD_A=""                     # 10_for_velocity.h5ad of run A
export SAMAP_H5AD_B=""                     # ... of run B (another species or run)
export SAMAP_ID_A=dl                       # two-letter ids used in the BLAST file names
export SAMAP_ID_B=ga
export SAMAP_BLAST_DIR=""                  # tools/samap_blast.sh output (maps/)
export GSEA=1                              # 14: fgsea on ranked DE lists (plus ORA)
export KEGG=0                              # 14: 1 = KEGG pathway enrichment as well as GO
export KEGG_ORG=""                         #   KEGG organism code when KEGG has this species
export KEGG_VIA=dre                        #   model species whose KEGG pathways we borrow through ORTHOLOG_TABLE (dre zebrafish, dme fly, hsa human;
                                           #   Small et al. 2017 used hsa for stickleback)
export KEGG_METHOD=ora                     #   ora (clusterProfiler, with GSEA when GSEA=1) | gage (GAGE on the
                                           #   ranked statistic, Luo 2009, as in Small et al. 2017)
export PATHVIEW=0                          #   1 = with KEGG_METHOD=gage, draw the top PATHVIEW_N pathways with
                                           #   our fold changes on the model species' map (network needed)
export PATHVIEW_N=5
export GO_SOURCE=eggnog                    # 14: eggnog (13's annotations) | ensembl (biomaRt GO for
                                           #   GO_ENSEMBL_DATASET, e.g. gaculeatus_gene_ensembl; Ensembl
                                           #   gene ids; cached under ${LAB_SHARED}/annotations/)
export GO_ENSEMBL_DATASET=""
export GENE_SETS_GMT=""                    # 14: optional .gmt of the lab's own gene sets (this
                                           #   species' ids), tested by ORA and fgsea too
export ENRICH_MARKERS=1                    # 14: also test the 06 cluster markers (KEGG per
                                           #   cluster as in Healey 2024)
export SHINYCELL=0                         # tools/export_shinycell.R after 06
export GRN_METHOD=none                     # 18: none | scenic (pySCENIC, GRN_ENV; cisTarget
                                           # resources of a model species) | pando (Multiome J02
                                           # object + Pando in R_ENV)
export GRN_ENV=scrnaseq-wf-grn-20261210    #   envs/environment_grn.yml
export GRN_TF_LIST=""                      #   scenic: one TF symbol per line (model species names)
export GRN_RANKING_DB=""                   #   scenic: cisTarget .feather ranking(s), comma-separated
export GRN_MOTIF_ANNOT=""                  #   scenic: motif-to-TF annotation .tbl
export GRN_OBJECT=""                       #   pando: Multiome object ("" = ${ATAC_DATA}/J02_multiome.rds)
export GRN_BSGENOME=""                     #   pando: BSgenome package name ("" = GENOME_FASTA)
export GRN_N_GENES=3000                    #   pando: variable genes modelled
export GRN_MAX_CELLS=20000                 #   cells subsampled above this (both methods)

# ---- functional annotation (steps 13-14, optional) ---------------------------
export PROTEIN_FASTA=""                    # proteome for eggNOG-mapper (13)
export EGGNOG_DATA=/projects/${PIRG}/shared/eggnog_data   # emapper databases (~50 GB, shared)
export EGGNOG_ANNOTATIONS=""               # path to <prefix>.emapper.annotations;
                                           # when set, 14 enrichment runs

# ---- velocity ----------------------------------------------------------------
export REPEATS_GTF=""                      # optional repeat-mask GTF for velocyto -m
                                           # (worth it for repeat-rich genomes, e.g. stickleback)

# ---- testing -----------------------------------------------------------------
export TEST_MODE=0                         # 1 = subsample to TEST_CELLS cells/sample
export TEST_CELLS=500                      #     after QC, to wire-check the chain fast

# ---- containers (optional): when set and the .sif exists, the run_* scripts
#      execute R/Python inside Apptainer instead of the conda env --------------
export CONTAINER_DIR=${LAB_SHARED}/containers   # where containers/build_containers.sh puts the .sif files
export R_CONTAINER=""                      # ${CONTAINER_DIR}/scrnaseq-r.sif once built ("" = conda env)
export ATAC_CONTAINER=""                   # ${CONTAINER_DIR}/scrnaseq-atac.sif
export PY_CONTAINER=""                     # ${CONTAINER_DIR}/scrnaseq-py.sif
export BULK_CONTAINER=""                   # ${CONTAINER_DIR}/scrnaseq-bulk.sif: B01-B03, BA01-BA03 and
                                           # MultiQC run inside it instead of BULK_ENV (wf_env.sh)

# ---- derived paths (no need to edit) ----------------------------------------
export COUNTS=${WORK}/counts               # cellranger output, one dir/sample
if [ "${COUNTS_ON_SCRATCH}" = "1" ]; then _wb=$(basename "${WORK}"); export COUNTS=${SCRATCH}/${_wb}/counts; unset _wb; fi
export ANALYSIS=${WORK}/analysis
export DATA=${ANALYSIS}/data               # .rds checkpoints between steps
export OUT=${ANALYSIS}/output              # figures + tables
export LOGS=${WORK}/logs
mkdir -p "${COUNTS}" "${DATA}" "${OUT}" "${LOGS}" 2>/dev/null || true
# sbatch options every submission gets (account from PIRG, failure e-mail if set)
export SB_OPTS="--account=${PIRG}"
[ -n "${SLURM_MAIL}" ] && export SB_OPTS="${SB_OPTS} --mail-type=FAIL --mail-user=${SLURM_MAIL}"

# =============================================================================
# scATAC-seq track (scripts A01-A09, J01, J02). Ignored by the scRNA-seq scripts.
# Shares WORK, SPECIES, GENOME_FASTA, GENOME_GTF, CONDA_MODULE with the RNA track.
# =============================================================================
export ATAC_FASTQ_DIR=${WORK}/fastq_atac           # GC3F scATAC delivery (I1, R1, R2, R3)
export ATAC_SAMPLES_TSV=${WF}/config/samples_atac.tsv   # same 4 columns as samples.tsv
export CELLRANGER_ATAC=/projects/${PIRG}/${USER}/software/cellranger-atac-2.2.0/cellranger-atac
export CR_ATAC_REF=${WORK}/ref/cellranger_atac_${SPECIES}
export ATAC_NON_NUCLEAR=""                         # mito contig name(s), comma-separated, e.g. "MT"
export ATAC_ENV=scrnaseq-wf-atac-20261207          # built from envs/environment_atac.yml

# ---- ATAC QC (loose defaults for a NEW species: inspect A03 plots, tighten) --
export ATAC_MIN_FRAGS=1000      # min fragments in peaks per cell
export ATAC_MAX_FRAGS=0         # max fragments in peaks per cell (0 = no cap)
export ATAC_MIN_TSS=2           # min TSS enrichment score
export ATAC_MAX_NUC=4           # max nucleosome signal
export ATAC_MIN_FRIP=0.15       # min fraction of fragments in peaks
export ATAC_DOUBLETS_REMOVE=1   # A04 scDblFinder (ATAC mode): 1 drop, 0 annotate
export ATAC_DOUBLET_METHOD=scdblfinder    # scdblfinder | amulet | both (both = union of calls)
export ATAC_PEAKS=cellranger    # cellranger = union of per-sample Cell Ranger peaks (A03);
                                # macs3 = after a first clustering in A05, re-call peaks
                                #   per cluster with MACS3 (Signac CallPeaks), re-count,
                                #   re-cluster. Finds peaks of rare cell types.
export ATAC_GENOME_SIZE=""      # MACS3 effective genome size (-g); "" = FASTA length x 0.8

# ---- ATAC analysis -----------------------------------------------------------
export ATAC_N_LSI=30            # LSI components computed
export ATAC_DEPTHCOR_MAX=0.7    # A05 drops every LSI component whose |correlation| with
                                # fragment depth exceeds this (component 1 nearly always);
                                # the decision is in A05_cluster/lsi_depth_correlation.tsv
export ATAC_CLUSTER_RES=0.5
export ATAC_CELLTYPE_MAP=""     # optional tsv: cluster<TAB>celltype (after A06)
export ATAC_JASPAR_TAXGROUP=vertebrates   # JASPAR group for motifs (A08): vertebrates
                                          # for fish; insects is the closest for Daphnia
export ATAC_MOTIF_SOURCE=jaspar           # jaspar | cisbp (inferred motifs matched through
                                          # TF orthology; needs ATAC_CISBP_DIR + ORTHOLOG_TABLE)
export ATAC_CISBP_DIR=""                  # unpacked CIS-BP bulk download (TF_Information.txt
                                          # + pwms_all_motifs/); tools/cisbp_to_pfm.R builds
                                          # ${ATAC_CISBP_DIR}/cisbp_${SPECIES}.rds for A08
export ATAC_LINKS=1                       # A09: LinkPeaks peak-gene links + footprints
export ATAC_FOOTPRINT_N=6                 # motifs per cluster to footprint in A09
# ---- RNA + ATAC join (J01) -----------------------------------------------------
export JOIN_RNA_OBJECT=${DATA}/06_annotated.rds    # annotated RNA object to transfer labels from
# ---- 10x Multiome (J02, true same-nucleus RNA+ATAC from cellranger-arc) ----------
export MULTIOME_DIR=""          # ${WORK}/counts_arc : one cellranger-arc outs/ per sample
                                # (<sample_id>/outs/filtered_feature_bc_matrix.h5 + atac_fragments.tsv.gz)
export MULTIOME_SAMPLES_TSV=${WF}/config/samples_multiome.tsv

# ---- derived ATAC paths (no need to edit) --------------------------------------
export COUNTS_ATAC=${WORK}/counts_atac
export ATAC_DATA=${ANALYSIS}/atac/data
export ATAC_OUT=${ANALYSIS}/atac/output
mkdir -p "${COUNTS_ATAC}" "${ATAC_DATA}" "${ATAC_OUT}" 2>/dev/null || true

# =============================================================================
# Bulk RNA-seq track (B01-B07). Shares WORK, SPECIES, GENOME_*, the DE_* design,
# the enrichment step (14, in bulk mode) and SB_OPTS with the single-cell tracks.
# =============================================================================
export BULK_FASTQ_DIR=${WORK}/fastq_bulk          # GC3F delivery (paired or single)
export BULK_SAMPLES_TSV=${WF}/config/samples_bulk.tsv   # sample_id fastq_sample condition
                                                  # replicate [sc_sample] (sc_sample = the
                                                  # scRNA sample_id from the same tissue, for B06)
export BULK_PAIRED=1                              # 1 = R1+R2, 0 = single-end
export BULK_QUANT=salmon                          # salmon (selective alignment, decoy-aware,
                                                  # transcript level -> tximport) | star
                                                  # (gene-level counts from STAR --quantMode)
export BULK_LIBTYPE=A                             # salmon --libType (A = detect; ISR for
                                                  # dUTP stranded kits such as GC3F's)
export BULK_STRAND_CHECK=1                        # B04 stops when samples disagree on strandedness or
                                                  # the reads do not fit BULK_LIBTYPE (salmon
                                                  # lib_format_counts.json; STAR column counts)
export BULK_MIN_COMPATIBLE=0.8                    # salmon compatible_fragment_ratio below this = wrong BULK_LIBTYPE
export BULK_GENES_BED12=""                        # optional BED12 of genes for RSeQC infer_experiment /
                                                  # read_distribution after STAR (B03); "" = skip
export SALMON_INDEX=${REF_DIR}/salmon_${SPECIES}
export BULK_STAR_INDEX=${STAR_INDEX}              # STAR index (shared with 01b when built)
export BULK_ENV=scrnaseq-wf-bulk-20261209         # envs/environment_bulk.yml (fastp, salmon,
                                                  # STAR, bowtie2, MACS3, Genrich, subread, MultiQC)
export BULK_MIN_COUNTS=10                         # genes with fewer total counts are dropped
export BULK_COMPARE_SC=1                          # B06: bulk vs summed pseudobulk for samples
                                                  # with sc_sample set, when ${DATA}/06_annotated.rds exists
export BULK_DECONV=0                              # B07: 1 = deconvolve bulk samples with the
                                                  # annotated single-cell object
export BULK_DECONV_METHOD=music                   # music | bayesprism
export BULK_DECONV_REF=${DATA}/06_annotated.rds   # the single-cell reference (needs celltype)
export BULK_DECONV_EXTRA=""                       # optional extra count matrix (genes x samples
                                                  # TSV, e.g. the lab's older bulk runs) to deconvolve too
# derived
export COUNTS_BULK=${WORK}/counts_bulk
export BULK_DATA=${ANALYSIS}/bulk/data
export BULK_OUT=${ANALYSIS}/bulk/output
mkdir -p "${COUNTS_BULK}" "${BULK_DATA}" "${BULK_OUT}" 2>/dev/null || true

# =============================================================================
# Bulk ATAC-seq track (BA01-BA06). Shares GENOME_FASTA, ATAC_NON_NUCLEAR,
# ATAC_GENOME_SIZE, the motif settings (ATAC_MOTIF_SOURCE, ATAC_JASPAR_TAXGROUP,
# ATAC_CISBP_DIR), the DE_* design and ATAC_ENV with the scATAC track.
# =============================================================================
export BATAC_FASTQ_DIR=${WORK}/fastq_bulk_atac
export BATAC_SAMPLES_TSV=${WF}/config/samples_bulk_atac.tsv   # sample_id fastq_sample condition replicate
export BOWTIE2_INDEX=${REF_DIR}/bowtie2_${SPECIES}/${SPECIES}   # prefix (BA01 builds it)
export BATAC_MIN_MAPQ=10                          # alignments below this MAPQ are dropped (papers: q10)
export BATAC_MAX_FRAG=2000                        # bowtie2 -X (max fragment length)
export BATAC_BLACKLIST=""                         # optional BED of regions to exclude ("" = none;
                                                  # no published blacklist exists for our species)
export ATAC_BULK_PEAKS=macs3                      # macs3 | genrich | both. macs3 = per-sample
                                                  # MACS3 (same settings as A05) + consensus;
                                                  # genrich = Genrich on all replicates at once
                                                  # (what Healey 2026 used); both = run both,
                                                  # BA04 tests the macs3 consensus set
export BATAC_MIN_REPLICATES=2                     # submit_bulk_atac.sh refuses a condition with
                                                  # fewer libraries (1 = allowed, no test possible)
export BATAC_IDR=0                                # 1 = IDR between every replicate pair of a
                                                  # condition on the MACS3 peaks (BA03 idr/)
export BATAC_CONSENSUS_MIN=2                      # a MACS3 peak enters the consensus set when
                                                  # found in >= this many samples (1 = union)
export BATAC_MACS_Q=0.01                          # MACS3 -q
# ENCODE-style thresholds for the per-sample QC table (BA04 flags, does not stop)
export BATAC_MIN_TSS=5                            # TSS enrichment (ENCODE: > 7 human; ~5 for a non-model genome)
export BATAC_MAX_MITO=0.3                         # fraction of mapped reads on the mitochondrion
export BATAC_MAX_DUP=0.3                          # duplication rate
export BATAC_MIN_NRF=0.7                          # non-redundant fraction (ENCODE: > 0.9 ideal, < 0.7 severe)
export BATAC_MIN_PBC1=0.7                         # PCR bottlenecking coefficient 1 (> 0.9 ideal)
export BATAC_MIN_PBC2=1                           # PCR bottlenecking coefficient 2 (> 3 ideal)
export BATAC_MIN_FRIP=0.2                         # fraction of fragments in peaks (> 0.3 ideal)
export BATAC_MOTIFS=1                             # BA05: motif enrichment on differential peaks
export BATAC_COMPARE_SC=1                         # BA06: compare with the scATAC peaks (A05) when present
# derived
export COUNTS_BATAC=${WORK}/counts_bulk_atac
export BATAC_DATA=${ANALYSIS}/bulk_atac/data
export BATAC_OUT=${ANALYSIS}/bulk_atac/output
mkdir -p "${COUNTS_BATAC}" "${BATAC_DATA}" "${BATAC_OUT}" 2>/dev/null || true

# ---- species preset (optional; keep this block LAST) ---------------------------
# A preset in config/presets/<name>.sh re-exports the species, reference, mito,
# cell-cycle and ortholog values for one of the lab's species. Values set
# above are the Daphnia lumholtzi defaults; a preset overrides them.
# ---- publishing (tools/package_results.sh) ---------------------------------------
export PACKAGE_GTF=0                       # 1: copy GENOME_GTF into the Dryad bundle (needed when the annotation was extended)
export ARCHIVE_DIR=${LAB_SHARED}/archive   # package_results.sh --archive: where the bundle .tar + sha256 go

if [ -n "${SPECIES_PRESET}" ]; then
  _preset="$(dirname "${BASH_SOURCE[0]}")/presets/${SPECIES_PRESET}.sh"
  # shellcheck disable=SC1090
  if [ -f "${_preset}" ]; then source "${_preset}"; else echo "!! SPECIES_PRESET=${SPECIES_PRESET}: ${_preset} not found" >&2; fi
  unset _preset
fi

# ---- env prefix (derived; keep after the preset) -----------------------------------
# With ENV_PREFIX_DIR set, `conda activate` gets a path rather than a name, so the
# shared or --prefix envs are found without touching ~/.condarc.
if [ -n "${ENV_PREFIX_DIR:-}" ]; then
  export R_ENV=${ENV_PREFIX_DIR}/${R_ENV}
  export PY_ENV=${ENV_PREFIX_DIR}/${PY_ENV}
  export PY_ENV_PATH=${PY_ENV}
  export ATAC_ENV=${ENV_PREFIX_DIR}/${ATAC_ENV}
  export BULK_ENV=${ENV_PREFIX_DIR}/${BULK_ENV}
  export EGGNOG_ENV=${ENV_PREFIX_DIR}/${EGGNOG_ENV}
  export SAMAP_ENV=${ENV_PREFIX_DIR}/${SAMAP_ENV}
  export CELLBENDER_ENV=${ENV_PREFIX_DIR}/${CELLBENDER_ENV}
  export GRN_ENV=${ENV_PREFIX_DIR}/${GRN_ENV}
fi
