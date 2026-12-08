# =============================================================================
# config.sh — the ONE file to edit per run / per species
# Every .sbatch script sources this; R/Python steps read these as env vars.
# =============================================================================

# ---- who/where -------------------------------------------------------------
export PIRG=creskolab                      # your PIRG (sbatch --account)
export WORK=/projects/${PIRG}/${USER}/scrnaseq_daphnia_run1   # run directory
export WF=${WORK}/workflow                 # where this folder lives on Talapas
export SLURM_MAIL=""                       # e-mail for job FAILURE notices ("" = none);
                                           # passed by the submit scripts as --mail-user
export SPECIES_PRESET=""                   # name of a file in config/presets/ (without .sh)
                                           # sourced at the END of this file, so a preset
                                           # overrides the species/QC/annotation values below;
                                           # e.g. daphnia_lumholtzi | stickleback | pipefish

# ---- species / reference ---------------------------------------------------
# Non-model species: build the Cell Ranger reference once from FASTA + GTF
# (script 01). For a new species, change these four lines and rerun script 01.
export SPECIES=daphnia_lumholtzi
export GENOME_FASTA=${WORK}/ref/${SPECIES}.genome.fa
export GENOME_GTF=${WORK}/ref/${SPECIES}.genes.gtf
export CR_REF=${WORK}/ref/cellranger_${SPECIES}

# ---- raw data (GC3F delivery) ----------------------------------------------
export FASTQ_DIR=${WORK}/fastq             # folder holding the GC3F FASTQs
export SAMPLES_TSV=${WF}/config/samples.tsv
export EXPECT_CELLS=8000                   # per-sample 10x loading estimate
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
export CELLRANGER=/projects/${PIRG}/${USER}/software/cellranger-9.0.0/cellranger
export EGGNOG_ENV=scrnaseq-wf-eggnog       # built from envs/environment_eggnog.yml (script 13 only)

# ---- QC parameters (loose defaults for a NEW species: inspect the QC plots
#      from 03, then tighten and rerun) ----------------------------------
export QC_MIN_FEATURES=300                 # min genes/cell
export QC_MAX_FEATURES=0                   # max genes/cell (0 = no cap)
export QC_MAX_MT=0                         # max %mito (0 = skip mito filter)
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
export DOUBLETS_REMOVE=1                   # 04 scDblFinder: 1 = drop called
                                           # doublets; 0 = annotate only

# ---- analysis parameters ---------------------------------------------------
export N_PCS=30                            # PCs for harmony/UMAP/clustering
export CLUSTER_RES=0.5                     # Seurat clustering resolution
export RES_SWEEP="0.2,0.4,0.6,0.8,1.0,1.2" # resolutions tried in the sweep (05:
                                           # clustree + silhouette); "" = skip
export NORM_METHOD=lognorm                 # lognorm (NormalizeData/ScaleData) |
                                           # sct (SCTransform v2, needs glmGamPoi)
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
                                           # gene/row) -> AddModuleScore assists
                                           # annotation (fish: zebrafish-ortholog
                                           # sets; see RUN_GUIDE species notes)
export TRAJ_START_CLUSTER=""               # optional slingshot start cluster id

# ---- differential testing design (07 DE, 08 abundance, A07 accessibility) ---
export DE_FACTOR=condition                 # samples.tsv column being tested
export DE_DESIGN="~ condition"             # DESeq2/miloR formula; extra terms must be
                                           # samples.tsv columns, e.g. "~ batch + condition"
                                           # or "~ pair + condition" for paired samples
export DE_REFERENCE=""                     # reference level ("" = alphabetically first)
export DE_CONTRASTS=""                     # "alt_vs_ref;alt2_vs_ref" ("" = every other
                                           # level vs the reference; >2 groups are fine)
export PB_MIN_CELLS=10                     # pseudobulk samples built from fewer cells
                                           # (per cell type x sample) are dropped
export LFC_SHRINK=1                        # 1 = add apeglm-shrunken log2FC (lfcShrink)
export PROPELLER=1                         # 1 = propeller (speckle) cell-type
                                           # composition test in 08, next to miloR

# ---- optional downstream steps (0/1; each needs its own packages, see envs/) --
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
export SHINYCELL=0                         # tools/export_shinycell.R after 06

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
export R_CONTAINER=""                      # e.g. /projects/${PIRG}/shared/containers/scrnaseq-r.sif
export ATAC_CONTAINER=""                   # e.g. .../scrnaseq-atac.sif
export PY_CONTAINER=""                     # e.g. .../scrnaseq-py.sif

# ---- derived paths (no need to edit) ----------------------------------------
export COUNTS=${WORK}/counts               # cellranger output, one dir/sample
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
export ATAC_N_LSI=30            # LSI components (component 1 is dropped: depth)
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

# ---- species preset (optional; keep this block LAST) ---------------------------
# A preset in config/presets/<name>.sh re-exports the species, reference, mito,
# cell-cycle and ortholog values for one of the lab's species. Values set
# above are the Daphnia lumholtzi defaults; a preset overrides them.
if [ -n "${SPECIES_PRESET}" ]; then
  _preset="$(dirname "${BASH_SOURCE[0]}")/presets/${SPECIES_PRESET}.sh"
  if [ -f "${_preset}" ]; then source "${_preset}"; else echo "!! SPECIES_PRESET=${SPECIES_PRESET}: ${_preset} not found" >&2; fi
  unset _preset
fi
