# =============================================================================
# config.sh — the ONE file to edit per run / per species
# Every .sbatch script sources this; R/Python steps read these as env vars.
# =============================================================================

# ---- who/where -------------------------------------------------------------
export PIRG=creskolab                      # your PIRG (sbatch --account)
export WORK=/projects/${PIRG}/${USER}/scrnaseq_daphnia_run1   # run directory
export WF=${WORK}/workflow                 # where this folder lives on Talapas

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

# ---- software --------------------------------------------------------------
# NOTE: #SBATCH directives (e.g. --account) are parsed before this file is
# sourced, so if your PIRG differs from the one baked into the scripts' headers,
# edit those lines too (grep -l 'account=' scripts/*.sbatch).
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

# ---- ambient RNA + doublets -------------------------------------------------
export SOUPX=0                             # 1 = SoupX ambient-RNA correction in
                                           # 03 (uses each sample's raw matrix
                                           # + cellranger clusters); 0 = off
export DOUBLETS_REMOVE=1                   # 04 scDblFinder: 1 = drop called
                                           # doublets; 0 = annotate only

# ---- analysis parameters ---------------------------------------------------
export N_PCS=30                            # PCs for harmony/UMAP/clustering
export CLUSTER_RES=0.5                     # Seurat clustering resolution
export CELLTYPE_MAP=""                     # optional tsv: cluster<TAB>celltype
                                           # (fill after reviewing 06 markers)
export MARKER_SETS_TSV=""                  # optional tsv: celltype<TAB>gene (one
                                           # gene/row) -> AddModuleScore assists
                                           # annotation (fish: zebrafish-ortholog
                                           # sets; see RUN_GUIDE species notes)
export TRAJ_START_CLUSTER=""               # optional slingshot start cluster id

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

# ---- derived paths (no need to edit) ----------------------------------------
export COUNTS=${WORK}/counts               # cellranger output, one dir/sample
export ANALYSIS=${WORK}/analysis
export DATA=${ANALYSIS}/data               # .rds checkpoints between steps
export OUT=${ANALYSIS}/output              # figures + tables
export LOGS=${WORK}/logs
mkdir -p "${COUNTS}" "${DATA}" "${OUT}" "${LOGS}" 2>/dev/null || true

# =============================================================================
# scATAC-seq track (scripts A01-A08, J01). Ignored by the scRNA-seq scripts.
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

# ---- ATAC analysis -----------------------------------------------------------
export ATAC_N_LSI=30            # LSI components (component 1 is dropped: depth)
export ATAC_CLUSTER_RES=0.5
export ATAC_CELLTYPE_MAP=""     # optional tsv: cluster<TAB>celltype (after A06)
export ATAC_JASPAR_TAXGROUP=vertebrates   # JASPAR group for motifs (A08): vertebrates
                                          # for fish; insects is the closest for Daphnia
# ---- RNA + ATAC join (J01) -----------------------------------------------------
export JOIN_RNA_OBJECT=${DATA}/06_annotated.rds    # annotated RNA object to transfer labels from

# ---- derived ATAC paths (no need to edit) --------------------------------------
export COUNTS_ATAC=${WORK}/counts_atac
export ATAC_DATA=${ANALYSIS}/atac/data
export ATAC_OUT=${ANALYSIS}/atac/output
mkdir -p "${COUNTS_ATAC}" "${ATAC_DATA}" "${ATAC_OUT}" 2>/dev/null || true
