#!/usr/bin/env Rscript
# Single-entrypoint runner for the entire Charophyte-seq pipeline.
# Edit the CONFIG block below (or pass --config my_run.R / CLI flags) and run:
#   Rscript run_all.R

# ==============================================================================
# 1. USER CONFIGURATION — Edit settings here, or override via --config / flags
# ==============================================================================
CONFIG <- list(
  # --- Input & Output (leave input_dir OR input_reads empty; set at least one) ---
  input_dir            = "",                          # Raw ONT fastq_pass folder (with barcodeXX/)
  input_reads          = "",                          # OR a single pre-cleaned FASTQ(.gz)
  out_dir              = "~/charophyte_work/run1",    # Output folder (NO SPACES for Flye!)
  mode                 = "pooled",                    # "pooled" (co-assemble) or "barcoded"
  threads              = 8L,                          # CPU threads (e.g., 12 on M4 Pro)
  include_unclassified = TRUE,                        # Include unclassified reads in pooled mode

  # --- Databases & Decontamination ---
  setup_db             = TRUE,                        # Run 01_setup_db.R if DB not yet built
  db_dir               = "./databases",               # Where external DBs are stored
  with_dreissena       = FALSE,                       # Also download zebra mussel (~550 MB)
  with_uniref          = FALSE,                       # Also download full UniRef50+taxdump (~35 GB)
  no_diamond           = FALSE,                       # TRUE = zero-download mode (refs + GC only)
  contam_genomes       = "",                          # Optional custom -G FASTA list ("" = repo defaults)
  taxdump              = "",                          # Optional NCBI taxdump dir (UniRef50 only)

  # --- Assembly & Partitioning (02_pipeline.R) ---
  run_core_pipeline    = TRUE,
  length_cutoff        = 8000L,                       # Long/short read partition cutoff (bp)
  genome_size          = "150m",                      # Flye --genome-size estimate
  polisher             = "medaka",                    # "medaka", "racon", or "none"

  # --- Downstream Modules (03_organelles.R & 04_qc_and_plots.R) ---
  run_organelle_150x   = TRUE,                        # 150x cpDNA/mtDNA downsampling + Flye/Medaka
  organelle_depth      = 150L,
  polish_organelles    = TRUE,
  run_organelle_compare = TRUE,                       # Per-barcode cpDNA/mtDNA variants & NJ trees (requires input_dir)
  run_genome_size      = TRUE,                        # Single-copy probe depth + bootstrap genome size
  kraken_db            = "",                          # Optional Kraken2 DB dir for genome-size filtering
  run_nuclear_bins     = TRUE                         # Functional binning of nuclear_clean.fasta
)
# ==============================================================================

.sd <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
})
.hp <- c(file.path(.sd, "scripts", "helpers.R"), file.path(getwd(), "scripts", "helpers.R"))
if (!any(file.exists(.hp))) stop("Cannot locate scripts/helpers.R")
source(.hp[file.exists(.hp)][1L])
prepend_conda_path()

usage <- paste(
  "Usage: Rscript run_all.R [options]",
  "  --config <file.R>    Optional R script overriding CONFIG list",
  "  -i, --input <dir>    Raw ONT fastq_pass directory",
  "  -r, --reads <fq>     Pre-cleaned FASTQ(.gz) (alternative to -i)",
  "  -o, --outdir <dir>   Output directory (no spaces when assembling)",
  "  -m, --mode <str>     pooled | barcoded (default: pooled)",
  "  -t, --threads <int>  CPU threads (default: 8)",
  "      --no-diamond     Skip DB download & DIAMOND (refs + GC only)",
  "      --with-dreissena Download Dreissena genome during setup_db",
  "      --dry-run        Print planned commands without executing",
  "  -h, --help           Show this help",
  sep = "\n"
)

apply_overrides <- function(cfg, argv) {
  opts <- parse_cli(
    argv,
    aliases = c(i = "input", o = "outdir", out_dir = "outdir", r = "reads", m = "mode", t = "threads"),
    bool_flags = c("no-diamond", "with-dreissena", "with-uniref", "dry-run")
  )
  if (isTRUE(opts$help)) { cat(usage, "\n"); quit(status = 0L) }
  if (!is.null(opts$config) && nzchar(opts$config)) {
    if (!file.exists(opts$config)) stop("Config file not found: ", opts$config)
    env <- new.env(parent = globalenv())
    env$CONFIG <- cfg
    sys.source(opts$config, envir = env)
    cfg <- modifyList(cfg, env$CONFIG)
  }
  map <- list(input = "input_dir", reads = "input_reads", outdir = "out_dir", mode = "mode",
              threads = "threads", no_diamond = "no_diamond", with_dreissena = "with_dreissena",
              with_uniref = "with_uniref")
  for (k in names(map)) if (!is.null(opts[[k]])) cfg[[map[[k]]]] <- opts[[k]]
  cfg$threads <- as.integer(cfg$threads)
  cfg$dry_run <- isTRUE(opts$dry_run)
  cfg
}

main <- function() {
  cfg <- apply_overrides(CONFIG, commandArgs(trailingOnly = TRUE))
  repo <- get_repo_root(.sd)
  sdir <- file.path(repo, "scripts")
  inp <- if (nzchar(cfg$input_dir)) path.expand(cfg$input_dir) else ""
  rds <- if (nzchar(cfg$input_reads)) path.expand(cfg$input_reads) else ""
  out <- path.expand(cfg$out_dir)
  if (!nzchar(inp) && !nzchar(rds)) stop("Set input_dir or input_reads in CONFIG (or pass -i / -r).\n", usage)
  if (nzchar(inp) && nzchar(rds)) stop("Specify either input_dir (-i) OR input_reads (-r), not both.")
  if (!nzchar(out)) stop("Set out_dir in CONFIG (or pass -o).")
  if ((isTRUE(cfg$run_core_pipeline) || isTRUE(cfg$run_organelle_150x)) && grepl(" ", out, fixed = TRUE)) {
    stop("Flye does not allow spaces in out_dir: ", out)
  }

  db_dir <- if (startsWith(cfg$db_dir, "/")) cfg$db_dir else file.path(repo, cfg$db_dir)
  light_db <- file.path(db_dir, "light", "plant_vs_nonplant.dmnd")
  drei_fa <- file.path(db_dir, "dreissena", "GCA_020536995.1_UMN_Dpol_1.0_genomic.fna.gz")
  uniref_db <- file.path(db_dir, "uniref50", "uniref50.dmnd")
  if (!isTRUE(cfg$dry_run)) dir.create(out, recursive = TRUE, showWarnings = FALSE)
  logf <- file.path(out, "run_all.log")
  exec_r <- function(label, script, args) {
    cmd_str <- paste(c("Rscript", shQuote(file.path(sdir, script)), shQuote(args)), collapse = " ")
    line <- sprintf("[%s] %s: %s", format(Sys.time(), "%F %T"), label, cmd_str)
    cat(line, "\n")
    if (!isTRUE(cfg$dry_run)) {
      cat(line, "\n", file = logf, append = TRUE)
      run_cmd("Rscript", c(file.path(sdir, script), args))
    }
  }

  # 1. Database setup
  need_light <- isTRUE(cfg$setup_db) && !isTRUE(cfg$no_diamond) && !file_nonempty(light_db)
  need_extra <- isTRUE(cfg$setup_db) && ((isTRUE(cfg$with_dreissena) && !file_nonempty(drei_fa)) ||
                                         (isTRUE(cfg$with_uniref) && !file_nonempty(uniref_db)))
  if (need_light || need_extra) {
    a1 <- c("-d", db_dir, "-t", as.character(cfg$threads))
    if (isTRUE(cfg$with_dreissena)) a1 <- c(a1, "--with-dreissena")
    if (isTRUE(cfg$with_uniref)) a1 <- c(a1, "--with-uniref")
    exec_r("Step 1/6 (setup_db)", "01_setup_db.R", a1)
  } else {
    cat("[setup_db] Skipped (already present or disabled).\n")
  }

  # 2. Core pipeline (trim -> decontam -> assemble -> align -> classify -> partition)
  if (isTRUE(cfg$run_core_pipeline)) {
    a2 <- c("run", if (nzchar(inp)) c("-i", inp) else c("-r", rds), "-o", out,
            "--mode", cfg$mode, "-c", as.character(cfg$length_cutoff),
            "-g", cfg$genome_size, "-p", cfg$polisher, "-t", as.character(cfg$threads))
    if (isTRUE(cfg$include_unclassified) && tolower(cfg$mode) == "pooled" && nzchar(inp)) a2 <- c(a2, "-u")
    if (isTRUE(cfg$no_diamond)) a2 <- c(a2, "--no-diamond") else if (file_nonempty(light_db) || (isTRUE(cfg$dry_run) && need_light)) a2 <- c(a2, "-d", light_db)  # dry run: DB not built yet
    if (nzchar(cfg$contam_genomes)) a2 <- c(a2, "-G", cfg$contam_genomes)
    if (nzchar(cfg$taxdump)) a2 <- c(a2, "-x", cfg$taxdump)
    exec_r("Step 2/6 (core_pipeline)", "02_pipeline.R", a2)
  }

  # Determine sample layout produced by 02_pipeline.R
  samples <- if (nzchar(inp)) {
    if (tolower(cfg$mode) == "pooled") "pooled" else {
      ls_f <- file.path(out, "assembly_output", ".last_samples")
      if (file_nonempty(ls_f)) setdiff(readLines(ls_f, warn = FALSE), c("", "pooled")) else "<barcode>"
    }
  } else sub("\\.(fastq|fq)(\\.gz)?$", "", basename(rds))
  per_sample <- nzchar(inp) && tolower(cfg$mode) == "barcoded"
  sub_d <- function(base, s) if (per_sample) file.path(out, base, s) else file.path(out, base)

  # 3. 150x Organelle assembly
  if (isTRUE(cfg$run_organelle_150x)) {
    for (s in samples) {
      ext_fq <- if (nzchar(inp)) file.path(out, "Decontam", s, paste0(s, "_extended.fastq")) else rds
      org_bam <- file.path(sub_d("analysis", s), "org_reads.bam")
      a3 <- c("assemble", "-r", ext_fq, "--org-bams", org_bam, "-o", sub_d(paste0("organelle_", cfg$organelle_depth, "x"), s),
              "-d", as.character(cfg$organelle_depth), "-t", as.character(cfg$threads))
      if (!isTRUE(cfg$polish_organelles)) a3 <- c(a3, "--no-polish")
      exec_r(paste0("Step 3/6 (organelle_150x:", s, ")"), "03_organelles.R", a3)
    }
  }

  # 4. Per-barcode organelle comparison
  if (isTRUE(cfg$run_organelle_compare) && nzchar(inp)) {
    exec_r("Step 4/6 (organelle_compare)", "03_organelles.R",
           c("compare", "-i", file.path(out, "Clean"), "-o", file.path(out, "organelle_compare"),
             "-t", as.character(cfg$threads)))
  }

  # 5. Genome size probe-depth estimation
  if (isTRUE(cfg$run_genome_size)) {
    mito_ref <- file.path(repo, "references", "Nitellopsis_obtusa_mitochondrion_MW556320.1.fasta")
    chlo_ref <- file.path(repo, "references", "Nitellopsis_obtusa_chloroplast_MW556321.1.fasta")
    gs_fq <- if (nzchar(inp)) file.path(out, "Clean", if (per_sample) "<barcode>" else "pooled",
                                        if (per_sample) "<barcode>_combined.fastq" else "pooled_combined.fastq") else rds
    if (!per_sample || isTRUE(cfg$dry_run)) {
      a5 <- c("genome-size", "-r", gs_fq, "-m", mito_ref, "-c", chlo_ref,
              "-o", file.path(out, "genome_size"), "-t", as.character(cfg$threads))
      if (nzchar(cfg$kraken_db)) a5 <- c(a5, "--kraken-db", path.expand(cfg$kraken_db))
      exec_r("Step 5/6 (genome_size)", "04_qc_and_plots.R", a5)
    }
  }

  # 6. Nuclear functional binning (requires DIAMOND hits)
  if (isTRUE(cfg$run_nuclear_bins) && !isTRUE(cfg$no_diamond)) {
    for (s in samples) {
      nuc_fa <- file.path(sub_d("stage1_partition", s), "nuclear_clean.fasta")
      dmnd_tsv <- file.path(sub_d("analysis", s), "coasm_contigs.diamond.tsv")
      a6 <- c("nuclear-bins", "-i", nuc_fa, "--diamond-tsv", dmnd_tsv,
              "-o", sub_d("nuclear_bins", s), "-t", as.character(cfg$threads))
      exec_r(paste0("Step 6/6 (nuclear_bins:", s, ")"), "04_qc_and_plots.R", a6)
    }
  } else if (isTRUE(cfg$run_nuclear_bins)) {
    cat("[nuclear_bins] Skipped (--no-diamond enabled; functional binning requires DIAMOND hits).\n")
  }
  cat(">>> run_all.R finished.\n")
}

if (sys.nframe() == 0L) main()
