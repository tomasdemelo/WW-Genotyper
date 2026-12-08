#!/usr/bin/env Rscript
# Unified Nitellopsis obtusa decontamination, assembly, alignment, classification,
# and contig/read partitioning pipeline (run | decontam | assemble | align | classify | partition).

.sd <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
})
.hp <- c(file.path(.sd, "helpers.R"), file.path(getwd(), "scripts", "helpers.R"))
source(.hp[file.exists(.hp)][1L])
prepend_conda_path()

MIN_SHARE <- 0.6
CUTOFFS <- c(0.50, 0.525, 0.55, 0.575, 0.60, 0.625, 0.65, 0.70, 1.01)
NUCLEAR_CATS <- c("Non-coding / Repeat", "Retrotransposon / TE", "Named Plant Gene", "Uncharacterized Plant", "Core Histone")
ORGANELLE_CATS <- c("Chloroplast", "Mitochondrion")
PARTS <- c("nuclear_clean", "organelle", "remaining")
BARCODE_SEQS <- c(
  barcode01 = "CACAAAGACACCGACAACTTTCTT", barcode02 = "ACAGACGACTACAAACGGAATCGA", barcode03 = "CCTGGTAACTGGGACACAAGACTC",
  barcode04 = "TAGGGAAACACGATAGAATCCGAA", barcode05 = "AAGGTTACACAAACCCTGGACAAG", barcode06 = "GACTACTTTCTGCCTTTGCGAGAA",
  barcode07 = "AAGGATTCATTCCCACGGTAACAC", barcode08 = "ACGTAACTTGGTTTGTTCCCTGAA", barcode09 = "AACCAAGACTCGCTGTGCCTAGTT",
  barcode10 = "GAGAGGACAAAGGTTTCAACGCTT", barcode11 = "TCCATTCCCTCCGATAGATGAAAC", barcode12 = "TCCGATTCTGCTTCTTTCTACCTG",
  barcode13 = "AGAACGACTTCCATACTCGTGTGA")

repo_refs <- function() {
  r <- get_repo_root(.sd)
  contam_files <- c(
    file.path(r, "references", "decontamination", "run2_epiphytes.fa.gz"),
    file.path(r, "references", "decontamination", "run1_contam.fa.gz"),
    file.path(r, "references", "decontamination", "epiphytes_and_run1_contam.fa.gz"),
    file.path(r, "references", "decontamination", "all_contaminants.fasta"),
    file.path(r, "databases", "dreissena", "GCA_020536995.1_UMN_Dpol_1.0_genomic.fna.gz")
  )
  list(repo = r, mito = file.path(r, "references", "Nitellopsis_obtusa_mitochondrion_MW556320.1.fasta"),
       chloro = file.path(r, "references", "Nitellopsis_obtusa_chloroplast_MW556321.1.fasta"),
       contam = paste(contam_files[file.exists(contam_files)], collapse = ","),
       dcs = file.path(r, "references", "lambda_phage_NC_001416.1.fasta"),
       default_db = file.path(r, "databases", "light", "plant_vs_nonplant.dmnd"))
}
strip_fq_ext <- function(p) sub("\\.(fastq|fq)(\\.gz)?$", "", basename(p))
require_opts <- function(opts, keys, cmd) {
  miss <- keys[!vapply(keys, function(k) !is.null(opts[[k]]) && nzchar(opts[[k]][1L]), logical(1L))]
  if (length(miss)) stop("Missing required option(s) for ", cmd, ": ", paste(miss, collapse = ", "))
}
resolve_db <- function(opts, refs) {
  list(db = opts$protein_db %nz% (Sys.getenv("PROTEIN_DB") %nz% (Sys.getenv("UNIREF50_DB") %nz% refs$default_db)),
       explicit = !is.null(opts$protein_db) && nzchar(opts$protein_db))
}
resolve_mode <- function(opts) {
  reqs <- unique(Filter(nzchar, c(if (!is.null(opts$mode)) tolower(opts$mode), if (isTRUE(opts$pooled)) "pooled", if (isTRUE(opts$barcoded)) "barcoded")))
  if (length(reqs) > 1L) stop("Conflicting mode options: ", paste(reqs, collapse = " vs "))
  m <- if (length(reqs)) reqs[1L] else tolower(Sys.getenv("CHAROPHYTE_MODE", "barcoded"))
  if (!(m %in% c("pooled", "barcoded"))) stop("Invalid mode '", m, "' (must be 'pooled' or 'barcoded')")
  list(mode = m, explicit = length(reqs) > 0L)
}
each_fastq_chunk <- function(path, fn, chunk_lines = 40000L) {
  fin <- open_maybe_gz(path, "rt"); on.exit(close(fin), add = TRUE)
  repeat {
    ln <- readLines(fin, n = chunk_lines, warn = FALSE); if (!length(ln)) break
    if (length(ln) %% 4L != 0L) stop("Truncated FASTQ record detected in ", path)
    i1 <- seq.int(1L, length(ln), by = 4L); seqs <- ln[i1 + 1L]
    fn(ln, i1, sub("\\s.*$", "", substring(ln[i1], 2L)), seqs, nchar(seqs))
  }
}
read_fasta_records <- function(path, trim_seq = FALSE) {
  fl <- readLines(path, warn = FALSE); hi <- which(startsWith(fl, ">"))
  if (!length(hi)) return(list(lines = fl, hi = integer(), ei = integer(), ids = character(), seqs = character()))
  ei <- c(hi[-1L] - 1L, length(fl)); ids <- sub("\\s.*$", "", substring(fl[hi], 2L))
  seqs <- vapply(seq_along(hi), function(k) {
    if (hi[k] >= ei[k]) "" else paste(if (trim_seq) trimws(fl[(hi[k] + 1L):ei[k]]) else fl[(hi[k] + 1L):ei[k]], collapse = "")
  }, "")
  list(lines = fl, hi = hi, ei = ei, ids = ids, seqs = seqs)
}
ensure_bam <- function(ref, fq, bam, threads, extra = "") {
  if (file_nonempty(bam) && file_nonempty(paste0(bam, ".bai"))) return(invisible(NULL))
  run_shell(sprintf("minimap2 -ax map-ont %s -t %s %s %s | samtools sort -@ %s -o %s -", extra, shQuote(threads), shQuote(ref), shQuote(fq), shQuote(threads), shQuote(bam)))
  run_cmd("samtools", c("index", "-@", as.character(threads), bam))
}
screen_paf_ids <- function(mm_args, min_cov, min_id = 0, exclude_re = NULL, log_p = NULL, append = FALSE) {
  tp <- tempfile(fileext = ".paf"); on.exit(unlink(tp), add = TRUE)
  redir <- if (is.null(log_p)) "" else paste(if (append) "2>>" else "2>", shQuote(log_p))
  run_shell(sprintf("minimap2 %s > %s %s", paste(shQuote(mm_args), collapse = " "), shQuote(tp), redir))
  filter_paf_coverage(tp, min_cov = min_cov, min_id = min_id, exclude_target_re = exclude_re)$id
}
resolve_diamond_sides <- function(dm, taxdump = "") {
  sseq <- as.character(dm$V2); c10 <- if (ncol(dm) >= 10L) as.character(dm$V10) else rep("", nrow(dm))
  side <- ifelse(startsWith(sseq, "plant|") | c10 == "plant", "plant", ifelse(startsWith(sseq, "nonplant|") | c10 == "nonplant", "nonplant", NA_character_))
  need <- is.na(side); is_n <- need & grepl("^[0-9]+$", c10); has_t <- need & !is_n & grepl("TaxID=[0-9]+", c10)
  if (any(is_n | has_t)) {
    if (!nzchar(taxdump) || !file.exists(file.path(taxdump, "nodes.dmp"))) stop("TaxID DIAMOND hits found; supply --taxdump or plant_vs_nonplant.dmnd")
    tids <- rep(NA_integer_, nrow(dm)); tids[is_n] <- suppressWarnings(as.integer(c10[is_n]))
    tids[has_t] <- as.integer(sub(".*TaxID=([0-9]+).*", "\\1", c10[has_t]))
    lut <- build_tax_side_lookup(tids[need], taxdump); side[need] <- lut$side[match(tids, lut$taxid)]
  }
  side
}
scan_bam_primary <- function(bam_path, threads) {
  tmp <- tempfile(fileext = ".tsv"); on.exit(unlink(tmp), add = TRUE)
  run_shell(sprintf("samtools view -@ %s -F 2308 %s | cut -f1,3 > %s", shQuote(threads), shQuote(bam_path), shQuote(tmp)))
  if (!file_nonempty(tmp)) return(data.table(qname = character(), rname = character()))
  fread(tmp, sep = "\t", header = FALSE, colClasses = c("character", "character"), col.names = c("qname", "rname"), quote = "", showProgress = FALSE)
}
usage_pipeline <- function(cmd = NULL) {
  cat(switch(cmd %nz% "top",
    decontam = "Usage: Rscript 02_pipeline.R decontam -i <reads.fq> -o <outdir> [-s sample -t 8 -G contam.fa -d db.dmnd --no-diamond -x taxdump --min-len 200 --min-id 0.3 --gc-max]\n  Standalone: --prep-only (--reads --organelle --contam --fasta --counts) | --select-only (--reads --fasta --diamond --organelle --labels --core --extended --summary [--remaining])\n",
    assemble = "Usage: Rscript 02_pipeline.R assemble (-i <fastq_pass> | -r <reads.fq>) [-o .] [-m pooled|barcoded --pooled/-P --barcoded -c 8000 -g 150m -t 8 -a flye|miniasm -p medaka|racon|none -n 2 -M model -u -D dcs.fa -X --decontam-set extended -G contam -d db --no-diamond -x taxdump]\n",
    align = "Usage: Rscript 02_pipeline.R align -a <assembly.fa> -r <reads.fq> -o <outdir> [-d db --no-diamond -G contam --org-reads fqs -t 8]\n",
    classify = "Usage: Rscript 02_pipeline.R classify --assembly <fa> --coverage <tsv> --org-paf <paf> --out-dir <dir> [--contam-paf <paf> --diamond-tsv <tsv> --taxdump <dir>]\n",
    partition = "Usage: Rscript 02_pipeline.R partition --out-dir <dir> [--annotated-tsv <tsv> --assembly-fasta <fa> --reads-bam <bam>] [--reads <fq> --coasm-bam <bam> --org-bams <bams> --partition-dir <dir> --preasm-remaining <fq>] [-t 8]\n",
    run = "Usage: Rscript 02_pipeline.R run (-i <fastq_pass> | -r <reads.fq>) -o <workdir> [--mode pooled|barcoded --pooled/-P --barcoded -u -c 8000 -g 150m -t 8 -d db --no-diamond -G contam -x taxdump --preasm-remaining fqs]\n",
    "Usage: Rscript 02_pipeline.R <run|decontam|assemble|align|classify|partition> [options]\nRun 'Rscript 02_pipeline.R <subcommand> --help' for subcommand options.\n"))
}

decontam_prep <- function(reads, org_path, con_path, fasta_out, counts_out, min_len = 200L) {
  org <- read_id_set(org_path); con <- read_id_set(con_path)
  cnt <- setNames(numeric(8L), c("organelle_reads", "organelle_bases", "contam_genome_reads", "contam_genome_bases", "short_reads", "short_bases", "query_reads", "query_bases"))
  tmp_fa <- paste0(fasta_out, ".tmp"); fout <- file(tmp_fa, "wt")
  tryCatch(each_fastq_chunk(reads, function(ln, i1, rids, seqs, sl) {
    io <- !is.na(chmatch(rids, org)); ic <- !io & !is.na(chmatch(rids, con)); is_ <- !io & !ic & (sl < min_len); iq <- !io & !ic & !is_; sln <- as.numeric(sl)
    cnt <<- cnt + c(sum(io), sum(sln[io]), sum(ic), sum(sln[ic]), sum(is_), sum(sln[is_]), sum(iq), sum(sln[iq]))
    if (any(iq)) writeLines(paste0(">", rids[iq], "\n", seqs[iq]), fout)
  }), finally = close(fout))
  file.rename(tmp_fa, fasta_out)
  keys <- sort(names(cnt)[cnt > 0])
  writeLines(if (length(keys)) sprintf("%s\t%.0f", keys, cnt[keys]) else character(), counts_out)
}

decontam_select <- function(reads, fasta, diamond, org_path, labels_out, core_out, ext_out, summary_out, rem_out = "", taxdump = "", gc_max = NA_real_) {
  org_ids <- read_id_set(org_path)
  fa <- if (file_nonempty(fasta)) read_fasta_records(fasta) else list(ids = character(), seqs = character())
  acgt <- nchar(gsub("[^ACGTacgt]", "", fa$seqs))
  qdt <- data.table(qseqid = fa$ids, length = nchar(fa$seqs), gc = ifelse(acgt > 0L, nchar(gsub("[^GCgc]", "", fa$seqs)) / acgt, 0.0))
  # Fail loudly if hits cannot be read (do not label every read no_hit).
  dm <- if (file_nonempty(diamond)) tryCatch(fread(diamond, sep = "\t", header = FALSE, quote = "", fill = TRUE, showProgress = FALSE, colClasses = list(character = c(1L, 2L, 10L), numeric = c(3L, 6L))), error = function(e) stop("Cannot read DIAMOND hits ", diamond, ": ", conditionMessage(e))) else data.table()
  if (nrow(dm)) dm <- dm[!startsWith(V1, "#")]
  if (nrow(dm)) {
    dm[, side := resolve_diamond_sides(dm, taxdump)]
    dm_bits <- dm[!is.na(side), .(plant_bits = sum(V6[side == "plant"]), nonplant_bits = sum(V6[side == "nonplant"])), by = .(qseqid = V1)]
    qdt[, has_hit := !is.na(chmatch(qseqid, unique(dm$V1)))]
    qdt <- merge(qdt, dm_bits, by = "qseqid", all.x = TRUE)
    qdt[is.na(plant_bits), plant_bits := 0.0]; qdt[is.na(nonplant_bits), nonplant_bits := 0.0]; qdt[, tot_bits := plant_bits + nonplant_bits]
    qdt[, group := ifelse(!has_hit, "no_hit", ifelse(tot_bits > 0.0 & plant_bits >= MIN_SHARE * tot_bits, "plant", "nonplant"))]
  } else qdt[, group := "no_hit"]

  pgc <- qdt[group == "plant", gc]; ngc <- qdt[group == "nonplant", gc]
  slines <- c(sprintf("GC cutoff calibration (%d plant, %d nonplant reads). pass = GC < cutoff", length(pgc), length(ngc)), sprintf("%7s%13s%15s%7s", "cutoff", "plant_pass%", "nonplant_pass%", "J"))
  chosen <- gc_max; best_j <- -1.0
  if (length(pgc) && length(ngc)) for (cut in CUTOFFS) {
    pp <- mean(pgc < cut); np <- mean(ngc < cut); slines <- c(slines, sprintf("%7.3f%13.1f%15.1f%7.3f", cut, 100 * pp, 100 * np, pp - np))
    if (is.na(gc_max) && (pp - np) > best_j) { best_j <- pp - np; chosen <- cut }
  }
  if (is.na(chosen)) { chosen <- 0.575; slines <- c(slines, "Too few labelled reads to calibrate; using fallback cutoff 0.575.") }
  slines <- c(slines, sprintf("Chosen cutoff: %g", chosen))
  qdt[, kept_as := ifelse(group == "plant", "plant", ifelse(group == "no_hit" & gc < chosen, "nohit_kept", ""))]
  lcon <- gzfile(labels_out, "wt")
  tryCatch({ writeLines("id\tgroup\tlength\tgc\tkept_as", lcon); if (nrow(qdt)) writeLines(sprintf("%s\t%s\t%d\t%.4f\t%s", qdt$qseqid, qdt$group, qdt$length, qdt$gc, qdt$kept_as), lcon) }, finally = close(lcon))

  p_ids <- qdt[kept_as == "plant", qseqid]; nh_ids <- qdt[kept_as == "nohit_kept", qseqid]; write_rem <- nzchar(rem_out)
  tc <- paste0(core_out, ".tmp"); te <- paste0(ext_out, ".tmp"); tr <- if (write_rem) paste0(rem_out, ".tmp") else NULL
  fc <- file(tc, "wt"); fe <- file(te, "wt"); fr <- if (write_rem) (if (endsWith(rem_out, ".gz")) gzfile(tr, "wt") else file(tr, "wt")) else NULL
  nc <- c(plant = 0, nohit_kept = 0, organelle = 0, remaining = 0); bc <- nc; tot_in <- 0L
  tryCatch(each_fastq_chunk(reads, function(ln, i1, rids, seqs, sl) {
    tot_in <<- tot_in + length(rids); sln <- as.numeric(sl)
    ip <- !is.na(chmatch(rids, p_ids)); inh <- !ip & !is.na(chmatch(rids, nh_ids)); io <- !ip & !inh & !is.na(chmatch(rids, org_ids)); ke <- ip | inh | io; kc <- ip | io; ir <- !ke
    if (any(ke)) writeLines(ln[rep(ke, each = 4L)], fe); if (any(kc)) writeLines(ln[rep(kc, each = 4L)], fc); if (write_rem && any(ir)) writeLines(ln[rep(ir, each = 4L)], fr)
    nc <<- nc + c(sum(ip), sum(inh), sum(io), sum(ir)); bc <<- bc + c(sum(sln[ip]), sum(sln[inh]), sum(sln[io]), sum(sln[ir]))
  }), finally = { close(fc); close(fe); if (!is.null(fr)) close(fr) })
  stopifnot(sum(nc) == tot_in); file.rename(tc, core_out); file.rename(te, ext_out); if (write_rem) file.rename(tr, rem_out)
  if (nrow(qdt)) {
    gb <- qdt[, .(bases = sum(as.numeric(length))), by = group][order(-bases)]
    slines <- c(slines, "", paste0("Query reads by label (% of bases): ", paste(sprintf("%s %.1f%%", gb$group, 100 * gb$bases / sum(gb$bases)), collapse = ", ")))
  }
  ws <- paste(vapply(c("plant", "nohit_kept", "organelle", "remaining"), function(k) sprintf("%s %.0f reads (%.1f Mb)", k, nc[[k]], bc[[k]] / 1e6), ""), collapse = ", ")
  slines <- c(slines, paste0("Written: ", ws), sprintf("core:      %s (%.1f Mb)", core_out, (bc[["plant"]] + bc[["organelle"]]) / 1e6),
              sprintf("extended:  %s (%.1f Mb)", ext_out, (bc[["plant"]] + bc[["organelle"]] + bc[["nohit_kept"]]) / 1e6),
              if (write_rem) sprintf("remaining: %s (%.1f Mb)", rem_out, bc[["remaining"]] / 1e6))
  writeLines(slines, summary_out); cat(paste(slines, collapse = "\n"), "\n")
}

cmd_decontam <- function(opts) {
  if (isTRUE(opts$prep_only)) { require_opts(opts, c("reads", "organelle", "contam", "fasta", "counts"), "decontam --prep-only")
    return(decontam_prep(opts$reads, opts$organelle, opts$contam, opts$fasta, opts$counts, as.integer(opts$min_len %nz% "200"))) }
  if (isTRUE(opts$select_only)) { require_opts(opts, c("reads", "fasta", "diamond", "organelle", "labels", "core", "extended", "summary"), "decontam --select-only")
    return(decontam_select(opts$reads, opts$fasta, opts$diamond, opts$organelle, opts$labels, opts$core, opts$extended, opts$summary, opts$remaining %nz% "", opts$taxdump %nz% "", if (!is.null(opts$gc_max)) as.numeric(opts$gc_max) else NA_real_)) }
  reads <- opts$input %nz% opts$reads; outdir <- opts$outdir
  if (is.null(reads) || !file_nonempty(reads) || is.null(outdir) || !nzchar(outdir)) stop("decontam requires -i <reads> and -o <outdir>")
  refs <- repo_refs(); if (!file_nonempty(refs$mito) || !file_nonempty(refs$chloro)) stop("Organelle references missing")
  sample <- opts$sample %nz% strip_fq_ext(reads); threads <- as.integer(opts$threads %nz% "8"); min_len <- as.integer(opts$min_len %nz% "200")
  min_id <- as.numeric(opts$min_id %nz% "0.3"); gc_max <- if (!is.null(opts$gc_max)) as.numeric(opts$gc_max) else NA_real_
  contam_g <- opts$contam_genomes %||% refs$contam; no_dmnd <- isTRUE(opts$no_diamond); db <- resolve_db(opts, refs)$db; taxdump <- opts$taxdump %nz% Sys.getenv("NCBI_TAXDUMP")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE); pfx <- file.path(outdir, sample); logf <- file.path(outdir, "commands.log")
  check_tools(c("minimap2", "gzip", "awk")); dmnd_gz <- paste0(pfx, ".diamond.tsv.gz")
  if (!no_dmnd && !file_nonempty(dmnd_gz)) { check_tools("diamond"); if (!file_nonempty(db)) stop("Protein DB not found: ", db) }
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S "), "decontam -i ", reads, " -o ", outdir, " -s ", sample, "\n", sep = "", file = logf, append = TRUE)
  org_ids_p <- paste0(pfx, ".organelle.ids")
  if (!file.exists(org_ids_p)) {
    org_fa <- paste0(pfx, ".organelles.fa"); writeLines(c(readLines(refs$mito, warn = FALSE), readLines(refs$chloro, warn = FALSE)), org_fa)
    writeLines(screen_paf_ids(c("-x", "map-ont", "-t", threads, "--secondary=no", org_fa, reads), 0.5, log_p = paste0(pfx, ".organelle.minimap2.log")), paste0(org_ids_p, ".tmp"))
    file.rename(paste0(org_ids_p, ".tmp"), org_ids_p)
  }
  con_ids_p <- paste0(pfx, ".contam.ids")
  if (!file.exists(con_ids_p)) {
    con_log <- paste0(pfx, ".contam.minimap2.log"); unlink(con_log); ids <- character()
    if (nzchar(contam_g)) for (g in Filter(nzchar, strsplit(contam_g, ",", fixed = TRUE)[[1L]])) {
      if (!file_nonempty(g)) stop("Contaminant FASTA not found: ", g)
      ids <- unique(c(ids, screen_paf_ids(c("-x", "map-ont", "-I", "4G", "-t", threads, "--secondary=no", g, reads), 0.5, min_id, "^contam\\|meta\\|", con_log, TRUE)))
    }
    writeLines(sort(ids), con_ids_p)
  }
  qfa <- paste0(pfx, ".query.fa"); cnts <- paste0(pfx, ".prep_counts.tsv")
  if (!file_nonempty(qfa)) decontam_prep(reads, org_ids_p, con_ids_p, qfa, cnts, min_len)
  if (!file_nonempty(dmnd_gz)) {
    tmp_gz <- paste0(dmnd_gz, ".tmp")
    if (no_dmnd || !file_nonempty(qfa)) { con <- gzfile(tmp_gz, "wt"); close(con); file.rename(tmp_gz, dmnd_gz) } else {
      dir.create(file.path(outdir, "tmp"), recursive = TRUE, showWarnings = FALSE)
      run_shell(sprintf("diamond blastx -d %s -q %s --long-reads --evalue 1e-5 -p %s -b 2 --tmpdir %s --outfmt 6 qseqid sseqid pident length evalue bitscore qstart qend qlen stitle 2> %s | awk -F'\\t' 'BEGIN{OFS=\"\\t\"}{if($2~/^plant\\|/)$10=\"plant\";else if($2~/^nonplant\\|/)$10=\"nonplant\";else if(match($10,/TaxID=[0-9]+/))$10=substr($10,RSTART+6,RLENGTH-6);else $10=\"NA\";print}' | gzip > %s",
                        shQuote(db), shQuote(qfa), shQuote(threads), shQuote(file.path(outdir, "tmp")), shQuote(paste0(pfx, ".diamond.log")), shQuote(tmp_gz)))
      file.rename(tmp_gz, dmnd_gz)
    }
  }
  core_fq <- paste0(pfx, "_core.fastq"); ext_fq <- paste0(pfx, "_extended.fastq"); rem_fq <- paste0(pfx, "_remaining.fastq.gz")
  if (!file_nonempty(ext_fq) || !file.exists(core_fq) || !file.exists(rem_fq)) decontam_select(reads, qfa, dmnd_gz, org_ids_p, paste0(pfx, ".labels.tsv.gz"), core_fq, ext_fq, paste0(pfx, ".summary.txt"), rem_fq, taxdump, gc_max)
}

cmd_assemble <- function(opts) {
  refs <- repo_refs(); mr <- resolve_mode(opts); mode <- mr$mode; pool <- mode == "pooled"
  reads_file <- opts$reads %nz% ""; input_dir <- opts$input %nz% ""; outdir <- opts$outdir %nz% "."
  if (nzchar(reads_file)) { if (!file_nonempty(reads_file) || endsWith(reads_file, ".gz")) stop("-r must be an existing plain FASTQ"); if (mr$explicit) warning("--mode=", mode, " ignored with -r") } else if (!nzchar(input_dir) || !dir.exists(input_dir)) stop("-i must be an existing directory, or use -r")
  abs_out <- normalizePath(outdir, mustWork = FALSE); if (grepl(" ", abs_out, fixed = TRUE)) stop("Flye cannot use paths with spaces: ", abs_out)
  cutoff <- as.integer(opts$cutoff %nz% "8000"); gs <- opts$genome_size %nz% "150m"; threads <- as.integer(opts$threads %nz% "8")
  assembler <- opts$assembler %nz% "flye"; polisher <- opts$polisher %nz% "medaka"; rounds <- as.integer(opts$rounds %nz% "2")
  medaka_model <- opts$medaka_model %nz% ""; dcs_ref <- opts$dcs_ref %nz% refs$dcs; decontam <- isTRUE(opts$decontam); decon_set <- opts$decontam_set %nz% "extended"
  if (!(decon_set %in% c("extended", "core"))) stop("--decontam-set must be 'extended' or 'core'")
  dbi <- resolve_db(opts, refs); no_dmnd <- isTRUE(opts$no_diamond)
  if (decontam && !no_dmnd && !file_nonempty(dbi$db)) { if (dbi$explicit) stop("-d DB not found: ", dbi$db); warning("Default DB missing; switching -X to --no-diamond."); no_dmnd <- TRUE }
  req <- c("cutadapt", "chopper", "minimap2", "flye", if (assembler == "miniasm") "miniasm", if (polisher == "racon") "racon", if (polisher == "medaka") "medaka_consensus", if (decontam && !no_dmnd) "diamond")
  check_tools(req[!is.na(req)]); if (!file_nonempty(dcs_ref)) stop("DCS reference not found: ", dcs_ref); has_np <- nzchar(Sys.which("NanoPlot"))
  for (d in c("Clean", "NanoPlot", "assembly_output")) dir.create(file.path(outdir, d), recursive = TRUE, showWarnings = FALSE)

  if (nzchar(reads_file)) samples <- strip_fq_ext(reads_file) else {
    ck <- paste0("dcs_cksum=", trimws(run_cmd("cksum", dcs_ref, stdout = TRUE)[1L]))
    fqs <- Filter(function(f) !grepl("/(fastq_fail|Clean|assembly_output)/", f), list.files(input_dir, "\\.fastq\\.gz$", recursive = TRUE, full.names = TRUE))
    bcs <- ifelse(grepl("barcode[0-9]+", fqs), sub(".*(barcode[0-9]+).*", "\\1", fqs), ifelse(isTRUE(opts$include_unclassified) & grepl("unclassified|unassigned", fqs), "unclassified", ""))
    bc_map <- split(fqs[nzchar(bcs)], bcs[nzchar(bcs)]); if (!length(bc_map)) stop("No barcoded *.fastq.gz files found in ", input_dir)
    barcodes <- sort(names(bc_map)); cleaned_now <- character()
    for (bc in barcodes) {
      bdir <- file.path(outdir, "Clean", bc); dir.create(bdir, recursive = TRUE, showWarnings = FALSE); done_f <- file.path(bdir, ".clean.done")
      if (file.exists(done_f) && identical(readLines(done_f, n = 1L, warn = FALSE), ck)) next
      unlink(done_f); raw <- file.path(bdir, paste0(bc, "_raw.fastq")); clean <- file.path(bdir, paste0(bc, "_combined.fastq"))
      run_shell(sprintf("gzip -dc %s > %s", paste(shQuote(bc_map[[bc]]), collapse = " "), shQuote(raw)))
      ids <- if (bc == "unclassified") names(BARCODE_SEQS) else bc
      targs <- paste(vapply(ids, function(id) sprintf("-g AAGGTTAA%sCAGCACCT -a AGGTGCTG%sTTAACCTT", BARCODE_SEQS[[id]], chartr("ACGT", "TGCA", paste(rev(strsplit(BARCODE_SEQS[[id]], "")[[1L]]), collapse = ""))), ""), collapse = " ")
      run_shell(sprintf("cutadapt -j %s -e 0.2 -O 10 -n 2 -m 100 %s %s 2> %s | chopper --contam %s -t %s | awk -v bc=%s 'NR%%4==1 && $0 !~ /(^|[[:space:]])barcode=/{print $0 \" barcode=\" bc; next}{print}' > %s",
                        shQuote(threads), targs, shQuote(raw), shQuote(file.path(bdir, paste0(bc, "_cutadapt.log"))), shQuote(dcs_ref), shQuote(threads), shQuote(bc), shQuote(clean)))
      unlink(raw); writeLines(ck, done_f); unlink(Sys.glob(file.path(outdir, "assembly_output", bc, ".*.done"))); cleaned_now <- c(cleaned_now, bc)
    }
    samples <- barcodes
    if (pool) {
      pdir <- file.path(outdir, "Clean", "pooled"); dir.create(pdir, recursive = TRUE, showWarnings = FALSE); pkey <- paste0(paste(barcodes, collapse = " "), " ", ck); pdone <- file.path(pdir, ".pool.done")
      if (length(cleaned_now) || !file.exists(pdone) || !identical(readLines(pdone, n = 1L, warn = FALSE), pkey)) {
        unlink(pdone); pfq <- file.path(pdir, "pooled_combined.fastq"); unlink(pfq)
        for (bc in barcodes) run_shell(sprintf("awk -v bc=%s 'NR%%4==1 && $0 !~ /(^|[[:space:]])barcode=/{print $0 \" barcode=\" bc; next}{print}' %s >> %s", shQuote(bc), shQuote(file.path(outdir, "Clean", bc, paste0(bc, "_combined.fastq"))), shQuote(pfq)))
        writeLines(pkey, pdone); unlink(Sys.glob(file.path(outdir, "assembly_output", "pooled", ".*.done")))
      }
      samples <- "pooled"
    }
  }
  clean_for <- function(s) if (nzchar(reads_file)) reads_file else file.path(outdir, "Clean", s, paste0(s, "_combined.fastq"))
  reads_for <- function(s) if (decontam) file.path(outdir, "Decontam", s, sprintf("%s_%s.fastq", s, decon_set)) else clean_for(s)
  if (decontam) for (s in samples) if (file_nonempty(clean_for(s))) cmd_decontam(list(input = clean_for(s), outdir = file.path(outdir, "Decontam", s), sample = s, threads = as.character(threads), contam_genomes = opts$contam_genomes, protein_db = if (!no_dmnd && file_nonempty(dbi$db)) dbi$db else NULL, no_diamond = no_dmnd, taxdump = opts$taxdump))
  dkey <- if (decontam) paste0(" decontam=", decon_set, " no_diamond=", as.integer(no_dmnd), if (!is.null(opts$contam_genomes) && nzchar(opts$contam_genomes)) paste0(" contam_genomes=", opts$contam_genomes) else "") else ""
  ok <- character(); fail <- character()
  for (s in samples) {
    cfq <- reads_for(s); if (!file_nonempty(cfq)) next
    od <- file.path(outdir, "assembly_output", s); dir.create(od, recursive = TRUE, showWarnings = FALSE)
    lfq <- file.path(od, "long_reads.fastq"); sfq <- file.path(od, "short_reads.fastq"); draft <- file.path(od, "draft_assembly.fasta"); ufq <- file.path(od, "unmapped_reads.fastq.gz"); ufa <- file.path(od, "unmapped_assembly.fasta"); merged <- file.path(od, "merged_assembly.fasta"); polished <- file.path(od, "polished_assembly.fasta"); fresh <- FALSE
    run_step <- function(n, key, fn) { mk <- file.path(od, sprintf(".step%d.done", n)); if (!fresh && file.exists(mk) && identical(readLines(mk, n = 1L, warn = FALSE), key)) return(); fresh <<- TRUE; for (k in n:5) unlink(file.path(od, sprintf(".step%d.done", k))); fn(); writeLines(key, mk) }
    res <- tryCatch({
      run_step(1L, paste0("lengths", if (nzchar(reads_file)) paste0(" reads=", reads_file) else "", dkey), function() run_shell(sprintf("awk 'NR%%4==2{print length($0)}' %s > %s", shQuote(cfq), shQuote(file.path(od, "read_lengths.txt")))))
      run_step(2L, paste0("cutoff=", cutoff), function() { unlink(c(lfq, paste0(lfq, ".gz"), sfq, paste0(sfq, ".gz")))
        run_shell(sprintf("awk -v c=%s -v lf=%s -v sf=%s '{h=$0;if(!(getline s))exit;if(!(getline p))exit;if(!(getline q))exit; if(length(s)>=c)print h\"\\n\"s\"\\n\"p\"\\n\"q>lf; else print h\"\\n\"s\"\\n\"p\"\\n\"q>sf}' %s", shQuote(cutoff), shQuote(lfq), shQuote(sfq), shQuote(cfq)))
        if (file.exists(sfq)) run_cmd("gzip", c("-f", sfq)); if (!file_nonempty(lfq)) stop("No reads >= ", cutoff, " bp for ", s); run_cmd("gzip", c("-f", lfq)) })
      run_step(3L, paste0("assembler=", assembler, " genome=", gs), function() { lgz <- paste0(lfq, ".gz")
        if (assembler == "flye") { run_cmd("flye", c("--nano-hq", lgz, "--out-dir", file.path(od, "flye_draft"), "--genome-size", gs, "--threads", as.character(threads))); file.copy(file.path(od, "flye_draft", "assembly.fasta"), draft, overwrite = TRUE) } else {
          ov <- file.path(od, "overlaps.paf.gz"); gfa <- file.path(od, "layout.gfa")
          run_shell(sprintf("minimap2 -x ava-ont -t %s %s %s | gzip -1 > %s && miniasm -f %s %s > %s && awk '/^S/{print \">\"$2\"\\n\"$3}' %s > %s", shQuote(threads), shQuote(lgz), shQuote(lgz), shQuote(ov), shQuote(lgz), shQuote(ov), shQuote(gfa), shQuote(gfa), shQuote(draft))); unlink(c(ov, gfa)) } })
      run_step(4L, "min_aligned=0.5", function() { writeLines(character(), ufa); sgz <- paste0(sfq, ".gz")
        if (file.exists(sgz)) { spaf <- file.path(od, "short_vs_draft.paf"); run_shell(sprintf("minimap2 -x map-ont -t %s %s %s > %s", shQuote(threads), shQuote(draft), shQuote(sgz), shQuote(spaf)))
          stream_filter_fastq(sgz, ufq, filter_paf_coverage(spaf, 0.5, primary_only = TRUE)$id, invert = TRUE); unlink(spaf)
          tryCatch({ run_cmd("flye", c("--nano-hq", ufq, "--out-dir", file.path(od, "flye_unmapped"), "--genome-size", "1m", "--threads", as.character(threads))); file.copy(file.path(od, "flye_unmapped", "assembly.fasta"), ufa, overwrite = TRUE) }, error = function(e) warning("Unmapped assembly failed for ", s)) } })
      run_step(5L, paste0("polisher=", polisher, " rounds=", rounds, " model=", medaka_model), function() { unlink(polished); run_shell(sprintf("sed 's/^>/>draft_/' %s > %s", shQuote(draft), shQuote(merged)))
        if (file_nonempty(ufa)) { apaf <- file.path(od, "accessory_vs_draft.paf"); run_shell(sprintf("minimap2 -x asm20 -t %s %s %s > %s", shQuote(threads), shQuote(draft), shQuote(ufa), shQuote(apaf)))
          drop <- filter_paf_coverage(apaf, 0.5, primary_only = TRUE)$id; fa <- read_fasta_records(ufa); keep <- which(!(fa$ids %in% drop))
          if (length(keep)) { fa$lines[fa$hi[keep]] <- paste0(">acc_", substring(fa$lines[fa$hi[keep]], 2L)); cat(paste0(fa$lines[unlist(lapply(keep, function(k) seq.int(fa$hi[k], fa$ei[k])))], collapse = "\n"), "\n", file = merged, append = TRUE) } }
        if (polisher == "none") file.copy(merged, polished, overwrite = TRUE) else if (polisher == "racon") {
          cur <- merged; for (r in seq_len(rounds)) { sam <- file.path(od, "polish.sam"); rf <- file.path(od, sprintf("racon_r%d.fasta", r))
            run_shell(sprintf("minimap2 -ax map-ont -t %s %s %s > %s && racon -t %s %s %s %s > %s", shQuote(threads), shQuote(cur), shQuote(cfq), shQuote(sam), shQuote(threads), shQuote(cfq), shQuote(sam), shQuote(cur), shQuote(rf))); unlink(sam); cur <- rf }; file.copy(cur, polished, overwrite = TRUE)
        } else if (polisher == "medaka") { mp <- file.path(od, "medaka_polish"); unlink(mp, recursive = TRUE); run_cmd("medaka_consensus", c("-i", cfq, "-d", merged, "-o", mp, "-t", as.character(threads), if (nzchar(medaka_model)) c("-m", medaka_model))); file.copy(file.path(mp, "consensus.fasta"), polished, overwrite = TRUE) } })
      if (has_np && !file.exists(file.path(od, ".nanoplot.done"))) tryCatch({ np <- file.path(outdir, "NanoPlot", s); dir.create(np, recursive = TRUE, showWarnings = FALSE); run_cmd("NanoPlot", c("--fastq", cfq, "--outdir", np, "--threads", as.character(threads), "--plots", "dot", "kde")); file.create(file.path(od, ".nanoplot.done")) }, error = function(e) NULL)
      TRUE
    }, error = function(e) { message("Assembly failed for ", s, ": ", e$message); FALSE })
    if (isTRUE(res)) ok <- c(ok, s) else fail <- c(fail, s)
  }
  if (length(ok)) writeLines(ok, file.path(outdir, "assembly_output", ".last_samples"))
  if (!length(ok) && !length(fail)) stop("No non-empty samples were assembled"); if (length(fail)) stop("Assembly failed for: ", paste(fail, collapse = ", ")); ok
}

cmd_align <- function(opts) {
  require_opts(opts, c("assembly", "reads", "outdir"), "align"); asm <- opts$assembly; reads <- opts$reads; outdir <- opts$outdir; threads <- as.integer(opts$threads %nz% "8")
  refs <- repo_refs(); if (!file_nonempty(refs$mito) || !file_nonempty(refs$chloro)) stop("Organelle references missing"); check_tools(c("minimap2", "samtools", "awk"))
  dbi <- resolve_db(opts, refs); no_dmnd <- isTRUE(opts$no_diamond); if (dbi$explicit && !no_dmnd && !file_nonempty(dbi$db)) stop("Specified DIAMOND DB not found: ", dbi$db)
  contam_g <- opts$contam_genomes %||% refs$contam; org_in <- strsplit(opts$org_reads %nz% reads, ",", fixed = TRUE)[[1L]]; dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  org_ref <- file.path(outdir, "organelles_ref.fasta"); writeLines(c(readLines(refs$chloro, warn = FALSE), readLines(refs$mito, warn = FALSE)), org_ref)
  bam <- file.path(outdir, "coasm_reads.bam"); ensure_bam(asm, reads, bam, threads); cov_tsv <- file.path(outdir, "coasm_coverage.tsv")
  if (!file_nonempty(cov_tsv)) run_shell(sprintf("samtools coverage %s > %s", shQuote(bam), shQuote(cov_tsv)))
  org_paf <- file.path(outdir, "org_contigs.paf"); if (!file.exists(org_paf)) { run_shell(sprintf("minimap2 -x asm5 -t %s %s %s > %s", shQuote(threads), shQuote(org_ref), shQuote(asm), shQuote(paste0(org_paf, ".tmp")))); file.rename(paste0(org_paf, ".tmp"), org_paf) }
  con_paf <- file.path(outdir, "contam_contigs.paf")
  if (!file.exists(con_paf)) { tmp <- paste0(con_paf, ".tmp"); file.create(tmp)
    if (nzchar(contam_g)) for (g in Filter(nzchar, strsplit(contam_g, ",", fixed = TRUE)[[1L]])) { if (!file_nonempty(g)) stop("Contaminant FASTA not found: ", g)
      run_shell(sprintf("minimap2 -x asm20 -I 4G -t %s --secondary=no %s %s | awk -F'\\t' '$6 !~ /^contam\\|meta\\|/' >> %s || true", shQuote(threads), shQuote(g), shQuote(asm), shQuote(tmp))) }
    file.rename(tmp, con_paf) }
  for (i in seq_along(org_in)) { if (!file_nonempty(org_in[i])) stop("Organelle read FASTQ not found: ", org_in[i])
    ensure_bam(org_ref, org_in[i], file.path(outdir, if (length(org_in) == 1L) "org_reads.bam" else sprintf("org_run%d.bam", i)), threads, "--secondary=no") }
  dm_tsv <- file.path(outdir, "coasm_contigs.diamond.tsv")
  if (!file.exists(dm_tsv)) {
    if (!no_dmnd && nzchar(dbi$db) && file_nonempty(dbi$db)) { check_tools("diamond"); dir.create(file.path(outdir, "tmp"), recursive = TRUE, showWarnings = FALSE)
      run_cmd("diamond", c("blastx", "-d", dbi$db, "-q", asm, "--long-reads", "--evalue", "1e-5", "-p", as.character(threads), "--tmpdir", file.path(outdir, "tmp"), "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "qstart", "qend", "qlen", "stitle", "-o", paste0(dm_tsv, ".tmp")))
      file.rename(paste0(dm_tsv, ".tmp"), dm_tsv) } else file.create(dm_tsv)
  }
  sym <- file.path(outdir, "coasm_contigs.uniref50.tsv"); unlink(sym); file.symlink("coasm_contigs.diamond.tsv", sym)
}

cmd_classify <- function(opts) {
  outdir <- opts$outdir %nz% opts$out_dir; if (is.null(outdir) || !nzchar(outdir)) stop("Missing required option --out-dir")
  require_opts(opts, c("assembly", "coverage", "org_paf"), "classify"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  contigs <- read_fasta_lens_gc(opts$assembly); if (!nrow(contigs)) stop("No FASTA headers found in assembly")
  read_paf <- function(p) { if (!file_nonempty(p)) return(data.table())
    dt <- suppressWarnings(fread(p, sep = "\t", header = FALSE, fill = Inf, quote = "", select = c(1L, 3L, 4L, 6L, 10L, 11L), colClasses = list(character = c(1L, 6L)), showProgress = FALSE))
    if (!nrow(dt)) return(data.table()); setnames(dt, c("contig_id", "qs", "qe", "tname", "nmatch", "alen"))
    dt[, `:=`(qs = as.integer(qs), qe = as.integer(qe), nmatch = as.integer(nmatch), alen = as.integer(alen))][!is.na(qs) & !is.na(qe)] }
  org_dt <- data.table(contig_id = character(), org_class = character(), org_hit = character()); po <- read_paf(opts$org_paf)
  if (nrow(po)) { os <- po[, .(cov_bp = merge_intervals_span(qs, qe)), by = .(contig_id, tname)]; setorderv(os, c("contig_id", "cov_bp"), c(1L, -1L))
    oh <- merge(os[, .SD[1L], by = contig_id], contigs[, .(contig_id, length)], by = "contig_id")[cov_bp >= 0.5 * length]
    if (nrow(oh)) org_dt <- oh[, .(contig_id, org_class = ifelse(grepl("MW556321", tname, fixed = TRUE) | grepl("chloro", tolower(tname), fixed = TRUE), "Chloroplast", "Mitochondrion"), org_hit = tname)] }
  con_dt <- data.table(contig_id = character(), is_contam_ref = logical(), contam_hit = character()); pc <- read_paf(opts$contam_paf %nz% ""); if (nrow(pc)) pc <- pc[!startsWith(tname, "contam|meta|")]
  if (nrow(pc)) { cc <- pc[, .(cov_bp = merge_intervals_span(qs, qe), m = sum(nmatch), b = sum(alen)), by = contig_id]; setorderv(pc, c("contig_id", "nmatch"), c(1L, -1L))
    ch <- merge(merge(cc, pc[, .(contam_hit = tname[1L]), by = contig_id], by = "contig_id"), contigs[, .(contig_id, length)], by = "contig_id")[cov_bp >= 0.5 * length & b > 0L & (m / b) >= 0.3]
    if (nrow(ch)) con_dt <- ch[, .(contig_id, is_contam_ref = TRUE, contam_hit)] }
  cov_dt <- fread(opts$coverage, sep = "\t", header = TRUE, quote = "", showProgress = FALSE, select = c(1L, 4L, 6L, 7L), col.names = c("contig_id", "reads", "cov_pct", "mean_depth"))
  dm_p <- opts$diamond_tsv %nz% ""; dm <- if (file_nonempty(dm_p)) fread(dm_p, sep = "\t", header = FALSE, quote = "", fill = TRUE, showProgress = FALSE) else data.table(); if (nrow(dm)) dm <- dm[!startsWith(V1, "#")]
  dm_dt <- if (nrow(dm)) { dm[, `:=`(row_ord = .I, bits = as.numeric(V6), hit_title = if (ncol(dm) >= 10L) as.character(V10) else as.character(V2), side = resolve_diamond_sides(dm, opts$taxdump %nz% ""))]
    setorderv(dm, c("V1", "bits", "row_ord"), c(1L, -1L, 1L))
    merge(dm[, .(best_hit = sub(" n=.*$", "", sub("^(plant|nonplant)\\|(chara\\|)?", "", hit_title[1L]))), by = .(contig_id = V1)],
          dm[!is.na(side), .(plant_bits = sum(bits[side == "plant"]), nonplant_bits = sum(bits[side == "nonplant"])), by = .(contig_id = V1)], by = "contig_id", all.x = TRUE)
  } else data.table(contig_id = character(), best_hit = character(), plant_bits = numeric(), nonplant_bits = numeric())
  m <- Reduce(function(x, y) merge(x, y, by = "contig_id", all.x = TRUE), list(contigs, cov_dt, org_dt, con_dt, dm_dt))
  m[is.na(reads), reads := 0L]; m[is.na(cov_pct), cov_pct := 0.0]; m[is.na(mean_depth), mean_depth := 0.0]; m[is.na(is_contam_ref), is_contam_ref := FALSE]; m[is.na(best_hit), best_hit := ""]; m[is.na(plant_bits), plant_bits := 0.0]; m[is.na(nonplant_bits), nonplant_bits := 0.0]
  m[, `:=`(gc_pct = 100.0 * gc_bases / pmax(1L, length), tot_bits = plant_bits + nonplant_bits)]; m[, plant_share := ifelse(tot_bits > 0, plant_bits / tot_bits, NA_real_)]
  m[, compartment := ifelse(!is.na(org_class), "organelle", ifelse(is_contam_ref | (tot_bits > 0 & plant_bits < MIN_SHARE * tot_bits), "remaining", "nuclear"))]
  m[, reason := ifelse(!is.na(org_class), org_class, ifelse(is_contam_ref, "contam_ref", ifelse(tot_bits > 0 & plant_bits < MIN_SHARE * tot_bits, "diamond_nonplant", ifelse(tot_bits > 0, "diamond_plant", "no_hit"))))]
  m[is_contam_ref == TRUE & !nzchar(best_hit), best_hit := contam_hit]; m[!is.na(org_class) & !nzchar(best_hit), best_hit := org_hit]; setorderv(m, c("length", "contig_id"), c(-1L, 1L))
  fwrite(data.frame(contig_id = m$contig_id, length = m$length, gc_pct = sprintf("%.2f", m$gc_pct), mean_depth = sprintf("%.2f", m$mean_depth), cov_pct = sprintf("%.1f", m$cov_pct), reads = m$reads,
                    compartment = m$compartment, reason = m$reason, plant_share = ifelse(is.na(m$plant_share), "", sprintf("%.3f", m$plant_share)), best_hit = m$best_hit, stringsAsFactors = FALSE),
         file = file.path(outdir, "coasm_contigs_annotated.tsv"), sep = "\t", quote = FALSE, na = "")
  tot_bp <- sum(as.numeric(m$length)); sl <- m$length; n50_i <- which(cumsum(as.numeric(sl)) >= tot_bp * 0.5)[1L]
  ct <- m[, .(bp = sum(as.numeric(length)), cnt = .N), by = compartment][order(-bp)]; rt <- m[, .(bp = sum(as.numeric(length)), cnt = .N), by = .(compartment, reason)][order(compartment, -bp)]
  sum_l <- c("=== Assembly Contig Classification Summary ===", sprintf("Contigs: %s | Total: %.2f Mb | N50: %s bp (L50: %s) | Max: %s bp", format(nrow(m), big.mark = ","), tot_bp / 1e6, format(sl[n50_i], big.mark = ","), format(n50_i, big.mark = ","), format(sl[1L], big.mark = ",")),
             "", "Compartment Breakdown:", sprintf("  %-14s %5.1f%%  %6.2f Mb  (%s contigs)", ct$compartment, 100 * ct$bp / tot_bp, ct$bp / 1e6, format(ct$cnt, big.mark = ",", trim = TRUE)),
             "", "Classification Reason Breakdown:", sprintf("  %-12s %-18s %5.1f%%  %6.2f Mb  (%s contigs)", rt$compartment, rt$reason, 100 * rt$bp / tot_bp, rt$bp / 1e6, format(rt$cnt, big.mark = ",", trim = TRUE)))
  writeLines(sum_l, file.path(outdir, "coasm_summary.txt")); cat(paste(sum_l, collapse = "\n"), "\n")
}

partition_contigs <- function(ann_tsv, asm_fa, outdir, reads_bam = "", threads = 8L) {
  dt <- fread(ann_tsv, sep = "\t", header = TRUE, quote = "", na.strings = character(0), showProgress = FALSE); if (anyDuplicated(dt$contig_id) > 0L) stop("Duplicate contig_id in annotated TSV")
  if ("compartment" %in% names(dt)) dt[, `:=`(partition = ifelse(compartment == "nuclear", "nuclear_clean", ifelse(compartment %in% c("organelle", "remaining"), compartment, NA_character_)), comp_tag = compartment)]
  else if ("coding_category" %in% names(dt)) { dt[, partition := ifelse(coding_category %in% NUCLEAR_CATS, "nuclear_clean", ifelse(coding_category %in% ORGANELLE_CATS, "organelle", ifelse(coding_category == "Residual Non-Plant", "remaining", NA_character_)))]; dt[, comp_tag := ifelse(partition == "nuclear_clean", "nuclear", partition)] }
  else stop("Annotated TSV must contain 'compartment' or 'coding_category'")
  if (anyNA(dt$partition)) stop("Unrecognized compartment/coding_category values")
  for (p in PARTS) { sd <- dt[partition == p, !c("partition", "comp_tag")]; fwrite(sd, file.path(outdir, sprintf("%s_contigs.tsv", p)), sep = "\t", quote = FALSE, na = ""); writeLines(sd$contig_id, file.path(outdir, sprintf("%s_ids.txt", p))) }
  fa <- read_fasta_records(asm_fa, trim_seq = TRUE); if (length(fa$hi) != nrow(dt)) stop(sprintf("Contig count mismatch: FASTA=%d vs TSV=%d", length(fa$hi), nrow(dt)))
  imap <- chmatch(fa$ids, dt$contig_id); if (anyNA(imap)) stop("Some FASTA contigs missing from TSV"); if (anyDuplicated(fa$ids) > 0L) stop("Duplicate FASTA headers")
  sl <- nchar(fa$seqs); el <- as.integer(dt$length[imap]); bad <- which(sl != el); if (length(bad)) stop(sprintf("Length mismatch for %s: FASTA=%d vs TSV=%d", fa$ids[bad[1L]], sl[bad[1L]], el[bad[1L]]))
  fa$lines[fa$hi] <- sprintf(">%s len=%d depth=%.2f cov=%.1f gc=%.2f reads=%d comp=%s", fa$ids, el, as.numeric(dt$mean_depth[imap]), as.numeric(dt$cov_pct[imap]), as.numeric(dt$gc_pct[imap]), as.integer(dt$reads[imap]), dt$comp_tag[imap])
  fp <- dt$partition[imap]
  for (p in PARTS) { sk <- which(fp == p); fc <- file(file.path(outdir, sprintf("%s.fasta", p)), "wt"); tryCatch(if (length(sk)) writeLines(fa$lines[unlist(lapply(sk, function(k) seq.int(fa$hi[k], fa$ei[k])), use.names = FALSE)], fc), finally = close(fc)) }
  nk <- which(fp == "nuclear_clean"); bed <- file.path(outdir, "nuclear_clean.bed"); writeLines(if (length(nk)) sprintf("%s\t0\t%d", fa$ids[nk], sl[nk]) else character(), bed)
  if (nzchar(Sys.which("samtools"))) {
    for (p in PARTS) { fap <- file.path(outdir, sprintf("%s.fasta", p)); if (file_nonempty(fap)) run_cmd("samtools", c("faidx", fap)) }
    if (nzchar(reads_bam)) { nb <- file.path(outdir, "nuclear_clean.bam"); run_cmd("samtools", c("view", "-@", as.character(threads), "-b", "-L", bed, reads_bam, "-o", nb)); run_cmd("samtools", c("index", "-@", as.character(threads), nb)); run_cmd("samtools", c("quickcheck", "-v", nb)) }
  }
  cs <- function(x) if (!nrow(x)) list(c = 0L, bp = 0, mb = 0, n50 = 0L, l50 = 0L, wgc = 0, md = 0, tr = 0) else { ls <- sort(as.numeric(x$length), decreasing = TRUE); tb <- sum(ls); l50 <- which(cumsum(ls) >= tb / 2.0)[1L]; list(c = nrow(x), bp = tb, mb = tb / 1e6, n50 = ls[l50], l50 = l50, wgc = sum(as.numeric(x$gc_pct) * as.numeric(x$length)) / tb, md = stats::median(as.numeric(x$mean_depth)), tr = sum(as.numeric(x$reads))) }
  ts <- cs(dt); slines <- c("Stage 1 Contig Partition Summary", "================================", sprintf("Total Contigs Verified: %s (%s bp / %.3f Mb)", format(ts$c, big.mark = ","), format(ts$bp, big.mark = ",", scientific = FALSE), ts$mb), "", sprintf("%-20s %8s %12s %8s %7s %8s %6s %7s %8s %12s", "Partition", "Contigs", "Total bp", "Mb", "Share%", "N50", "L50", "wGC%", "medDep", "MappedReads"))
  for (p in c(PARTS, "TOTAL")) { s <- if (p == "TOTAL") ts else cs(dt[partition == p])
    slines <- c(slines, sprintf("%-20s %8s %12s %8.3f %6.2f%% %8s %6s %6.2f%% %7.1fx %12s", p, format(s$c, big.mark = ",", trim = TRUE), format(s$bp, big.mark = ",", scientific = FALSE, trim = TRUE), s$mb, if (ts$bp > 0) 100 * s$bp / ts$bp else 0, format(s$n50, big.mark = ",", trim = TRUE), format(s$l50, big.mark = ",", trim = TRUE), s$wgc, s$md, format(s$tr, big.mark = ",", scientific = FALSE, trim = TRUE))) }
  writeLines(slines, file.path(outdir, "stage1_partition_summary.txt")); cat(paste(slines, collapse = "\n"), "\n")
}

extract_reads <- function(reads_fq, coasm_bam, org_bams, part_dir, outdir, preasm_rem = character(), threads = 8L) {
  check_tools("samtools"); nuc_c <- read_id_set(file.path(part_dir, "nuclear_clean_ids.txt")); org_c <- read_id_set(file.path(part_dir, "organelle_ids.txt"))
  rem_p <- file.path(part_dir, "remaining_ids.txt"); if (!file.exists(rem_p)) rem_p <- file.path(part_dir, "residual_nonplant_ids.txt"); rem_c <- read_id_set(rem_p)
  co_dt <- scan_bam_primary(coasm_bam, threads)[!duplicated(qname)]; org_dt <- rbindlist(lapply(org_bams, scan_bam_primary, threads = threads)); if (nrow(org_dt)) org_dt <- org_dt[!duplicated(qname, fromLast = TRUE)]
  o_org <- file.path(outdir, "organelle_reads.fasta"); o_na <- file.path(outdir, "nuclear_all_reads.fasta"); o_nm <- file.path(outdir, "nuclear_mapped_reads.fasta")
  o_rf <- file.path(outdir, "remaining_reads.fasta"); o_rq <- file.path(outdir, "remaining_reads.fastq.gz"); t_rf <- paste0(o_rf, ".tmp"); t_rq <- paste0(o_rq, ".tmp")
  l_org <- l_nm <- l_nu <- l_rp <- l_rr <- integer(); oc <- mc <- oc_only <- nn_ov <- ext_n <- pre_n <- 0L; seen <- list()
  fo <- file(o_org, "wt"); fna <- file(o_na, "wt"); fnm <- file(o_nm, "wt"); frf <- file(t_rf, "wt"); frq <- gzfile(t_rq, "wt")
  tryCatch({
    each_fastq_chunk(reads_fq, function(ln, i1, rids, seqs, sl) {
      ext_n <<- ext_n + length(rids); seen[[length(seen) + 1L]] <<- rids; ci <- chmatch(rids, co_dt$qname); oi <- chmatch(rids, org_dt$qname)
      cref <- ifelse(is.na(ci), NA_character_, co_dt$rname[ci]); oref <- ifelse(is.na(oi), NA_character_, org_dt$rname[oi])
      hc <- !is.na(cref); ir <- hc & !is.na(chmatch(cref, rem_c)); ioc <- hc & !ir & !is.na(chmatch(cref, org_c)); inc <- hc & !ir & !ioc & !is.na(chmatch(cref, nuc_c))
      if (any(hc & !ir & !ioc & !inc)) stop("Unknown contig reference in coasm BAM: ", cref[which(hc & !ir & !ioc & !inc)[1L]])
      hor <- !is.na(oref); io <- ioc | (!hc & hor); inm <- inc; inu <- !hc & !hor; ina <- inm | inu
      cp_f <- !is.na(oref) & (grepl("MW556321", oref, fixed = TRUE) | grepl("chloro", tolower(oref), fixed = TRUE))
      oc <<- oc + sum(io & cp_f); mc <<- mc + sum(io & !cp_f & hor); oc_only <<- oc_only + sum(ioc & !hor); nn_ov <<- nn_ov + sum(inm & hor); fa <- paste0(">", rids, "\n", seqs)
      if (any(io)) { writeLines(fa[io], fo); l_org <<- c(l_org, sl[io]) }; if (any(ina)) writeLines(fa[ina], fna)
      if (any(inm)) { writeLines(fa[inm], fnm); l_nm <<- c(l_nm, sl[inm]) }; if (any(inu)) l_nu <<- c(l_nu, sl[inu])
      if (any(ir)) { writeLines(fa[ir], frf); writeLines(ln[rep(ir, each = 4L)], frq); l_rp <<- c(l_rp, sl[ir]) }
    }, chunk_lines = 400000L)
    if (length(preasm_rem)) { sids <- unique(unlist(seen, use.names = FALSE))
      for (pf in preasm_rem) if (file_nonempty(pf)) each_fastq_chunk(pf, function(pl, p1, pr, ps, psl) {
        fresh <- is.na(chmatch(pr, sids)) & !duplicated(pr)
        if (any(fresh)) { sids <<- c(sids, pr[fresh]); pre_n <<- pre_n + sum(fresh); l_rr <<- c(l_rr, psl[fresh]); writeLines(paste0(">", pr[fresh], "\n", ps[fresh]), frf); writeLines(pl[rep(fresh, each = 4L)], frq) }
      }, chunk_lines = 400000L) }
  }, finally = { close(fo); close(fna); close(fnm); close(frf); close(frq) })
  file.rename(t_rf, o_rf); file.rename(t_rq, o_rq)
  rs <- function(x) { s <- compute_seq_stats(x); list(count = s$n, bp = s$total_bp, gb = s$total_bp / 1e9, mean = s$mean_len, n50 = s$n50) }
  so <- rs(l_org); snm <- rs(l_nm); snu <- rs(l_nu); sna <- rs(c(l_nm, l_nu)); srp <- rs(l_rp); srr <- rs(l_rr); srt <- rs(c(l_rp, l_rr))
  tot_r <- ext_n + pre_n; tot_b <- so$bp + sna$bp + srt$bp; stopifnot(so$count + sna$count + srp$count == ext_n, so$count + sna$count + srt$count == tot_r)
  bks <- list(list("nuclear_all (output)", sna), list("  nuclear_mapped", snm), list("  nuclear_unassembled", snu), list("organelle (output)", so), list("remaining_total (output)", srt), list("  remaining_postasm", srp), if (srr$count > 0L) list("  remaining_preasm", srr))
  slines <- c("Stage 1 Read-Level Partition Summary", "====================================", sprintf("Extended FASTQ: %s (%s reads)", reads_fq, format(ext_n, big.mark = ",")),
              sprintf("Total Accounted Reads (host + pooled remaining): %s reads | %s bp / %.3f Gb", format(tot_r, big.mark = ","), format(tot_b, big.mark = ",", scientific = FALSE), tot_b / 1e9), "",
              sprintf("%-26s %11s %8s %15s %7s %8s %8s %8s", "Bucket", "Reads", "%Reads", "Total bp", "Gb", "%Bases", "MeanLen", "ReadN50"))
  for (b in Filter(Negate(is.null), bks)) slines <- c(slines, sprintf("%-26s %11s %7.2f%% %15s %7.3f %7.2f%% %8.1f %8s", b[[1L]], format(b[[2L]]$count, big.mark = ",", trim = TRUE), if (tot_r > 0L) 100 * b[[2L]]$count / tot_r else 0,
                                                                       format(b[[2L]]$bp, big.mark = ",", scientific = FALSE, trim = TRUE), b[[2L]]$gb, if (tot_b > 0) 100 * b[[2L]]$bp / tot_b else 0, b[[2L]]$mean, format(b[[2L]]$n50, big.mark = ",", trim = TRUE)))
  slines <- c(slines, "", sprintf("Organelle reads primary to cpDNA: %s | mtDNA: %s | contig-only: %s", format(oc, big.mark = ","), format(mc, big.mark = ","), format(oc_only, big.mark = ",")),
              sprintf("Nuclear-mapped reads also sharing organelle homology (retained in nuclear): %s", format(nn_ov, big.mark = ",")), sprintf("Pooled remaining outputs: %s, %s", o_rf, o_rq))
  writeLines(slines, file.path(outdir, "stage1_read_partition_summary.txt")); cat(paste(slines, collapse = "\n"), "\n")
}

cmd_partition <- function(opts) {
  outdir <- opts$outdir %nz% opts$out_dir; if (is.null(outdir) || !nzchar(outdir)) stop("Missing required option --out-dir")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE); threads <- as.integer(opts$threads %nz% "8")
  has_ctg <- !is.null(opts$annotated_tsv) && !is.null(opts$assembly); has_rd <- !is.null(opts$reads) && !is.null(opts$coasm_bam)
  if (!has_ctg && !has_rd) stop("partition requires (--annotated-tsv & --assembly-fasta) and/or (--reads & --coasm-bam)")
  if (has_ctg) partition_contigs(opts$annotated_tsv, opts$assembly, outdir, opts$reads_bam %nz% "", threads)
  if (has_rd) { require_opts(opts, "org_bams", "partition"); extract_reads(opts$reads, opts$coasm_bam, opts$org_bams, opts$partition_dir %nz% outdir, outdir, opts$preasm_remaining %||% character(), threads) }
}

cmd_run <- function(opts) {
  outdir <- opts$outdir %nz% opts$out_dir; inp <- opts$input %nz% ""; rds <- opts$reads %nz% ""
  if (!nzchar(outdir) || (!nzchar(inp) && !nzchar(rds))) stop("run requires -o <outdir> and (-i <fastq_pass> or -r <reads.fq>)")
  refs <- repo_refs(); mr <- resolve_mode(opts); mode <- mr$mode; dbi <- resolve_db(opts, refs); no_dmnd <- isTRUE(opts$no_diamond)
  if (dbi$explicit && !no_dmnd && !file_nonempty(dbi$db)) stop("Specified DIAMOND DB not found: ", dbi$db)
  if (!no_dmnd && !file_nonempty(dbi$db)) { warning("No DIAMOND DB found; running --no-diamond."); no_dmnd <- TRUE }
  taxdump <- opts$taxdump %nz% Sys.getenv("NCBI_TAXDUMP")
  cmd_assemble(modifyList(opts, list(outdir = outdir, no_diamond = no_dmnd, protein_db = if (!no_dmnd && file_nonempty(dbi$db)) dbi$db else NULL, decontam = nzchar(inp))))
  if (nzchar(inp)) {
    if (mode == "pooled") { samples <- "pooled"; layout <- "flat" } else { layout <- "per_sample"; ls <- file.path(outdir, "assembly_output", ".last_samples")
      samples <- if (file_nonempty(ls)) setdiff(readLines(ls, warn = FALSE), c("", "pooled")) else character()
      if (!length(samples)) { ds <- list.dirs(file.path(outdir, "assembly_output"), recursive = FALSE); samples <- basename(ds[basename(ds) != "pooled" & file_nonempty(file.path(ds, "polished_assembly.fasta"))]) }
      if (!length(samples)) stop("No assembled barcoded samples found") }
  } else { if (mr$explicit) warning("--mode=", mode, " ignored with -r"); samples <- strip_fq_ext(rds); layout <- "flat" }
  for (s in samples) {
    ext_fq <- if (nzchar(inp)) file.path(outdir, "Decontam", s, paste0(s, "_extended.fastq")) else rds
    pre_rem <- if (nzchar(inp)) file.path(outdir, "Decontam", s, paste0(s, "_remaining.fastq.gz")) else (opts$preasm_remaining %||% character())
    asm <- file.path(outdir, "assembly_output", s, "polished_assembly.fasta"); if (!file_nonempty(asm) || !file_nonempty(ext_fq)) stop("Missing assembly or extended FASTQ for ", s)
    sub_d <- function(base) if (layout == "per_sample") file.path(outdir, base, s) else file.path(outdir, base)
    an_d <- sub_d("analysis"); cl_d <- sub_d("classified"); pt_d <- sub_d("stage1_partition")
    cmd_align(list(assembly = asm, reads = ext_fq, outdir = an_d, threads = opts$threads, no_diamond = no_dmnd, protein_db = if (!no_dmnd && file_nonempty(dbi$db)) dbi$db else NULL, contam_genomes = opts$contam_genomes))
    cmd_classify(list(assembly = asm, coverage = file.path(an_d, "coasm_coverage.tsv"), org_paf = file.path(an_d, "org_contigs.paf"), contam_paf = file.path(an_d, "contam_contigs.paf"), diamond_tsv = file.path(an_d, "coasm_contigs.diamond.tsv"), outdir = cl_d, taxdump = taxdump))
    cmd_partition(list(annotated_tsv = file.path(cl_d, "coasm_contigs_annotated.tsv"), assembly = asm, outdir = pt_d, reads_bam = file.path(an_d, "coasm_reads.bam"), reads = ext_fq, coasm_bam = file.path(an_d, "coasm_reads.bam"), org_bams = file.path(an_d, "org_reads.bam"), preasm_remaining = pre_rem, threads = opts$threads))
  }
  message(">>> Pipeline complete! Outputs in: ", file.path(outdir, "stage1_partition"))
}

main <- function() {
  argv <- commandArgs(trailingOnly = TRUE); subcmd <- if (length(argv) && !startsWith(argv[1L], "-")) argv[1L] else NULL
  aliases <- c(i = "input", o = "outdir", out_dir = "outdir", s = "sample", t = "threads", G = "contam_genomes", d = "protein_db", uniref_db = "protein_db",
               x = "taxdump", r = "reads", reads_fastq = "reads", assembly_fasta = "assembly", m = "mode", c = "cutoff", g = "genome_size", p = "polisher",
               n = "rounds", M = "medaka_model", D = "dcs_ref", P = "pooled", pool = "pooled", X = "decontam", u = "include_unclassified",
               a = if (!is.null(subcmd) && subcmd %in% c("assemble", "run")) "assembler" else "assembly")
  opts <- parse_cli(argv, aliases = aliases, bool_flags = c("no-diamond", "prep-only", "select-only", "pooled", "barcoded", "include-unclassified", "decontam"),
                    multi_flags = c("org-bams", "preasm-remaining"), has_subcmd = TRUE)
  if (isTRUE(opts$help) || is.null(opts$cmd)) { usage_pipeline(opts$cmd); return(invisible(NULL)) }
  switch(opts$cmd, decontam = cmd_decontam(opts), assemble = cmd_assemble(opts), align = cmd_align(opts),
         classify = cmd_classify(opts), partition = cmd_partition(opts), run = cmd_run(opts), stop("Unknown subcommand: ", opts$cmd))
}

if (sys.nframe() == 0L) main()
