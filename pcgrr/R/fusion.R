#' Function that checks for recurrence of RNA fusions in Mitelman database
#' and annotates with clinical and cytogenetic features
#'
#' @param query_fusions data frame with RNA fusion calls
#' @param ref_data PCGR reference data bundle (list)
#'
#' @return data frame with RNA fusion calls annotated with Mitelman database features
#' @export
rna_fusion_recurrence_mitdb <- function(
    query_fusions = NULL,
    ref_data = NULL) {

  assertthat::assert_that(!is.null(query_fusions))
  assertthat::assert_that(is.data.frame(query_fusions))
  assertthat::assert_that(NROW(query_fusions) > 0)
  assertthat::assert_that(!is.null(ref_data))
  assertthat::assert_that(is.list(ref_data))
  assertthat::assert_that(!is.null(ref_data$fusion))
  assertthat::assert_that(!is.null(ref_data$fusion$variant))
  assertthat::assert_that(is.data.frame(ref_data$fusion$variant))
  assertthat::assert_that(NROW(ref_data$fusion$variant) > 0)
  assertthat::assert_that(!is.null(ref_data$fusion$recurrent))
  assertthat::assert_that(is.data.frame(ref_data$fusion$recurrent))
  assertthat::assert_that(NROW(ref_data$fusion$recurrent) > 0)

  assertable::assert_colnames(
    query_fusions,
    c("SAMPLE_ID",
      "VAR_ID",
      "FUSION_GENE2"),
    only_colnames = FALSE,
    quiet = TRUE
  )

  assertable::assert_colnames(
    ref_data$fusion$variant,
    c("VARIANT_ALIAS"),
    only_colnames = FALSE,
    quiet = TRUE
  )

  assertable::assert_colnames(
    ref_data$fusion$recurrent,
    c("FUSION_GENE2",
      "MITDB_PRIMARY_SITE",
      "MITDB_KARYOTYPE",
      "MITDB_EVIDENCE",
      "MITDB_EVIDENCE2",
      "MITDB_NUM_EVIDENCE",
      "MITDB_PRIMARY_DIAGNOSIS",
      "MITDB_SOURCE_ID"),
    only_colnames = FALSE,
    quiet = TRUE
  )


  query_fusions <- query_fusions |>
    dplyr::select(
      c("SAMPLE_ID",
        "VAR_ID",
        "FUSION_GENE2")) |>
    dplyr::distinct()

  mitdb_hits <- query_fusions |>
    dplyr::inner_join(
      dplyr::select(
        ref_data$fusion$variant,
        c("VARIANT_ALIAS"),
      ),
      by = c("FUSION_GENE2" = "VARIANT_ALIAS"),
      relationship = "many-to-many"
    ) |>
    dplyr::distinct()

  if (NROW(mitdb_hits) > 0) {
    ## adds clinical and cytogenetic features of
    ##recurrent fusions in Mitelman database
    ## 1. MITDB_PRIMARY_SITE
    ## 2. MITDB_KARYOTYPE
    ## 3. MITDB_EVIDENCE
    ## 4. MITDB_EVIDENCE2
    ## 5. MITDB_NUM_EVIDENCE
    ## 6. MITDB_PRIMARY_DIAGNOSIS
    ## 7. MITDB_SOURCE_ID
    mitdb_hits <- mitdb_hits |>
      dplyr::left_join(
        ref_data$fusion$recurrent,
        by = "FUSION_GENE2",
        relationship = "many-to-many"
      ) |>
      dplyr::arrange(
        .data$SAMPLE_ID,
        .data$VAR_ID,
        .data$MITDB_PRIMARY_SITE,
        .data$MITDB_KARYOTYPE,
        dplyr::desc(.data$MITDB_SOURCE_ID)
      )
  }else{
    mitdb_hits <- query_fusions |>
      dplyr::mutate(
        MITDB_PRIMARY_SITE = NA_character_,
        MITDB_KARYOTYPE = NA_character_,
        MITDB_EVIDENCE = NA_character_,
        MITDB_EVIDENCE2 = NA_character_,
        MITDB_NUM_EVIDENCE = 0,
        MITDB_PRIMARY_DIAGNOSIS = NA_character_,
        MITDB_SOURCE_ID = NA_character_
      )

  }

  return(mitdb_hits)

}

#' Function that generates fusion data for PCGR report
#'
#' @param ref_data PCGR reference data object
#' @param settings PCGR run/configuration settings
#'
#' @export
generate_report_data_fusion <-
  function(ref_data = NULL,
           settings = NULL) {

    pcg_report_fusion <-
      init_fusion_content()
    pcg_report_fusion[["eval"]] <- TRUE

    if (settings$molecular_data$fname_rna_fusion_tsv != "None" &
       file.exists(settings$molecular_data$fname_rna_fusion_tsv)) {

      ## header-only file (no fusions detected): keep the initialized,
      ## empty callset so that the report can state that no fusions were found
      n_fusion_records <- NROW(readr::read_tsv(
        file = settings$molecular_data$fname_rna_fusion_tsv,
        col_types = readr::cols(.default = "c"),
        n_max = 1, progress = FALSE))

      if (n_fusion_records == 0) {
        log4r_info("No RNA fusion calls found in input file")
      } else {
        pcg_report_fusion[["callset"]] <-
          load_rna_fusions(
            settings = settings,
            ref_data = ref_data)
      }
    }

    return(pcg_report_fusion)
  }




#' Find transcripts covering given splice junction breakpoints
#'
#' This function identifies transcripts that cover specified
#' junction breakpoints.
#'
#' @param bp_junctions A data frame with columns:
#'  - BP_CHROM: Chromosome of the breakpoint junction
#'  - BP_POSITION: Chromosome position of the breakpoint junction
#' @param ref_data PCGR reference data bundle (list)
#' @return A data frame with columns:
#'  - CHROM: Chromosome of the breakpoint junction
#'  - BP_POSITION: Position of the breakpoint junction
#'  - ENSEMBL_TRANSCRIPT_ID: Ensembl transcript ID covering the splice junction
#'  - ENSEMBL_GENE_ID: Ensembl gene ID
#'  - GENE_BIOTYPE: Biotype of the transcript
#'  - TRANSCRIPT_START: Start position of the transcript
#'  - TRANSCRIPT_END: End position of the transcript
#'
#' @export
#'
bp_junction_transcript_overlap <- function(
    bp_junctions = NULL,
    ref_data = NULL) {

  # Input checks
  assertthat::assert_that(!is.null(bp_junctions))
  assertthat::assert_that(NROW(bp_junctions) > 0)

  assertthat::assert_that(is.data.frame(bp_junctions))
  assertthat::assert_that(is.list(ref_data))
  assertthat::assert_that(!is.null(ref_data[['gene']]))
  assertthat::assert_that(!is.null(ref_data[['gene']][['transcript_biotype']]))
  assertthat::assert_that(is.data.frame(
    ref_data[['gene']][['transcript_biotype']]))

  assertable::assert_colnames(
    bp_junctions,
    c("BP_CHROM", "BP_POSITION"),
    only_colnames = FALSE,
    quiet = TRUE
  )

  bp_junctions <- bp_junctions |>
    dplyr::mutate(
      BP_START = .data$BP_POSITION,
      BP_END = .data$BP_POSITION
    ) |>
    dplyr::select(
      c("BP_CHROM",
      "BP_START",
      "BP_END")
    ) |>
    dplyr::distinct()

  assertable::assert_colnames(
    ref_data[['gene']][['transcript_biotype']],
    c("CHROM",
      "TRANSCRIPT_START",
      "TRANSCRIPT_END",
      "ENSEMBL_TRANSCRIPT_ID",
      "ENSEMBL_GENE_ID",
      "GENE_BIOTYPE"),
    only_colnames = FALSE,
    quiet = TRUE
  )

  # Convert data.frames to data.tables
  bp_j <- data.table::as.data.table(bp_junctions)

  transcripts <-
    ref_data[["gene"]][["transcript_biotype"]][, c(
      "CHROM",
      "ENSEMBL_GENE_ID",
      "ENSEMBL_TRANSCRIPT_ID",
      "GENCODE_TRANSCRIPT_BIOTYPE",
      "GENE_BIOTYPE",
      "MANE_SELECT2",
      "TRANSCRIPT_START",
      "TRANSCRIPT_END"
    )]

  transcripts <- unique(transcripts)
  tx <- data.table::as.data.table(transcripts)

  # Check column names match expectations
  data.table::setnames(
    bp_j, c("BP_CHROM", "BP_START","BP_END"))
  data.table::setnames(
    tx, c("CHROM",
          "ENSEMBL_GENE_ID",
          "ENSEMBL_TRANSCRIPT_ID",
          "GENCODE_TRANSCRIPT_BIOTYPE",
          "GENE_BIOTYPE",
          "MANE_SELECT2",
          "TRANSCRIPT_START",
          "TRANSCRIPT_END"))

  # Join on chromosome and transcript start and end
  data.table::setkey(
    tx, "CHROM", "TRANSCRIPT_START", "TRANSCRIPT_END")
  data.table::setkey(
    bp_j, "BP_CHROM", "BP_START", "BP_END")

  # Find overlaps between breakpoint junction and
  # transcript coordinates - using a fast binary-search based
  # overlap join
  tx <- data.table::as.data.table(tx)
  stopifnot(data.table::is.data.table(tx))
  bp_j <- data.table::as.data.table(bp_j)
  stopifnot(data.table::is.data.table(bp_j))

  bp_tx_joined <- data.table::foverlaps(
    x = bp_j,
    y = tx,
    by.x =
      c("BP_CHROM", "BP_START", "BP_END"),
    by.y =
      c("CHROM", "TRANSCRIPT_START", "TRANSCRIPT_END"),
    nomatch = 0L
  )

  final_bp_tx <- data.frame()
  if (NROW(bp_tx_joined) > 0) {

    final_bp_tx <-
      as.data.frame(bp_tx_joined) |>
      dplyr::rename(
        BP_POSITION = .data$BP_START
      ) |>
      dplyr::select(
        c("BP_CHROM",
        "BP_POSITION",
        "ENSEMBL_TRANSCRIPT_ID",
        "ENSEMBL_GENE_ID",
        "GENE_BIOTYPE",
        "MANE_SELECT2",
        "TRANSCRIPT_START",
        "TRANSCRIPT_END")
      ) |>
      dplyr::distinct()

  }

  return(final_bp_tx)
}


#' Whether a gene symbol is a real symbol (not missing, empty or an Ensembl
#' gene identifier standing in for a gene without an official symbol)
#'
#' @param symbol character vector of gene symbols
#' @return logical vector
#' @keywords internal
is_named_gene_symbol <- function(symbol) {
  !is.na(symbol) & symbol != "" & !grepl("^ENSG[0-9]+", symbol)
}

#' Select a single gene per fusion for a breakpoint that overlaps
#' several genes
#'
#' Used to reveal the fusion partner when it is not given in the fusion
#' call (e.g. "--ALK", "FGFR2--"). A breakpoint may lie within several
#' (overlapping) genes, and only one of them is chosen, preferring genes
#' with a MANE Select transcript at the breakpoint, then protein-coding
#' genes, then genes with an official symbol, then genes with the most
#' transcripts covering the breakpoint.
#'
#' @param df data frame with fusions joined with breakpoint-transcript
#' overlaps, with columns VAR_ID, SYMBOL_<partner>,
#' ENSEMBL_TRANSCRIPT_ID_<partner>, MANE_SELECT2_<partner> and
#' GENE_BIOTYPE_<partner>
#' @param partner "5P" or "3P"
#'
#' @return data frame with columns VAR_ID and BEST_SYMBOL_<partner>
#' (one row per VAR_ID)
#' @keywords internal
best_breakpoint_partner <- function(df, partner = "5P") {
  assertthat::assert_that(partner %in% c("5P", "3P"))
  out_col <- paste0("BEST_SYMBOL_", partner)
  cols <- paste0(
    c("SYMBOL_",
      "ENSEMBL_TRANSCRIPT_ID_",
      "MANE_SELECT2_",
      "GENE_BIOTYPE_"),
    partner)
  empty <- data.frame(
    VAR_ID = character(),
    BEST = character())
  colnames(empty)[2] <- out_col
  if (NROW(df) == 0 || !all(c("VAR_ID", cols) %in% colnames(df))) {
    return(empty)
  }

  best <- df |>
    dplyr::select(
      "VAR_ID",
      SYMBOL = dplyr::all_of(cols[1]),
      TX = dplyr::all_of(cols[2]),
      MANE = dplyr::all_of(cols[3]),
      BIOTYPE = dplyr::all_of(cols[4])) |>
    dplyr::filter(!is.na(.data$SYMBOL) & .data$SYMBOL != "") |>
    dplyr::distinct() |>
    dplyr::group_by(.data$VAR_ID, .data$SYMBOL) |>
    dplyr::summarise(
      HAS_MANE = any(!is.na(.data$MANE) & .data$MANE != ""),
      PROTEIN_CODING = any(.data$BIOTYPE %in% "protein_coding"),
      N_TX = dplyr::n_distinct(.data$TX),
      .groups = "drop") |>
    dplyr::mutate(NAMED = is_named_gene_symbol(.data$SYMBOL)) |>
    dplyr::arrange(
      .data$VAR_ID,
      dplyr::desc(.data$HAS_MANE),
      dplyr::desc(.data$PROTEIN_CODING),
      dplyr::desc(.data$NAMED),
      dplyr::desc(.data$N_TX),
      .data$SYMBOL) |>
    dplyr::distinct(.data$VAR_ID, .keep_all = TRUE) |>
    dplyr::select("VAR_ID", "SYMBOL")

  if (NROW(best) == 0) {
    return(empty)
  }
  colnames(best)[2] <- out_col
  as.data.frame(best)
}

#' Collapse fusion records that describe the same fusion junction
#'
#' Fusion callers (e.g. DRAGEN) may report the same junction (identical 5'
#' and 3' breakpoints) several times, once per overlapping gene annotation
#' (e.g. 'YAP1--KMT2A' and 'YAP1--' for a symbol-less gene overlapping
#' KMT2A, or 'ZNF816--X' and 'ZNF816-ZNF321P--X' for a read-through gene).
#' Records with different breakpoints are never merged. Per junction, one
#' record is kept, chosen by (in order): biomarker/OncoKB evidence, number
#' of partners with an official gene symbol, number of partners with a MANE
#' Select transcript, number of partners named in the input fusion call,
#' split reads, and input order. Other records of the junction are
#' dropped, and their gene pairs listed in FUSION_GENE_ALT of the kept
#' record, except records with biomarker/OncoKB evidence, which are always
#' kept.
#'
#' @param fusions data frame with fusions, with columns SAMPLE_ID, VAR_ID,
#' FUSION_GENE, FUSION_GENE2, BREAKPOINT_5P, BREAKPOINT_3P, FUSION_GENE_5P,
#' FUSION_GENE_3P, and optionally ENSEMBL_GENE_ID_5P, ENSEMBL_GENE_ID_3P,
#' SPLIT_READS
#' @param mane_gene_ids Ensembl gene identifiers of genes with a MANE
#' Select transcript
#' @param actionable_var_ids VAR_IDs of fusions with biomarker or OncoKB
#' evidence
#'
#' @return data frame with one record per junction (plus records with
#' evidence), with column FUSION_GENE_ALT added
#' @keywords internal
collapse_fusion_junctions <- function(
    fusions,
    mane_gene_ids = character(),
    actionable_var_ids = character()) {

  if (NROW(fusions) == 0) {
    return(fusions)
  }
  assertable::assert_colnames(
    fusions,
    c("SAMPLE_ID", "VAR_ID", "FUSION_GENE", "FUSION_GENE2",
      "BREAKPOINT_5P", "BREAKPOINT_3P",
      "FUSION_GENE_5P", "FUSION_GENE_3P"),
    only_colnames = FALSE, quiet = TRUE)

  col_or_na <- function(col) {
    if (col %in% colnames(fusions)) fusions[[col]] else NA
  }
  n_user_named <- vapply(
    strsplit(dplyr::coalesce(as.character(fusions$FUSION_GENE), ""),
             "--|::"),
    function(x) sum(nchar(x) > 0), integer(1))

  ranked <- fusions |>
    dplyr::mutate(
      .ROW = dplyr::row_number(),
      .ACTIONABLE = .data$VAR_ID %in% actionable_var_ids,
      .N_NAMED =
        as.integer(is_named_gene_symbol(.data$FUSION_GENE_5P)) +
        as.integer(is_named_gene_symbol(.data$FUSION_GENE_3P)),
      .N_MANE =
        as.integer(col_or_na("ENSEMBL_GENE_ID_5P") %in% mane_gene_ids) +
        as.integer(col_or_na("ENSEMBL_GENE_ID_3P") %in% mane_gene_ids),
      .N_USER_NAMED = n_user_named,
      .SPLIT_READS = dplyr::coalesce(
        suppressWarnings(as.numeric(col_or_na("SPLIT_READS"))), 0)) |>
    dplyr::group_by(
      .data$SAMPLE_ID, .data$BREAKPOINT_5P, .data$BREAKPOINT_3P) |>
    dplyr::arrange(
      dplyr::desc(.data$.ACTIONABLE),
      dplyr::desc(.data$.N_NAMED),
      dplyr::desc(.data$.N_MANE),
      dplyr::desc(.data$.N_USER_NAMED),
      dplyr::desc(.data$.SPLIT_READS),
      .data$.ROW,
      .by_group = TRUE) |>
    dplyr::mutate(
      .RANK = dplyr::row_number(),
      .KEEP = .data$.RANK == 1 | .data$.ACTIONABLE) |>
    dplyr::mutate(
      FUSION_GENE_ALT = {
        kept_pairs <- unique(.data$FUSION_GENE2[.data$.KEEP])
        alt <- setdiff(unique(.data$FUSION_GENE2[!.data$.KEEP]), kept_pairs)
        dplyr::if_else(
          .data$.RANK == 1 & length(alt) > 0,
          paste(alt, collapse = ", "),
          NA_character_)
      }) |>
    dplyr::ungroup()

  n_dropped <- sum(!ranked$.KEEP)
  # if (n_dropped > 0) {
  #   log4r_info(paste0(
  #     "Collapsed ", n_dropped, " fusion record(s) that duplicate the ",
  #     "breakpoints of another record (alternative gene annotations of the ",
  #     "same junction are listed in FUSION_GENE_ALT)"))
  # }

  ranked |>
    dplyr::filter(.data$.KEEP) |>
    dplyr::arrange(.data$.ROW) |>
    dplyr::select(-dplyr::starts_with(".")) |>
    as.data.frame()
}

#' Identify druggable fusion partners
#'
#' This function identifies druggable fusion partners from a given data frame of fusion genes.
#' It uses a reference data bundle to append targeted drug annotations based on the specified primary site.
#'
#' @param df A data frame containing fusion gene information with columns "VAR_ID" and "FUSION_GENE_5P" or "FUSION_GENE_3P".
#' @param partner A character string indicating whether to analyze the 5' or 3
#' ' fusion partner. Default is "5P".
#' @param ref_data A list containing reference data, including drug annotations.
#' @param variant_display A logical value indicating whether to use variant-level drug annotations. Default
#' is FALSE.
#' @param primary_site A character string specifying the primary site for drug annotation. Default is
#' "Lung".
#' @return A data frame with druggable fusion partners and their associated targeted drug annotations.
#' @export
#'
get_druggable_fusion_partner <- function(
    df = NULL,
    partner = "5P",
    ref_data = NULL,
    variant_display = FALSE,
    primary_site = "Lung") {

  assertthat::assert_that(is.character(partner))
  assertthat::assert_that(partner %in% c("5P", "3P"))
  assertthat::assert_that(!is.null(ref_data))
  assertthat::assert_that(is.list(ref_data))
  assertthat::assert_that(!is.null(df))
  assertthat::assert_that(is.data.frame(df))
  gene_col <- paste0("FUSION_GENE_", partner)
  assertable::assert_colnames(
    df, c("VAR_ID", gene_col),
    only_colnames = FALSE, quiet = TRUE
  )

  if ("SYMBOL" %in% colnames(df)) {
    df$SYMBOL <- NULL
  }

  ## append_targeted_drug_annotations require a 'VAR_ID'
  ## and 'SYMBOL' column
  df <- df |>
    dplyr::rename(SYMBOL = dplyr::all_of(gene_col))

  targeted_drugs <- append_targeted_drug_annotations(
    var_df = df,
    primary_site = primary_site,
    ref_data = ref_data)

  targeted_drugs_display <-
    append_drug_var_link(
      var_df = df,
      primary_site = primary_site,
      ref_data = ref_data
    )

  if (variant_display == TRUE) {
    if ("TARGETED_INHIBITORS_ALL" %in% colnames(targeted_drugs_display) &
       "TARGETED_INHIBITORS" %in% colnames(targeted_drugs_display)) {

      targeted_drugs_display[,paste0("TARGETED_INHIBITORS_ALL_", partner)] <-
        targeted_drugs_display$TARGETED_INHIBITORS_ALL
      targeted_drugs_display[,paste0("TARGETED_INHIBITORS_", partner)] <-
        targeted_drugs_display$TARGETED_INHIBITORS
      targeted_drugs_display[,paste0("FUSION_GENE_", partner)] <-
        targeted_drugs_display$SYMBOL

      for (e in c("SYMBOL",
                 "TARGETED_INHIBITORS_ALL",
                 "TARGETED_INHIBITORS")) {
        if (e %in% colnames(targeted_drugs_display)) {
          targeted_drugs_display[,e] <- NULL
        }
      }
    }

  }else{
    if ("TARGETED_INHIBITORS_ALL2" %in% colnames(targeted_drugs) &
       "TARGETED_INHIBITORS2" %in% colnames(targeted_drugs)) {

      targeted_drugs[,paste0("TARGETED_INHIBITORS_ALL2_", partner)] <-
        targeted_drugs$TARGETED_INHIBITORS_ALL2
      targeted_drugs[,paste0("TARGETED_INHIBITORS2_", partner)] <-
        targeted_drugs$TARGETED_INHIBITORS2
      targeted_drugs[,paste0("FUSION_GENE_", partner)] <-
        targeted_drugs$SYMBOL

      for (e in c("SYMBOL",
                 "TARGETED_INHIBITORS_ALL2",
                 "TARGETED_INHIBITORS2")) {
        if (e %in% colnames(targeted_drugs)) {
          targeted_drugs[,e] <- NULL
        }
      }
    }
  }

  if (variant_display == TRUE) {
    targeted_drugs <- targeted_drugs_display
  }

  return(targeted_drugs)

}

#' Actionable RNA fusions as records for the PDF report tables (gene pair
#' as 'SYMBOL', as for SNVs/InDels and CNAs)
#'
#' @param fusions data frame with fusions (fusion callset 'variant')
#'
#' @return data frame with SYMBOL, ALTERATION, VARIANT_CLASS and
#' ACTIONABILITY_TIER (integer), and ONCOGENICITY_OKB when OncoKB
#' annotations are present
#' @keywords internal
fusion_tier_records <- function(fusions) {
  if (NROW(fusions) == 0 ||
      !all(c("FUSION_GENE2", "ACTIONABILITY_TIER") %in% colnames(fusions))) {
    return(data.frame())
  }
  recs <- data.frame(
    SYMBOL = as.character(fusions$FUSION_GENE2),
    ALTERATION = "fusion",
    VARIANT_CLASS = as.character(fusions$VARIANT_CLASS),
    ACTIONABILITY_TIER = suppressWarnings(
      as.integer(fusions$ACTIONABILITY_TIER)))
  if ("ONCOGENICITY_OKB" %in% colnames(fusions)) {
    recs$ONCOGENICITY_OKB <- as.character(fusions$ONCOGENICITY_OKB)
  }
  recs
}

#' Number of Mitelman DB records of a fusion in a given tumor site, parsed
#' from the annotated Mitelman evidence ('<b>Site</b> (<i>n = 3</i>) - ...')
#'
#' @param evidence Mitelman evidence per fusion (MITDB_EVIDENCE)
#' @param site primary tumor site (e.g. 'Colon/Rectum')
#'
#' @return integer vector (0 when the site is not recorded)
#' @keywords internal
mitdb_site_count <- function(evidence, site) {
  if (is.null(site) || site %in% c("Any", "")) {
    return(rep(0L, length(evidence)))
  }
  site_re <- stringr::str_replace_all(site, "([.|()\\^{}+$*?\\[\\]\\\\])",
                                      "\\\\\\1")
  m <- stringr::str_match(
    dplyr::coalesce(evidence, ""),
    paste0("<b>", site_re, "</b>\\s*\\(<i>n\\s*=\\s*([0-9]+)</i>\\)"))
  dplyr::coalesce(as.integer(m[, 2]), 0L)
}

#' Rank RNA fusions for the PDF report: actionability tier (Tier 1 first, no
#' tier last), then recurrence in the tumor site of the sample (Mitelman
#' DB), then the number of split reads
#'
#' @param fusions data frame with fusions (fusion callset - variant_display)
#' @param site primary tumor site of the sample
#'
#' @return ordered data frame, with column SITE_RECURRENCE
#' @keywords internal
rank_fusions <- function(fusions, site = "Any") {
  d <- fusions
  if (NROW(d) == 0) return(d)
  d$SITE_RECURRENCE <- mitdb_site_count(d$MITDB_EVIDENCE, site)
  tier <- suppressWarnings(as.integer(d$ACTIONABILITY_TIER))
  d[order(dplyr::coalesce(tier, 99L), -d$SITE_RECURRENCE,
          -dplyr::coalesce(as.numeric(d$SPLIT_READS), 0)), , drop = FALSE]
}
