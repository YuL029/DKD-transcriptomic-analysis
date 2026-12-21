bulk <- function() {
    library(data.table)
    library(ggplot2)
    library(ggvenn)
    library(stringr)
    library(limma)
    library(dplyr)
    tpms_log2 <- read.csv("GSE30122_exp.csv", row.names = 1, check.names = FALSE)
    pdata1 <- fread("GSE30122_metadata.tsv", data.table = FALSE)
    group_list <- ifelse(str_detect(pdata1$group, "Diabetic kidney disease"),
        "Diabetic Nephropathy", "Control")
    group_list <- factor(group_list, levels = c("Control", "Diabetic Nephropathy"))
    names(pdata1)[1] = "Sample_ID"
    stopifnot(!anyDuplicated(pdata1$Sample_ID), setequal(colnames(tpms_log2),
        pdata1$Sample_ID))
    tpms_log2 <- tpms_log2[, pdata1$Sample_ID]
    design <- model.matrix(~group_list)
    fit <- lmFit(tpms_log2, design)
    fit <- eBayes(fit)
    DEG <- topTable(fit, coef = 2, number = Inf, adjust.method = "fdr")
    save(DEG, file = "GSE30122_DEG.rda")
    write.csv(DEG, file = "All_DEG_Results.csv")
    logFC_cutoff <- 1
    type1 <- (DEG$adj.P.Val < 0.05) & (DEG$logFC < -logFC_cutoff)
    type2 <- (DEG$adj.P.Val < 0.05) & (DEG$logFC > logFC_cutoff)
    DEG$change <- ifelse(type1, "DOWN", ifelse(type2, "UP", "NOT"))
    table(DEG$change)
    up_genes <- filter(DEG, change == "UP")
    down_genes <- filter(DEG, change == "DOWN")
    deg_sig <- rbind(up_genes, down_genes)
    exp_diff <- tpms_log2[rownames(deg_sig), ]
    deg_sava <- cbind(Gene_Symbol = rownames(deg_sig), deg_sig)
    write.csv(deg_sava, file = "GEO_Significant_DEGs.csv", row.names = FALSE)
    write.csv(exp_diff, file = "DEG_Expression_Matrix.csv")
    genes_lit <- read.csv("Merged_Genes.csv", header = TRUE)[, 1]
    genes_msigdb <- read.csv("Pathway_Backbone_Genes.csv", header = TRUE)[, 1]
    genes_genecards <- read.csv("GeneCards_score_gt_1.csv", header = TRUE)[,
        1]
    genes_deg <- read.csv("GEO_Significant_DEGs.csv", header = TRUE)$Gene_Symbol
    LRGs_total <- unique(c(genes_lit, genes_msigdb, genes_genecards))
    write.csv(data.frame(Gene = LRGs_total), file = "LRGs_total.csv", row.names = FALSE)
    DE_LRGs <- intersect(LRGs_total, genes_deg)
    write.csv(data.frame(Gene_Symbol = DE_LRGs), file = "Final_Target_DE_LRGs.csv",
        row.names = FALSE)
    print(DE_LRGs)
    dir.create("input", showWarnings = FALSE)
    writeLines(DE_LRGs, "input/deg_gene.txt")
    DEG = unique(genes_deg)
    LRGs = unique(LRGs_total)
    geneList <- list(DEGs = DEG, LRGs = LRGs)
    p <- ggvenn(geneList, c("DEGs", "LRGs"), fill_color = c("#0073C2FF", "#EFC000FF"),
        stroke_size = 0.8, stroke_color = "white", set_name_size = 5.5, text_size = 6,
        fill_alpha = 0.7) + ggtitle("Intersection of DEGs and LRGs") + theme(plot.title = element_text(hjust = 0.5,
        size = 16, face = "bold", family = "sans"))
    ggsave("DEG_LRGs_Venn.pdf", plot = p, width = 6, height = 5)
}

enrichment <- function() {
    library(dplyr)
    library(tidyverse)
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(enrichplot)
    library(ggplot2)
    library(RColorBrewer)
    library(circlize)
    rt <- read.csv("GEO_Significant_DEGs.csv", row.names = 1)
    rt$genes <- rownames(rt)
    genes <- unique(as.vector(rt$genes))
    entrezIDs <- mget(genes, org.Hs.egSYMBOL2EG, ifnotfound = NA)
    entrezIDs <- as.character(entrezIDs)
    rt$entrezIDs <- entrezIDs
    rt2 <- rt[rt$entrezIDs != "NA", ]
    gene <- rt2$entrezIDs
    kk <- enrichKEGG(gene = gene, organism = "hsa", pvalueCutoff = 1, qvalueCutoff = 1)
    kkx <- setReadable(kk, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
    KEGG <- as.data.frame(kkx)
    pvalueFilter <- 0.05
    adjPvalFilter <- 0.05
    KEGG <- KEGG[KEGG$pvalue < pvalueFilter & KEGG$p.adjust < adjPvalFilter,
        ]
    write.csv(KEGG, file = "KEGG_0.05.csv")
    categorys <- head(KEGG$Description, 15)
    p <- dotplot(kk, showCategory = categorys, color = "pvalue")
    p$data$pvalue <- as.numeric(p$data$pvalue)
    p1 <- ggplot(p$data, aes(x = GeneRatio, y = Description, size = Count, colour = pvalue)) +
        geom_point() + scale_colour_gradientn(colours = c("#7B5A9A", "#7F8DBA",
        "#A8D5C2", "#E6EE9C")) + theme_bw()
    ggsave("KEGG_dotplot.pdf", plot = p1, width = 8, height = 6)
    deg.gene <- rt$genes
    goAnalysis <- enrichGO(gene = deg.gene, keyType = "SYMBOL", OrgDb = org.Hs.eg.db,
        pvalueCutoff = 1, qvalueCutoff = 1, ont = "all", readable = TRUE)
    goResult <- as.data.frame(goAnalysis)
    pvalThreshold <- 0.05
    padjThreshold <- 0.05
    filteredGO <- goResult[goResult$pvalue < pvalThreshold & goResult$p.adjust <
        padjThreshold, ]
    write.csv(filteredGO, file = "GO_0.05.csv")
    filteredGO <- read.csv("GO_0.05.csv", row.names = 1)
    topGO <- filteredGO %>% dplyr::filter(ONTOLOGY %in% c("BP", "CC", "MF")) %>%
        group_by(ONTOLOGY) %>% slice_min(order_by = p.adjust, n = 10) %>% ungroup()
    topGO <- topGO %>% arrange(ONTOLOGY, desc(Count))
    topGO$Description <- factor(topGO$Description, levels = topGO$Description)
    library(stringr)
    topGO$Description_wrapped <- stringr::str_wrap(as.character(topGO$Description),
        width = 30)
    topGO$Description_wrapped <- factor(topGO$Description_wrapped, levels = topGO$Description_wrapped)
    p_wrapped <- ggplot(topGO, aes(x = Description_wrapped, y = Count, color = ONTOLOGY)) +
        geom_segment(aes(x = Description_wrapped, xend = Description_wrapped,
            y = 0, yend = Count), size = 1.2, alpha = 0.8) + geom_point(size = 4,
        alpha = 0.9) + scale_color_manual(values = c(BP = "#69B9DD", CC = "#7B7FB8",
        MF = "#E49A77"), labels = c(BP = "Biological Process", CC = "Cellular Component",
        MF = "Molecular Function")) + labs(x = "", y = "Count", color = "") +
        theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 90,
        hjust = 1, size = 8, color = "black"), axis.text.y = element_text(size = 10,
        color = "black"), axis.title.y = element_text(size = 12, face = "bold"),
        legend.position = "top", legend.text = element_text(size = 10), panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_line(color = "grey90",
            size = 0.5), plot.margin = margin(t = 20, r = 20, b = 100, l = 20,
            unit = "pt")) + geom_text(aes(label = Count), vjust = -0.5, size = 3,
        color = "black") + scale_y_continuous(expand = expansion(mult = c(0,
        0.1)))
    ggsave("GO_terms.pdf", p_wrapped, width = 10, height = 8)
}

mr <- function() {
    options(stringsAsFactors = FALSE)
    options(timeout = max(3600, getOption("timeout")))
    suppressPackageStartupMessages({
        library(data.table)
        library(Rsamtools)
        library(GenomicRanges)
        library(TwoSampleMR)
        library(MRPRESSO)
        library(ggplot2)
        library(patchwork)
        library(scales)
    })
    resolve_gene_col <- function(dt) {
        nms <- names(dt)
        hits <- c("gene", "gene_symbol", "symbol", "Gene", "GeneSymbol", "exposure")
        hit <- hits[hits %in% nms]
        if (length(hit)) {
            return(hit[1])
        }
        idx <- grep("gene|symbol|exposure", nms, ignore.case = TRUE)
        if (!length(idx)) {
            stop("Could not identify a gene column.")
        }
        nms[idx[1]]
    }
    ensure_column <- function(dt, col_name, default_value) {
        if (!col_name %in% names(dt)) {
            dt[, `:=`((col_name), default_value)]
        }
        dt
    }
    read_target_genes <- function(path) {
        if (!file.exists(path)) {
            stop(sprintf("Target gene file does not exist: %s", normalizePath(path,
                winslash = "/", mustWork = FALSE)))
        }
        raw_lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
        if (length(raw_lines)) {
            raw_lines[1] <- sub("^\ufeff", "", raw_lines[1], useBytes = TRUE)
        }
        raw_lines <- trimws(raw_lines)
        raw_lines <- raw_lines[nzchar(raw_lines)]
        if (!length(raw_lines)) {
            stop("The target gene file is empty after removing blank lines.")
        }
        looks_like_plain_gene_list <- !any(grepl("\t|,", raw_lines))
        if (looks_like_plain_gene_list) {
            dt <- data.table::data.table(gene = raw_lines)
            if (nrow(dt) && tolower(dt$gene[1]) %in% c("gene", "symbol", "genesymbol",
                "gene_symbol", "hgnc")) {
                dt <- dt[-1]
            }
        }
        else {
            dt <- data.table::fread(path)
            gene_col <- resolve_gene_col(dt)
            data.table::setnames(dt, gene_col, "gene")
        }
        dt <- ensure_column(dt, "source", "deg_gene_txt")
        dt <- ensure_column(dt, "selection_stage", "start_deg_txt")
        dt <- ensure_column(dt, "logFC", NA_real_)
        dt <- ensure_column(dt, "adj.P.Val", NA_real_)
        dt <- ensure_column(dt, "expression_direction", NA_character_)
        unique(dt[!is.na(gene) & nzchar(gene)], by = "gene")
    }
    read_optional_gene_metadata <- function(path) {
        if (!file.exists(path)) {
            return(data.table::data.table())
        }
        dt <- data.table::fread(path)
        gene_col <- resolve_gene_col(dt)
        data.table::setnames(dt, gene_col, "gene")
        unique(dt[!is.na(gene) & nzchar(gene)], by = "gene")
    }
    merge_gene_metadata <- function(target_genes, metadata) {
        if (!nrow(metadata)) {
            return(target_genes)
        }
        meta_cols <- setdiff(names(metadata), "gene")
        merge(target_genes, metadata[, c("gene", meta_cols), with = FALSE], by = "gene",
            all.x = TRUE, suffixes = c("", ".meta"))
    }
    find_single_outcome_vcf <- function(path) {
        if (!dir.exists(path)) {
            stop(sprintf("Outcome directory does not exist: %s", normalizePath(path,
                winslash = "/", mustWork = FALSE)))
        }
        vcfs <- list.files(path, pattern = "\\.vcf\\.gz$", recursive = TRUE,
            full.names = TRUE)
        vcfs <- vcfs[!grepl("\\.tbi$", vcfs, ignore.case = TRUE)]
        if (!length(vcfs)) {
            stop(sprintf("No outcome .vcf.gz file was found under %s", normalizePath(path,
                winslash = "/", mustWork = FALSE)))
        }
        non_example <- vcfs[!grepl("example_", vcfs, ignore.case = TRUE)]
        if (length(non_example) == 1L) {
            vcfs <- non_example
        }
        else if (length(non_example) > 1L) {
            vcfs <- non_example
        }
        if (length(vcfs) != 1L) {
            stop(sprintf("Expected exactly one usable outcome .vcf.gz file under %s, found %d: %s",
                normalizePath(path, winslash = "/", mustWork = FALSE), length(vcfs),
                paste(basename(vcfs), collapse = ", ")))
        }
        vcf_path <- vcfs[1]
        tbi_path <- paste0(vcf_path, ".tbi")
        if (!file.exists(tbi_path)) {
            stop(sprintf("Outcome VCF index is missing: %s", normalizePath(tbi_path,
                winslash = "/", mustWork = FALSE)))
        }
        vcf_path
    }
    parse_clumped_file <- function(path) {
        lines <- readLines(path, warn = FALSE)
        lines <- lines[nzchar(trimws(lines))]
        if (!length(lines)) {
            return(data.table::data.table())
        }
        body <- lines[!grepl("^\\s*PLINK", lines) & !grepl("^\\s*$", lines)]
        if (!length(body)) {
            return(data.table::data.table())
        }
        text <- paste(body, collapse = "\n")
        dt <- data.table::fread(text = text, fill = TRUE)
        data.table::setnames(dt, trimws(names(dt)))
        dt
    }
    calc_eaf <- function(assessed, other, allele_a, allele_b, af_b) {
        out <- rep(NA_real_, length(assessed))
        idx_b <- assessed == allele_b & other == allele_a
        idx_a <- assessed == allele_a & other == allele_b
        out[idx_b] <- af_b[idx_b]
        out[idx_a] <- 1 - af_b[idx_a]
        out
    }
    z_to_beta <- function(z, eaf, n) {
        z/sqrt(2 * eaf * (1 - eaf) * (n + z^2))
    }
    z_to_se <- function(z, eaf, n) {
        1/sqrt(2 * eaf * (1 - eaf) * (n + z^2))
    }
    parse_vcf_record <- function(line, outcome_id, outcome_label) {
        fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
        fmt_keys <- strsplit(fields[9], ":", fixed = TRUE)[[1]]
        fmt_vals <- strsplit(fields[10], ":", fixed = TRUE)[[1]]
        fmt <- as.list(fmt_vals)
        names(fmt) <- fmt_keys
        lp <- suppressWarnings(as.numeric(fmt$LP))
        af_match <- regmatches(fields[8], regexpr("AF=[^;]+", fields[8]))
        af_value <- NA_real_
        if (length(af_match) && nzchar(af_match[1])) {
            af_value <- suppressWarnings(as.numeric(sub("AF=", "", af_match[1])))
        }
        pval <- ifelse(is.na(lp), NA_real_, 10^(-lp))
        data.table::data.table(id = outcome_id, trait = outcome_label, chr = suppressWarnings(as.integer(fields[1])),
            position = suppressWarnings(as.integer(fields[2])), rsid = fields[3],
            ea = toupper(fields[5]), nea = toupper(fields[4]), eaf = af_value,
            beta = suppressWarnings(as.numeric(fmt$ES)), se = suppressWarnings(as.numeric(fmt$SE)),
            p = pval, n = NA_real_)
    }
    read_outcome_from_vcf <- function(snp_dt, vcf_path, outcome_id, outcome_label) {
        tbx <- Rsamtools::TabixFile(vcf_path)
        on.exit(close(tbx))
        open(tbx)
        regions <- unique(snp_dt[, .(chr = as.character(chr.exposure), pos = as.integer(pos.exposure),
            rsid = SNP)])
        gr <- GenomicRanges::GRanges(seqnames = regions$chr, ranges = IRanges::IRanges(start = regions$pos,
            end = regions$pos))
        raw_list <- Rsamtools::scanTabix(tbx, param = gr)
        out <- vector("list", length(raw_list))
        for (i in seq_along(raw_list)) {
            rsid_target <- regions$rsid[i]
            lines <- raw_list[[i]]
            if (!length(lines)) {
                next
            }
            parsed <- data.table::rbindlist(lapply(lines, parse_vcf_record, outcome_id = outcome_id,
                outcome_label = outcome_label), fill = TRUE)
            parsed <- parsed[rsid == rsid_target]
            if (nrow(parsed)) {
                out[[i]] <- parsed[1]
            }
        }
        data.table::rbindlist(out, fill = TRUE)
    }
    paste_nonmissing_cols <- function(dt, cols) {
        if (!length(cols) || !nrow(dt)) {
            return(rep("", nrow(dt)))
        }
        vals <- lapply(cols, function(col) {
            x <- as.character(dt[[col]])
            x[is.na(x)] <- ""
            x
        })
        trimws(do.call(paste, c(vals, sep = " | ")))
    }
    load_local_gwas_catalog_matches <- function(assoc_path, query_snps, keyword_pattern) {
        if (!file.exists(assoc_path)) {
            stop(sprintf("Local GWAS Catalog associations file is missing: %s",
                normalizePath(assoc_path, winslash = "/", mustWork = FALSE)))
        }
        header <- names(data.table::fread(assoc_path, nrows = 0, showProgress = FALSE))
        if (!length(header)) {
            stop(sprintf("Could not read the GWAS Catalog header from %s", assoc_path))
        }
        wanted_orig <- unique(c("SNPS", "STRONGEST SNP-RISK ALLELE", "DISEASE/TRAIT",
            "MAPPED_TRAIT", "MAPPED_TRAIT_URI", "P-VALUE", "STUDY ACCESSION",
            "PUBMEDID"))
        select_orig <- intersect(wanted_orig, header)
        if (!length(intersect(c("SNPS", "STRONGEST SNP-RISK ALLELE"), select_orig))) {
            stop("The local GWAS Catalog file does not contain a usable SNP column.")
        }
        message("Reading the local GWAS Catalog bulk associations file")
        dt <- data.table::fread(assoc_path, select = select_orig, showProgress = FALSE)
        orig_names <- names(dt)
        clean_names <- make.names(orig_names, unique = TRUE)
        data.table::setnames(dt, clean_names)
        name_map <- setNames(clean_names, orig_names)
        snp_cols <- unname(name_map[intersect(c("SNPS", "STRONGEST SNP-RISK ALLELE"),
            names(name_map))])
        trait_cols <- unname(name_map[intersect(c("DISEASE/TRAIT", "MAPPED_TRAIT",
            "MAPPED_TRAIT_URI"), names(name_map))])
        p_col <- unname(name_map[intersect("P-VALUE", names(name_map))])[1]
        study_col <- unname(name_map[intersect("STUDY ACCESSION", names(name_map))])[1]
        pubmed_col <- unname(name_map[intersect("PUBMEDID", names(name_map))])[1]
        query_map <- unique(data.table::data.table(query_snp = tolower(as.character(query_snps)),
            SNP = as.character(query_snps)))
        query_map <- query_map[!is.na(query_snp) & nzchar(query_snp)]
        if (!nrow(query_map)) {
            return(list(matches = data.table::data.table(), audit = data.table::data.table()))
        }
        snp_text <- tolower(paste_nonmissing_cols(dt, snp_cols))
        rs_matches <- regmatches(snp_text, gregexpr("rs[0-9]+", snp_text, perl = TRUE))
        hit_idx <- which(lengths(rs_matches) > 0L)
        match_long <- if (length(hit_idx)) {
            data.table::data.table(row_id = rep.int(hit_idx, lengths(rs_matches[hit_idx])),
                query_snp = unlist(rs_matches[hit_idx], use.names = FALSE))
        }
        else {
            data.table::data.table(row_id = integer(), query_snp = character())
        }
        match_long <- unique(match_long[query_snp %in% query_map$query_snp],
            by = c("row_id", "query_snp"))
        if (!nrow(match_long)) {
            audit <- data.table::copy(query_map)
            audit[, `:=`(source_mode = "local_bulk_catalog", match_status = "no_local_match",
                n_associations = 0L, n_remove = 0L)]
            return(list(matches = data.table::data.table(), audit = audit))
        }
        dt[, `:=`(row_id, .I)]
        matched_rows <- merge(match_long, dt, by = "row_id", all.x = TRUE, allow.cartesian = TRUE)
        matched_rows[, `:=`(trait_text, tolower(paste_nonmissing_cols(.SD, trait_cols)))]
        if (!is.na(p_col) && nzchar(p_col)) {
            matched_rows[, `:=`(pvalue_num, suppressWarnings(as.numeric(gsub(",",
                "", get(p_col)))))]
        }
        else {
            matched_rows[, `:=`(pvalue_num, NA_real_)]
        }
        if (!is.na(study_col) && nzchar(study_col)) {
            matched_rows[, `:=`(study_accession, as.character(get(study_col)))]
        }
        else {
            matched_rows[, `:=`(study_accession, NA_character_)]
        }
        if (!is.na(pubmed_col) && nzchar(pubmed_col)) {
            matched_rows[, `:=`(pubmedid, as.character(get(pubmed_col)))]
        }
        else {
            matched_rows[, `:=`(pubmedid, NA_character_)]
        }
        matched_rows[, `:=`(trait_text_available, nzchar(trimws(trait_text)))]
        matched_rows[, `:=`(confounder_keyword_match, trait_text_available &
            grepl(keyword_pattern, trait_text))]
        matched_rows[, `:=`(confounder_filter_status, fifelse(confounder_keyword_match &
            !is.na(pvalue_num) & pvalue_num < 1e-05, "remove", fifelse(trait_text_available,
            "keep_checked", "keep_unresolved_no_trait_text")))]
        matched_rows[, `:=`(source_mode, "local_bulk_catalog")]
        audit <- matched_rows[, .(n_associations = .N, n_remove = sum(confounder_filter_status ==
            "remove", na.rm = TRUE)), by = query_snp]
        audit <- merge(query_map, audit, by = "query_snp", all.x = TRUE)
        audit[is.na(n_associations), `:=`(n_associations, 0L)]
        audit[is.na(n_remove), `:=`(n_remove, 0L)]
        audit[, `:=`(source_mode, "local_bulk_catalog")]
        audit[, `:=`(match_status, fifelse(n_associations > 0, "matched_in_local_bulk",
            "no_local_match"))]
        list(matches = matched_rows, audit = audit)
    }
    overall_count <- function(dt, step_label) {
        if (!nrow(dt)) {
            return(data.table::data.table(step = step_label, n_gene_snp = 0L,
                n_unique_snps = 0L, n_genes = 0L))
        }
        data.table::data.table(step = step_label, n_gene_snp = as.integer(data.table::uniqueN(dt[,
            .(gene, SNP)])), n_unique_snps = as.integer(data.table::uniqueN(dt$SNP)),
            n_genes = as.integer(data.table::uniqueN(dt$gene)))
    }
    by_gene_count <- function(dt) {
        if (!nrow(dt)) {
            return(data.table::data.table(gene = character(), n_snps = integer()))
        }
        dt[, .(n_snps = as.integer(data.table::uniqueN(SNP))), by = gene]
    }
    merge_trace_col <- function(base, counts_dt, col_name) {
        tmp <- data.table::copy(counts_dt)
        if (!nrow(tmp)) {
            base[[col_name]] <- 0L
            return(base)
        }
        data.table::setnames(tmp, "n_snps", col_name)
        out <- merge(base, tmp, by = "gene", all.x = TRUE)
        out[is.na(get(col_name)), `:=`((col_name), 0L)]
        out
    }
    safe_rbind <- function(x) {
        if (!length(x)) {
            return(data.table::data.table())
        }
        data.table::rbindlist(x, fill = TRUE)
    }
    build_exposure_dat <- function(dt) {
        out <- data.table::copy(dt[, .(gene, id.exposure, SNP, beta.exposure,
            se.exposure, pval.exposure, samplesize.exposure, effect_allele.exposure,
            other_allele.exposure, eaf.exposure, F_stat, instrument_source)])
        out[, `:=`(id.exposure, as.character(id.exposure))]
        out[, `:=`(id.exposure, fifelse(!is.na(id.exposure) & nzchar(id.exposure),
            id.exposure, paste0("local-eqtlgen-", gene)))]
        out[, `:=`(exposure, gene)]
        out[, `:=`(effect_allele.exposure, toupper(effect_allele.exposure))]
        out[, `:=`(other_allele.exposure, toupper(other_allele.exposure))]
        out[, `:=`(samplesize.exposure, suppressWarnings(as.numeric(samplesize.exposure)))]
        out[, `:=`(pval.exposure, suppressWarnings(as.numeric(pval.exposure)))]
        out[, `:=`(beta.exposure, suppressWarnings(as.numeric(beta.exposure)))]
        out[, `:=`(se.exposure, suppressWarnings(as.numeric(se.exposure)))]
        out[, `:=`(eaf.exposure, suppressWarnings(as.numeric(eaf.exposure)))]
        out[]
    }
    build_outcome_lookup <- function(dt, outcome_id, outcome_label) {
        out <- unique(dt[, .(SNP = as.character(rsid), beta.outcome = suppressWarnings(as.numeric(beta)),
            se.outcome = suppressWarnings(as.numeric(se)), pval.outcome = suppressWarnings(as.numeric(p)),
            effect_allele.outcome = toupper(as.character(ea)), other_allele.outcome = toupper(as.character(nea)),
            eaf.outcome = suppressWarnings(as.numeric(eaf)), chr.outcome = suppressWarnings(as.integer(chr)),
            pos.outcome = suppressWarnings(as.integer(position)), samplesize.outcome = suppressWarnings(as.numeric(n)))],
            by = "SNP")
        out[, `:=`(id.outcome, outcome_id)]
        out[, `:=`(outcome, outcome_label)]
        out[]
    }
    run_methods_for_gene <- function(dat_gene, primary_ivw_method) {
        nsnp <- nrow(dat_gene)
        methods <- if (nsnp == 1) {
            c("mr_wald_ratio")
        }
        else if (nsnp == 2) {
            c(primary_ivw_method)
        }
        else {
            c("mr_egger_regression", "mr_weighted_median", primary_ivw_method,
                "mr_simple_mode", "mr_weighted_mode")
        }
        out_list <- list()
        for (method_id in methods) {
            res <- tryCatch(data.table::as.data.table(TwoSampleMR::mr(dat_gene,
                method_list = method_id)), error = function(e) data.table::data.table())
            if (!nrow(res)) {
                next
            }
            res[, `:=`(method_id, method_id)]
            out_list[[method_id]] <- res
        }
        data.table::rbindlist(out_list, fill = TRUE)
    }
    pick_primary_result <- function(method_dt, nsnp) {
        if (!nrow(method_dt)) {
            return(data.table::data.table())
        }
        if (nsnp == 1) {
            out <- method_dt[grepl("^Wald ratio", method)][1]
            if (!nrow(out)) {
                out <- method_dt[1]
            }
            return(out)
        }
        out <- method_dt[grepl("^Inverse variance weighted", method)][1]
        if (!nrow(out)) {
            out <- method_dt[1]
        }
        out
    }
    choose_ivw_method <- function(dat_gene) {
        if (nrow(dat_gene) < 2) {
            return(list(method = NA_character_, heterogeneity = data.table::data.table(),
                heterogeneity_p = NA_real_))
        }
        het <- tryCatch(data.table::as.data.table(TwoSampleMR::mr_heterogeneity(dat_gene,
            method_list = c("mr_ivw", "mr_egger_regression"))), error = function(e) data.table::data.table())
        ivw_het_p <- if (nrow(het) && "method" %in% names(het) && "Q_pval" %in%
            names(het)) {
            het[grepl("^Inverse variance weighted", method), Q_pval][1]
        }
        else {
            NA_real_
        }
        if (is.na(ivw_het_p) || ivw_het_p >= 0.05) {
            return(list(method = "mr_ivw_fe", heterogeneity = het, heterogeneity_p = ivw_het_p))
        }
        list(method = "mr_ivw_mre", heterogeneity = het, heterogeneity_p = ivw_het_p)
    }
    save_plot_pair <- function(plot_obj, png_path, pdf_path, width, height, dpi = 220) {
        ggplot2::ggsave(png_path, plot_obj, width = width, height = height, dpi = dpi,
            bg = "white")
        ggplot2::ggsave(pdf_path, plot_obj, width = width, height = height, bg = "white")
        tiff_path <- sub("\\.pdf$", ".tiff", pdf_path)
        ggplot2::ggsave(tiff_path, plot_obj, width = width, height = height,
            dpi = dpi, bg = "white", compression = "lzw")
    }
    format_p <- function(x) {
        ifelse(is.na(x), "NA", ifelse(x < 1e-04, formatC(x, format = "e", digits = 2),
            sprintf("%.4f", x)))
    }
    method_label <- function(x) {
        out <- x
        out <- sub("^Inverse variance weighted \\(fixed effects\\)$", "IVW (FE)",
            out)
        out <- sub("^Inverse variance weighted \\(multiplicative random effects\\)$",
            "IVW (MRE)", out)
        out <- sub("^Weighted median$", "Weighted median", out)
        out <- sub("^MR Egger$", "MR-Egger", out)
        out <- sub("^Simple mode$", "Simple mode", out)
        out <- sub("^Weighted mode$", "Weighted mode", out)
        out <- sub("^Wald ratio$", "Wald ratio", out)
        out
    }
    make_empty_plot <- function(gene_name, plot_type, subtitle, detail) {
        ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = detail,
            size = 4.2) + ggplot2::labs(title = sprintf("%s: %s", gene_name,
            plot_type), subtitle = subtitle) + ggplot2::theme_void(base_size = 11) +
            ggplot2::theme(plot.title = ggplot2::element_text(face = "bold",
                hjust = 0.5), plot.subtitle = ggplot2::element_text(hjust = 0.5))
    }
    build_gene_subtitle <- function(primary_dt, workflow_dt, gene_name) {
        primary_row <- primary_dt[gene == gene_name][1]
        if (!nrow(primary_row)) {
            return("No primary MR result available")
        }
        stage_text <- if (nrow(workflow_dt) && "workflow_stage" %in% names(workflow_dt)) {
            workflow_dt[gene == gene_name, workflow_stage][1]
        }
        else {
            NA_character_
        }
        stage_text <- ifelse(is.na(stage_text) || !nzchar(stage_text), "stage unavailable",
            stage_text)
        sprintf("%s | nsnp=%d | OR=%.3f | P=%s | %s", method_label(primary_row$method),
            as.integer(primary_row$nsnp_final), primary_row$or, format_p(primary_row$pval),
            stage_text)
    }
    build_scatter_plot <- function(gene_name, analysis_dat, method_dt, primary_dt,
        workflow_dt, scatter_palette) {
        dat_gene <- analysis_dat[gene == gene_name]
        res_gene <- method_dt[gene == gene_name]
        subtitle <- build_gene_subtitle(primary_dt, workflow_dt, gene_name)
        if (!nrow(dat_gene) || !nrow(res_gene)) {
            return(make_empty_plot(gene_name, "Scatter", subtitle, "No harmonized MR data"))
        }
        res_gene <- data.table::copy(res_gene[order(match(method, c("MR Egger",
            "Weighted median", "Inverse variance weighted (fixed effects)", "Inverse variance weighted (multiplicative random effects)",
            "Simple mode", "Weighted mode", "Wald ratio")))])
        res_gene[, `:=`(plot_method, method_label(method))]
        x_limits <- range(c(dat_gene$beta.exposure - dat_gene$se.exposure, dat_gene$beta.exposure +
            dat_gene$se.exposure), na.rm = TRUE)
        x_pad <- max(diff(x_limits) * 0.08, 0.02)
        x_vals <- seq(x_limits[1] - x_pad, x_limits[2] + x_pad, length.out = 200)
        line_dt <- data.table::rbindlist(lapply(seq_len(nrow(res_gene)), function(i) {
            data.table::data.table(plot_method = res_gene$plot_method[i], x = x_vals,
                y = res_gene$b[i] * x_vals)
        }))
        ggplot2::ggplot(dat_gene, ggplot2::aes(x = beta.exposure, y = beta.outcome)) +
            ggplot2::geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
            ggplot2::geom_vline(xintercept = 0, color = "grey85", linewidth = 0.4) +
            ggplot2::geom_segment(ggplot2::aes(x = beta.exposure - se.exposure,
                xend = beta.exposure + se.exposure, y = beta.outcome, yend = beta.outcome),
                color = "grey72", linewidth = 0.35) + ggplot2::geom_segment(ggplot2::aes(x = beta.exposure,
            xend = beta.exposure, y = beta.outcome - se.outcome, yend = beta.outcome +
                se.outcome), color = "grey72", linewidth = 0.35) + ggplot2::geom_line(data = line_dt,
            ggplot2::aes(x = x, y = y, color = plot_method), linewidth = 0.8,
            alpha = 0.9, inherit.aes = FALSE) + ggplot2::geom_point(shape = 21,
            size = 2.5, fill = "#1f3d5b", color = "white", stroke = 0.4) + ggplot2::scale_color_manual(values = scatter_palette,
            breaks = unique(line_dt$plot_method)) + ggplot2::labs(title = gene_name,
            subtitle = subtitle, x = "SNP effect on gene expression (beta)",
            y = "SNP effect on outcome risk (beta)", color = "MR method") + ggplot2::theme_bw(base_size = 10) +
            ggplot2::theme(plot.title = ggplot2::element_text(face = "bold",
                hjust = 0.5), plot.subtitle = ggplot2::element_text(hjust = 0.5),
                legend.position = "bottom", legend.box = "vertical", panel.grid.minor = ggplot2::element_blank())
    }
    build_forest_plot <- function(gene_name, single_dt, primary_dt, workflow_dt) {
        dat_gene <- single_dt[gene == gene_name]
        primary_row <- primary_dt[gene == gene_name][1]
        subtitle <- build_gene_subtitle(primary_dt, workflow_dt, gene_name)
        if (!nrow(dat_gene) || !nrow(primary_row)) {
            return(make_empty_plot(gene_name, "Forest", subtitle, "No single-SNP MR results"))
        }
        plot_dt <- data.table::copy(dat_gene[!is.na(b) & !is.na(se)])
        plot_dt[, `:=`(estimate = exp(b), lci = exp(b - 1.96 * se), uci = exp(b +
            1.96 * se), label = SNP, is_summary = FALSE)]
        plot_dt <- plot_dt[, .(label, estimate, lci, uci, is_summary)]
        summary_row <- data.table::data.table(label = sprintf("Overall (%s)",
            method_label(primary_row$method)), estimate = primary_row$or, lci = primary_row$or_lci95,
            uci = primary_row$or_uci95, is_summary = TRUE)
        plot_dt <- rbind(plot_dt, summary_row, fill = TRUE)
        plot_dt[, `:=`(label, factor(label, levels = rev(label)))]
        ggplot2::ggplot(plot_dt, ggplot2::aes(x = estimate, y = label)) + ggplot2::geom_vline(xintercept = 1,
            color = "grey60", linetype = "dashed", linewidth = 0.5) + ggplot2::geom_segment(ggplot2::aes(x = lci,
            xend = uci, y = label, yend = label, color = is_summary), linewidth = 0.75) +
            ggplot2::geom_point(ggplot2::aes(color = is_summary, shape = is_summary),
                size = 2.3) + ggplot2::scale_color_manual(values = c(`FALSE` = "#4d4d4d",
            `TRUE` = "#b22222"), guide = "none") + ggplot2::scale_shape_manual(values = c(`FALSE` = 16,
            `TRUE` = 18), guide = "none") + ggplot2::labs(title = gene_name,
            subtitle = subtitle, x = "Odds ratio per SNP / overall MR estimate",
            y = NULL) + ggplot2::theme_bw(base_size = 10) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold",
            hjust = 0.5), plot.subtitle = ggplot2::element_text(hjust = 0.5),
            panel.grid.minor = ggplot2::element_blank())
    }
    build_funnel_plot <- function(gene_name, single_dt, primary_dt, workflow_dt) {
        dat_gene <- single_dt[gene == gene_name]
        primary_row <- primary_dt[gene == gene_name][1]
        subtitle <- build_gene_subtitle(primary_dt, workflow_dt, gene_name)
        if (nrow(dat_gene) < 2 || !nrow(primary_row)) {
            return(make_empty_plot(gene_name, "Funnel", subtitle, "Need at least 2 SNPs"))
        }
        dat_gene <- data.table::copy(dat_gene[!is.na(b) & !is.na(se)])
        dat_gene[, `:=`(precision, 1/se)]
        ggplot2::ggplot(dat_gene, ggplot2::aes(x = b, y = precision)) + ggplot2::geom_vline(xintercept = primary_row$b,
            color = "#b22222", linetype = "dashed", linewidth = 0.6) + ggplot2::geom_point(size = 2.4,
            color = "#1f78b4", alpha = 0.9) + ggplot2::labs(title = gene_name,
            subtitle = subtitle, x = "Single-SNP causal estimate (beta)", y = "Precision (1 / SE)") +
            ggplot2::theme_bw(base_size = 10) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold",
            hjust = 0.5), plot.subtitle = ggplot2::element_text(hjust = 0.5),
            panel.grid.minor = ggplot2::element_blank())
    }
    build_loo_plot <- function(gene_name, loo_dt, primary_dt, workflow_dt) {
        dat_gene <- loo_dt[gene == gene_name]
        primary_row <- primary_dt[gene == gene_name][1]
        subtitle <- build_gene_subtitle(primary_dt, workflow_dt, gene_name)
        if (!nrow(dat_gene) || !nrow(primary_row)) {
            return(make_empty_plot(gene_name, "Leave-one-out", subtitle, "No leave-one-out results"))
        }
        plot_dt <- data.table::copy(dat_gene[!is.na(b) & !is.na(se)])
        plot_dt[, `:=`(lci = b - 1.96 * se, uci = b + 1.96 * se, label = sprintf("Leave out %s",
            SNP))]
        plot_dt[, `:=`(label, factor(label, levels = rev(label)))]
        ggplot2::ggplot(plot_dt, ggplot2::aes(x = b, y = label)) + ggplot2::geom_vline(xintercept = primary_row$b,
            color = "#b22222", linetype = "dashed", linewidth = 0.6) + ggplot2::geom_segment(ggplot2::aes(x = lci,
            xend = uci, y = label, yend = label), color = "#365c8d", linewidth = 0.75) +
            ggplot2::geom_point(color = "#365c8d", size = 2.2) + ggplot2::labs(title = gene_name,
            subtitle = subtitle, x = "Leave-one-out MR estimate (beta)", y = NULL) +
            ggplot2::theme_bw(base_size = 10) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold",
            hjust = 0.5), plot.subtitle = ggplot2::element_text(hjust = 0.5),
            panel.grid.minor = ggplot2::element_blank())
    }
    project_root = getwd()
    input_dir <- file.path(project_root, "input")
    outcome_dir <- file.path(input_dir, "outcome")
    resources_dir <- file.path(project_root, "resources")
    output_dir <- file.path(project_root, "output")
    plots_dir <- file.path(output_dir, "plots")
    individual_plot_dir <- file.path(plots_dir, "individual")
    combined_plot_dir <- file.path(plots_dir, "combined")
    tmp_dir <- file.path(output_dir, "tmp")
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(individual_plot_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(combined_plot_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
    deg_gene_path <- file.path(input_dir, "deg_gene.txt")
    gene_metadata_path <- file.path(input_dir, "gene_metadata.tsv")
    outcome_label_path <- file.path(input_dir, "outcome_label.txt")
    outcome_vcf <- find_single_outcome_vcf(outcome_dir)
    outcome_id <- sub("\\.vcf\\.gz$", "", basename(outcome_vcf))
    outcome_label <- if (file.exists(outcome_label_path)) {
        lab <- trimws(readLines(outcome_label_path, warn = FALSE, encoding = "UTF-8"))
        lab <- lab[nzchar(lab)]
        if (length(lab))
            lab[1]
        else outcome_id
    }
    else {
        outcome_id
    }
    eqtl_path <- file.path(resources_dir, "eQTLGen", "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz")
    af_path <- file.path(resources_dir, "eQTLGen", "2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz")
    plink_bin <- file.path(resources_dir, "plink", "plink.exe")
    ld_ref_prefix <- file.path(resources_dir, "ldref", "EUR", "1000G.EUR.QC")
    gwas_catalog_assoc_path <- file.path(resources_dir, "GWASCatalog", "releases",
        "latest", "gwas-catalog-associations_ontology-annotated.tsv")
    required_paths <- c(deg_gene_path, outcome_vcf, paste0(outcome_vcf, ".tbi"),
        eqtl_path, af_path, plink_bin, gwas_catalog_assoc_path)
    missing_paths <- required_paths[!file.exists(required_paths)]
    if (length(missing_paths)) {
        stop(sprintf("Missing required files: %s", paste(normalizePath(missing_paths,
            winslash = "/", mustWork = FALSE), collapse = " ; ")))
    }
    if (!all(file.exists(paste0(ld_ref_prefix, c(".bed", ".bim", ".fam"))))) {
        stop(sprintf("LD reference panel prefix is incomplete: %s", normalizePath(ld_ref_prefix,
            winslash = "/", mustWork = FALSE)))
    }
    message("Step 1/4: Prepare eQTL subsets from deg_gene.txt")
    target_genes <- read_target_genes(deg_gene_path)
    gene_metadata <- read_optional_gene_metadata(gene_metadata_path)
    target_genes <- merge_gene_metadata(target_genes, gene_metadata)
    target_genes <- ensure_column(target_genes, "source", "deg_gene_txt")
    target_genes <- ensure_column(target_genes, "selection_stage", "start_deg_txt")
    target_genes <- ensure_column(target_genes, "logFC", NA_real_)
    target_genes <- ensure_column(target_genes, "adj.P.Val", NA_real_)
    target_genes <- ensure_column(target_genes, "expression_direction", NA_character_)
    target_genes <- unique(target_genes[!is.na(gene) & nzchar(gene)], by = "gene")
    fwrite(target_genes, file.path(output_dir, "standardized_target_genes.tsv"),
        sep = "\t")
    eqtl_all <- fread(eqtl_path)
    preferred_gene_cols <- grep("genesymbol|hgnc|symbol", names(eqtl_all), ignore.case = TRUE,
        value = TRUE)
    fallback_gene_cols <- grep("^gene$|gene", names(eqtl_all), ignore.case = TRUE,
        value = TRUE)
    eqtl_gene_col <- if (length(preferred_gene_cols))
        preferred_gene_cols[1]
    else fallback_gene_cols[1]
    if (is.na(eqtl_gene_col)) {
        stop("Could not identify the gene-symbol column in the eQTLGen file.")
    }
    eqtl_subset <- copy(eqtl_all[get(eqtl_gene_col) %in% target_genes$gene])
    eqtl_subset[, `:=`(gene, get(eqtl_gene_col))]
    fwrite(eqtl_subset, file.path(output_dir, "eqtl_target_gene_subset.tsv"),
        sep = "\t")
    eqtl_counts <- eqtl_subset[, .(n_eqtl_rows = .N, n_genomewide_sig = sum(Pvalue <
        5e-08, na.rm = TRUE), best_eqtl_p = suppressWarnings(min(Pvalue, na.rm = TRUE))),
        by = gene]
    eqtl_counts[!is.finite(best_eqtl_p), `:=`(best_eqtl_p, NA_real_)]
    setorder(eqtl_counts, -n_genomewide_sig, best_eqtl_p, gene)
    fwrite(eqtl_counts, file.path(output_dir, "eqtl_target_gene_counts.tsv"),
        sep = "\t")
    if ("SNPName" %in% names(eqtl_subset)) {
        snp_col <- "SNPName"
    }
    else if ("SNP" %in% names(eqtl_subset)) {
        snp_col <- "SNP"
    }
    else {
        snp_col <- names(eqtl_subset)[1]
    }
    target_snps <- sort(unique(eqtl_subset[[snp_col]]))
    fwrite(data.table(snp = target_snps), file.path(output_dir, "target_snps.tsv"),
        sep = "\t")
    af_all <- fread(af_path)
    af_snp_col <- grep("^snp$|snp", names(af_all), ignore.case = TRUE, value = TRUE)[1]
    if (is.na(af_snp_col)) {
        stop("Could not identify the SNP column in the allele-frequency file.")
    }
    af_subset <- af_all[get(af_snp_col) %in% target_snps]
    fwrite(af_subset, file.path(output_dir, "target_snps_allele_frequency.tsv"),
        sep = "\t")
    trace_dt <- unique(target_genes[, .(gene, start_source = source, selection_stage = selection_stage,
        logFC = logFC, adj.P.Val = adj.P.Val, expression_direction = expression_direction)],
        by = "gene")
    trace_dt[, `:=`(in_start_set, TRUE)]
    trace_dt <- merge(trace_dt, eqtl_counts, by = "gene", all.x = TRUE)
    trace_dt[, `:=`(has_genomewide_eqtl, !is.na(n_genomewide_sig) & n_genomewide_sig >
        0)]
    trace_dt[is.na(has_genomewide_eqtl), `:=`(has_genomewide_eqtl, FALSE)]
    fwrite(trace_dt, file.path(output_dir, "gene_start_trace.tsv"), sep = "\t")
    message("Step 2/4: Prepare instruments and filter SNPs locally")
    required_eqtl_cols <- c("gene", "SNP", "SNPChr", "SNPPos", "AssessedAllele",
        "OtherAllele", "Zscore", "NrSamples", "Pvalue")
    missing_eqtl_cols <- setdiff(required_eqtl_cols, names(eqtl_subset))
    if (length(missing_eqtl_cols)) {
        stop(sprintf("Missing expected eQTLGen columns: %s", paste(missing_eqtl_cols,
            collapse = ", ")))
    }
    eqtl <- unique(eqtl_subset[, .(gene = as.character(gene), SNP = as.character(SNP),
        SNPChr = suppressWarnings(as.integer(SNPChr)), SNPPos = suppressWarnings(as.integer(SNPPos)),
        AssessedAllele = toupper(as.character(AssessedAllele)), OtherAllele = toupper(as.character(OtherAllele)),
        Zscore = suppressWarnings(as.numeric(Zscore)), NrSamples = suppressWarnings(as.numeric(NrSamples)),
        Pvalue = suppressWarnings(as.numeric(Pvalue)))], by = c("gene", "SNP"))
    eqtl <- eqtl[gene %in% target_genes$gene]
    trace_by_gene <- list()
    trace_overall <- list()
    trace_by_gene$all_eqtl_rows <- by_gene_count(eqtl)
    trace_overall[[length(trace_overall) + 1L]] <- overall_count(eqtl, "all_eqtl_rows")
    sig_eqtl <- eqtl[!is.na(Pvalue) & Pvalue < 5e-08]
    trace_by_gene$genomewide_sig_snps <- by_gene_count(sig_eqtl)
    trace_overall[[length(trace_overall) + 1L]] <- overall_count(sig_eqtl, "genomewide_sig_snps")
    clumped_list <- list()
    clump_audit <- list()
    for (gene_name in unique(sig_eqtl$gene)) {
        gene_eqtl <- sig_eqtl[gene == gene_name]
        dat <- unique(gene_eqtl[, .(SNP, Pvalue, SNPChr, SNPPos)])
        if (!nrow(dat)) {
            next
        }
        in_file <- file.path(tmp_dir, paste0(gene_name, "_clump_input.tsv"))
        out_prefix <- file.path(tmp_dir, paste0(gene_name, "_clump"))
        fwrite(dat[, .(SNP, P = Pvalue)], in_file, sep = "\t")
        args <- c("--bfile", ld_ref_prefix, "--clump", in_file, "--clump-snp-field",
            "SNP", "--clump-field", "P", "--clump-p1", "5e-8", "--clump-r2",
            "0.001", "--clump-kb", "10000", "--out", out_prefix)
        status <- system2(plink_bin, args = args, stdout = TRUE, stderr = TRUE)
        exit_code <- attr(status, "status")
        if (is.null(exit_code)) {
            exit_code <- 0L
        }
        writeLines(status, paste0(out_prefix, ".stdout.txt"))
        if (exit_code != 0L) {
            stop(sprintf("PLINK clumping failed for %s. See %s", gene_name, paste0(out_prefix,
                ".stdout.txt")))
        }
        clumped_path <- paste0(out_prefix, ".clumped")
        if (!file.exists(clumped_path)) {
            clump_audit[[gene_name]] <- data.table(gene = gene_name, total_input = nrow(dat),
                retained = 0L, note = "no_clumped_file")
            next
        }
        lead_dt <- parse_clumped_file(clumped_path)
        if (!nrow(lead_dt) || !"SNP" %in% names(lead_dt)) {
            clump_audit[[gene_name]] <- data.table(gene = gene_name, total_input = nrow(dat),
                retained = 0L, note = "no_lead_snps")
            next
        }
        keep_dt <- merge(data.table(SNP = trimws(as.character(lead_dt$SNP))),
            dat, by = "SNP", all.x = TRUE)
        keep_dt[, `:=`(gene, gene_name)]
        clumped_list[[gene_name]] <- keep_dt[]
        clump_audit[[gene_name]] <- data.table(gene = gene_name, total_input = nrow(dat),
            retained = nrow(keep_dt), note = "ok")
    }
    clumped_dt <- rbindlist(clumped_list, fill = TRUE)
    clump_audit_dt <- rbindlist(clump_audit, fill = TRUE)
    fwrite(clump_audit_dt, file.path(output_dir, "local_plink_clump_audit.tsv"),
        sep = "\t")
    if (!nrow(clumped_dt)) {
        stop("No SNPs remained after LD clumping.")
    }
    trace_by_gene$ld_clumped_snps <- by_gene_count(clumped_dt[, .(gene, SNP)])
    trace_overall[[length(trace_overall) + 1L]] <- overall_count(clumped_dt[,
        .(gene, SNP)], "ld_clumped_snps")
    af <- af_subset
    clumped_exp <- merge(clumped_dt, sig_eqtl[, .(gene, SNP, AssessedAllele,
        OtherAllele, Zscore, NrSamples)], by = c("gene", "SNP"), all.x = TRUE)
    clumped_exp <- merge(clumped_exp, af[, .(SNP = as.character(SNP), AlleleA = toupper(as.character(AlleleA)),
        AlleleB = toupper(as.character(AlleleB)), eaf_b = suppressWarnings(as.numeric(AlleleB_all)))],
        by = "SNP", all.x = TRUE)
    clumped_exp[, `:=`(eaf.exposure, calc_eaf(AssessedAllele, OtherAllele, AlleleA,
        AlleleB, eaf_b))]
    clumped_exp[, `:=`(beta.exposure, z_to_beta(Zscore, eaf.exposure, NrSamples))]
    clumped_exp[, `:=`(se.exposure, z_to_se(Zscore, eaf.exposure, NrSamples))]
    clumped_exp[, `:=`(F_stat, (beta.exposure/se.exposure)^2)]
    clumped_exp[, `:=`(id.exposure, NA_character_)]
    clumped_exp[, `:=`(instrument_source, "local_eqtlgen_clumped")]
    clumped_instruments <- unique(clumped_exp[, .(gene, id.exposure, SNP, chr.exposure = SNPChr,
        pos.exposure = SNPPos, beta.exposure, se.exposure, pval.exposure = Pvalue,
        samplesize.exposure = NrSamples, effect_allele.exposure = AssessedAllele,
        other_allele.exposure = OtherAllele, eaf.exposure, F_stat, instrument_source)],
        by = c("gene", "SNP"))
    fwrite(clumped_instruments, file.path(output_dir, "eqtl_clumped_instruments.tsv"),
        sep = "\t")
    strong_instruments <- clumped_instruments[!is.na(F_stat) & F_stat > 10]
    trace_by_gene$strong_f_snps <- by_gene_count(strong_instruments)
    trace_overall[[length(trace_overall) + 1L]] <- overall_count(strong_instruments,
        "strong_f_snps")
    keyword_pattern <- paste(c("educational attainment", "education", "intelligence",
        "cognitive performance", "cognitive ability", "brain volume", "hippocampal volume",
        "intracranial volume", "cortical thickness", "cognitive reserve", "brain reserve"),
        collapse = "|")
    catalog_lookup <- load_local_gwas_catalog_matches(gwas_catalog_assoc_path,
        unique(strong_instruments$SNP), keyword_pattern)
    gc_dt <- catalog_lookup$matches
    cache_audit_dt <- catalog_lookup$audit
    confounder_hits <- if (nrow(gc_dt))
        unique(gc_dt[confounder_filter_status == "remove", query_snp])
    else character()
    cache_miss_dt <- if (nrow(cache_audit_dt))
        cache_audit_dt[match_status == "no_local_match"]
    else data.table()
    fwrite(gc_dt, file.path(output_dir, "gwas_catalog_snp_associations.tsv"),
        sep = "\t")
    fwrite(cache_audit_dt, file.path(output_dir, "gwas_catalog_audit.tsv"), sep = "\t")
    fwrite(cache_miss_dt, file.path(output_dir, "gwas_catalog_no_match.tsv"),
        sep = "\t")
    fwrite(unique(cache_audit_dt[tolower(SNP) %in% confounder_hits, .(SNP)]),
        file.path(output_dir, "gwas_catalog_confounder_hit_snps.tsv"), sep = "\t")
    after_confounder <- strong_instruments[!tolower(SNP) %in% confounder_hits]
    fwrite(after_confounder, file.path(output_dir, "exposure_instruments_after_confounder_filter.tsv"),
        sep = "\t")
    trace_by_gene$after_confounder_filter_snps <- by_gene_count(after_confounder)
    trace_overall[[length(trace_overall) + 1L]] <- overall_count(after_confounder,
        "after_confounder_filter_snps")
    outcome_assoc <- read_outcome_from_vcf(after_confounder, outcome_vcf, outcome_id,
        outcome_label)
    fwrite(outcome_assoc, file.path(output_dir, "outcome_snp_associations.tsv"),
        sep = "\t")
    instrument_with_outcome <- merge(after_confounder, outcome_assoc[, .(SNP = rsid,
        beta.outcome = beta, se.outcome = se, pval.outcome = p, effect_allele.outcome = ea,
        other_allele.outcome = nea, eaf.outcome = eaf)], by = "SNP", all.x = TRUE)
    fwrite(instrument_with_outcome, file.path(output_dir, "exposure_instruments_with_outcome_lookup.tsv"),
        sep = "\t")
    with_outcome <- instrument_with_outcome[!is.na(beta.outcome)]
    trace_by_gene$with_outcome_snps <- by_gene_count(with_outcome)
    trace_overall[[length(trace_overall) + 1L]] <- overall_count(with_outcome,
        "with_outcome_snps")
    final_iv <- with_outcome[is.na(pval.outcome) | pval.outcome >= 5e-08]
    fwrite(final_iv, file.path(output_dir, "exposure_instruments_for_mr.tsv"),
        sep = "\t")
    trace_by_gene$after_outcome_sig_filter_snps <- by_gene_count(final_iv)
    trace_overall[[length(trace_overall) + 1L]] <- overall_count(final_iv, "after_outcome_sig_filter_snps")
    exposure_gene_counts <- final_iv[, .(n_snps = as.integer(.N), mean_F = mean(F_stat,
        na.rm = TRUE), median_F = median(F_stat, na.rm = TRUE), instrument_source = instrument_source[1]),
        by = gene]
    exposure_gene_counts[, `:=`(eligible_for_multi_snp_mr, n_snps >= 3)]
    exposure_gene_counts[, `:=`(eligible_for_any_mr, n_snps >= 1)]
    fwrite(exposure_gene_counts, file.path(output_dir, "exposure_gene_counts.tsv"),
        sep = "\t")
    gene_trace <- unique(target_genes[, .(gene)])
    trace_order <- c("all_eqtl_rows", "genomewide_sig_snps", "ld_clumped_snps",
        "strong_f_snps", "after_confounder_filter_snps", "with_outcome_snps",
        "after_outcome_sig_filter_snps")
    for (nm in trace_order) {
        gene_trace <- merge_trace_col(gene_trace, trace_by_gene[[nm]], nm)
    }
    gene_trace[, `:=`(has_any_final_iv, after_outcome_sig_filter_snps > 0)]
    gene_trace[, `:=`(eligible_for_multi_snp_mr, after_outcome_sig_filter_snps >=
        3)]
    gene_trace[, `:=`(local_selection_stage, fifelse(eligible_for_multi_snp_mr,
        "eligible_for_multi_snp_mr", fifelse(has_any_final_iv, "eligible_for_any_mr",
            "dropped_before_mr")))]
    fwrite(gene_trace, file.path(output_dir, "gene_filter_trace.tsv"), sep = "\t")
    overall_trace_dt <- rbindlist(trace_overall, fill = TRUE)
    overall_trace_dt[, `:=`(step_order, seq_len(.N))]
    setcolorder(overall_trace_dt, c("step_order", "step", "n_gene_snp", "n_unique_snps",
        "n_genes"))
    fwrite(overall_trace_dt, file.path(output_dir, "snp_filter_trace.tsv"), sep = "\t")
    message("Step 3/4: Run MR analysis and sensitivity checks")
    exposure_dat <- build_exposure_dat(final_iv)
    outcome_lookup <- build_outcome_lookup(outcome_assoc, outcome_id = paste0("local-",
        outcome_id), outcome_label = outcome_label)
    harm_all <- list()
    method_results_all <- list()
    primary_results_all <- list()
    heterogeneity_all <- list()
    pleiotropy_all <- list()
    presso_all <- list()
    loo_all <- list()
    single_all <- list()
    instrument_summary_all <- list()
    for (gene_name in unique(exposure_dat$gene)) {
        exp_gene <- exposure_dat[gene == gene_name]
        out_gene <- merge(unique(exp_gene[, .(SNP)]), outcome_lookup, by = "SNP",
            all = FALSE)
        if (!nrow(out_gene)) {
            instrument_summary_all[[gene_name]] <- data.table(gene = gene_name,
                instrument_source = exp_gene$instrument_source[1], total_input = nrow(exp_gene),
                with_outcome = 0L, outcome_sig_removed = 0L, palindromic_removed = 0L,
                allele_mismatch_removed = 0L, weak_removed = sum(is.na(exp_gene$F_stat) |
                  exp_gene$F_stat <= 10, na.rm = TRUE), kept_for_mr = 0L, eligible_for_any_mr_after_harmonization = FALSE,
                eligible_for_multi_snp_mr_after_harmonization = FALSE)
            next
        }
        harm <- tryCatch(as.data.table(harmonise_data(as.data.frame(exp_gene),
            as.data.frame(out_gene), action = 3)), error = function(e) data.table())
        if (!nrow(harm)) {
            instrument_summary_all[[gene_name]] <- data.table(gene = gene_name,
                instrument_source = exp_gene$instrument_source[1], total_input = nrow(exp_gene),
                with_outcome = nrow(out_gene), outcome_sig_removed = 0L, palindromic_removed = 0L,
                allele_mismatch_removed = 0L, weak_removed = sum(is.na(exp_gene$F_stat) |
                  exp_gene$F_stat <= 10, na.rm = TRUE), kept_for_mr = 0L, eligible_for_any_mr_after_harmonization = FALSE,
                eligible_for_multi_snp_mr_after_harmonization = FALSE)
            next
        }
        harm[, `:=`(gene, gene_name)]
        harm[, `:=`(outcome_sig_removed, !is.na(pval.outcome) & pval.outcome <
            5e-08)]
        harm[, `:=`(keep, remove == FALSE & palindromic == FALSE & !outcome_sig_removed &
            !is.na(F_stat) & F_stat > 10)]
        harm_all[[gene_name]] <- harm
        kept <- harm[keep == TRUE]
        instrument_summary_all[[gene_name]] <- data.table(gene = gene_name, instrument_source = exp_gene$instrument_source[1],
            total_input = nrow(exp_gene), with_outcome = sum(!is.na(harm$beta.outcome)),
            outcome_sig_removed = sum(harm$outcome_sig_removed, na.rm = TRUE),
            palindromic_removed = sum(harm$palindromic, na.rm = TRUE), allele_mismatch_removed = sum(harm$remove &
                !harm$palindromic, na.rm = TRUE), weak_removed = sum(is.na(harm$F_stat) |
                harm$F_stat <= 10, na.rm = TRUE), kept_for_mr = nrow(kept), eligible_for_any_mr_after_harmonization = nrow(kept) >=
                1, eligible_for_multi_snp_mr_after_harmonization = nrow(kept) >=
                3)
        if (!nrow(kept)) {
            next
        }
        ivw_choice <- choose_ivw_method(kept)
        nsnp_final <- nrow(kept)
        method_dt_gene <- run_methods_for_gene(kept, ivw_choice$method)
        if (nrow(method_dt_gene)) {
            method_dt_gene <- as.data.table(generate_odds_ratios(as.data.frame(method_dt_gene)))
            method_dt_gene[, `:=`(gene, gene_name)]
            method_dt_gene[, `:=`(nsnp_final, nsnp_final)]
            method_dt_gene[, `:=`(selected_primary_ivw_method, ivw_choice$method)]
            method_dt_gene[, `:=`(ivw_heterogeneity_p, ivw_choice$heterogeneity_p)]
            method_results_all[[gene_name]] <- method_dt_gene
            primary_dt_gene <- pick_primary_result(method_dt_gene, nsnp_final)
            if (nrow(primary_dt_gene)) {
                primary_dt_gene[, `:=`(gene, gene_name)]
                primary_dt_gene[, `:=`(nsnp_final, nsnp_final)]
                primary_dt_gene[, `:=`(selected_primary_ivw_method, ivw_choice$method)]
                primary_dt_gene[, `:=`(ivw_heterogeneity_p, ivw_choice$heterogeneity_p)]
                primary_results_all[[gene_name]] <- primary_dt_gene
            }
        }
        if (nrow(ivw_choice$heterogeneity)) {
            het_dt <- copy(ivw_choice$heterogeneity)
            het_dt[, `:=`(gene, gene_name)]
            heterogeneity_all[[gene_name]] <- het_dt
        }
        pleio_dt <- if (nsnp_final >= 3) {
            tryCatch(as.data.table(mr_pleiotropy_test(kept)), error = function(e) data.table())
        }
        else {
            data.table()
        }
        if (nrow(pleio_dt)) {
            pleio_dt[, `:=`(gene, gene_name)]
            pleiotropy_all[[gene_name]] <- pleio_dt
        }
        else {
            pleiotropy_all[[gene_name]] <- data.table(gene = gene_name, egger_intercept = NA_real_,
                se = NA_real_, pval = NA_real_, pleiotropy_status = if (nsnp_final >=
                  3)
                  "no_result"
                else "skipped_lt3_snps")
        }
        if (nsnp_final >= 4) {
            presso_obj <- tryCatch(mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                SdOutcome = "se.outcome", SdExposure = "se.exposure", data = as.data.frame(kept),
                OUTLIERtest = TRUE, DISTORTIONtest = TRUE, SignifThreshold = 0.05,
                NbDistribution = 1000, seed = 123), error = function(e) e)
            if (inherits(presso_obj, "error")) {
                presso_all[[gene_name]] <- data.table(gene = gene_name, presso_status = conditionMessage(presso_obj),
                  presso_main_p = NA_real_, presso_global_p = NA_real_)
            }
            else {
                main_p <- tryCatch(presso_obj$`Main MR results`$`P-value`[1],
                  error = function(e) NA_real_)
                global_p <- tryCatch(presso_obj$`MR-PRESSO results`$`Global Test`$Pvalue,
                  error = function(e) NA_real_)
                presso_all[[gene_name]] <- data.table(gene = gene_name, presso_status = "ok",
                  presso_main_p = main_p, presso_global_p = global_p)
            }
        }
        else {
            presso_all[[gene_name]] <- data.table(gene = gene_name, presso_status = "skipped_lt4_snps",
                presso_main_p = NA_real_, presso_global_p = NA_real_)
        }
        if (nsnp_final >= 2) {
            loo_dt_gene <- tryCatch(as.data.table(mr_leaveoneout(kept)), error = function(e) data.table())
            if (nrow(loo_dt_gene)) {
                loo_dt_gene[, `:=`(gene, gene_name)]
                loo_all[[gene_name]] <- loo_dt_gene
            }
        }
        single_dt_gene <- tryCatch(as.data.table(mr_singlesnp(kept)), error = function(e) data.table())
        if (nrow(single_dt_gene)) {
            single_dt_gene[, `:=`(gene, gene_name)]
            single_all[[gene_name]] <- single_dt_gene
        }
    }
    harm_dt <- safe_rbind(harm_all)
    method_dt <- safe_rbind(method_results_all)
    primary_dt <- safe_rbind(primary_results_all)
    heterogeneity_dt <- safe_rbind(heterogeneity_all)
    pleiotropy_dt <- safe_rbind(pleiotropy_all)
    presso_dt <- safe_rbind(presso_all)
    loo_dt <- safe_rbind(loo_all)
    single_dt <- safe_rbind(single_all)
    instrument_summary <- safe_rbind(instrument_summary_all)
    fwrite(harm_dt, file.path(output_dir, "mr_harmonized_instruments.tsv"), sep = "\t")
    fwrite(harm_dt[keep == TRUE], file.path(output_dir, "mr_analysis_ready.tsv"),
        sep = "\t")
    fwrite(instrument_summary, file.path(output_dir, "mr_instrument_summary.tsv"),
        sep = "\t")
    fwrite(method_dt, file.path(output_dir, "mr_results_all_methods.tsv"), sep = "\t")
    fwrite(primary_dt, file.path(output_dir, "mr_results_primary.tsv"), sep = "\t")
    fwrite(heterogeneity_dt, file.path(output_dir, "mr_heterogeneity.tsv"), sep = "\t")
    fwrite(pleiotropy_dt, file.path(output_dir, "mr_pleiotropy.tsv"), sep = "\t")
    fwrite(presso_dt, file.path(output_dir, "mr_presso_summary.tsv"), sep = "\t")
    fwrite(loo_dt, file.path(output_dir, "mr_leaveoneout.tsv"), sep = "\t")
    fwrite(single_dt, file.path(output_dir, "mr_singlesnp.tsv"), sep = "\t")
    primary_dt[, `:=`(BH_q, p.adjust(pval, method = "BH"))]
    fwrite(primary_dt, file.path(output_dir, "primary_MR_BH.csv"))
    workflow_dt = primary_dt[, .(gene, workflow_stage = ifelse(pval < 0.05, "Nominal association",
        "Other"))]
    plot_genes = primary_dt[!is.na(pval) & pval < 0.05, gene]
    plot_genes <- plot_genes[nzchar(plot_genes)]
    analysis_dat <- harm_dt[keep == TRUE]
    plot_genes <- intersect(plot_genes, unique(analysis_dat$gene))
    if (!length(plot_genes)) {
        stop("No requested genes are present in mr_analysis_ready.tsv.")
    }
    scatter_palette <- c(`MR-Egger` = "#d95f02", `Weighted median` = "#1b9e77",
        `IVW (FE)` = "#2c7fb8", `IVW (MRE)` = "#2c7fb8", `Simple mode` = "#7570b3",
        `Weighted mode` = "#e7298a", `Wald ratio` = "#636363")
    scatter_plots <- list()
    forest_plots <- list()
    funnel_plots <- list()
    loo_plots <- list()
    manifest <- list()
    for (gene_name in plot_genes) {
        p_scatter <- build_scatter_plot(gene_name, analysis_dat, method_dt, primary_dt,
            workflow_dt, scatter_palette)
        p_forest <- build_forest_plot(gene_name, single_dt, primary_dt, workflow_dt)
        p_funnel <- build_funnel_plot(gene_name, single_dt, primary_dt, workflow_dt)
        p_loo <- build_loo_plot(gene_name, loo_dt, primary_dt, workflow_dt)
        scatter_plots[[gene_name]] <- p_scatter
        forest_plots[[gene_name]] <- p_forest
        funnel_plots[[gene_name]] <- p_funnel
        loo_plots[[gene_name]] <- p_loo
        gene_panel <- (p_scatter | p_forest)/(p_funnel | p_loo) + plot_annotation(title = sprintf("%s MR panels",
            gene_name))
        png_path <- file.path(individual_plot_dir, sprintf("%s_mr_panels.png",
            gene_name))
        pdf_path <- file.path(individual_plot_dir, sprintf("%s_mr_panels.pdf",
            gene_name))
        save_plot_pair(gene_panel, png_path, pdf_path, width = 12, height = 10)
        manifest[[length(manifest) + 1L]] <- data.table(gene = gene_name, plot_type = "per_gene_panel",
            png_path = png_path, pdf_path = pdf_path)
    }
    scatter_combined <- wrap_plots(scatter_plots, ncol = 2) + plot_annotation(title = "MR scatter plots")
    forest_combined <- wrap_plots(forest_plots, ncol = 2) + plot_annotation(title = "MR forest plots")
    funnel_combined <- wrap_plots(funnel_plots, ncol = 2) + plot_annotation(title = "MR funnel plots")
    loo_combined <- wrap_plots(loo_plots, ncol = 2) + plot_annotation(title = "MR leave-one-out plots")
    save_plot_pair(scatter_combined, file.path(combined_plot_dir, "focus_genes_scatter.png"),
        file.path(combined_plot_dir, "focus_genes_scatter.pdf"), width = 12,
        height = 10)
    save_plot_pair(forest_combined, file.path(combined_plot_dir, "focus_genes_forest.png"),
        file.path(combined_plot_dir, "focus_genes_forest.pdf"), width = 12, height = 10)
    save_plot_pair(funnel_combined, file.path(combined_plot_dir, "focus_genes_funnel.png"),
        file.path(combined_plot_dir, "focus_genes_funnel.pdf"), width = 12, height = 10)
    save_plot_pair(loo_combined, file.path(combined_plot_dir, "focus_genes_leaveoneout.png"),
        file.path(combined_plot_dir, "focus_genes_leaveoneout.pdf"), width = 12,
        height = 10)
    manifest[[length(manifest) + 1L]] <- data.table(gene = "ALL", plot_type = c("scatter_combined",
        "forest_combined", "funnel_combined", "leaveoneout_combined"), png_path = c(file.path(combined_plot_dir,
        "focus_genes_scatter.png"), file.path(combined_plot_dir, "focus_genes_forest.png"),
        file.path(combined_plot_dir, "focus_genes_funnel.png"), file.path(combined_plot_dir,
            "focus_genes_leaveoneout.png")), pdf_path = c(file.path(combined_plot_dir,
        "focus_genes_scatter.pdf"), file.path(combined_plot_dir, "focus_genes_forest.pdf"),
        file.path(combined_plot_dir, "focus_genes_funnel.pdf"), file.path(combined_plot_dir,
            "focus_genes_leaveoneout.pdf")))
    manifest_dt <- rbindlist(manifest, fill = TRUE)
    fwrite(manifest_dt, file.path(output_dir, "plot_manifest.tsv"), sep = "\t")
}

selection <- function() {
    library(recipes)
    library(glmnet)
    library(tidyverse)
    library(Boruta)
    library(ggvenn)
    library(data.table)
    exp_matrix <- read.csv("DEG_Expression_Matrix.csv", row.names = 1, check.names = FALSE)
    pdata <- fread("GSE30122_metadata.tsv", data.table = FALSE)
    colnames(pdata)[1] <- "Sample_ID"
    target_genes <- c("TGFBI", "EVI2A", "HLA-DRA", "HCLS1", "LTB", "IL7R", "GZMA",
        "HLA-DQA1", "CKLF", "HLA-DPB1")
    exp_target <- exp_matrix[target_genes[target_genes %in% rownames(exp_matrix)],
        ]
    X_data <- as.data.frame(t(exp_target))
    X_data$Sample_ID <- rownames(X_data)
    rawdata <- inner_join(pdata[, c("Sample_ID", "group")], X_data, by = "Sample_ID")
    rawdata <- rawdata %>% dplyr::select(-Sample_ID)
    rawdata$Target <- ifelse(grepl("Diabetic kidney disease|DKD", rawdata$group),
        "DKD", "Control")
    rawdata$Target <- factor(rawdata$Target, levels = c("Control", "DKD"))
    rawdata <- rawdata %>% dplyr::select(-group)
    alldata <- rawdata
    datarecipe <- recipe(Target ~ ., alldata) %>% step_filter_missing(all_predictors(),
        threshold = 0) %>% step_zv(all_predictors()) %>% prep()
    all_x <- bake(datarecipe, new_data = alldata) %>% select(-Target)
    allY_factor <- alldata$Target
    allY_numeric <- ifelse(alldata$Target == "DKD", 1, 0)
    set.seed(2000)
    cvlasso_cls2 <- cv.glmnet(x = as.matrix(all_x), y = allY_numeric, family = "binomial",
        alpha = 1, nfolds = 10, type.measure = "auc")
    pdf("LASSO.pdf")
    plot(cvlasso_cls2, main = "LASSO CV Error")
    lasso_cls2 <- glmnet(x = as.matrix(all_x), y = allY_numeric, family = "binomial",
        alpha = 1)
    plot(lasso_cls2, xvar = "lambda", main = "LASSO Coefficients")
    dev.off()
    lasso1se <- predict(cvlasso_cls2, type = "coef", s = "lambda.1se") %>% as.matrix() %>%
        as.data.frame() %>% setNames("coef") %>% rownames_to_column("x") %>%
        filter(x != "(Intercept)", coef != 0) %>% pull(x)
    lassomin <- predict(cvlasso_cls2, type = "coef", s = "lambda.min") %>% as.matrix() %>%
        as.data.frame() %>% setNames("coef") %>% rownames_to_column("x") %>%
        filter(x != "(Intercept)", coef != 0) %>% pull(x)
    set.seed(2025)
    result_boruta <- Boruta(x = all_x, y = allY_factor, doTrace = 1, maxRuns = 200)
    pdf("Boruta.pdf")
    par(las = 3, mar = c(8, 4, 4, 2))
    plot(result_boruta, xlab = "", main = "Boruta Importance")
    legend("topleft", legend = c("Confirmed", "Tentative", "Rejected"), pch = 22,
        pt.bg = c("green", "yellow", "red"))
    dev.off()
    boruta_var <- getSelectedAttributes(result_boruta, withTentative = FALSE)
    core_var1 <- intersect(lasso1se, boruta_var)
    core_var2 <- intersect(lassomin, boruta_var)
    writeLines(core_var2, "selected_genes.txt")
    geneList <- list(LASSO = lassomin, Boruta = boruta_var)
    p <- ggvenn(geneList, c("LASSO", "Boruta"), fill_color = c("#0073C2FF", "#EFC000FF"),
        stroke_size = 0.8, stroke_color = "white", set_name_size = 5.5, text_size = 6,
        fill_alpha = 0.7) + ggtitle("Intersection of Machine Learning Target Genes") +
        theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold",
            family = "sans"))
    print(p)
    ggsave("ML_Intersection_Venn.pdf", plot = p, width = 6, height = 5)
    stopifnot(setequal(core_var2, c("TGFBI", "EVI2A", "HLA-DRA", "CKLF", "HLA-DPB1")))
    panel = alldata[, core_var2, drop = FALSE]
    panel$GroupType = allY_numeric
    write.csv(panel, "training_panel.csv", row.names = FALSE)
    names(panel) = make.names(names(panel))
    model = rms::lrm(GroupType ~ ., data = panel, x = TRUE, y = TRUE)
    saveRDS(model, "five_gene_model.rds")
}

validation <- function() {
    options(stringsAsFactors = FALSE)
    suppressPackageStartupMessages({
        library(data.table)
        library(GEOquery)
        library(Biobase)
        library(pROC)
        library(rms)
        library(glmnet)
        library(Boruta)
    })
    model_dir = source_dir = getwd()
    output_dir = out = "validation"
    dir.create(out, showWarnings = FALSE)
    genes <- five <- c("TGFBI", "EVI2A", "HLA-DRA", "CKLF", "HLA-DPB1")
    ten <- c("TGFBI", "EVI2A", "HLA-DRA", "HCLS1", "LTB", "IL7R", "GZMA", "HLA-DQA1",
        "CKLF", "HLA-DPB1")
    save_table <- function(x, name, sub = NULL) fwrite(x, file.path(out, name),
        bom = TRUE, na = "NA")
    aucf <- function(y, p) as.numeric(auc(roc(y, p, levels = c(0, 1), direction = "<",
        quiet = TRUE)))
    trainmat <- read.csv(file.path(model_dir, "DEG_Expression_Matrix.csv"), row.names = 1,
        check.names = FALSE)
    pd <- fread(file.path(model_dir, "GSE30122_metadata.tsv"), data.table = FALSE)
    names(pd)[1] <- "Sample_ID"
    idx <- match(colnames(trainmat), pd$Sample_ID)
    stopifnot(!anyNA(idx))
    y <- as.integer(pd$group[idx] == "Diabetic kidney disease")
    stopifnot(sum(y) == 19, length(y) == 69)
    x <- as.data.frame(t(trainmat[five, ]))
    names(x) <- make.names(five)
    x10 <- as.data.frame(t(trainmat[ten, ]))
    names(x10) <- make.names(ten)
    original <- readRDS(file.path(model_dir, "five_gene_model.rds"))
    co <- coef(original)
    p <- plogis(as.numeric(co[1] + as.matrix(x[, names(co)[-1]]) %*% co[-1]))
    old <- read.csv(file.path(model_dir, "training_panel.csv"), check.names = FALSE)
    stopifnot(identical(as.integer(old$GroupType), y))
    set.seed(20261015)
    v <- validate(original, method = "boot", B = 1000, pr = FALSE)
    bt <- data.frame(metric = rownames(v), as.data.frame.matrix(v), check.names = FALSE)
    names(bt) <- c("metric", "apparent", "train", "test", "optimism", "corrected",
        "valid")
    save_table(bt, "GSE30122_Bootstrap_corrected.csv")
    folds <- function(yy, k = 5) {
        ff <- integer(length(yy))
        for (cl in c(0, 1)) {
            z <- which(yy == cl)
            ff[z] <- sample(rep(1:k, length.out = length(z)))
        }
        ff
    }
    cvrecords <- list()
    cvmet <- list()
    selections <- list()
    failures <- list()
    nw <- 0
    fitglm <- function(xx, yy) {
        dd <- data.frame(outcome = yy, xx, check.names = FALSE)
        suppressWarnings(glm(reformulate(names(xx), response = "outcome"), data = dd,
            family = binomial(), control = glm.control(maxit = 100)))
    }
    for (rep in 1:20) {
        set.seed(20262000 + rep)
        f <- folds(y)
        pred <- numeric(length(y))
        for (k in 1:5) {
            tr <- which(f != k)
            te <- which(f == k)
            fit <- fitglm(x[tr, , drop = FALSE], y[tr])
            pred[te] <- predict(fit, newdata = x[te, , drop = FALSE], type = "response")
            if (!fit$converged) {
                nw <- nw + 1
                failures[[length(failures) + 1]] <- data.frame(method = "fixed",
                  repeat_id = rep, fold = k, warning = "nonconvergence")
            }
        }
        cvrecords[[length(cvrecords) + 1]] <- data.frame(method = "fixed", repeat_id = rep,
            sample_id = colnames(trainmat), fold = f, outcome = y, probability = pred)
        cvmet[[length(cvmet) + 1]] <- data.frame(method = "fixed", repeat_id = rep,
            AUC = aucf(y, pred), Brier = mean((y - pred)^2))
    }
    for (rep in 1:5) {
        set.seed(20263000 + rep)
        f <- folds(y)
        pred <- numeric(length(y))
        for (k in 1:5) {
            tr <- which(f != k)
            te <- which(f == k)
            set.seed(20264000 + rep * 10 + k)
            inner <- folds(y[tr])
            lasso <- cv.glmnet(as.matrix(x10[tr, ]), y[tr], family = "binomial",
                alpha = 1, type.measure = "auc", foldid = inner)
            cc <- as.matrix(coef(lasso, s = "lambda.min"))
            lg <- setdiff(rownames(cc)[cc[, 1] != 0], "(Intercept)")
            bor <- Boruta(x = x10[tr, ], y = factor(y[tr], levels = c(0, 1)),
                maxRuns = 200, doTrace = 0)
            bg <- getSelectedAttributes(bor, withTentative = FALSE)
            gs <- intersect(lg, bg)
            selections[[length(selections) + 1]] <- data.frame(repeat_id = rep,
                fold = k, LASSO_genes = paste(lg, collapse = ";"), Boruta_genes = paste(bg,
                  collapse = ";"), intersection = paste(gs, collapse = ";"),
                count = length(gs))
            if (length(gs)) {
                fit <- fitglm(x10[tr, gs, drop = FALSE], y[tr])
                pred[te] <- predict(fit, newdata = x10[te, gs, drop = FALSE],
                  type = "response")
                if (!fit$converged)
                  failures[[length(failures) + 1]] <- data.frame(method = "nested",
                    repeat_id = rep, fold = k, warning = "nonconvergence")
            }
            else pred[te] <- mean(y[tr])
            invisible(NULL)
        }
        cvrecords[[length(cvrecords) + 1]] <- data.frame(method = "nested", repeat_id = rep,
            sample_id = colnames(trainmat), fold = f, outcome = y, probability = pred)
        cvmet[[length(cvmet) + 1]] <- data.frame(method = "nested", repeat_id = rep,
            AUC = aucf(y, pred), Brier = mean((y - pred)^2))
    }
    cvr <- do.call(rbind, cvrecords)
    cvm <- do.call(rbind, cvmet)
    save_table(cvm, "GSE30122_cv_repeats.csv")
    if (length(failures))
        save_table(do.call(rbind, failures), "GSE30122_failures.csv")
    aggregates <- do.call(rbind, lapply(split(cvm, cvm$method), function(d) data.frame(method = d$method[1],
        repeats = nrow(d), AUC_mean = mean(d$AUC), AUC_SD = sd(d$AUC), AUC_min = min(d$AUC),
        AUC_max = max(d$AUC), Brier_mean = mean(d$Brier))))
    gset <- getGEO(filename = file.path(source_dir, "GSE104948_series_matrix.txt.gz"),
        getGPL = FALSE)
    probe_matrix <- exprs(gset)
    metadata <- pData(gset)
    annotation <- fread(file.path(source_dir, "GSE104948_annotation.txt"), skip = "ID\tSymbol", data.table = FALSE)
    annotation <- annotation[, 1:2]
    names(annotation) <- c("Probe_ID", "Gene")
    annotation$Gene <- trimws(sub(" /// .*", "", annotation$Gene))
    annotated <- merge(annotation, data.frame(Probe_ID = rownames(probe_matrix),
        probe_matrix, check.names = FALSE), by = "Probe_ID", sort = TRUE)
    annotated <- annotated[!is.na(annotated$Gene) & annotated$Gene != "" & !duplicated(annotated$Gene),
        ]
    expression_all <- as.matrix(annotated[, -c(1, 2)])
    rownames(expression_all) <- annotated$Gene
    storage.mode(expression_all) <- "double"
    historical <- read.csv(file.path(source_dir, "GSE104948_H7.csv"), row.names = 1,
        check.names = FALSE)
    sample_ids <- rownames(historical)
    y_external <- historical$Grouptype
    sample_titles <- as.character(metadata[sample_ids, "title"])
    stopifnot(length(sample_ids) == 25, sum(y_external == 1) == 7, sum(y_external ==
        0) == 18, !anyDuplicated(sample_ids), all(grepl("-DN", sample_titles[y_external ==
        1])), all(grepl("-LD", sample_titles[y_external == 0])))
    x_external <- as.data.frame(t(expression_all[genes, sample_ids, drop = FALSE]))
    fwrite(data.frame(Sample_ID = sample_ids, Outcome = y_external, x_external,
        check.names = FALSE), file.path(output_dir, "GSE104948_expression.csv"),
        bom = TRUE)
    coefficients <- coef(original)
    x_model <- x_external
    names(x_model) <- make.names(names(x_model))
    coefficient_names <- names(coefficients)[-1]
    stopifnot(all(coefficient_names %in% names(x_model)))
    combined_score <- as.numeric(coefficients[1] + as.matrix(x_model[, coefficient_names,
        drop = FALSE]) %*% coefficients[-1])
    training_data <- read.csv(file.path(model_dir, "training_panel.csv"), check.names = FALSE)
    single_scores <- setNames(lapply(genes, function(gene) {
        fit <- glm(Outcome ~ Expression, data = data.frame(Outcome = training_data$GroupType,
            Expression = training_data[[gene]]), family = binomial())
        as.numeric(predict(fit, newdata = data.frame(Expression = x_external[[gene]]),
            type = "link"))
    }), genes)
    make_roc <- function(score) {
        roc(y_external, score, levels = c(0, 1), direction = "<", quiet = TRUE)
    }
    single_rocs <- lapply(single_scores, make_roc)
    combined_roc <- make_roc(combined_score)
    all_rocs <- c(single_rocs, list(`Five-gene composite score` = combined_roc))
    results <- do.call(rbind, lapply(names(all_rocs), function(model_name) {
        r <- all_rocs[[model_name]]
        ci <- if (as.numeric(auc(r)) == 1)
            rep(NA_real_, 3)
        else as.numeric(ci.auc(r, method = "delong"))
        data.frame(Model = model_name, AUC = as.numeric(auc(r)), CI_lower = ci[1],
            CI_upper = ci[3], CI_method = "DeLong", Cases = 7, Controls = 18,
            Note = ifelse(as.numeric(auc(r)) == 1, "Degenerate CI under complete separation",
                ""))
    }))
    fwrite(results, file.path(output_dir, "GSE104948_ROC_results.csv"), bom = TRUE)
    fwrite(data.frame(Sample_ID = sample_ids, Outcome = y_external, Linear_score = combined_score),
        file.path(output_dir, "GSE104948_fixed_scores.csv"), bom = TRUE)
    save_table(aggregates, "cv_summary.csv")
    print(c(apparent = aucf(y, p), corrected = (v["Dxy", "index.corrected"] +
        1)/2))
}

donor_cv <- function() {
    options(stringsAsFactors = FALSE, warn = 1)
    suppressPackageStartupMessages({
        library(data.table)
        library(pROC)
        library(glmnet)
        library(Boruta)
    })
    q = "donor_results"
    dir.create(q, showWarnings = FALSE)
    mat <- read.csv(file.path("DEG_Expression_Matrix.csv"), row.names = 1, check.names = FALSE)
    m <- fread(file.path("donors.csv"), data.table = FALSE)
    m <- m[match(colnames(mat), m$geo_accession), ]
    stopifnot(!anyNA(m$geo_accession))
    dup <- split(seq_len(nrow(m)), m$Array_ID)
    dd <- do.call(rbind, lapply(dup, function(i) data.frame(Array_ID = m$Array_ID[i[1]],
        Records = length(i), Max_expression_difference = if (length(i) > 1)
            max(abs(mat[, i[1]] - mat[, i[2]]))
        else 0)))
    fwrite(dd, file.path(q, "array_duplicates.csv"), bom = TRUE)
    keep <- !duplicated(m$Array_ID)
    m <- m[keep, ]
    mat <- mat[, keep]
    y <- as.integer(m$group == "Diabetic kidney disease")
    stopifnot(length(y) == 44, sum(y) == 19, length(unique(m$Donor_ID)) == 35)
    five <- c("TGFBI", "EVI2A", "HLA-DRA", "CKLF", "HLA-DPB1")
    ten <- c("TGFBI", "EVI2A", "HLA-DRA", "HCLS1", "LTB", "IL7R", "GZMA", "HLA-DQA1",
        "CKLF", "HLA-DPB1")
    x <- as.data.frame(t(mat[ten, ]))
    names(x) <- make.names(ten)
    fixed <- make.names(five)
    groupfold <- function(yy, donor, k = 5) {
        ud <- unique(donor)
        dy <- vapply(ud, function(d) unique(yy[donor == d])[1], numeric(1))
        ff <- integer(length(ud))
        for (cl in c(0, 1)) {
            idx <- which(dy == cl)
            ff[idx] <- sample(rep(1:k, length.out = length(idx)))
        }
        ff[match(donor, ud)]
    }
    fitpred <- function(tr, te, gs) {
        if (!length(gs))
            return(rep(mean(y[tr]), length(te)))
        z <- data.frame(Outcome = y[tr], x[tr, gs, drop = FALSE])
        f <- suppressWarnings(glm(Outcome ~ ., data = z, family = binomial(),
            control = glm.control(maxit = 100)))
        suppressWarnings(as.numeric(predict(f, newdata = x[te, gs, drop = FALSE],
            type = "response")))
    }
    aucf <- function(yy, pp) as.numeric(auc(roc(yy, pp, levels = c(0, 1), direction = "<",
        quiet = TRUE)))
    result <- list()
    preds <- list()
    selected <- list()
    for (method in c("Fixed five genes", "Nested LASSO and Boruta")) {
        reps <- if (method == "Fixed five genes")
            20
        else 5
        for (rep in seq_len(reps)) {
            set.seed(20265000 + rep)
            ff <- groupfold(y, m$Donor_ID)
            pred <- numeric(length(y))
            for (k in 1:5) {
                tr <- which(ff != k)
                te <- which(ff == k)
                stopifnot(length(intersect(m$Donor_ID[tr], m$Donor_ID[te])) ==
                  0)
                gs <- fixed
                if (method != "Fixed five genes") {
                  set.seed(20266000 + rep * 10 + k)
                  inner <- groupfold(y[tr], m$Donor_ID[tr])
                  lasso <- cv.glmnet(as.matrix(x[tr, ]), y[tr], family = "binomial",
                    alpha = 1, type.measure = "deviance", foldid = inner)
                  cc <- as.matrix(coef(lasso, s = "lambda.min"))
                  lg <- setdiff(rownames(cc)[cc[, 1] != 0], "(Intercept)")
                  bo <- Boruta(x = x[tr, ], y = factor(y[tr], levels = c(0, 1)),
                    maxRuns = 200, doTrace = 0)
                  bg <- getSelectedAttributes(bo, withTentative = FALSE)
                  gs <- intersect(lg, bg)
                }
                pred[te] <- fitpred(tr, te, gs)
                selected[[length(selected) + 1]] <- data.frame(Method = method,
                  Repeat = rep, Fold = k, Genes = paste(gs, collapse = ";"),
                  Train_donors = length(unique(m$Donor_ID[tr])), Test_donors = length(unique(m$Donor_ID[te])))
            }
            ag <- aggregate(cbind(Outcome = y, Prediction = pred), list(Donor = m$Donor_ID),
                mean)
            result[[length(result) + 1]] <- data.frame(Method = method, Repeat = rep,
                Array_level_AUC = aucf(y, pred), Donor_level_AUC = aucf(ag$Outcome,
                  ag$Prediction))
            preds[[length(preds) + 1]] <- data.frame(Method = method, Repeat = rep,
                Sample = m$geo_accession, Array = m$Array_ID, Donor = m$Donor_ID,
                Outcome = y, Prediction = pred)
            cat(method, rep, "/", reps, "AUC", aucf(y, pred), "\n")
            flush.console()
        }
    }
    rr <- rbindlist(result)
    fwrite(rr, file.path(q, "donor_cv_repeats.csv"), bom = TRUE)
    summary <- rr[, .(Repeats = .N, Mean_array_AUC = mean(Array_level_AUC), SD_array_AUC = sd(Array_level_AUC),
        Mean_donor_AUC = mean(Donor_level_AUC), SD_donor_AUC = sd(Donor_level_AUC)),
        by = Method]
    fwrite(summary, file.path(q, "donor_cv_summary.csv"), bom = TRUE)
    fwrite(rbindlist(preds), file.path(q, "donor_cv_predictions.csv"), bom = TRUE)
    fwrite(rbindlist(selected), file.path(q, "donor_cv_selection.csv"), bom = TRUE)
    print(summary)
    cat("COMPLETE\n")
}

single_cell <- function() {
    library(dplyr)
    library(Seurat)
    library(ggplot2)
    library(RColorBrewer)
    library(patchwork)
    library(viridis)
    library(DoubletFinder)
    seurat_standard_normalize_and_scale <- function(colon, cluster, cluster_resolution) {
        colon <- NormalizeData(colon, normalization.method = "LogNormalize",
            scale.factor = 10000)
        colon <- FindVariableFeatures(colon, selection.method = "vst", nfeatures = 2000)
        all.genes <- rownames(colon)
        colon <- ScaleData(colon, features = all.genes)
        colon <- RunPCA(colon, features = VariableFeatures(object = colon))
        if (cluster) {
            colon <- FindNeighbors(colon, dims = 1:20)
            colon <- FindClusters(colon, resolution = cluster_resolution)
        }
        colon <- RunUMAP(colon, dims = 1:20)
        return(colon)
    }
    make_seurat_object_and_doublet_removal <- function(file_path, project_name) {
        temp_dir <- tempfile(pattern = project_name)
        if (!dir.exists(temp_dir))
            dir.create(temp_dir)
        untar(tarfile = file_path, exdir = temp_dir)
        barcode_path <- list.files(temp_dir, pattern = "barcode", recursive = TRUE,
            full.names = TRUE, ignore.case = TRUE)
        if (length(barcode_path) == 0) {
            stop(paste("Missing barcode file in", file_path))
        }
        actual_data_dir <- dirname(barcode_path[1])
        files_in_actual_dir <- list.files(actual_data_dir, full.names = TRUE)
        for (f in files_in_actual_dir) {
            fname <- tolower(basename(f))
            is_gz <- grepl("\\.gz$", fname)
            if (grepl("barcode", fname) && basename(f) != "barcodes.tsv.gz") {
                file.rename(f, file.path(actual_data_dir, ifelse(is_gz, "barcodes.tsv.gz",
                  "barcodes.tsv")))
            }
            else if (grepl("feature|gene", fname) && basename(f) != "features.tsv.gz") {
                file.rename(f, file.path(actual_data_dir, ifelse(is_gz, "features.tsv.gz",
                  "features.tsv")))
            }
            else if (grepl("matrix", fname) && basename(f) != "matrix.mtx.gz") {
                file.rename(f, file.path(actual_data_dir, ifelse(is_gz, "matrix.mtx.gz",
                  "matrix.mtx")))
            }
        }
        raw_counts <- Read10X(data.dir = actual_data_dir)
        unlink(temp_dir, recursive = TRUE)
        currentSample <- CreateSeuratObject(counts = raw_counts, project = project_name,
            min.cells = 3, min.features = 40)
        currentSample[["percent.mt"]] <- PercentageFeatureSet(currentSample,
            pattern = "^MT-")
        out_dir = "QC"
        if (!dir.exists(out_dir))
            dir.create(out_dir, recursive = TRUE)
        pdf(file.path(out_dir, paste0("qc_plots_", project_name, "_prefiltered.pdf")))
        print(VlnPlot(currentSample, features = c("nFeature_RNA", "nCount_RNA",
            "percent.mt"), ncol = 3, pt.size = 0.05))
        dev.off()
        pdf(file.path(out_dir, paste0("qc_plots_", project_name, "_prefiltered_no_points.pdf")))
        print(VlnPlot(currentSample, features = c("nFeature_RNA", "nCount_RNA",
            "percent.mt"), ncol = 3, pt.size = 0))
        dev.off()
        currentSample <- subset(currentSample, subset = nFeature_RNA > 300 &
            nCount_RNA > 1000 & percent.mt < 20)
        currentSample <- seurat_standard_normalize_and_scale(currentSample, FALSE)
        nExp_poi <- round(0.08 * length(currentSample@meta.data$orig.ident) *
            length(currentSample@meta.data$orig.ident)/10000)
        seu_obj <- doubletFinder(currentSample, PCs = 1:20, pN = 0.25, pK = 0.09,
            nExp = nExp_poi, reuse.pANN = NULL, sct = FALSE)
        df_colname <- paste0("DF.classifications_0.25_0.09_", nExp_poi)
        seu_obj$doublet.class <- seu_obj@meta.data[[df_colname]]
        seu_obj[[df_colname]] <- NULL
        pann <- grep(pattern = "^pANN", x = names(seu_obj@meta.data), value = TRUE)
        seu_obj$pANN <- seu_obj@meta.data[[pann]]
        seu_obj[[pann]] <- NULL
        pdf(file.path(out_dir, paste0("UMAP_pre_double_removal_", project_name,
            ".pdf")))
        print(DimPlot(seu_obj, reduction = "umap", group.by = "doublet.class",
            cols = c("#D51F26", "#272E6A")))
        dev.off()
        seu_obj <- subset(seu_obj, subset = doublet.class != "Doublet")
        pdf(file.path(out_dir, paste0("UMAP_post_double_removal_", project_name,
            ".pdf")))
        print(DimPlot(seu_obj, reduction = "umap", cols = c("#D51F26")))
        dev.off()
        seu_obj <- DietSeurat(seu_obj, counts = TRUE, data = TRUE, scale.data = FALSE,
            assays = "RNA")
        return(seu_obj)
    }
    file_paths <- c("GSE209781_RAW/GSM6395358_NM01.tar.gz", "GSE209781_RAW/GSM6395359_NM02.tar.gz",
        "GSE209781_RAW/GSM6395360_NM03.tar.gz", "GSE209781_RAW/GSM6395361_DKD01.tar.gz",
        "GSE209781_RAW/GSM6395362_DKD02.tar.gz", "GSE209781_RAW/GSM6395363_DKD03.tar.gz")
    project_names <- c("Control_1", "Control_2", "Control_3", "DKD_1", "DKD_2",
        "DKD_3")
    seu_list <- list()
    for (i in 1:length(project_names)) {
        sc.i <- make_seurat_object_and_doublet_removal(file_path = file_paths[i],
            project_name = project_names[i])
        seu_list[[i]] <- sc.i
    }
    seu_merged <- merge(x = seu_list[[1]], y = seu_list[2:length(seu_list)],
        add.cell.ids = project_names, project = "DKD_GSE209781")
    print(seu_merged)
    seu_merged$Condition <- ifelse(grepl("Control", seu_merged$orig.ident), "Control",
        "DKD")
    scRNA_harmony <- seu_merged
    scRNA_harmony <- NormalizeData(scRNA_harmony) %>% FindVariableFeatures() %>%
        ScaleData() %>% RunPCA(verbose = FALSE)
    library(harmony)
    scRNA_harmony <- RunHarmony(scRNA_harmony, group.by.vars = "orig.ident")
    scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:20) %>%
        FindClusters(resolution = 0.5)
    scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "harmony", dims = 1:20)
    p1 <- DimPlot(scRNA_harmony, reduction = "umap", label = TRUE)
    p2 <- DimPlot(scRNA_harmony, reduction = "umap", split.by = "Condition",
        group.by = "Condition", cols = c("#00BFC4", "#F8766D"))
    p3 <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident")
    pdf("Harmony_Integration_UMAP.pdf", width = 15, height = 5)
    print(p1 | p2 | p3)
    dev.off()
    pdf("UMAP_cluster.pdf", width = 10, height = 8)
    print(p1)
    dev.off()
    pdf("UMAP_Condition.pdf", width = 5, height = 5)
    print(p2)
    dev.off()
    pdf("UMAP_orig.ident.pdf", width = 5, height = 5)
    print(p3)
    dev.off()
    table(scRNA_harmony$orig.ident)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
    scRNA_harmony[["RNA"]] <- JoinLayers(scRNA_harmony[["RNA"]])
    counts_mat <- LayerData(scRNA_harmony, assay = "RNA", layer = "counts")
    data_mat <- LayerData(scRNA_harmony, assay = "RNA", layer = "data")
    ensembl_ids <- rownames(counts_mat)
    ensembl_ids_base <- gsub("\\..*", "", ensembl_ids)
    gene_symbols <- mapIds(org.Hs.eg.db, keys = ensembl_ids_base, column = "SYMBOL",
        keytype = "ENSEMBL", multiVals = "first")
    gene_symbols[is.na(gene_symbols)] <- ensembl_ids[is.na(gene_symbols)]
    gene_symbols <- make.unique(as.character(gene_symbols))
    rownames(counts_mat) <- gene_symbols
    rownames(data_mat) <- gene_symbols
    new_assay <- CreateAssay5Object(counts = counts_mat, data = data_mat)
    scRNA_harmony[["RNA_symbol"]] <- new_assay
    DefaultAssay(scRNA_harmony) <- "RNA_symbol"
    scRNA_harmony[["RNA"]] <- NULL
    scRNA_harmony <- RenameAssays(scRNA_harmony, RNA_symbol = "RNA")
    library(MAST)
    sc.s <- subset(scRNA_harmony, downsample = 100)
    markers <- FindAllMarkers(sc.s, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
        test.use = "MAST")
    clean_markers <- markers %>% dplyr::filter(!grepl("^ENSG", gene))
    top10_clean <- clean_markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
    write.csv(top10_clean, "Top10_Markers_per_Cluster.csv")
    write.csv(clean_markers, "markers_Cluster.csv")
    genes_to_check <- list(Proximal_Tubule = c("LRP2", "SLC34A1", "CUBN"), Injured_PT = c("HAVCR1",
        "VCAM1", "LCN2"), Loop_of_Henle = c("UMOD", "SLC12A1"), Distal_Convoluted_Tubule = c("SLC12A3",
        "TRPM6"), CD_Principal = c("AQP2", "AQP3"), CD_Intercalated = c("ATP6V1B1",
        "FOXI1"), Endothelial = c("PECAM1", "EMCN", "KDR", "VWF"), Pericyte = c("RGS5",
        "MCAM", "CSPG4"), Fibroblast = c("DCN", "COL1A1", "PDGFRA"), Mesangial = c("ITGA8",
        "COL4A1", "PDGFRB"), Podocyte = c("NPHS1", "NPHS2", "SYNPO"), Macrophage = c("CD68",
        "LYZ", "CTSB", "TYROBP"), Dendritic_Cell = c("FCER1A", "CLEC10A", "LILRA4"),
        T_Cell = c("CD3D", "TRAC", "IL7R"), NK_Cell = c("NKG7", "GNLY"), B_Cell = c("CD79A",
            "MS4A1"))
    ggsave("marker_overview.pdf", DotPlot(scRNA_harmony, features = genes_to_check),
        width = 15, height = 8)
    Idents(scRNA_harmony) <- "seurat_clusters"
    scRNA_harmony <- RenameIdents(scRNA_harmony, `0` = "T cell", `1` = "Proximal_Tubule",
        `2` = "Proximal_Tubule", `3` = "Endothelial", `4` = "Macrophage", `5` = "NK cell",
        `6` = "Injured_PT", `7` = "Mesangial", `8` = "Loop of Henle", `9` = "B cell",
        `10` = "Endothelial", `11` = "Loop of Henle", `12` = "Proximal_Tubule",
        `13` = "CD_Principal", `14` = "Macrophage", `15` = "Macrophage", `16` = "Macrophage",
        `17` = "T cell", `18` = "Endothelial", `19` = "NK cell", `20` = "Macrophage")
    scRNA_harmony$CellType <- Idents(scRNA_harmony)
    save(scRNA_harmony, file = "GSE209781_annotated.RData")
    pdf("Global_UMAP_Annotated.pdf", width = 10, height = 8)
    DimPlot(scRNA_harmony, reduction = "umap", label = TRUE, repel = TRUE) +
        ggtitle("Global Cell Types in Kidney")
    dev.off()
    Idents(scRNA_harmony) <- "CellType"
    ideal_order <- c("Proximal_Tubule", "Injured_PT", "Loop of Henle", "CD_Principal",
        "Endothelial", "Mesangial", "Macrophage", "T cell", "NK cell", "B cell")
    levels(scRNA_harmony) <- rev(ideal_order)
    selected_markers <- c("LRP2", "SLC34A1", "HAVCR1", "LCN2", "UMOD", "SLC12A1",
        "AQP2", "AQP3", "PECAM1", "EMCN", "COL4A1", "PDGFRB", "CD68", "LYZ",
        "CD3D", "TRAC", "NKG7", "GNLY", "CD79A", "MS4A1")
    p_dot_final <- DotPlot(scRNA_harmony, features = selected_markers) + theme_bw(base_size = 14) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic",
            color = "black", size = 12), axis.text.y = element_text(color = "black",
            face = "bold", size = 12), panel.grid.major = element_line(color = "grey90",
            linewidth = 0.5), panel.border = element_rect(color = "black", linewidth = 1),
            legend.position = "right") + scale_color_gradientn(colors = c("grey95",
        "#ffeda0", "#feb24c", "#f03b20", "#800026")) + scale_size_continuous(range = c(2,
        8)) + labs(x = "Canonical Marker Genes", y = "")
    print(p_dot_final)
    ggsave(filename = "DotPlot_kidney_markers.pdf", plot = p_dot_final, width = 10,
        height = 8, units = "in")
    cell_counts <- table(scRNA_harmony$Condition, scRNA_harmony$CellType)
    cell_props <- prop.table(cell_counts, margin = 1) * 100
    props_df <- as.data.frame(as.table(cell_props))
    colnames(props_df) <- c("Condition", "CellType", "Percentage")
    write.csv(props_df, file = "props_df.csv", quote = FALSE)
    plot_order <- c("Proximal_Tubule", "Injured_PT", "Loop of Henle", "CD_Principal",
        "Endothelial", "Mesangial", "Macrophage", "NK cell", "T cell", "B cell")
    props_df$CellType <- factor(props_df$CellType, levels = plot_order)
    celltype_colors <- c(Proximal_Tubule = "#E64B35", Injured_PT = "#F39B7F",
        `Loop of Henle` = "#FDB462", CD_Principal = "#FCCDE5", Endothelial = "#4DBBD5",
        Mesangial = "#8491B4", Macrophage = "#00A087", `NK cell` = "#7E6148",
        `T cell` = "#3C5488", `B cell` = "#91D1C2")
    p_bar_upgraded <- ggplot(props_df, aes(x = Condition, y = Percentage, fill = CellType)) +
        geom_bar(stat = "identity", width = 0.6, color = "black", linewidth = 0.3) +
        geom_text(aes(label = ifelse(Percentage > 3, sprintf("%.1f%%", Percentage),
            "")), position = position_stack(vjust = 0.5), size = 3.5, fontface = "bold",
            color = "white") + scale_fill_manual(values = celltype_colors) +
        labs(y = "Relative Proportion (%)", x = NULL, title = "Cellular Composition Shift") +
        theme_classic(base_size = 14) + theme(plot.title = element_text(hjust = 0.5,
        face = "bold", size = 16), axis.text.x = element_text(size = 13, face = "bold",
        color = "black"), axis.text.y = element_text(size = 12, color = "black"),
        axis.title.y = element_text(face = "bold", size = 13), legend.title = element_blank(),
        legend.text = element_text(size = 12), legend.key.size = unit(0.6, "cm"),
        axis.line = element_line(color = "black", linewidth = 0.8))
    print(p_bar_upgraded)
    ggsave("cell_composition.pdf", p_bar_upgraded, width = 10, height = 8)
    hub_genes <- c("TGFBI", "EVI2A", "HLA-DRA", "CKLF", "HLA-DPB1")
    for (gene in hub_genes) {
        p_feature <- FeaturePlot(scRNA_harmony, features = gene, split.by = "Condition",
            cols = c("lightgrey", "#C00000"))
        print(p_feature)
        ggsave(filename = paste0(gene, "_feature_plot.pdf"), plot = p_feature,
            width = 10, height = 5)
    }
    for (gene in hub_genes) {
        p_vln <- VlnPlot(scRNA_harmony, features = gene, group.by = "CellType",
            split.by = "Condition", cols = c("#4E79A7", "#E15759"), pt.size = 0) +
            theme_classic(base_size = 13) + theme(axis.text.x = element_text(angle = 45,
            hjust = 1, face = "bold", color = "black"), axis.text.y = element_text(color = "black"),
            axis.title.x = element_blank(), plot.title = element_text(face = "bold",
                hjust = 0.5)) + labs(title = paste0(gene, " Expression Pattern"))
        print(p_vln)
        ggsave(filename = paste0(gene, "_violin_plot.pdf"), plot = p_vln, width = 10,
            height = 5)
    }
    p_dot_hub <- DotPlot(scRNA_harmony, features = c("TGFBI", "EVI2A", "HLA-DRA",
        "CKLF", "HLA-DPB1"), group.by = "CellType") + theme_bw(base_size = 14) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic",
            color = "black", size = 12), axis.text.y = element_text(color = "black",
            face = "bold", size = 12), panel.grid.major = element_line(color = "grey90",
            linewidth = 0.5), panel.border = element_rect(color = "black", linewidth = 1),
            legend.position = "right") + scale_color_gradientn(colors = c("grey95",
        "#ffeda0", "#feb24c", "#f03b20", "#800026")) + scale_size_continuous(range = c(2,
        8)) + labs(x = "Hub Genes", y = "")
    print(p_dot_hub)
    ggsave(filename = "HubGenes_DotPlot.pdf", plot = p_dot_hub, width = 10, height = 6,
        units = "in")
}

communication <- function() {
    suppressPackageStartupMessages({
        library(Seurat)
        library(CellChat)
        library(ggplot2)
        library(patchwork)
    })
    root <- normalizePath(".", winslash = "/")
    dir.create("figures", showWarnings = FALSE)
    dir.create("results", showWarnings = FALSE)
    writeLines(capture.output(sessionInfo()), "results/session.txt")
    future::plan("sequential")
    options(future.globals.maxSize = 8 * 1024^3)
    cat("Loading original Seurat object\n")
    load(file.path(root, "GSE209781_annotated.RData"))
    write.csv(as.data.frame(table(scRNA_harmony$Condition, scRNA_harmony$CellType)),
        "results/cell_counts.csv", row.names = FALSE)
    run_cellchat <- function(seurat_obj) {
        data.input <- GetAssayData(seurat_obj, layer = "data")
        identity <- subset(seurat_obj@meta.data, select = "CellType")
        cellchat <- createCellChat(object = data.input, meta = identity, group.by = "CellType")
        cellchat@DB <- CellChatDB.human
        cellchat <- subsetData(cellchat)
        cellchat <- identifyOverExpressedGenes(cellchat)
        cellchat <- identifyOverExpressedInteractions(cellchat)
        cellchat <- computeCommunProb(cellchat, raw.use = TRUE, nboot = 1000,
            seed.use = 1)
        cellchat <- filterCommunication(cellchat, min.cells = 3)
        cellchat <- computeCommunProbPathway(cellchat)
        aggregateNet(cellchat)
    }
    object.list <- list()
    for (g in c("Control", "DKD")) {
        path <- file.path("results", paste0(g, "_perm1000.rds"))
        if (file.exists(path)) {
            object.list[[g]] <- readRDS(path)
        }
        else {
            cat("START", g, format(Sys.time()), "\n")
            object.list[[g]] <- run_cellchat(subset(scRNA_harmony, subset = Condition ==
                g))
            saveRDS(object.list[[g]], path)
        }
    }
    cellchat_merged <- mergeCellChat(object.list, add.names = names(object.list))
    saveRDS(cellchat_merged, "results/merged_perm1000.rds")
    gc()
    path <- "results/pooled_perm1000.rds"
    if (file.exists(path)) {
        cellchat <- readRDS(path)
    }
    else {
        if (!file.exists("cellchat.rds")) {
            cellchat = run_cellchat(scRNA_harmony)
        }
        else {
            cellchat <- readRDS(file.path(root, "cellchat.rds"))
            cat("START pooled", format(Sys.time()), "\n")
            cellchat <- computeCommunProb(cellchat, raw.use = TRUE, nboot = 1000,
                seed.use = 1)
            cellchat <- filterCommunication(cellchat, min.cells = 3)
            cellchat <- computeCommunProbPathway(cellchat)
            cellchat <- aggregateNet(cellchat)
        }
        saveRDS(cellchat, path)
    }
    stopifnot(all(vapply(c(object.list, list(Pooled = cellchat)), function(x) x@options$parameter$nboot ==
        1000, logical(1))))
    write.csv(subsetCommunication(cellchat, signaling = "MHC-II"), "results/pooled_MHCII_signals.csv",
        row.names = FALSE)
    for (g in names(object.list)) write.csv(subsetCommunication(object.list[[g]],
        signaling = "MHC-II"), file.path("results", paste0(g, "_MHCII_signals.csv")),
        row.names = FALSE)
    plot_dual <- function(name, fun, w = 8, h = 7) {
        for (ext in c("pdf", "png")) {
            f <- file.path("figures", paste0(name, ".", ext))
            if (ext == "pdf")
                pdf(f, width = w, height = h, useDingbats = FALSE)
            else png(f, width = w, height = h, units = "in", res = 300)
            tryCatch(fun(), finally = dev.off())
        }
    }
    plot_dual("Fig9D_global_comparison", function() {
        wc <- getMaxWeight(object.list, attribute = c("idents", "count"))
        ww <- getMaxWeight(object.list, attribute = c("idents", "weight"))
        layout(matrix(1:4, 2, byrow = TRUE))
        par(mar = c(2, 2, 4, 2), xpd = TRUE)
        for (g in names(object.list)) for (m in c("count", "weight")) {
            o <- object.list[[g]]
            netVisual_circle(o@net[[m]], vertex.weight = as.numeric(table(o@idents)),
                weight.scale = TRUE, label.edge = FALSE, edge.weight.max = if (m ==
                  "count")
                  wc[2]
                else ww[2], edge.width.max = 12, title.name = paste(if (m ==
                  "count")
                  "Number of interactions -"
                else "Interaction strength -", g))
        }
    }, 12, 12)
    plot_dual("Fig9E_pooledMHCII_network", function() {
        netVisual_aggregate(cellchat, signaling = "MHC-II", layout = "chord",
            vertex.size = as.numeric(table(cellchat@idents)))
    })
    plot_dual("Fig9F_MHCII_contribution", function() {
        print(netAnalysis_contribution(cellchat, signaling = "MHC-II"))
    }, 8, 5)
    for (gene in c("HLA-DPB1", "HLA-DRA")) {
        lr <- extractEnrichedLR(cellchat, signaling = "MHC-II", geneLR.return = FALSE)
        hit <- lr[grepl(gene, lr$interaction_name, fixed = TRUE), , drop = FALSE]
        if (nrow(hit) != 1)
            stop(paste("Cannot identify unique pair", gene))
        plot_dual(paste0(if (gene == "HLA-DPB1")
            "Fig9G"
        else "Fig9H", "_", gene, "_CD4_network"), local({
            pair <- hit
            function() {
                netVisual_individual(cellchat, signaling = "MHC-II", pairLR.use = pair,
                  layout = "chord")
            }
        }))
    }
    plot_dual("Fig9I_pooledMHCII_bubble", function() {
        print(netVisual_bubble(cellchat, sources.use = c("Proximal_Tubule", "Injured_PT"),
            targets.use = c("T cell", "Macrophage"), signaling = "MHC-II", remove.isolate = FALSE))
    }, 8, 7)
}

compartment_adjusted_limma <- function(input_dir = ".", output_dir = "results/limma") {
    library(limma)
    library(statmod)
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    rd <- function(f, ...) read.csv(file.path(input_dir, f), check.names = FALSE, ...)
    out <- function(x, f) write.csv(x, file.path(output_dir, paste0(f, ".csv")), row.names = FALSE)
    x <- as.matrix(rd("GSE30122_exp.csv", row.names = 1))
    m <- rd("donor_map.csv")
    stopifnot(!anyDuplicated(m$geo_accession), setequal(m$geo_accession, colnames(x)), all(is.finite(x)))
    m <- m[match(colnames(x), m$geo_accession), ]
    con <- gzfile(file.path(input_dir, "GSE30122_series_matrix.txt.gz"), "rt")
    hdr <- readLines(con, 150)
    close(con)
    fields <- function(key, i = 1) gsub("\"", "", strsplit(hdr[startsWith(hdr, paste0("!Sample_",
        key, "\t"))][i], "\t")[[1]][-1], fixed = TRUE)
    idx <- match(m$geo_accession, fields("geo_accession"))
    stopifnot(all(fields("description", 2)[idx] == m$Array_ID), all(fields("description")[idx] ==
        paste0(m$Donor_ID, substr(m$Compartment, 1, 1))))
    m$status <- factor(ifelse(m$group == "Control", "Control", "DKD"), levels = c("Control", "DKD"))
    m$Compartment <- factor(m$Compartment, levels = c("Glomerular", "Tubulointerstitial"))
    keep <- m$geo_accession %in% paste0("GSM", 756992:757035)
    d <- m[keep, ]
    z <- x[, keep]
    stopifnot(nrow(d) == 44, !anyDuplicated(d$Array_ID), all(m$Array_ID %in% d$Array_ID), length(unique(d$Donor_ID)) ==
        35, all(table(d$Donor_ID, d$Compartment) <= 1), all(tapply(as.character(m$status), m$Donor_ID,
        function(v) length(unique(v)) == 1)))
    jj <- match(m$Array_ID, d$Array_ID)
    stopifnot(all(d$Donor_ID[jj] == m$Donor_ID), all(d$Compartment[jj] == m$Compartment), all(m$status[!keep] ==
        "Control"))
    out(data.frame(m, Retained = keep, Selected_GSM = d$geo_accession[jj], Max_abs_difference = apply(abs(x -
        z[, jj]), 2, max)), "sample_audit")
    write.csv(z, file.path(output_dir, "expression_44.csv"))
    print(table(d$status, d$Compartment))
    print(table(table(d$Donor_ID)))
    lrg <- rd("LRGs_total.csv")$Gene
    stopifnot(length(unique(lrg)) == 1885)
    tab <- function(f) {
        t <- topTable(eBayes(f), coef = "statusDKD", number = Inf, sort.by = "none", adjust.method = "BH")
        stopifnot(identical(rownames(t), rownames(x)))
        data.frame(logFC = t$logFC, P = t$P.Value, FDR = t$adj.P.Val, Pass = abs(t$logFC) > 1 &
            t$adj.P.Val < 0.05)
    }
    base <- tab(lmFit(x, model.matrix(~status, m)))
    design <- model.matrix(~Compartment + status, d)
    rho <- duplicateCorrelation(z, design, block = d$Donor_ID)$consensus.correlation
    print(rho)
    fit <- lmFit(z, design, block = d$Donor_ID, correlation = rho)
    adj <- tab(fit)
    full <- data.frame(Gene = rownames(x), LRG = rownames(x) %in% lrg, Original = base, Adjusted = adj,
        Same_direction = sign(base$logFC) == sign(adj$logFC))
    full <- full[order(full$Adjusted.P), ]
    out(full, "all_genes")
    hits <- full[full$Adjusted.Pass, ]
    out(data.frame(Gene = hits$Gene, LRG_membership = hits$LRG, log2FC = hits$Adjusted.logFC, P_value = hits$Adjusted.P,
        BH_adjusted_P = hits$Adjusted.FDR), "GSE30122_compartment_adjusted_DEGs")
    out(hits[hits$LRG, ], "adjusted_DE_LRGs")
    out(full[full$LRG & full$Original.Pass, ], "original_DE_LRGs")
    out(full[full$Gene %in% c("TGFBI", "EVI2A", "HLA-DRA", "CKLF", "HLA-DPB1"), ], "panel_genes")
    out(data.frame(Genes = nrow(x), Distinct_arrays = nrow(d), Donors = length(unique(d$Donor_ID)),
        Paired = sum(table(d$Donor_ID) == 2), Consensus_correlation = rho, DEGs = sum(adj$Pass),
        Up = sum(adj$Pass & adj$logFC > 0), Down = sum(adj$Pass & adj$logFC < 0), DE_LRGs = sum(full$Adjusted.Pass &
            full$LRG)), "model")
}

donor_single_cell <- function(annotated_file = "GSE209781_annotated.RData", output_dir = "results/donor_single_cell") {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    suppressPackageStartupMessages({
        library(Matrix)
        library(SeuratObject)
        library(edgeR)
        library(speckle)
    })
    stopifnot(packageVersion("speckle") == "1.6.0")
    out <- function(a, f) write.csv(a, file.path(output_dir, paste0(f, ".csv")), row.names = FALSE)
    env <- new.env()
    load(annotated_file, envir = env)
    scRNA_harmony <- env$scRNA_harmony
    stopifnot(!is.null(scRNA_harmony))
    m <- scRNA_harmony@meta.data
    x <- LayerData(scRNA_harmony, assay = "RNA", layer = "counts")
    stopifnot(identical(colnames(x), rownames(m)), "doublet.class" %in% names(m), all(m$doublet.class ==
        "Singlet"), all(x@x >= 0), all(x@x == round(x@x)), all(colSums(x) == m$nCount_RNA), ncol(x) ==
        31744)
    don <- factor(m$orig.ident)
    type <- factor(m$CellType)
    group <- factor(m$Condition, levels = c("Control", "DKD"))
    stopifnot(!anyNA(c(don, type, group)), all(rowSums(table(don, group) > 0) == 1), nlevels(type) ==
        10)
    ids <- levels(don)
    cond <- group[match(ids, don)]
    stopifnot(all(table(cond) == 3))
    N <- table(don, type)
    Q <- prop.table(N, 1) * 100
    out(data.frame(Donor = ids, Group = cond, Total = rowSums(N), as.matrix(unclass(N)), check.names = FALSE),
        "01_donor_counts")
    out(data.frame(Donor = ids, Group = cond, Total = rowSums(N), as.matrix(unclass(Q)), check.names = FALSE),
        "02_donor_pct")
    res <- speckle::propeller(clusters = type, sample = don, group = group, transform = "logit",
        robust = TRUE, trend = FALSE)
    print(res)
    res <- res[colnames(N), ]
    C <- colMeans(Q[cond == "Control", ])
    D <- colMeans(Q[cond == "DKD", ])
    stopifnot(all.equal(as.numeric(res$PropMean.Control) * 100, as.numeric(C)) == TRUE, all.equal(as.numeric(res$PropMean.DKD) *
        100, as.numeric(D)) == TRUE)
    pp <- data.frame(Cell_type = colnames(N), Control_mean_pct = C, DKD_mean_pct = D, Change_pp = D -
        C, P = res$P.Value, BH_FDR = res$FDR)
    out(pp[order(pp$P), ], "03_propeller")
    genes <- c("TGFBI", "EVI2A", "HLA-DRA", "HLA-DPB1", "CKLF")
    focus <- c("Macrophage", "Injured_PT", "Proximal_Tubule")
    design <- model.matrix(~cond)
    targets <- list()
    for (ct in focus) {
        w <- type == ct
        mat <- as.matrix(x[, w] %*% sparse.model.matrix(~0 + don, data = data.frame(don = don[w])))
        colnames(mat) <- ids
        stopifnot(all(colSums(mat) == as.numeric(tapply(m$nCount_RNA[w], don[w], sum))), all(N[,
            ct] > 0))
        out(data.frame(Gene = rownames(mat), mat), paste0("counts_", ct))
        y <- DGEList(mat, group = cond)
        keep <- filterByExpr(y, design = design)
        y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
        y <- estimateDisp(y, design, robust = TRUE)
        fit <- glmQLFit(y, design, robust = TRUE)
        test <- glmQLFTest(fit, coef = 2)
        a <- test$table
        a <- data.frame(Gene = rownames(a), a, BH_FDR = p.adjust(a$PValue, "BH"))
        out(a[order(a$PValue), ], paste0("DE_", ct))
        p <- a[match(genes, a$Gene), ]
        p$Gene <- genes
        targets[[ct]] <- data.frame(Cell_type = ct, Genes_tested = nrow(a), p, check.names = FALSE)
        out(data.frame(Donor = ids, Condition = cond, Cells = N[, ct], Raw_UMIs = colSums(mat),
            y$samples[, 2:3], t(cpm(y, log = TRUE, prior.count = 2)[intersect(genes, rownames(y)),
                , drop = FALSE]), check.names = FALSE), paste0("QC_logCPM_", ct))
    }
    final <- do.call(rbind, targets)
    out(final, "04_panel_pseudobulk")
    print(final[, c("Cell_type", "Gene", "Genes_tested", "logFC", "PValue", "BH_FDR")])
}
