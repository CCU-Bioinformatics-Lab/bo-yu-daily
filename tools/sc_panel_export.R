#!/usr/bin/env Rscript
# Export Miles 2020 clone tables and Morita 2020 (TreeMHN) trees to plain TSV for
# tools/sc_truncal_vs_clones.py.  Inputs are untrusted downloads: only readRDS/load + data access.
# Usage: Rscript tools/sc_panel_export.R miles <final_sample_summary.rds> <out_dir>
#        Rscript tools/sc_panel_export.R morita <AML_tree_obj.RData> <out_dir>
a <- commandArgs(trailingOnly = TRUE)
dir.create(a[3], showWarnings = FALSE, recursive = TRUE)
if (a[1] == "miles") {
  x <- readRDS(a[2])
  rows <- do.call(rbind, lapply(names(x), function(s) {
    muts <- setdiff(colnames(x[[s]]$NGT), "Clone")
    cl <- x[[s]]$Clones
    data.frame(sample = s, clone = as.character(cl$Clone), count = cl$Count,
               lci = cl$LCI, n_cells = nrow(x[[s]]$NGT), mutations = paste(muts, collapse = ";"))
  }))
  write.table(rows, file.path(a[3], "miles_clones.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
} else if (a[1] == "morita") {
  e <- new.env(); load(a[2], envir = e); o <- e$AML
  d <- o$tree_df
  d$label <- o$tree_labels[d$Tree_ID]
  d$gene <- ifelse(d$Mutation_ID == 0, "root", o$mutations[pmax(d$Mutation_ID, 1)])
  write.table(d, file.path(a[3], "morita_trees.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
