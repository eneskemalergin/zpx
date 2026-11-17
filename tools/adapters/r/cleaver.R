# Cleavage sites of the rules of Bioconductor's cleaver package, from its own
# sources, without installing it.
#
# usage: Rscript --vanilla cleaver.R CLEAVER_R_DIR SELECTORS SEQUENCES
#
# CLEAVER_R_DIR is the package's R directory. SELECTORS holds one of its rule
# names per line, and SEQUENCES one sequence per line.
#
# For each rule, in order, it writes `rule TAB cleaver TAB NAME TAB
# EXPRESSION`, the rule's expression followed by `; exceptions=` and its
# exception when it has one, then for each sequence `sites TAB cleaver TAB NAME
# TAB INDEX TAB SITES`: cleaver's cleavage sites, in order, joined by commas.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
for (name in c("rules.R", "helper-functions.R", "cleavageSites-functions.R")) {
    source(file.path(args[1L], name))
}
selectors <- readLines(args[2L])
sequences <- readLines(args[3L], warn = FALSE)
for (selector in selectors) {
    stopifnot(selector %in% names(rules))
    expression <- rules[selector]
    exception <- exceptions[selector]
    if (!is.na(exception)) expression <- paste0(expression, "; exceptions=", exception)
    cat("rule", "cleaver", selector, expression, sep = "\t")
    cat("\n")
    positions <- .cleavageSites(sequences, selector)
    for (i in seq_along(positions)) {
        cat("sites", "cleaver", selector, i - 1L, paste(sort(positions[[i]]), collapse = ","), sep = "\t")
        cat("\n")
    }
}
