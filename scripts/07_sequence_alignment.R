# =============================================================================
# 07_phylogeny.R
# Bristol Bacteria Meat Mystery - Step 7: phylogenetic analysis
#
# Adapted from the R phylogenetics practical (coronavirus alignment):
#   - pairwise distances and a neighbour-joining (NJ) starting tree
#   - maximum-likelihood (ML) tree with optim.pml()
#   - model comparison by AIC
#   - bootstrap support with bootstrap.pml()
#   - rooting with an outgroup
# Changes from the practical: the data are amino acids, so protein models
# (LG, WAG, JTT) are compared with modelTest() instead of JC vs HKY; tips are
# coloured by sequence group; the tree and figures are saved to files.
#
# Input : results/tree_proteins_aligned.fasta  (Clustal Omega, Step 6)
#         results/tree_labels.csv              (from 06_prepare_tree_input.py)
#         results/groups_by_outlet.csv         (from 03_sequence_groups.R)
# Output: results/phylogeny/model_test.csv     model comparison
#         results/phylogeny/ml_tree.nwk        rooted ML tree with bootstrap support
#         figures/fig3_ml_tree.png / .pdf      tree figure for the report
#
# Open Bristol-Bacteria-Meat-Mystery.Rproj, then run this script.
# Bootstrapping can take several minutes.
# =============================================================================


# ---- 1. Packages ------------------------------------------------------------

for (pkg in c("ape", "phangorn", "here")) {
  if (!require(pkg, character.only = TRUE)) install.packages(pkg)
  library(pkg, character.only = TRUE)
}

out_dir <- here("results", "phylogeny")
dir.create(out_dir, showWarnings = FALSE)
dir.create(here("figures"), showWarnings = FALSE)


# ---- 2. Read the alignment and the tip labels -------------------------------

aln <- read.phyDat(here("results", "tree_proteins_aligned.fasta"),
                   format = "fasta", type = "AA")
aln                     # number of sequences and alignment length

labels <- read.csv(here("results", "tree_labels.csv"))
outgroup <- labels$label[labels$type == "outgroup"]
outgroup

# every sequence in the alignment should have a label
stopifnot(all(names(aln) %in% labels$label))


# ---- 3. Choose a protein substitution model ----------------------------------
# As in the practical, models are compared by AIC (lower = better), here for
# the common protein models, with and without rate variation (+G) and
# invariant sites (+I).

mt <- modelTest(aln, model = c("LG", "WAG", "JTT"), multicore = FALSE)
mt <- mt[order(mt$AIC), ]
mt[, c("Model", "df", "logLik", "AIC")]
write.csv(mt, file.path(out_dir, "model_test.csv"), row.names = FALSE)

best_model <- mt$Model[1]
base_model <- sub("\\+.*", "", best_model)        # e.g. "LG"
use_gamma  <- grepl("\\+G", best_model)
use_inv    <- grepl("\\+I", best_model)
best_model


# ---- 4. Neighbour-joining starting tree -------------------------------------

dist_aa <- dist.ml(aln, model = base_model)
nj_tree <- nj(dist_aa)                 


# ---- 5. Maximum-likelihood tree ---------------------------------------------

fit <- pml(nj_tree, data = aln, model = base_model,
           k = if (use_gamma) 4 else 1,
           inv = if (use_inv) 0.2 else 0)

fit_ml <- optim.pml(fit,
                    optGamma = use_gamma,
                    optInv = use_inv,
                    rearrangement = "NNI",
                    control = pml.control(trace = 0))
fit_ml


# ---- 6. Bootstrap support ---------------------------------------------------
# The alignment is resampled 100 times and the tree re-estimated each time;
# the support for a branch is the percentage of bootstrap trees containing it.

set.seed(123)
bs <- bootstrap.pml(fit_ml, bs = 100, optNni = TRUE, multicore = FALSE,
                    control = pml.control(trace = 0))

# ---- 7. Root with the outgroup and add support values -----------------------

# outgroup
OG <- which(fit_ml$tree$tip.label == outgroup)

# Root the maximum-likelihood tree using the outgroup
tree <- root(fit_ml$tree, outgroup = OG, resolve.root = TRUE)

# get bootstrap support (as proportions 0-1), then convert to percentages
tree <- addConfidences(tree, bs)
tree$node.label <- round(as.numeric(tree$node.label) * 100)
tree <- ladderize(tree)

write.tree(tree, file.path(out_dir, "ml_tree.nwk"))


# ---- 7b. Sensitivity of the tree to the substitution model ----

# Alternative models (no bootstrap; topology comparison only)
fit_lg_g <- optim.pml(pml(nj_tree, aln, model = "LG", k = 4),
                      optGamma = TRUE, rearrangement = "NNI",
                      control = pml.control(trace = 0))

fit_wag <- optim.pml(pml(nj_tree, aln, model = "WAG", k = 4, inv = 0.2),
                     optGamma = TRUE, optInv = TRUE, rearrangement = "NNI",
                     control = pml.control(trace = 0))

alt_trees <- list("LG+G(4)" = fit_lg_g$tree, "WAG+G(4)+I" = fit_wag$tree)

# 1. Topological difference from the main tree (0 = identical)
rf <- sapply(alt_trees, function(t) RF.dist(fit_ml$tree, t))
rf

# 2. Closest relative(s) of each representative in a rooted tree
sister_of <- function(tr, tip) {
  tr <- root(tr, outgroup = outgroup, resolve.root = TRUE)
  i <- which(tr$tip.label == tip)
  parent <- tr$edge[tr$edge[, 2] == i, 1]
  sisters <- setdiff(tr$tip.label[Descendants(tr, parent, type = "tips")[[1]]], tip)
  paste(sort(sisters), collapse = "; ")
}

reps <- grep("^GROUP", fit_ml$tree$tip.label, value = TRUE)
all_trees <- c(list("LG+G(4)+I (main)" = fit_ml$tree), alt_trees)

sister_table <- sapply(all_trees, function(t) sapply(reps, sister_of, tr = t))
sister_table

write.csv(sister_table, here("results", "phylogeny", "model_sensitivity.csv"))


# ---- 8. Plot the tree -------------------------------------------------------

# Tips are coloured by sequence group; the representatives are shown in bold
# and the references in italics.

group_cols <- c(group1 = "#0072B2", group2 = "#56B4E9", group3 = "#009E73",
                group4 = "#CC79A7", group5 = "#D55E00", outgroup = "grey40")

# outlets at which each sequence group was found (for the legend)
outlet_table <- read.csv(here("results", "groups_by_outlet.csv"),
                         row.names = 1, check.names = FALSE)
group_outlets <- sapply(colnames(outlet_table), function(g) {
  present <- rownames(outlet_table)[outlet_table[, g] > 0]
  paste(sub("outlet_", "", present), collapse = ", ")
})
legend_text <- c(paste0("Group ", names(group_outlets),
                        " (outlets ", group_outlets, ")"),
                 "Outgroup")

# information for each tip, in the order of the tree
tip_info <- labels[match(tree$tip.label, labels$label), ]
tip_cols <- group_cols[tip_info$group]
tip_fonts <- ifelse(tip_info$type == "representative", 2, 3)   # 2 = bold, 3 = italic

# readable tip labels: "Genus species (accession)" and "GROUP 5 (outlet 01, seq068)"
species_short <- sapply(strsplit(tip_info$species, " "),
                        function(x) paste(x[1:2], collapse = " "))
display_labels <- ifelse(
  tip_info$type == "representative",
  sub("GROUP(\\d+)_outlet(\\d+)_(seq\\d+)", "GROUP \\1 (outlet \\2, \\3)", tree$tip.label),
  paste0(species_short, " (", sub("\\.\\d+$", "", tip_info$accession), ")")
)
tree_plot <- tree
tree_plot$tip.label <- display_labels

# bootstrap support: hide the root (set by the outgroup) and values below 50%
# bootstrap support shown as circles on nodes:
# black >= 95%, grey 70-94%, white 50-69%; hidden below 50% and at the root
support <- suppressWarnings(as.numeric(tree$node.label))
node_bg <- ifelse(is.na(support) | support < 50, NA,
                  ifelse(support >= 95, "black",
                         ifelse(support >= 70, "grey60", "white")))
# bootstrap support: hide the root (set by the outgroup) and values below 50%
support <- suppressWarnings(as.numeric(tree$node.label))
support_text <- ifelse(is.na(support) | support < 50, "", support)
support_text[1] <- ""

plot_tree <- function() {
  layout(matrix(1:2, ncol = 1), heights = c(9, 1))   # more space for the tree, less for the legend
  
  # tree panel
  par(mar = c(2, 1, 1, 1), xpd = NA)
  plot(tree_plot, tip.color = tip_cols, font = tip_fonts, cex = 0.75,
       label.offset = 0.01, underscore = TRUE)
  # bootstrap values with a white background so they don't sit on branch lines
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)        # node positions from the plot just drawn
  node_ids <- (Ntip(tree_plot) + 1):(Ntip(tree_plot) + Nnode(tree_plot))
  show <- support_text != ""
  nx <- pp$xx[node_ids][show]
  ny <- pp$yy[node_ids][show]
  lab <- support_text[show]
  w <- strwidth(lab, cex = 0.55)
  h <- strheight(lab, cex = 0.55)
  rect(nx - 1.15 * w, ny + 0.2 * h, nx - 0.05 * w, ny + 1.4 * h,
       col = "white", border = NA)                             # white box behind each number
  text(nx, ny, lab, adj = c(1.1, -0.4), cex = 0.55)            # number on top
  add.scale.bar(x = 0, y = 0, cex = 0.6)
  
  # legend panel
  par(mar = c(0, 1, 0, 1))
  plot.new()
  legend("center", legend = legend_text, text.col = group_cols,
         ncol = 2, bty = "n", cex = 0.75)
  
  layout(1)
}

plot_tree()

graphics.off()   # closes any device left open, so the PNG isn't locked
png(here("figures", "fig3_ml_tree.png"), width = 9, height = 10, units = "in", res = 300)
plot_tree()
dev.off()

pdf(here("figures", "fig3_ml_tree.pdf"), width = 9, height = 10)
plot_tree()
dev.off()

svg(here("figures", "fig3_ml_tree.svg"), width = 6.3, height = 8)
plot_tree()
dev.off()

# ---- 9. Record package versions ---------------------------------------------

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_R.txt"))