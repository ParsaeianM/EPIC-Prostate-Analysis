# =============================================================================
# Bayesian Network Analysis of Protein Networks in Prostate Cancer
# Study:   EPIC (European Prospective Investigation into Cancer and Nutrition)
# Group:   Cases vs Controls | Follow-up > 7 years | Significance threshold: 0.01
# Purpose: Learn Bayesian network structures for prostate cancer cases and
#          controls, compute edge strengths, filter to first-order neighbourhood
#          of key proteins, and export node/edge data and differential degree
#          analysis as CSV files.
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Setup: libraries and paths
# -----------------------------------------------------------------------------

rm(list = ls())

libs <- c(
  "data.table", "dplyr",
  "igraph", "bnlearn", "Hmisc", "MASS"
)
lapply(libs, require, character.only = TRUE)

# !! Update this path to your local working directory before running !!
wd <- "path-to-output"
setwd(wd)

# Load pre-processed workspace (contains: comb_dat_complete, co_vars, pr_sig)
load("load-the-data.RData")

# Proteins of primary interest
main_proteins <- c("IL15", "FLT3LG", "CKAP4", "PGF", "TNFRSF11A", "BCL2L11")

# First-order neighbourhood proteins to retain after sparsification
# (union of main proteins and their direct neighbours identified from the network)
target_proteins <- unique(c(
  main_proteins,
  "AGRN", "CD79B", "CLEC4A", "COLEC12", "FSTL3", "GZMA",
  "IFNG", "LGALS9", "LIFR"
))


# =============================================================================
# HELPER FUNCTION: run_bn_analysis()
#
# Runs the full Bayesian network pipeline for one group (cases or controls):
#   1. Learn network structure via Hill-Climbing (HC)
#   2. Compute arc strengths
#   3. Fit BN and convert to igraph
#   4. Bin edge strengths into quintiles
#   5. Remove covariate nodes (age, BMI)
#   6. Sparsify by dropping weakest edges (quintiles 1-2)
#   7. Keep only target proteins (1st-order neighbourhood)
#   8. Compute node degree
#   9. Export node and edge tables as CSV
#
# Arguments:
#   dt_subset     - data.frame of selected variables for the group
#   target_nodes  - character vector of protein names to retain
#   group_label   - short string used in output file names ("case" / "control")
#
# Returns a named list:
#   $ig       - final filtered igraph object
#   $hc       - learned bn structure (bnlearn)
#   $edge_df  - data.frame of edges with strength attributes
#   $node_df  - data.frame of nodes with degree attributes
# =============================================================================

run_bn_analysis <- function(dt_subset,
                            target_nodes,
                            group_label) {
  
  cat("\n========================================\n")
  cat("Running BN analysis for group:", group_label, "\n")
  cat("========================================\n")
  
  # -------------------------------------------------------------------
  # 1. Learn network structure
  # -------------------------------------------------------------------
  hc_net   <- hc(dt_subset)
  cat("Nodes in learned network:", nnodes(hc_net), "\n")
  cat("Arcs  in learned network:", narcs(hc_net),  "\n")
  
  # -------------------------------------------------------------------
  # 2. Compute arc strengths (log-likelihood score)
  # -------------------------------------------------------------------
  strength <- arc.strength(x = hc_net, data = dt_subset)
  v_edges  <- paste0(strength[, "from"], "~", strength[, "to"])
  e_width  <- abs(strength$strength)
  names(e_width) <- v_edges
  
  cat("Arc strength summary:\n")
  print(summary(strength$strength))
  
  # -------------------------------------------------------------------
  # 3. Fit BN and convert to igraph
  # -------------------------------------------------------------------
  fitted_bn  <- bn.fit(hc_net, data = dt_subset)
  ig         <- as.igraph(fitted_bn)
  V(ig)$name <- toupper(V(ig)$name)
  
  # Attach raw strength to edges
  E(ig)$strength <- e_width
  
  # -------------------------------------------------------------------
  # 4. Bin edge strength into 5 quintiles
  # -------------------------------------------------------------------
  E(ig)$q_str <- cut2(e_width, g = 5)
  lvls        <- levels(E(ig)$q_str)
  
  E(ig)$num_str <- case_when(
    E(ig)$q_str == lvls[1] ~ 1,
    E(ig)$q_str == lvls[2] ~ 2,
    E(ig)$q_str == lvls[3] ~ 3,
    E(ig)$q_str == lvls[4] ~ 4,
    E(ig)$q_str == lvls[5] ~ 5
  )
  E(ig)$fct_str <- factor(E(ig)$num_str, levels = 1:5, labels = lvls)
  
  cat("\nEdge strength quintile distribution:\n")
  print(table(E(ig)$num_str))
  
  # -------------------------------------------------------------------
  # 5. Remove covariate nodes (positions 1 & 2 = age + BMI)
  # -------------------------------------------------------------------
  ig <- delete_vertices(ig, c(1, 2))
  
  # -------------------------------------------------------------------
  # 6. Sparsify: drop weakest edges (quintiles 1 and 2)
  # -------------------------------------------------------------------
  n_before <- ecount(ig)
  ig       <- delete_edges(ig, which(E(ig)$num_str <= 2))
  cat("\nEdges removed by sparsification:", n_before - ecount(ig), "\n")
  cat("Edges remaining:", ecount(ig), "\n")
  
  # -------------------------------------------------------------------
  # 7. Keep only target proteins (1st-order neighbourhood)
  # -------------------------------------------------------------------
  drop_idx <- which(!(V(ig)$name %in% target_nodes))
  ig       <- delete_vertices(ig, drop_idx)
  cat("Nodes after neighbourhood filter:", vcount(ig), "\n")
  
  # -------------------------------------------------------------------
  # 8. Compute node degree
  # -------------------------------------------------------------------
  V(ig)$degree  <- igraph::degree(ig, v = V(ig))
  V(ig)$is_main <- V(ig)$name %in% main_proteins
  
  cat("\nNode degree summary:\n")
  print(summary(V(ig)$degree))
  
  # -------------------------------------------------------------------
  # 9. Export edge data as CSV
  # -------------------------------------------------------------------
  edge_list           <- as.data.frame(as_edgelist(ig), stringsAsFactors = FALSE)
  colnames(edge_list) <- c("from", "to")
  
  edge_df <- data.frame(
    from     = edge_list$from,
    to       = edge_list$to,
    strength = E(ig)$strength,
    num_str  = E(ig)$num_str,
    fct_str  = as.character(E(ig)$fct_str),
    stringsAsFactors = FALSE
  )
  
  edge_csv <- file.path(wd, paste0("edge_data_", group_label, "_01sig_sparse_order1.csv"))
  write.csv(edge_df, edge_csv, row.names = FALSE)
  cat("Edge data saved:", edge_csv, "\n")
  
  # -------------------------------------------------------------------
  # 10. Export node data as CSV
  # -------------------------------------------------------------------
  node_df <- data.frame(
    node_id  = V(ig)$name,
    degree   = V(ig)$degree,
    is_main  = V(ig)$is_main,
    stringsAsFactors = FALSE
  )
  
  node_csv <- file.path(wd, paste0("node_data_", group_label, "_01sig_sparse_order1.csv"))
  write.csv(node_df, node_csv, row.names = FALSE)
  cat("Node data saved:", node_csv, "\n")
  
  return(list(
    ig      = ig,
    hc      = hc_net,
    edge_df = edge_df,
    node_df = node_df
  ))
}


# =============================================================================
# 1. CASES ANALYSIS  (cc == 1)
# =============================================================================

dt_cases <- comb_dat_complete %>%
  filter(cc == 1) %>%
  dplyr::select(all_of(c(co_vars, pr_sig)))

cat("Cases dataset dimensions:", dim(dt_cases), "\n")

result_case <- run_bn_analysis(
  dt_subset    = dt_cases,
  target_nodes = target_proteins,
  group_label  = "case"
)

ig_case <- result_case$ig


# =============================================================================
# 2. CONTROLS ANALYSIS  (cc == 0)
# =============================================================================

dt_controls <- comb_dat_complete %>%
  filter(cc == 0) %>%
  dplyr::select(all_of(c(co_vars, pr_sig)))

cat("Controls dataset dimensions:", dim(dt_controls), "\n")

result_control <- run_bn_analysis(
  dt_subset    = dt_controls,
  target_nodes = target_proteins,
  group_label  = "control"
)

ig_control <- result_control$ig


# =============================================================================
# 3. DIFFERENTIAL DEGREE ANALYSIS  (Cases minus Controls)
#
# For each shared node:
#   diff_deg = degree(case) - degree(control)
#   > 0  Gain  : node has more connections in cases
#   = 0  No change
#   < 0  Loss  : node has fewer connections in cases
# =============================================================================

cat("\n========================================\n")
cat("Differential degree analysis\n")
cat("========================================\n")

# Identify nodes present in both networks
shared_nodes <- intersect(V(ig_case)$name, V(ig_control)$name)
cat("Shared nodes:", length(shared_nodes), "\n")

deg_case    <- igraph::degree(ig_case)[shared_nodes]
deg_control <- igraph::degree(ig_control)[shared_nodes]
diff_deg    <- deg_case - deg_control

# Categorise direction of change
diff_cat <- case_when(
  diff_deg < 0  ~ "Loss",
  diff_deg == 0 ~ "No change",
  diff_deg > 0  ~ "Gain"
)

cat("\nDifferential degree category counts:\n")
print(table(diff_cat))

# Build and save summary table
diff_table <- data.frame(
  protein        = shared_nodes,
  degree_case    = deg_case,
  degree_control = deg_control,
  diff_deg       = diff_deg,
  diff_category  = diff_cat,
  is_main        = shared_nodes %in% main_proteins,
  stringsAsFactors = FALSE
) %>% arrange(desc(abs(diff_deg)))

diff_csv <- file.path(wd, "differential_degree_analysis.csv")
fwrite(diff_table, diff_csv)
cat("Differential degree table saved:", diff_csv, "\n")

cat("\nTop proteins by absolute differential degree:\n")
print(head(diff_table, 10))


# =============================================================================
# 4. SESSION INFO  (for reproducibility)
# =============================================================================

cat("\n--- Session Info ---\n")
sessionInfo()
