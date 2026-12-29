
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(jsonlite)
})

set.seed(20260824)

# ============================================================
# 0. Directories and parameters
# ============================================================

root <- normalizePath(".", winslash = "/", mustWork = TRUE)

res_dir <- file.path(root, "analysis", "results")
tab_dir <- file.path(res_dir, "tables", "cell_communication")
fig_dir <- file.path(res_dir, "figures", "cell_communication")
prov_dir <- file.path(res_dir, "provenance")

dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(prov_dir, recursive = TRUE, showWarnings = FALSE)

input_file <- file.path(
  root,
  "group_level_all_cell_dialogue_lr_scores.tsv.gz"
)

groups_use <- c("M", "AM")
directions_use <- c("incoming", "outgoing")

nmf_rank <- 4L
nmf_starts <- 30L
nmf_max_iter <- 2500L
nmf_tol <- 1e-9
top_n_signals <- 20L

seed_map <- list(
  incoming_M = 202608240L,
  incoming_AM = 202608241L,
  outgoing_M = 202608242L,
  outgoing_AM = 202608243L
)

# ============================================================
# 1. Read and filter communication data
# ============================================================

comm <- as.data.table(
  read.delim(
    gzfile(input_file),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
)

required_columns <- c(
  "group",
  "source",
  "target",
  "interaction_id",
  "median_lr_score",
  "classification"
)

missing_columns <- setdiff(required_columns, names(comm))

if (length(missing_columns) > 0L) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

comm <- comm[
  group %in% groups_use &
    is.finite(median_lr_score) &
    median_lr_score > 0 &
    !is.na(classification) &
    nzchar(trimws(classification)) &
    !is.na(source) &
    nzchar(trimws(source)) &
    !is.na(target) &
    nzchar(trimws(target))
]

if (nrow(comm) == 0L) {
  stop("No valid communication records after filtering.")
}

# ============================================================
# 2. Signaling family abbreviations
# ============================================================

signal_abbreviations <- c(
  "Chemokines" = "CHEMOKINE",
  "Ephrin" = "EPHRIN",
  "Notch" = "NOTCH",
  "Tumor necrosis factor" = "TNF",
  "Fibroblast growth factor" = "FGF",
  "Vascular endothelial growth factor" = "VEGF",
  "Epidermal growth factor" = "EGF",
  "Platelet-derived growth factor" = "PDGF",
  "Insulin-like growth factor" = "IGF",
  "Transforming growth factor" = "TGF",
  "Amyloid-beta precursor protein" = "APP",
  "Amyloid-like protein" = "APLP",
  "Colony-Stimulating factor" = "CSF",
  "Semaphorin" = "SEMA",
  "Complement" = "COMPLEMENT",
  "Interleukin" = "IL",
  "Fibronectin" = "FN1",
  "Collagen/Integrin" = "COL/INTEGRIN",
  "Nectin" = "NECTIN",
  "Cadherin" = "CDH",
  "ICAM" = "ICAM",
  "Selectin" = "SELECTIN",
  "Galectin" = "GALECTIN",
  "Plasminogen Activator" = "PLAU",
  "Growth arrest" = "GAS",
  "R-spondin" = "RSPO",
  "Neuregulin" = "NRG",
  "Pro-neuregulin" = "NRG",
  "Neurotrophin" = "NTF",
  "Beta-nerve growth factor" = "NGF",
  "Brain-derived neurotrophic factor" = "BDNF",
  "SLIT and NTRK-like protein" = "SLITRK",
  "Leucine Rich Repeat And Fibronectin" = "LRFN",
  "Leucine-Rich Repeat Transmembrane Neuronal Protein" = "LRRTM",
  "Sclerostin domain-containing protein" = "SOSTDC",
  "Thrombospondin precursor" = "THBS",
  "Ectonucleoside" = "ECTO-NUC",
  "Placenta growth factor" = "PGF",
  "Insulin-like precursor" = "INS",
  "Pituitary adenylate" = "PACAP",
  "Pro-glucagon precursor" = "GCG",
  "Proopiomelanocortin" = "POMC",
  "Neuropeptide precursor" = "NP",
  "Parathyroid hormone" = "PTH",
  "Corticotropin-releasing factor" = "CRH",
  "Growth hormone-releasing hormone" = "GHRH",
  "Cholecystokinin" = "CCK",
  "Progonadoliberin" = "GNRH",
  "Lipoxin/Leukotriene" = "LIPOXIN/LT",
  "Urocortin/Urotensin" = "UCN/UTS",
  "Thy1" = "THY1",
  "antigen THY1" = "THY1",
  "Retinoid acid" = "RETINOID"
)

short_signal <- function(x) {
  
  y <- sub("^Signaling by ", "", x)
  y <- sub("^Adhesion by ", "", y)
  
  mapped <- unname(signal_abbreviations[y])
  
  mapped[is.na(mapped)] <- toupper(y[is.na(mapped)])
  
  mapped
}

comm[, signal_family := short_signal(classification)]

# Save classification mapping

classification_map <- unique(
  comm[, .(classification, signal_family)]
)

setorder(
  classification_map,
  signal_family,
  classification
)

fwrite(
  classification_map,
  file.path(
    tab_dir,
    "communication_signal_classification_map.tsv"
  ),
  sep = "\t"
)

# ============================================================
# 3. Construct incoming and outgoing communication matrices
# ============================================================

# Incoming:
# All sender cell types -> target cell
incoming_full <- comm[
  ,
  .(
    communication_strength = sum(median_lr_score),
    contributing_lr_pairs = uniqueN(interaction_id),
    contributing_cells = uniqueN(source)
  ),
  by = .(
    group,
    cell = target,
    signal_family
  )
]

incoming_full[, direction := "incoming"]

# Outgoing:
# Source cell -> all receiver cell types
outgoing_full <- comm[
  ,
  .(
    communication_strength = sum(median_lr_score),
    contributing_lr_pairs = uniqueN(interaction_id),
    contributing_cells = uniqueN(target)
  ),
  by = .(
    group,
    cell = source,
    signal_family
  )
]

outgoing_full[, direction := "outgoing"]

# Combine

communication_full <- rbindlist(
  list(incoming_full, outgoing_full),
  use.names = TRUE
)

setorder(
  communication_full,
  direction,
  group,
  cell,
  -communication_strength
)

fwrite(
  communication_full,
  file.path(
    tab_dir,
    "communication_direction_signal_strengths.tsv"
  ),
  sep = "\t"
)

# Save direction-specific full tables

fwrite(
  incoming_full,
  file.path(
    tab_dir,
    "incoming_target_signal_strengths.tsv"
  ),
  sep = "\t"
)

fwrite(
  outgoing_full,
  file.path(
    tab_dir,
    "outgoing_source_signal_strengths.tsv"
  ),
  sep = "\t"
)

# ============================================================
# 4. Non-negative matrix factorization
# ============================================================

nmf_mu <- function(
    x,
    rank = 4L,
    starts = 30L,
    max_iter = 2500L,
    tol = 1e-9,
    seed = 1L
) {
  
  stopifnot(
    all(is.finite(x)),
    all(x >= 0),
    sum(x) > 0,
    nrow(x) >= rank,
    ncol(x) >= rank
  )
  
  eps <- 1e-12
  
  best <- NULL
  best_loss <- Inf
  best_iter <- NA_integer_
  
  for (run in seq_len(starts)) {
    
    set.seed(seed + run)
    
    w <- matrix(
      runif(nrow(x) * rank, 0.2, 1),
      nrow(x),
      rank
    )
    
    h <- matrix(
      runif(rank * ncol(x), 0.2, 1),
      rank,
      ncol(x)
    )
    
    previous_loss <- Inf
    converged_iter <- max_iter
    
    for (iter in seq_len(max_iter)) {
      
      # Update H
      
      h <- h * (
        crossprod(w, x) /
          (crossprod(w, w) %*% h + eps)
      )
      
      # Update W
      
      w <- w * (
        (x %*% t(h)) /
          (w %*% (h %*% t(h)) + eps)
      )
      
      # Convergence check
      
      if (iter %% 25L == 0L) {
        
        loss <- sum((x - w %*% h)^2)
        
        if (
          is.finite(previous_loss) &&
          abs(previous_loss - loss) /
          (previous_loss + eps) < tol
        ) {
          
          converged_iter <- iter
          break
        }
        
        previous_loss <- loss
      }
    }
    
    loss <- sum((x - w %*% h)^2)
    
    if (loss < best_loss) {
      
      best_loss <- loss
      
      best <- list(
        w = w,
        h = h
      )
      
      best_iter <- converged_iter
    }
  }
  
  # Normalize W and transfer scale to H
  
  column_scale <- colSums(best$w)
  
  w <- sweep(
    best$w,
    2,
    column_scale,
    "/"
  )
  
  h <- best$h * column_scale
  
  # Order patterns by total contribution
  
  pattern_order <- order(
    rowSums(h),
    decreasing = TRUE
  )
  
  w <- w[, pattern_order, drop = FALSE]
  h <- h[pattern_order, , drop = FALSE]
  
  reconstructed <- w %*% h
  
  list(
    w = w,
    h = h,
    rss = sum((x - reconstructed)^2),
    relative_error = sqrt(
      sum((x - reconstructed)^2) / sum(x^2)
    ),
    iterations = best_iter
  )
}

# ============================================================
# 5. River plot geometry
# ============================================================

make_nodes <- function(
    weights,
    order_levels,
    gap,
    scale
) {
  
  dt <- data.table(
    node = names(weights),
    weight = as.numeric(weights)
  )
  
  dt[, node_order := match(node, order_levels)]
  
  setorder(dt, node_order)
  
  used <- sum(dt$weight * scale) +
    gap * max(0, nrow(dt) - 1L)
  
  cursor <- 0.5 + used / 2
  
  dt[, `:=`(
    ymin = NA_real_,
    ymax = NA_real_
  )]
  
  for (i in seq_len(nrow(dt))) {
    
    dt$ymax[i] <- cursor
    
    dt$ymin[i] <- cursor -
      dt$weight[i] * scale
    
    cursor <- dt$ymin[i] - gap
  }
  
  dt
}

make_flow_geometry <- function(
    flows,
    source_nodes,
    target_nodes,
    source_col,
    target_col,
    pattern_col,
    x0,
    x1,
    gap_source,
    gap_target
) {
  
  f <- flows[
    ,
    .(
      source_node = get(source_col),
      target_node = get(target_col),
      pattern = get(pattern_col),
      weight = weight
    )
  ]
  
  f[, flow_id := seq_len(.N)]
  
  total_weight <- sum(f$weight)
  
  if (total_weight <= 0) {
    stop("Flow weight must be positive.")
  }
  
  source_scale <- (
    1 - gap_source * max(0, nrow(source_nodes) - 1L)
  ) / total_weight
  
  target_scale <- (
    1 - gap_target * max(0, nrow(target_nodes) - 1L)
  ) / total_weight
  
  scale <- min(source_scale, target_scale)
  
  source_nodes <- make_nodes(
    setNames(
      source_nodes$weight,
      source_nodes$node
    ),
    source_nodes$node,
    gap_source,
    scale
  )
  
  target_nodes <- make_nodes(
    setNames(
      target_nodes$weight,
      target_nodes$node
    ),
    target_nodes$node,
    gap_target,
    scale
  )
  
  source_nodes[, node_order := seq_len(.N)]
  target_nodes[, node_order := seq_len(.N)]
  
  f[
    ,
    source_order := source_nodes$node_order[
      match(source_node, source_nodes$node)
    ]
  ]
  
  f[
    ,
    target_order := target_nodes$node_order[
      match(target_node, target_nodes$node)
    ]
  ]
  
  if (anyNA(f$source_order) || anyNA(f$target_order)) {
    stop("Unmatched source or target nodes in river plot.")
  }
  
  # Source-side flow positions
  
  setorder(
    f,
    source_order,
    target_order,
    pattern
  )
  
  f[
    ,
    source_before := shift(
      cumsum(weight),
      fill = 0
    ),
    by = source_node
  ]
  
  f[
    ,
    source_ymax := source_nodes$ymax[
      match(source_node, source_nodes$node)
    ] - source_before * scale
  ]
  
  f[
    ,
    source_ymin := source_ymax - weight * scale
  ]
  
  # Target-side flow positions
  
  setorder(
    f,
    target_order,
    source_order,
    pattern
  )
  
  f[
    ,
    target_before := shift(
      cumsum(weight),
      fill = 0
    ),
    by = target_node
  ]
  
  f[
    ,
    target_ymax := target_nodes$ymax[
      match(target_node, target_nodes$node)
    ] - target_before * scale
  ]
  
  f[
    ,
    target_ymin := target_ymax - weight * scale
  ]
  
  # Curved flow polygons
  
  curve_points <- 70L
  
  polygons <- rbindlist(
    lapply(seq_len(nrow(f)), function(i) {
      
      t <- seq(
        0,
        1,
        length.out = curve_points
      )
      
      smooth <- 3 * t^2 - 2 * t^3
      
      x <- x0 + (x1 - x0) * t
      
      top <- f$source_ymax[i] +
        (f$target_ymax[i] - f$source_ymax[i]) * smooth
      
      bottom <- f$source_ymin[i] +
        (f$target_ymin[i] - f$source_ymin[i]) * smooth
      
      data.table(
        flow_id = paste0(x0, "_", f$flow_id[i]),
        pattern = f$pattern[i],
        x = c(x, rev(x)),
        y = c(top, rev(bottom))
      )
    })
  )
  
  list(
    polygons = polygons,
    source_nodes = source_nodes,
    target_nodes = target_nodes
  )
}

# ============================================================
# 6. River plot function
# ============================================================

plot_river <- function(
    group_name,
    cell_flows,
    signal_flows,
    output_stem,
    direction
) {
  
  pattern_levels <- paste(
    "Pattern",
    seq_len(nmf_rank)
  )
  
  pattern_colors <- c(
    "Pattern 1" = "#F4C91B",
    "Pattern 2" = "#65AE8A",
    "Pattern 3" = "#2F79B7",
    "Pattern 4" = "#D96292"
  )
  
  reference_cell_palette <- c(
    "B_cell" = "#2AA1BF",
    "Fibroblast" = "#8FC06A",
    "Pericyte" = "#6A1326",
    "Cycling_immune" = "#B8A7A5",
    "Dendritic_cell" = "#686BA8",
    "Mast_cell" = "#DFA9AE",
    "Endothelial" = "#65AE8A",
    "Macrophage" = "#F4C91B",
    "Monocyte" = "#FFD23B",
    "Neutrophil" = "#D96292",
    "Plasma_cell" = "#E6B916",
    "Epithelial" = "#2F79B7",
    "NK_ILC" = "#C44950",
    "T_cell" = "#FF792E",
    "Smooth_muscle" = "#F1D594",
    "ILC" = "#79B9A6"
  )
  
  # ----------------------------------------------------------
  # Cell nodes
  # ----------------------------------------------------------
  
  cell_weights <- cell_flows[
    ,
    .(weight = sum(weight)),
    by = cell
  ]
  
  setorder(
    cell_weights,
    -weight,
    cell
  )
  
  cell_nodes <- data.table(
    node = cell_weights$cell,
    weight = cell_weights$weight
  )
  
  # ----------------------------------------------------------
  # Left pattern nodes
  # ----------------------------------------------------------
  
  pattern_weights_left <- cell_flows[
    ,
    .(weight = sum(weight)),
    by = pattern
  ]
  
  pattern_weights_left[
    ,
    pattern := factor(
      pattern,
      levels = pattern_levels
    )
  ]
  
  setorder(
    pattern_weights_left,
    pattern
  )
  
  pattern_nodes_left <- data.table(
    node = as.character(pattern_weights_left$pattern),
    weight = pattern_weights_left$weight
  )
  
  # ----------------------------------------------------------
  # Right pattern nodes
  # ----------------------------------------------------------
  
  pattern_weights_right <- signal_flows[
    ,
    .(weight = sum(weight)),
    by = pattern
  ]
  
  pattern_weights_right[
    ,
    pattern := factor(
      pattern,
      levels = pattern_levels
    )
  ]
  
  setorder(
    pattern_weights_right,
    pattern
  )
  
  pattern_nodes_right <- data.table(
    node = as.character(pattern_weights_right$pattern),
    weight = pattern_weights_right$weight
  )
  
  # ----------------------------------------------------------
  # Signaling nodes
  # ----------------------------------------------------------
  
  signal_weights <- signal_flows[
    ,
    .(weight = sum(weight)),
    by = signal
  ]
  
  setorder(
    signal_weights,
    -weight,
    signal
  )
  
  signal_nodes <- data.table(
    node = signal_weights$signal,
    weight = signal_weights$weight
  )
  
  # ----------------------------------------------------------
  # Construct left and right flows
  # ----------------------------------------------------------
  
  left <- make_flow_geometry(
    cell_flows,
    cell_nodes,
    pattern_nodes_left,
    "cell",
    "pattern",
    "pattern",
    0,
    1,
    gap_source = 0.006,
    gap_target = 0.018
  )
  
  right <- make_flow_geometry(
    signal_flows,
    pattern_nodes_right,
    signal_nodes,
    "pattern",
    "signal",
    "pattern",
    2.15,
    3.15,
    gap_source = 0.018,
    gap_target = 0.004
  )
  
  # ----------------------------------------------------------
  # Cell colors
  # ----------------------------------------------------------
  
  cell_palette <- reference_cell_palette[
    left$source_nodes$node
  ]
  
  names(cell_palette) <- left$source_nodes$node
  
  if (anyNA(cell_palette)) {
    
    missing_nodes <- names(cell_palette)[
      is.na(cell_palette)
    ]
    
    cell_palette[missing_nodes] <- grDevices::hcl.colors(
      length(missing_nodes),
      palette = "Dynamic"
    )
  }
  
  # ----------------------------------------------------------
  # Node rectangles
  # ----------------------------------------------------------
  
  node_rect <- function(nodes, x, type) {
    
    copy(nodes)[
      ,
      `:=`(
        xmin = x - 0.16,
        xmax = x + 0.16,
        x = x,
        type = type
      )
    ]
  }
  
  cells_rect <- node_rect(
    left$source_nodes,
    0,
    "cell"
  )
  
  pleft_rect <- node_rect(
    left$target_nodes,
    1,
    "pattern"
  )
  
  pright_rect <- node_rect(
    right$source_nodes,
    2.15,
    "pattern"
  )
  
  signal_rect <- node_rect(
    right$target_nodes,
    3.15,
    "signal"
  )
  
  cells_rect[, fill := cell_palette[node]]
  pleft_rect[, fill := pattern_colors[node]]
  pright_rect[, fill := pattern_colors[node]]
  signal_rect[, fill := "#B8B8B8"]
  
  nodes <- rbindlist(
    list(
      cells_rect,
      pleft_rect,
      pright_rect,
      signal_rect
    ),
    fill = TRUE
  )
  
  # ----------------------------------------------------------
  # Polygon fill colors
  # ----------------------------------------------------------
  
  polygons <- rbindlist(
    list(
      left$polygons,
      right$polygons
    )
  )
  
  polygons[
    ,
    fill := unname(pattern_colors[as.character(pattern)])
  ]
  
  # ----------------------------------------------------------
  # Plot
  # ----------------------------------------------------------
  
  p <- ggplot() +
    
    geom_polygon(
      data = polygons,
      aes(
        x = x,
        y = y,
        group = flow_id,
        fill = fill
      ),
      alpha = 0.48,
      colour = NA
    ) +
    
    scale_fill_identity() +
    
    geom_rect(
      data = nodes,
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        fill = fill
      ),
      colour = "#575757",
      linewidth = 0.35
    ) +
    
    geom_text(
      data = cells_rect,
      aes(
        x = x,
        y = (ymin + ymax) / 2,
        label = node
      ),
      size = 3.0,
      lineheight = 0.88
    ) +
    
    geom_text(
      data = rbindlist(
        list(pleft_rect, pright_rect)
      ),
      aes(
        x = x,
        y = (ymin + ymax) / 2,
        label = node
      ),
      size = 3.1
    ) +
    
    geom_text(
      data = signal_rect,
      aes(
        x = x,
        y = (ymin + ymax) / 2,
        label = node
      ),
      size = 2.45,
      lineheight = 0.84
    ) +
    
    annotate(
      "text",
      x = c(0, 1, 2.15, 3.15),
      y = -0.055,
      label = c(
        ifelse(
          direction == "incoming",
          "Target cell groups",
          "Source cell groups"
        ),
        "Patterns",
        "Patterns",
        "Signaling"
      ),
      size = 4.2,
      colour = "#333333"
    ) +
    
    coord_cartesian(
      xlim = c(-0.58, 3.7),
      ylim = c(-0.075, 1.04),
      clip = "off"
    ) +
    
    labs(
      title = paste0(
        toupper(direction),
        " communication patterns - ",
        group_name
      ),
      subtitle = paste0(
        "Four-pattern NMF of sample-median ligand-receptor scores; ",
        direction,
        " communication strength"
      )
    ) +
    
    theme_void(base_size = 11) +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 18,
        margin = margin(b = 7)
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 9.5,
        colour = "#555555",
        margin = margin(b = 14)
      ),
      plot.margin = margin(20, 24, 34, 24),
      plot.background = element_rect(
        fill = "white",
        colour = NA
      ),
      panel.background = element_rect(
        fill = "white",
        colour = NA
      )
    )
  
  # Save PNG and PDF
  
  ggsave(
    file.path(
      fig_dir,
      paste0(output_stem, ".png")
    ),
    p,
    width = 14,
    height = 16,
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    file.path(
      fig_dir,
      paste0(output_stem, ".pdf")
    ),
    p,
    width = 14,
    height = 16,
    bg = "white"
  )
  
  invisible(p)
}

# ============================================================
# 7. Run NMF for incoming and outgoing
# ============================================================

cell_output <- list()
signal_output <- list()
summary_output <- list()
top_output <- list()

for (direction in directions_use) {
  
  for (group_name in groups_use) {
    
    message(
      "\n========================================\n",
      "Direction: ", direction, "\n",
      "Group: ", group_name, "\n",
      "========================================"
    )
    
    # --------------------------------------------------------
    # 7.1 Select current direction and group
    # --------------------------------------------------------
    
    current_direction <- direction
current_group <- group_name

group_dt <- communication_full[
  get("direction") == current_direction &
    get("group") == current_group
]
    
    if (nrow(group_dt) == 0L) {
      stop(
        "No communication records for ",
        direction, " / ", group_name
      )
    }
    
    # --------------------------------------------------------
    # 7.2 Select top 20 signaling families
    # --------------------------------------------------------
    
    signal_totals <- group_dt[
      ,
      .(
        total_strength = sum(communication_strength)
      ),
      by = signal_family
    ]
    
    setorder(
      signal_totals,
      -total_strength,
      signal_family
    )
    
    top_signals <- head(
      signal_totals$signal_family,
      top_n_signals
    )
    
    group_dt[
      ,
      signal_plot := fifelse(
        signal_family %in% top_signals,
        signal_family,
        "OTHER"
      )
    ]
    
    # --------------------------------------------------------
    # 7.3 Construct cell x signaling matrix
    # --------------------------------------------------------
    
    plot_dt <- group_dt[
      ,
      .(
        communication_strength = sum(
          communication_strength
        )
      ),
      by = .(
        cell,
        signal_plot
      )
    ]
    
    wide <- dcast(
      plot_dt,
      cell ~ signal_plot,
      value.var = "communication_strength",
      fill = 0
    )
    
    cell_names <- wide$cell
    
    signal_names <- setdiff(
      names(wide),
      "cell"
    )
    
    x_raw <- as.matrix(
      wide[, ..signal_names]
    )
    
    storage.mode(x_raw) <- "double"
    
    rownames(x_raw) <- cell_names
    
    if (
      nrow(x_raw) < nmf_rank ||
      ncol(x_raw) < nmf_rank
    ) {
      
      stop(
        "Insufficient matrix dimensions for ",
        nmf_rank,
        "-pattern NMF: ",
        direction, " / ", group_name,
        ". Matrix dimensions: ",
        nrow(x_raw), " x ", ncol(x_raw)
      )
    }
    
    if (sum(x_raw) <= 0) {
      stop("Input matrix has zero total strength.")
    }
    
    # Normalize matrix
    
    x <- x_raw / sum(x_raw)
    
    # --------------------------------------------------------
    # 7.4 Run NMF
    # --------------------------------------------------------
    
    current_seed <- seed_map[[
      paste(direction, group_name, sep = "_")
    ]]
    
    fit <- nmf_mu(
      x,
      rank = nmf_rank,
      starts = nmf_starts,
      max_iter = nmf_max_iter,
      tol = nmf_tol,
      seed = current_seed
    )
    
    pattern_names <- paste(
      "Pattern",
      seq_len(nmf_rank)
    )
    
    colnames(fit$w) <- pattern_names
    rownames(fit$h) <- pattern_names
    
    rownames(fit$w) <- rownames(x)
    colnames(fit$h) <- colnames(x)
    
    # --------------------------------------------------------
    # 7.5 Pattern mass
    # --------------------------------------------------------
    
    pattern_mass <- rowSums(fit$h)
    
    # --------------------------------------------------------
    # 7.6 Cell contributions
    # --------------------------------------------------------
    
    cell_flows <- rbindlist(
      lapply(seq_len(nmf_rank), function(k) {
        
        data.table(
          direction = direction,
          group = group_name,
          cell = rownames(fit$w),
          pattern = pattern_names[k],
          weight = fit$w[, k] * pattern_mass[k]
        )
      })
    )
    
    # --------------------------------------------------------
    # 7.7 Signaling contributions
    # --------------------------------------------------------
    
    signal_flows <- rbindlist(
      lapply(seq_len(nmf_rank), function(k) {
        
        data.table(
          direction = direction,
          group = group_name,
          pattern = pattern_names[k],
          signal = colnames(fit$h),
          weight = fit$h[k, ]
        )
      })
    )
    
    # --------------------------------------------------------
    # 7.8 Calculate contributions and proportions
    # --------------------------------------------------------
    
    total_mass <- sum(cell_flows$weight)
    
    if (total_mass <= 0) {
      stop("NMF reconstructed communication mass is zero.")
    }
    
    cell_flows[
      ,
      proportion_of_reconstructed_communication :=
        weight / total_mass
    ]
    
    signal_flows[
      ,
      proportion_of_reconstructed_communication :=
        weight / total_mass
    ]
    
    # Pattern-specific proportions
    
    cell_flows[
      ,
      proportion_within_pattern :=
        weight / sum(weight),
      by = pattern
    ]
    
    signal_flows[
      ,
      proportion_within_pattern :=
        weight / sum(weight),
      by = pattern
    ]
    
    # Ranking
    
    cell_flows[
      ,
      rank_within_pattern := frank(
        -weight,
        ties.method = "first"
      ),
      by = pattern
    ]
    
    signal_flows[
      ,
      rank_within_pattern := frank(
        -weight,
        ties.method = "first"
      ),
      by = pattern
    ]
    
    # --------------------------------------------------------
    # 7.9 Save cell and signal contributions
    # --------------------------------------------------------
    
    cell_output[[
      paste(direction, group_name, sep = "_")
    ]] <- cell_flows
    
    signal_output[[
      paste(direction, group_name, sep = "_")
    ]] <- signal_flows
    
    # --------------------------------------------------------
    # 7.10 Top contributors
    # --------------------------------------------------------
    
    top_cell <- cell_flows[
      rank_within_pattern <= 3L,
      .(
        direction,
        group,
        pattern,
        contribution_type = "cell",
        feature = cell,
        weight,
        proportion_of_reconstructed_communication,
        proportion_within_pattern,
        rank_within_pattern
      )
    ]
    
    top_signal <- signal_flows[
      rank_within_pattern <= 5L,
      .(
        direction,
        group,
        pattern,
        contribution_type = "signal_family",
        feature = signal,
        weight,
        proportion_of_reconstructed_communication,
        proportion_within_pattern,
        rank_within_pattern
      )
    ]
    
    top_output[[
      paste(direction, group_name, sep = "_")
    ]] <- rbindlist(
      list(top_cell, top_signal),
      use.names = TRUE
    )
    
    # --------------------------------------------------------
    # 7.11 NMF summary
    # --------------------------------------------------------
    
    summary_output[[
      paste(direction, group_name, sep = "_")
    ]] <- data.table(
      
      direction = direction,
      
      group = group_name,
      
      pattern_rank = nmf_rank,
      
      cell_types = nrow(x),
      
      signal_families_in_full_table =
        uniqueN(group_dt$signal_family),
      
      signal_families_shown =
        ncol(x),
      
      top_signal_families_retained =
        length(top_signals),
      
      other_category_present =
        "OTHER" %in% colnames(x),
      
      total_input_communication_strength =
        sum(x_raw),
      
      total_normalized_input_strength =
        sum(x),
      
      nmf_rss_on_normalized_matrix =
        fit$rss,
      
      nmf_relative_reconstruction_error =
        fit$relative_error,
      
      best_run_iterations =
        fit$iterations,
      
      nmf_starts =
        nmf_starts,
      
      nmf_max_iterations =
        nmf_max_iter,
      
      seed =
        current_seed
    )
    
    # --------------------------------------------------------
    # 7.12 Save direction-specific intermediate tables
    # --------------------------------------------------------
    
    fwrite(
      cell_flows,
      file.path(
        tab_dir,
        paste0(
          direction, "_", group_name,
          "_cell_contributions.tsv"
        )
      ),
      sep = "\t"
    )
    
    fwrite(
      signal_flows,
      file.path(
        tab_dir,
        paste0(
          direction, "_", group_name,
          "_signal_contributions.tsv"
        )
      ),
      sep = "\t"
    )
    
    # --------------------------------------------------------
    # 7.13 River plot
    # --------------------------------------------------------
    
    plot_river(
      group_name = group_name,
      cell_flows = cell_flows,
      signal_flows = signal_flows,
      output_stem = paste0(
        direction,
        "_communication_patterns_",
        group_name
      ),
      direction = direction
    )
    
    message(
      "Completed: ",
      direction,
      " / ",
      group_name,
      "\nRelative reconstruction error: ",
      signif(fit$relative_error, 4)
    )
  }
}

# ============================================================
# 8. Combine and save all results
# ============================================================

cell_result <- rbindlist(
  cell_output,
  use.names = TRUE
)

signal_result <- rbindlist(
  signal_output,
  use.names = TRUE
)

summary_result <- rbindlist(
  summary_output,
  use.names = TRUE
)

top_result <- rbindlist(
  top_output,
  use.names = TRUE
)

setorder(
  cell_result,
  direction,
  group,
  pattern,
  rank_within_pattern
)

setorder(
  signal_result,
  direction,
  group,
  pattern,
  rank_within_pattern
)

setorder(
  top_result,
  direction,
  group,
  pattern,
  contribution_type,
  rank_within_pattern
)

setorder(
  summary_result,
  direction,
  group
)

# All cell contributions

fwrite(
  cell_result,
  file.path(
    tab_dir,
    "communication_pattern_cell_contributions.tsv"
  ),
  sep = "\t"
)

# All signaling contributions

fwrite(
  signal_result,
  file.path(
    tab_dir,
    "communication_pattern_signaling_contributions.tsv"
  ),
  sep = "\t"
)

# All top contributors

fwrite(
  top_result,
  file.path(
    tab_dir,
    "communication_pattern_top_contributors.tsv"
  ),
  sep = "\t"
)

# NMF summary

fwrite(
  summary_result,
  file.path(
    tab_dir,
    "communication_pattern_nmf_summary.tsv"
  ),
  sep = "\t"
)

# ============================================================
# 9. Provenance
# ============================================================

status <- list(
  
  method = paste(
    "Independent four-pattern nonnegative matrix",
    "factorization of incoming and outgoing",
    "communication strengths"
  ),
  
  input = basename(input_file),
  
  included_groups = groups_use,
  
  healthy_included = FALSE,
  
  communication_directions = directions_use,
  
  incoming_definition =
    "Communication strength aggregated by target cell and signaling family across sender cell types",
  
  outgoing_definition =
    "Communication strength aggregated by source cell and signaling family across receiver cell types",
  
  source_aggregation =
    "Summed across sender or receiver cell types",
  
  signaling_definition =
    "CellPhoneDB classification",
  
  empty_classifications_excluded = TRUE,
  
  pattern_rank = nmf_rank,
  
  signaling_families_displayed =
    paste0(
      "Top ",
      top_n_signals,
      " plus OTHER per group and direction"
    ),
  
  sample_level_summary =
    "median_lr_score",
  
  nmf_starts = nmf_starts,
  
  nmf_max_iterations = nmf_max_iter,
  
  nmf_tolerance = nmf_tol,
  
  seeds = seed_map,
  
  result_tables = c(
    
    "communication_direction_signal_strengths.tsv",
    
    "incoming_target_signal_strengths.tsv",
    
    "outgoing_source_signal_strengths.tsv",
    
    "communication_pattern_cell_contributions.tsv",
    
    "communication_pattern_signaling_contributions.tsv",
    
    "communication_pattern_top_contributors.tsv",
    
    "communication_pattern_nmf_summary.tsv"
  ),
  
  figures = c(
    
    "incoming_communication_patterns_M.png",
    
    "incoming_communication_patterns_AM.png",
    
    "outgoing_communication_patterns_M.png",
    
    "outgoing_communication_patterns_AM.png",
    
    "incoming_communication_patterns_M.pdf",
    
    "incoming_communication_patterns_AM.pdf",
    
    "outgoing_communication_patterns_M.pdf",
    
    "outgoing_communication_patterns_AM.pdf"
  )
)

write_json(
  status,
  file.path(
    prov_dir,
    "09_incoming_outgoing_communication_patterns_status.json"
  ),
  pretty = TRUE,
  auto_unbox = TRUE
)

# ============================================================
# 10. Completion report
# ============================================================

message("\n========================================")
message("Incoming + Outgoing NMF analysis complete")
message("========================================")

message(
  "Directions: ",
  paste(directions_use, collapse = ", ")
)

message(
  "Groups: ",
  paste(groups_use, collapse = ", ")
)

message(
  "NMF rank: ",
  nmf_rank
)

message(
  "Total plots: ",
  length(directions_use) * length(groups_use) * 2L,
  " (PNG + PDF)"
)

message(
  "Tables saved to: ",
  tab_dir
)

message(
  "Figures saved to: ",
  fig_dir
)

message(
  "Provenance saved to: ",
  prov_dir
)

print(summary_result)

message("\nAll analyses finished successfully.")
