# One ggplot per file. Panel letters are used only in filenames.
cmp_theme <- function() {
  ggplot2::theme_minimal(base_size = 11, base_family = "sans") +
    ggplot2::theme(
      text = ggplot2::element_text(colour = "#192C3B"),
      axis.text = ggplot2::element_text(colour = "#233E50", size = 10),
      axis.title = ggplot2::element_text(size = 11),
      panel.grid.major = ggplot2::element_line(colour = "#DDE5EA", linewidth = .35),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(size = 14, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 10, colour = "#466173",
                                             margin = ggplot2::margin(b = 10)),
      plot.title.position = "plot", plot.margin = ggplot2::margin(12, 16, 10, 12),
      legend.position = "bottom", legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 10),
      legend.margin = ggplot2::margin(t = 2))
}

cmp_long <- function(z) {
  fields <- c("primary_rank", "count_rank", "enrichment_rank")
  methods <- c("PROMISE-miR", "Upregulated targets", "Enrichment")
  data.frame(miRNA = rep(sub("^hsa-", "", z$mirna), times = 3L),
             method = factor(rep(methods, each = nrow(z)), levels = methods),
             rank = unlist(z[fields], use.names = FALSE))
}

cmp_rank_plot <- function(z) {
  x <- cmp_long(head(z, 10L))
  x$miRNA <- factor(x$miRNA, levels = rev(unique(x$miRNA)))
  x$band <- cut(x$rank, c(0, 10, 25, 100, 500, Inf),
                labels = c("1-10", "11-25", "26-100", "101-500", ">500"))
  ggplot2::ggplot(x, ggplot2::aes(method, miRNA)) +
    ggplot2::geom_tile(ggplot2::aes(fill = band), width = .985, height = .95) +
    ggplot2::geom_text(ggplot2::aes(label = rank, colour = rank <= 25),
                       size = 3.55, fontface = "bold", show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "#112D42")) +
    ggplot2::scale_fill_manual(values = c("#154669","#256F91","#91BCCF","#C8DFE9","#EBF2F5"),
                               drop = FALSE) +
    ggplot2::scale_x_discrete(position = "top", expand = c(0, .5)) +
    ggplot2::scale_y_discrete(expand = c(0, .5)) +
    ggplot2::labs(title = paste(z$dataset[1], "candidate ranks across methods"),
                  subtitle = sprintf("Top %d by PROMISE-miR among %s ranked miRNAs",
                    nlevels(x$miRNA), format(nrow(z), big.mark = ",")), x = NULL, y = NULL) +
    cmp_theme() + ggplot2::theme(panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(face = "bold"),
      legend.key.size = grid::unit(10, "pt"))
}

cmp_overlap_plot <- function(ans) {
  x <- subset(ans$overlap, reference == "primary_rank")
  x$method[x$method == "Target count"] <- "Upregulated targets"
  x$series <- factor(paste(x$dataset, x$method, sep = " / "),
                     levels = unique(paste(x$dataset, x$method, sep = " / ")))
  cols <- c("#245C8D","#70A9C5","#B84634","#E69555")
  dodge <- ggplot2::position_dodge(width = .84)
  ggplot2::ggplot(x, ggplot2::aes(factor(k), overlap, fill = series)) +
    ggplot2::geom_col(width = .78, position = dodge) +
    ggplot2::geom_text(ggplot2::aes(label = overlap), vjust = -.45, size = 3.5,
                       colour = "#192C3B", position = dodge) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_y_continuous(limits = c(0, max(1, max(x$overlap)) * 1.14),
      expand = c(0,0), breaks = function(lim) {
        v <- pretty(lim, 5); v[v == floor(v)]
      }) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 2, byrow = TRUE)) +
    ggplot2::labs(title = "Shortlist overlap with PROMISE-miR",
      subtitle = "Each pair of methods selects the same number of miRNAs within a study.",
      x = "Number of miRNAs selected per method", y = "Shared miRNAs") +
    cmp_theme() + ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
}

cmp_focus_plot <- function(z, n) {
  long <- cmp_long(z)
  ids <- unique(long$miRNA)
  long$y <- length(ids) + 1 - match(long$miRNA, ids) +
    c(.22, 0, -.22)[as.integer(long$method)]
  ticks <- c(1, 5, 10, 25, 50, 100, 250, 500, 1000, 2500, 5000, 10000)
  ggplot2::ggplot(long, ggplot2::aes(x = rank, y = y, colour = method)) +
    ggplot2::geom_hline(yintercept = seq_along(ids) - .5, colour = "#DDE5EA") +
    ggplot2::geom_segment(ggplot2::aes(xend = 1, yend = y), linewidth = .6, alpha = .55) +
    ggplot2::geom_point(size = 2.9) +
    ggplot2::geom_text(ggplot2::aes(label = rank), hjust = 0, nudge_x = .075, size = 3.5,
                       fontface = "bold", show.legend = FALSE) +
    ggplot2::scale_x_log10(breaks = ticks[ticks <= n], limits = c(1, max(n, 2)),
                           expand = ggplot2::expansion(mult = c(.035, .13))) +
    ggplot2::scale_y_continuous(breaks = seq_along(ids), labels = rev(ids),
                               limits = c(.5, length(ids) + .5), expand = c(0,0)) +
    ggplot2::scale_colour_manual(values = c("#184F7A", "#B34530", "#007864")) +
    ggplot2::labs(title = paste("Selected", z$dataset[1], "miRNAs across methods"),
      subtitle = "Labels give exact ranks. Smaller values indicate higher priority.",
      x = "Rank (log scale)", y = NULL) +
    cmp_theme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(face = "bold"))
}

cmp_shift_plot <- function(ans, field, title) {
  z <- subset(ans$ranks, primary_rank <= 25L)
  z$alternative <- z[[field]]
  studies <- ans$dataset_summary$dataset
  z$dataset <- factor(z$dataset, levels = studies)
  cols <- setNames(c("#245F8F","#BE4834")[seq_along(studies)], studies)
  retained <- vapply(studies, function(ds) {
    r <- z$alternative[z$dataset == ds]
    sprintf("%s  (%d/%d retained)", ds, sum(r <= 25L), length(r))
  }, character(1))
  # Label each original leader, the largest absolute shift per study and
  # the selected validation candidates, without changing the other points.
  picked <- z$primary_rank == 1L
  for (ds in studies) {
    ix <- which(z$dataset == ds)
    change <- abs(z$alternative[ix] - z$primary_rank[ix])
    if (max(change) > 0) picked[ix[which.max(change)]] <- TRUE
  }
  if (NROW(ans$focus))
    picked <- picked | (z$dataset == ans$focus$dataset[1] & z$mirna_key %in% ans$focus$requested_key &
                         abs(z$alternative - z$primary_rank) >= 5L)
  z$label <- ifelse(picked, sub("^hsa-", "", z$mirna), "")
  cap <- max(z$primary_rank)
  ticks <- unique(c(1, seq_len(cap)[seq_len(cap) %% 5 == 0]))
  z$x <- z$primary_rank
  if (length(studies) == 2L) z$x <- z$x + c(-.22, .22)[as.integer(z$dataset)]
  p <- ggplot2::ggplot(z, ggplot2::aes(x, alternative, colour = dataset)) +
    ggplot2::geom_segment(data = data.frame(x = 1, y = 1, x2 = cap, y2 = cap),
      ggplot2::aes(x, y, xend = x2, yend = y2), inherit.aes = FALSE,
      linetype = "dashed", linewidth = .5, colour = "#647785") +
    ggplot2::geom_point(ggplot2::aes(shape = dataset), size = 2.65, alpha = .89) +
    ggrepel::geom_label_repel(ggplot2::aes(label = label), seed = 1301L, size = 3.15,
      label.size = 0, label.padding = grid::unit(.12, "lines"), fill = "white",
      min.segment.length = 0, segment.size = .32, box.padding = .42, point.padding = .45,
      max.overlaps = Inf, max.iter = 20000, max.time = Inf, show.legend = FALSE) +
    ggplot2::scale_x_continuous(breaks = ticks, expand = ggplot2::expansion(add = 1.45)) +
    ggplot2::scale_y_reverse(breaks = function(limits) {
      v <- pretty(limits, 6); v <- v[v > 1 & v == floor(v)]
      c(1, v)
    }, expand = ggplot2::expansion(mult = c(.12,.12), add = .5)) +
    ggplot2::scale_colour_manual(values = cols, labels = retained) +
    ggplot2::scale_shape_manual(values = c(16, 17), labels = retained) +
    ggplot2::labs(title = title,
      subtitle = sprintf("Original top %d per study. The dashed line marks unchanged ranks.", cap),
      x = "Original rank", y = "Rank after removal") + cmp_theme()
  p
}

cmp_plots <- function(ans) {
  plots <- list()
  meta <- ans$dataset_summary
  for (i in seq_len(nrow(meta))) {
    ds <- meta$dataset[i]
    key <- paste0("S9", meta$panel[i], "_rank_comparison_", diagnostic_slug(ds))
    plots[[key]] <- cmp_rank_plot(ans$ranks[ans$ranks$dataset == ds, ])
  }
  plots$S9C_shortlist_overlap <- cmp_overlap_plot(ans)
  if (NROW(ans$focus) && any(ans$focus$available)) {
    z <- ans$focus[ans$focus$available, ]
    plots$S9D_selected_candidates <- cmp_focus_plot(z, meta$ranked[match(z$dataset[1], meta$dataset)])
  }
  plots$S9E_tf_weighting <- cmp_shift_plot(ans, "no_tf_promotion_rank",
                                          "Ranks without extra transcription factor weighting")
  plots$S9F_functional_support <- cmp_shift_plot(ans, "no_support_bonus_rank",
                                                "Ranks without the functional evidence bonus")
  plots
}
