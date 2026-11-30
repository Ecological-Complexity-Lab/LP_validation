## ---------------------------------------------------------------------------
## Panel (a) of fig:main_accumulation_base, and the figure itself.
##
## The panel is the posterior in its simplest form, before either extension:
## binary evidence, one symmetric rate per source, uniform prior. The eight
## likelihoods of Eq. likelihood sum to one, so P(E) = 1/8 and the posterior
## equals the likelihood. It is the figure version of SI Table tab:worked and
## of the bar panel in the interactive guide, computed and coloured the same
## way.
##
## Running this script sources main_accumulation.R for its two panels and
## writes main_accumulation_base: (a) alone on the top row with its legend
## inside the panel, (b) and (c) below, keeping the shared legend they have in
## the two-panel figure. main_accumulation.R still writes that two-panel
## figure when it is run directly.
## ---------------------------------------------------------------------------

library(ggplot2)
library(patchwork)

## Figures are written to Bayesian_framework/bayesian_figures. Resolved here so
## the script works whether it is run from the project root or from inside
## Bayesian_framework/, and the folder is created if it is missing.
fig_dir <- if (dir.exists("Bayesian_framework"))
             file.path("Bayesian_framework", "bayesian_figures") else "bayesian_figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

## Carry the mismatch blocks in a legend, which sits in the empty lower right
## of the panel, or name them at the right of the panel instead.
BLOCK_LABELS <- FALSE

## Save the panel on its own rather than composing the figure.
STANDALONE <- FALSE

## ---- the simplest form ------------------------------------------------------
## One symmetric rate per source: a source errs at the same rate whichever way
## the error runs. eps_r is a single bit here, which is what panel (b) relaxes.
eps <- c(eY = 0.20, el = 0.30, er = 0.10)
E   <- c(1, 0, 1)        # predicted, unobserved locally, recorded in replicates

## eight categories as their error-free signatures (z_cY, z_cl, z_cr)
sig <- rbind(c(1,1,1), c(1,1,0), c(1,0,1), c(1,0,0),
             c(0,1,1), c(0,1,0), c(0,0,1), c(0,0,0))
rownames(sig) <- c("Recurrent", "Locally unique", "Possibly missing", "Phantom",
                   "Model-elusive", "Weakly-supported", "Locally absent",
                   "Possibly forbidden")

## Eq. likelihood: 1 - eps_d on each source whose signature matches the
## evidence, eps_d on each that differs. The prior is uniform, so it cancels
## in the normalisation; dividing by the sum keeps the step explicit for a
## prior that is not.
lik  <- apply(sig, 1, function(z) prod(ifelse(z == E, 1 - eps, eps)))
post <- lik / sum(lik)

## Mismatched sources: those on which the category disagrees with the evidence.
## They carry the colour, as in the interactive guide, and they set the row
## order: by how many, then by which (model, then local, then replicates), so
## the order depends on the evidence alone and not on the rates. This groups
## the categories rather than ranking them; with three different rates a
## two-mismatch category can outrank a one-mismatch one when the source it
## agrees with is the unreliable one.
src  <- c("model", "local", "replicates")
mism <- apply(sig, 1, function(z) sum(z != E))
code <- apply(sig, 1, function(z) sum((z != E) * c(4, 2, 1)))

d <- data.frame(
  name  = rownames(sig),
  p     = post,
  mism  = mism,
  zc    = apply(sig, 1, paste, collapse = ","),
  srcs  = apply(sig, 1, function(z)
            if (all(z == E)) "none" else paste(src[z != E], collapse = ", ")),
  row.names = NULL)
d <- d[order(d$mism, -code), ]
d$row  <- seq_len(nrow(d))
d$name <- factor(d$name, levels = rev(d$name))   # first row at the top

## ---- the panel --------------------------------------------------------------
## Colours of the interactive guide: accent for the category the evidence
## matches, then three steps of grey-blue as the mismatches accumulate.
DCOL <- c("#E07B39", "#3B82C4", "#9DBBD6", "#C9CED4")
ACCENT_D <- "#B4531A"; TEXT <- "#1f2933"; MUTED <- "#5b6472"; GRID <- "#e5e8ec"

pct <- function(x) paste0(round(100 * x), "%")
n   <- nrow(d)
yof <- n - d$row + 1                       # y position of each row, top to bottom
sep <- n - which(diff(d$mism) != 0) + 0.5  # rules between the blocks

lev <- sort(unique(d$mism))
key <- c("no mismatch", "1 mismatched source", "2 mismatched",
         "3 mismatched")[lev + 1]
## The matching category is named on the axis and carries the accent colour, so
## only the mismatch blocks are labelled, each in the colour of its own bars.
blk <- data.frame(y = as.numeric(tapply(yof, d$mism, mean)), lab = key,
                  col = DCOL[lev + 1])[lev > 0, ]

p_base <- ggplot(d, aes(p, name, fill = factor(mism))) +
  geom_hline(yintercept = sep, colour = GRID, linewidth = 0.3) +
  geom_col(width = 0.62) +
  geom_text(aes(x = p + 0.012, label = sprintf("%.1f%%", 100 * p)),
            hjust = 0, size = 2.8, colour = MUTED) +
  ## The matching category is named on the axis in the accent colour, so it is
  ## dropped from the legend and only the mismatch blocks are keyed there.
  scale_fill_manual(values = setNames(DCOL[lev + 1], lev),
                    breaks = lev[lev > 0], labels = key[lev > 0],
                    name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = pct,
                     expand = expansion(mult = 0)) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(x = "Posterior probability", y = NULL)

if (BLOCK_LABELS)
  p_base <- p_base +
    geom_text(data = blk, aes(1, y, label = lab, colour = col),
              inherit.aes = FALSE, hjust = 1, size = 2.7, fontface = "italic") +
    scale_colour_identity() +
    guides(fill = "none")

## Everything panel (a) needs on top of the shared theme. It is separate because
## `base` is a complete theme and replaces whatever it is added to, so this has
## to come after it, not before.
## The bars shorten down the panel, so its lower right is empty and the legend
## goes there, on a white ground so the gridlines do not run through it.
## legend.position.inside needs ggplot2 >= 3.5.0; the numeric legend.position
## it replaces is deprecated there.
p_base_theme <- theme(
  axis.line.y        = element_blank(),
  axis.ticks.y       = element_blank(),
  panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
  legend.position        = "inside",
  legend.position.inside = c(0.99, 0.03),
  legend.justification   = c(1, 0),
  legend.background      = element_rect(fill = "white", colour = NA),
  legend.margin          = margin(2, 4, 2, 4),
  ## one entry per category, in axis order, which runs bottom to top
  axis.text.y = element_text(colour = rev(ifelse(d$mism == 0, ACCENT_D, TEXT)),
                             face   = rev(ifelse(d$mism == 0, "bold", "plain")),
                             size   = 8.5))

## Same theme as in main_accumulation.R, defined here so the script also runs
## on its own. Sourcing that script below redefines it identically.
base <- theme_classic(base_size = 10) +
  theme(legend.position = "bottom", legend.key.width = unit(16, "pt"),
        legend.text = element_text(face = "bold", size = 7.5),
        legend.title = element_text(size = 8.5, vjust = 0.5),
        legend.margin = margin(t = 0, b = 0),
        legend.box.spacing = unit(4, "pt"),
        plot.tag = element_text(size = 16.5, face = "bold"),
        axis.line = element_line(colour = "grey40", linewidth = 0.3),
        axis.ticks = element_line(colour = "grey40", linewidth = 0.3))

## ---- the figure -------------------------------------------------------------
if (STANDALONE) {
  fig <- p_base + base + p_base_theme
  ggsave(file.path(fig_dir, "main_base_posterior.pdf"), fig, width = 4.2, height = 3.0)
  ggsave(file.path(fig_dir, "main_base_posterior.png"), fig, width = 4.2, height = 3.0,
         dpi = 300)
} else {
  ## main_accumulation.R hands over pa and pb without writing its own figure.
  ## The flag is removed afterwards so that running that script later in the
  ## same session is not silently muted.
  SOURCED_FOR_PANELS <- TRUE
  source(file.path(dirname(fig_dir), "main_accumulation.R"))
  rm(SOURCED_FOR_PANELS)

  ## (b) and (c) are composed first and collect their legend at their own
  ## level, which is what keeps it under them. Tags are set by hand because a
  ## nested patchwork takes one tag for the pair.
  p_bc <- ((pa + labs(tag = "b")) + (pb + labs(tag = "c")) & base) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom")

  ## free() releases (a) from the grid's alignment (patchwork >= 1.2.0).
  ## Without it the left edge of (b) is matched to (a)'s, and (a)'s category
  ## labels are wide, so (b)'s axis title and tick labels end up far from its
  ## panel. `base` is added panel by panel rather than with `&`, which would
  ## reach panel (a) as well: it is a complete theme and would replace
  ## p_base_theme. Guides are not collected here, which is what leaves (a)'s
  ## legend inside its own panel.
  fig <- free(p_base + base + p_base_theme + labs(tag = "a")) + p_bc +
    plot_layout(design = "A#\nBB", widths = c(1, 1), heights = c(1, 1))
  ggsave(file.path(fig_dir, "main_accumulation_base.pdf"), fig,
         width = 9.0, height = 6.4)
  ggsave(file.path(fig_dir, "main_accumulation_base.png"), fig,
         width = 9.0, height = 6.4, dpi = 300)
}

## ---- reported values --------------------------------------------------------
## Against SI Table tab:worked, which is this panel in numbers.
print(data.frame(category = as.character(d$name),
                 signature = d$zc,
                 mismatched = d$srcs,
                 posterior = paste0(sprintf("%.1f", 100 * d$p), "%"),
                 row.names = NULL))
cat(sprintf("phi = %.1f%%\n",
            100 * (1 - d$p[d$name == "Phantom"] -
                       d$p[d$name == "Possibly forbidden"])))
