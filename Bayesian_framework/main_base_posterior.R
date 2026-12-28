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
## writes main_accumulation_base, a two by two figure: (a) and (b) on the top
## row, (c) below (a), and the legend the pair shares in the two-panel figure
## in the fourth quarter. (a) keeps its own legend inside its panel.
## main_accumulation.R still writes that two-panel figure when it is run
## directly.
## ---------------------------------------------------------------------------

library(ggplot2)
library(patchwork)

## Figures are written to Bayesian_framework/bayesian_figures. Resolved here so
## the script works whether it is run from the project root or from inside
## Bayesian_framework/. The folder is created by save_fig() rather than here,
## so that a preview of the panel alone writes nothing at all. A preview of the
## whole figure still creates it, empty: main_accumulation.R does that when it
## is sourced for its panels.
fig_dir <- if (dir.exists("Bayesian_framework"))
             file.path("Bayesian_framework", "bayesian_figures") else "bayesian_figures"

## Carry the mismatch blocks in a legend, which sits in the empty lower right
## of the panel, or name them at the right of the panel instead.
BLOCK_LABELS <- FALSE

## Save the panel on its own rather than composing the figure.
STANDALONE <- FALSE

## Draw the figure on the open graphics device and write nothing; save_fig()
## at the end then writes it when called. The panel is measured on the device
## it is drawn to, so it is laid out for that one: a device the size the saved
## figure is given, dev.new(width = 9, height = 6.4, noRStudioGD = TRUE), shows
## it as it will be saved, while a pane of another shape stretches it, as it
## would any plot. Preview needs a screen device, so run the script in R rather
## than through Rscript, which has none and prints to a file instead.
PREVIEW <- FALSE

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
  ## The category names are drawn inside the panel rather than set as axis
  ## text. They are wide, and axis text is what patchwork matches across the
  ## grid: as axis text they would widen the column (b) keeps its axis in and
  ## strand its axis title far from its panel. Drawn here they take no column,
  ## so (b)'s own axis sets it and the two y axes still align. The category the
  ## evidence matches is marked by the accent colour and the bold face.
  geom_text(aes(x = -0.012, label = name,
                colour   = ifelse(mism == 0, ACCENT_D, TEXT),
                fontface = ifelse(mism == 0, "bold", "plain")),
            hjust = 1, size = 8.5 / .pt) +
  scale_colour_identity() +
  geom_text(aes(x = p + 0.012, label = sprintf("%.1f%%", 100 * p)),
            hjust = 0, size = 2.8, colour = MUTED) +
  ## The matching category is named in the accent colour, so it is dropped from
  ## the legend and only the mismatch blocks are keyed there.
  scale_fill_manual(values = setNames(DCOL[lev + 1], lev),
                    breaks = lev[lev > 0], labels = key[lev > 0],
                    name = NULL) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), labels = pct,
                     expand = expansion(mult = 0)) +
  ## The names sit left of x = 0, so the panel is bounded by the coordinates
  ## rather than by scale limits, which would drop them, and nothing is clipped
  ## to the panel.
  coord_cartesian(xlim = c(0, 1), clip = "off") +
  guides(fill = guide_legend(ncol = 1)) +
  labs(x = "Posterior probability", y = NULL)

if (BLOCK_LABELS)
  p_base <- p_base +
    geom_text(data = blk, aes(1, y, label = lab, colour = col),
              inherit.aes = FALSE, hjust = 1, size = 2.7, fontface = "italic") +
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
  axis.text.y        = element_blank(),   # the names are drawn in the panel
  panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
  legend.position        = "inside",
  legend.position.inside = c(0.99, 0.03),
  legend.justification   = c(1, 0),
  legend.background      = element_rect(fill = "white", colour = NA),
  legend.margin          = margin(2, 4, 2, 4))

## Room the category names need to the left of the panel. Text metrics come
## from the open graphics device and the same string comes out wider on the png
## device than on the pdf one, so this is measured once per output, with that
## output's device current. It only sets how much white space sits left of the
## names: the panels are aligned by patchwork either way.
label_room <- function()
  max(vapply(levels(d$name), function(s)
    grid::convertWidth(grid::grobWidth(grid::textGrob(
      s, gp = grid::gpar(fontsize = 8.5, fontface = "bold"))), "pt", TRUE),
    numeric(1))) + 5

on_device <- function(open, f) { open(); on.exit(dev.off()); f() }
dev_pdf   <- function() pdf(NULL)
dev_png   <- function() png(tempfile(fileext = ".png"), width = 9, height = 6.4,
                            units = "in", res = 300)

## A plot's legend on its own, to be placed as a grob. The guide box ggplot
## leaves empty is a zeroGrob, so the populated one is the one taken.
guide_grob <- function(p) {
  g <- ggplotGrob(p)
  i <- grep("^guide-box", g$layout$name)
  i <- i[!vapply(g$grobs[i], inherits, logical(1), "zeroGrob")][1]
  g$grobs[[i]]
}

## Width a plot reserves left of its plotting area: margin, axis title and
## tick labels.
left_pad <- function(p) {
  g <- ggplotGrob(p)
  k <- min(g$layout$l[grepl("^panel", g$layout$name)])
  sum(grid::convertWidth(g$widths[seq_len(k - 1)], "pt", valueOnly = TRUE))
}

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
## Each branch leaves behind compose(), which builds the plot and takes the
## measurements it needs off the device that is current when it runs, and the
## size and name that go with it.
if (STANDALONE) {
  W <- 4.2; H <- 3.0
  stem <- "main_base_posterior"

  ## The x scale is unexpanded, so the last break sits on the edge of the panel
  ## and half of its label falls outside; the wider right margin keeps it on
  ## the page.
  compose <- function()
    p_base + base + p_base_theme +
      theme(plot.margin = margin(5.5, 12, 5.5, 5.5 + label_room()))
} else {
  ## main_accumulation.R hands over pa and pb without writing its own figure.
  ## The flag is removed afterwards so that running that script later in the
  ## same session is not silently muted.
  SOURCED_FOR_PANELS <- TRUE
  source(file.path(dirname(fig_dir), "main_accumulation.R"))
  rm(SOURCED_FOR_PANELS)

  ## Tags are set by hand because a nested patchwork takes one tag for the
  ## pair. `base` is added panel by panel rather than with `&` over the whole
  ## figure, which would reach panel (a) as well: it is a complete theme and
  ## would replace p_base_theme.
  p_a <- p_base + base + p_base_theme + labs(tag = "a")
  p_b <- pa + base + labs(tag = "b")
  p_c <- pb + base + labs(tag = "c")

  ## The legend of (b) and (c) is lifted out of (b) as a grob and set in the
  ## fourth quarter. Collecting it instead would take (a)'s legend out of its
  ## panel too, since patchwork gathers a legend placed inside a panel like any
  ## other; collecting it inside a right column of its own avoids that but
  ## leaves (a) and (b) different heights, each column splitting its own
  ## height and only the column under (a) paying for (c)'s axis. Panel (c)
  ## draws no legend of its own, its scales carrying guide = "none" in
  ## main_accumulation.R, so (b)'s is the one legend of the pair. In the two-panel
  ## figure that legend is one row with its title at the left, which is far
  ## wider than a quarter of this figure, so the four categories are stacked
  ## under the title here. `base` sets a legend that runs along the foot of a
  ## figure, where type is kept small; standing in a panel of its own, this one
  ## takes the 10 pt of the panels' axis titles for its own title, and 9 pt,
  ## just under it, for the categories. The bold face `base` gives the keys is
  ## kept, since only the size is set here.
  ## The grob is centred in its quarter, so the legend is drawn towards (c) by
  ## padding its box on the right: it moves left by half of what is added.
  leg <- list(
    guides(colour   = guide_legend(ncol = 1, title.position = "top"),
           linetype = guide_legend(ncol = 1, title.position = "top")),
    theme(legend.title  = element_text(size = 10),
          legend.text   = element_text(size = 9),
          legend.margin = margin(0, 90, 0, 0)))

  ## (a) and (c) share the grid's margin, tag, axis-title and axis-text
  ## columns, so patchwork aligns their y axes on its own. Panel (a) carries no
  ## axis text, and the names it draws in its place reach left across those
  ## columns; the left margin widens them by what is left over, so the names
  ## clear the edge of the figure. Both panels move with it and the axes stay
  ## aligned. The x scale of (a) is unexpanded, so its last break sits on the
  ## edge of the panel and half of that label falls outside; the right margin
  ## keeps it clear of panel (b).
  W <- 9.0; H <- 6.4
  stem <- "main_accumulation_base"

  ## One grid of four, not two columns of two: the panels of a row share it, so
  ## (a) and (b) are the same height and their axes sit level.
  compose <- function() {
    m <- label_room() - (left_pad(p_c) - 5.5)
    p_am <- p_a + theme(plot.margin = margin(5.5, 12, 5.5, 5.5 + max(0, m)))
    (p_am | (p_b + theme(legend.position = "none"))) /
      (p_c | wrap_elements(full = guide_grob(p_b + leg)))
  }
}

## Writes the pdf and the png, each composed for the device it is written to.
## Nothing is written until it is called, so with PREVIEW set this is what
## saves the figure once the preview looks right.
save_fig <- function() {
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(fig_dir, stem)
  save_one <- function(path, open)
    ggsave(path, on_device(open, compose), width = W, height = H, dpi = 300)
  save_one(paste0(f, ".pdf"), dev_pdf)
  save_one(paste0(f, ".png"), dev_png)
  invisible(f)
}

## Drawn on the device that is already open, and measured on it.
if (PREVIEW) print(compose()) else save_fig()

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
