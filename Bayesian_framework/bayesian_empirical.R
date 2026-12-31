# ---- Bayesian reading of of predicted links taxonomy: the Cabrera worked example ----
#
# Every candidate link gets eight posterior probabilities, one per category,
# instead of a single hard label.
#
# There is one master posterior function. Every SI section is a setting of its
# arguments, not a separate implementation, so the equation printed in the
# manuscript and the code producing the results are the same object.

library(tidyverse)

DATA_OBS <- "results/predictions/serra_marin_loo_prediction_results.csv"
OUT_DIR  <- "results/bayesian_empirical"

# ---- Which figures to save ----
# Rerunning the whole script rewrites every figure. The default
# is to write none of them; the numbers, tables and CSVs are produced either
# way. Turn on the one you are working on, or SAVE_ALL before a final run.
SAVE_ALL <- FALSE
SAVE_FIG <- c(
  maps          = FALSE,   # Section 7   category maps, and the 2 x 2 run panels
  distributions = FALSE,   # Section 8   category distributions, with and without nu
  camera_box    = FALSE,   # Section 9   posterior by camera outcome
  camera_odds   = FALSE,   # Section 9   odds of a camera record against posterior
  accumulation  = FALSE,   # Section 10  evidence accumulation
  per_plant     = FALSE,   # Section 11  per-species dots and heatmaps
  plant         = FALSE,   # Section 11  the chosen plants, one figure each
  leakage       = FALSE,   # Section 12  category leakage networks
  zoom_panels   = FALSE,   # Section 13  manuscript panels, and anchors.tex
  main_fig3     = FALSE    # Section 14  main-text Fig. 3 on the fitted rates
)

saving <- function(what) isTRUE(SAVE_ALL) || isTRUE(unname(SAVE_FIG[what]))

# ggsave, unless this figure is switched off. Arguments are ggsave's.
save_fig <- function(what, filename, plot, ...) {
  if (!saving(what)) return(invisible(FALSE))
  ggsave(filename, plot, ...)
  invisible(TRUE)
}

cat(sprintf("Figures: %s\n",
            if (SAVE_ALL) "saving all"
            else if (any(SAVE_FIG)) paste("saving", paste(names(SAVE_FIG)[SAVE_FIG], collapse = ", "))
            else "saving none (set SAVE_ALL or a switch in SAVE_FIG)"))

# The eight categories and their error-free signatures (SI Table S2).
#   zY = the model would predict it
#   zl = it is realised at the focal site
#   zr = it is realisable somewhere in the replicates
cats <- tibble(
  category = c("recurrent", "locally unique", "possibly missing", "phantom",
               "model-elusive", "weakly-supported", "locally absent",
               "possibly forbidden"),
  zY = c(1, 1, 1, 1, 0, 0, 0, 0),
  zl = c(1, 1, 0, 0, 1, 1, 0, 0),
  zr = c(1, 0, 1, 0, 1, 0, 1, 0)
)

# Categories in which the link is neither realised locally nor realisable in
# the replicates. Feasibility confidence is one minus their posterior mass.
NOT_FEASIBLE <- c("phantom", "possibly forbidden")

# -- Cross-method validation scope, per category --
# A record from the other method is sought where the label leaves the link's status open.
# What the label settles differs by category.
#   all_sites           possibly forbidden: nothing is recorded anywhere and
#                       the model agrees, so feasibility is open everywhere.
#   other_sites         locally unique: presence here is already established,
#                       so what is open is realisation at the other sites.
#   here_and_elsewhere  recurrent: the claim is presence here AND in the
#                       replicates, so both halves must be corroborated.
#   focal_site          the open question is about the predicted site alone.
# Same rule as VALIDATION_SCOPE in code/serra_marin_link_classification_clean.R
# and in code/make_interactive_sankey_app.R; change all three together.
VALIDATION_SCOPE <- c(
  "possibly forbidden" = "all_sites",
  "locally unique"     = "other_sites",
  "recurrent"          = "here_and_elsewhere",
  "phantom"            = "focal_site",
  "possibly missing"   = "focal_site",
  "model-elusive"      = "focal_site",
  "locally absent"     = "focal_site",
  "weakly-supported"   = "focal_site"
)

# How each scope is named wherever a reader sees it.
# "any of" is deliberate: these scopes search a set of sites and one record in
# it is enough. Only here_and_elsewhere requires a record at two of them.
SCOPE_LABEL <- c(
  "all_sites"          = "any of the 6 sites",
  "other_sites"        = "any of the other 5",
  "here_and_elsewhere" = "predicted site and at least one other",
  "focal_site"         = "predicted site"
)

# Each scope also fixes who is IN the test: the links the cameras could have
# recorded under it. For recurrent that means watched here and at >= 1 other
# site, so its n is smaller than the other categories'. Both columns are built
# in Section 1 and travel on `results`.
SCOPE_OUTCOME <- c(all_sites          = "cam_any",
                   other_sites        = "cam_other",
                   here_and_elsewhere = "cam_both",
                   focal_site         = "camera")
SCOPE_IN_TEST <- c(all_sites          = "watch_any",
                   other_sites        = "watch_other",
                   here_and_elsewhere = "watch_both",
                   focal_site         = "watch_here")

# Each row's camera outcome under the scope of the category named in `k`,
# defaulting to the row's own deterministic label. Returns 1 only where the
# scope put the link in the test AND the cameras recorded it there, so a link
# the scope never watched reads as 0, the same as one watched and not found.
# Used by the maps and the corroboration tables so none of them re-derives it.
cam_at_scope <- function(d, k = d$det_category) {
  sc <- unname(VALIDATION_SCOPE[k])
  hit <- dplyr::case_when(
    sc == "all_sites"          ~ as.integer(d$cam_any),
    sc == "other_sites"        ~ as.integer(d$cam_other),
    sc == "here_and_elsewhere" ~ as.integer(d$cam_both),
    sc == "focal_site"         ~ as.integer(d$camera),
    TRUE                       ~ NA_integer_)
  inn <- dplyr::case_when(
    sc == "all_sites"          ~ d$watch_any,
    sc == "other_sites"        ~ d$watch_other,
    sc == "here_and_elsewhere" ~ d$watch_both,
    sc == "focal_site"         ~ d$watch_here,
    TRUE                       ~ NA)
  as.integer(!is.na(inn) & inn & !is.na(hit) & hit == 1)
}


# ---- 1. The evidence ----
# Each link needs four things: Y, O_l, n and R.
#
# On R. Every other site is a replicate, so R is the same for every link: the
# number of sites minus the focal one. A link can go unrecorded at a replicate
# for three reasons: the partners were not
# there, or they were there and the interaction was not realised or not
# detected. Both sit inside the per-replicate detection rate
# p1 = rho * (1 - eps_l) (SI Section S4), where rho is the whole ecological
# step, co-occurrence included (SI Table S7: "Co-occurrence, phenology -> rho").
# So a site where the partners were never recorded together still counts, as a
# replicate that did not record the link.
#
# There is an ecological reason not to drop those sites. A species enters a
# site's data only if it was recorded interacting there, and co-occurring species
# are not always detected. A site without both partners in its data may well
# have held both, so excluding it would treat an undetected species as an absent
# one.
#
# n counts the replicates that recorded the link. A pair appears in a site's
# candidate grid only where both partners were recorded, so every detection
# comes from a row that exists, and a site with no row contributes n = 0.

raw <- read_csv(DATA_OBS, show_col_types = FALSE)

obs <- raw %>%
  filter(method == "obs") %>%
  mutate(pair = paste(higher_level, lower_level, sep = "||"))

N_REPLICATES <- n_distinct(obs$focal_site) - 1     # every site but the focal one

# camera records, used twice: to estimate the miss rate, and to mark the map.
# "rpi" is the camera method as the CSV labels it; figures call it "camera".
cam <- raw %>%
  filter(method == "rpi") %>%
  transmute(higher_level, lower_level, focal_site, camera = ground_truth)

# Per-pair camera totals across the six sites, so the scopes that look beyond
# the predicted site can be built: cam_sites counts the sites where the pair
# was in the camera grid at all, cam_hits those where the cameras recorded it.
cam_pair <- cam %>%
  group_by(higher_level, lower_level) %>%
  summarise(cam_hits = sum(camera), cam_sites = n(), .groups = "drop")

ev <- obs %>%
  group_by(pair) %>%
  mutate(
    R = N_REPLICATES,                      # every other site
    n = sum(ground_truth) - ground_truth   # replicates that recorded the link
  ) %>%
  ungroup() %>%
  transmute(
    focal_site,
    pollinator = higher_level,
    plant      = lower_level,
    Y   = prediction,                      # hard model call
    O_l = ground_truth,                    # seen here?
    n, R,
    score = raw_score                      # raw softImpute value, see step 3
  ) %>%
  left_join(cam, by = c("pollinator" = "higher_level",
                        "plant"      = "lower_level",
                        "focal_site" = "focal_site")) %>%
  left_join(cam_pair, by = c("pollinator" = "higher_level",
                             "plant"      = "lower_level")) %>%
  mutate(
    cam_hits  = replace_na(cam_hits, 0L),
    cam_sites = replace_na(cam_sites, 0L),
    # who the cameras could have recorded, per scope. `camera` is NA where the
    # pair is outside this site's camera grid, so watch_here is its complement.
    watch_here  = !is.na(camera),
    watch_other = (cam_sites - as.integer(watch_here)) >= 1,
    watch_any   = cam_sites >= 1,
    watch_both  = watch_here & watch_other,
    # the outcome each scope tests. cam_other subtracts this site's own record,
    # as n does for the replicates above.
    cam_here  = watch_here & camera == 1,
    cam_other = as.integer((cam_hits - as.integer(cam_here %in% TRUE)) >= 1),
    cam_any   = as.integer(cam_hits >= 1),
    cam_both  = as.integer((cam_here %in% TRUE) & cam_other == 1)
  ) %>%
  select(-cam_here)

# the deterministic label, for side-by-side comparison later
ev <- ev %>%
  mutate(O_r = as.integer(n > 0)) %>%
  left_join(cats, by = character()) %>%
  filter(Y == zY, O_l == zl, O_r == zr) %>%
  select(-zY, -zl, -zr) %>%
  rename(det_category = category)


# ---- 2. The rates ----

# --- eps_Y: model error -----------------------------------------------------
# Cross-validation returns delta, the error of Y against the OBSERVATIONS, not
# eps_Y, its error against the truth-fitted prediction. No held-out set can
# give eps_Y, so delta is the stand-in, as the SI prescribes. It understates
# the model error, leaving the posterior somewhat overconfident. The SI wants a
# blocked delta; these predictions are leave-one-out by site, so this one is. 
# Here we use 1 - balanced accuracy as delta.
#
# Symmetric here, directional elsewhere, following the SI: it makes the two
# OBSERVATION axes directional (eps_l vs f, p1 vs p0) and carries the model as
# one rate. So this returns 1 - balanced accuracy and posterior() expands the
# scalar to both directions. That also keeps kappa as the SI prints it, since
# its (1-eps_Y) factor equals P(z_Y=1 | Y=1) only under symmetry. The two
# directions are far apart here (false negative 0.43, false positive 0.13);
# passing eps_Y = c(0.43, 0.13) instead raises kappa to 0.60.

estimate_eps_Y <- function(d) {
  tp <- sum(d$ground_truth == 1 & d$prediction == 1)
  fp <- sum(d$ground_truth == 0 & d$prediction == 1)
  fn <- sum(d$ground_truth == 1 & d$prediction == 0)
  tn <- sum(d$ground_truth == 0 & d$prediction == 0)
  1 - (tp / (tp + fn) + tn / (tn + fp)) / 2
}

EPS_Y <- estimate_eps_Y(obs)

# --- eps_l: local miss rate -------------------------------------------------
# From the camera contrast. Both methods watch the same site at the same time,
# so realisation is identical for both and the difference between them is
# detection alone. This is what breaks the rho / eps_l confounding: replicate
# counts alone can never separate "rarely happens" from "often missed".
#
# Conditioning on the camera-recorded links makes this DIRECTIONAL, which is
# what eps_l = P(not observed | present) needs. It is the Lincoln-Petersen
# two-sample estimator, 1 - |A n B| / |B|, and camera misses cancel from that
# ratio, so it is exactly unbiased when the two methods miss independently. A
# symmetric index is not: 1 - Jaccard also charges direct observation for the
# 124 links the CAMERA missed, giving 0.55 rather than 0.34 and dropping kappa
# from 0.533 to 0.458. Jaccard measures method overlap (J = 0.45, the two
# agreeing on under half the links they jointly recover) and belongs with the
# methodological-independence assumption, not in the likelihood.
#
# Still a lower bound, but not because the cameras miss links, which cancel.
# Detection is CORRELATED: frequent, abundant interactions are the ones both
# methods find, so the camera-recorded set is enriched for easy links and the
# miss rate measured on it understates the rate on hard ones.

estimate_eps_l <- function(obs, cam) {
  both <- obs %>% inner_join(cam, by = c("higher_level", "lower_level",
                                         "focal_site"))
  1 - sum(both$camera == 1 & both$ground_truth == 1) / sum(both$camera == 1)
}

EPS_L <- estimate_eps_l(obs, cam)

# --- f: false detection -----------------------------------------------------
# Nothing in the data identifies this. Non-co-occurring pairs, the usual
# negative control, are excluded from the candidate set by construction.
# Fixed a priori and swept in sensitivity (Section 6 below).

F_POS <- 0.05

# --- p1 and nu: replicate detection -----------------------------------------
# p1 = rho * (1 - eps_l), SI Section S4. Only the product ever enters the
# replicate factor, so we estimate it directly and never assume rho (we cannot
# separate rho from eps_l).
#
# Every site is a trial for every pair, as in Section 1, so p1 is the chance
# that a given site records the link, whatever stopped it: the partners absent,
# the interaction not realised, or the interaction missed. This is the SI's own
# estimate of p1, "the proportion of networks in which the interaction is
# recorded" (Section S9), taken over all networks rather than only those where
# the partners were recorded together. Fitting over the co-occurring sites alone
# would leave out the absent-partner step and overstate p1, and every empty
# replicate would then count as a far stronger sign of absence than it is. It
# would also rest on the recorded co-occurrence being complete, which it is not:
# co-occurring species are not always detected (Section 1).
#
# Fit to pairs recorded at least once, which is our working definition of
# "realisable in the replicates". Conditioning on n >= 1 truncates the
# distribution, so the naive proportion is biased upward. The zero-truncated
# likelihood corrects for it. The beta-binomial version also returns nu, the
# concentration that SI Section S6 needs.
#
# The homogeneous alternative is fitted alongside it. Dropping heterogeneity
# means REMOVING nu, not estimating it as infinite: the binomial is the
# beta-binomial at nu -> Inf, and under that constraint p1 is the only free
# parameter left. It has to be refitted, because the mean of a beta-binomial is
# not the binomial MLE and passing P1 with nu = Inf would be neither model.
#
# The two are nested, so which one the data prefer is testable rather than a
# matter of taste, and the likelihood ratio is reported with the rates below.

estimate_p1 <- function(obs) {
  pairs <- obs %>%
    group_by(pair) %>%
    summarise(n = sum(ground_truth), .groups = "drop") %>%
    mutate(R = N_REPLICATES + 1) %>%                  # every site is a trial
    filter(n >= 1)

  # log P(n | R) for a beta-binomial, without the binomial coefficient (it
  # cancels everywhere), minus log P(n >= 1) to correct the truncation
  nll <- function(par) {
    m <- plogis(par[1]); nu <- exp(par[2])
    a <- m * nu; b <- (1 - m) * nu
    lp <- function(k, N) lbeta(k + a, N - k + b) - lbeta(a, b)
    -sum(lp(pairs$n, pairs$R) - log1p(-exp(lp(0, pairs$R))))
  }

  # the same expression with nu removed: one detection rate shared by all links
  nll_hom <- function(par) {
    p  <- plogis(par)
    lp <- function(k, N) k * log(p) + (N - k) * log1p(-p)
    -sum(lp(pairs$n, pairs$R) - log1p(-exp(lp(0, pairs$R))))
  }

  fit <- optim(c(0, log(5)), nll)
  hom <- optimize(nll_hom, c(-8, 8))
  list(p1 = plogis(fit$par[1]), nu = exp(fit$par[2]), ll = -fit$value,
       p1_hom = plogis(hom$minimum),                  ll_hom = -hom$objective,
       n_pairs = nrow(pairs),
       n_all   = n_distinct(obs$pair),
       set     = "species pairs recorded at 1+ site, every site a trial")
}

rep_fit <- estimate_p1(obs)
P1  <- rep_fit$p1
NU  <- rep_fit$nu
P1_HOM <- rep_fit$p1_hom    # the same rate with link heterogeneity removed
P0  <- F_POS
RHO <- P1 / (1 - EPS_L)     # derived and reported, never an input

cat("\nRATES\n")
cat(sprintf("  eps_Y = %.3f   (1 - balanced accuracy)\n", EPS_Y))
cat(sprintf("  eps_l = %.3f   (camera contrast)\n", EPS_L))
cat(sprintf("  f     = %.3f   (fixed a priori)\n", F_POS))
cat(sprintf("  p1    = %.3f   nu = %.2f\n", P1, NU))
cat(sprintf("          estimated on %d of %d species pairs: %s\n",
            rep_fit$n_pairs, rep_fit$n_all, rep_fit$set))

# Heterogeneity is a nested hypothesis (nu -> Inf removes it), so the choice is
# testable. nu -> Inf sits on the boundary of the parameter space, which is why
# the null is the 50:50 mixture of chi2_0 and chi2_1 and the p-value is halved.
#
# Reading the printed line. The model with nu has one extra parameter, so it
# always fits at least as well; the question is whether the gain is worth it.
#   LR       twice the gain in log-likelihood from adding nu; 1 df = one extra
#            parameter
#   p        chance of a gain this large if all links truly shared one rate
#   dAIC     AIC with nu minus AIC without. AIC charges 2 per parameter, so
#            negative means nu still wins after paying for itself; a gap of
#            2 to 4 is weak support
LR_NU <- 2 * (rep_fit$ll - rep_fit$ll_hom)
cat(sprintf("  p1    = %.3f   with heterogeneity removed (nu absent, refitted)\n",
            P1_HOM))
cat(sprintf("          keeping nu: LR = %.2f on 1 df, boundary p = %.3f, dAIC = %.1f\n",
            LR_NU, 0.5 * pchisq(LR_NU, 1, lower.tail = FALSE), 2 - LR_NU))

# ---- 3. Calibrating the model score ----
# The `probability` column is not a probability. The prediction pipeline clips
# negative softImpute values to zero, then squashes them with a sigmoid, and a
# sigmoid maps [0, Inf) onto [0.5, 1). So the score cannot fall below 0.5 by
# construction, and a fifth of the links sit at exactly 0.5.
#
# `score` above recovers the raw value by inverting the sigmoid. Platt scaling
# is a logistic regression on that raw value, fitted site-blocked so that no
# site calibrates itself.
#
# Platt is strictly monotone, so it cannot reorder anything and the hard
# predictions must survive intact. The checklist below proves that rather than
# asserting it: the two scales give the SAME classification, and only the
# number on the threshold changes, from 0.70 on the sigmoid scale to
# Q_THRESHOLD on the calibrated one.
# Platt is monotone within a fold. Site-blocking fits six separate models, so links from different sites
# are NOT on a common scale and global monotonicity is not expected. What has
# to hold is that a single threshold still reproduces the hard predictions.

platt_calibrate <- function(ev) {
  d <- tibble(focal_site = ev$focal_site, score = ev$score, y = ev$O_l)
  q <- numeric(nrow(d))
  for (s in unique(d$focal_site)) {
    hold <- d$focal_site == s
    fit  <- glm(y ~ score, family = binomial, data = d[!hold, ])
    q[hold] <- predict(fit, newdata = d[hold, ], type = "response")
  }
  q
}

ev$q <- platt_calibrate(ev)

# the calibrated value sitting exactly at the old decision boundary
Q_THRESHOLD <- mean(c(max(ev$q[ev$Y == 0]), min(ev$q[ev$Y == 1])))

cat("\nCONSISTENCY CHECK: does Platt agree with the sigmoid classification?\n")

# Monotonicity is guaranteed within a fold, not across them, so test it there.
# A pooled Spearman below 1 is the six calibrations differing, not a failure.
fold_rho <- ev %>%
  group_by(focal_site) %>%
  summarise(rho = cor(score, q, method = "spearman"), .groups = "drop")

rank_ok <- min(fold_rho$rho)
gap_ok  <- min(ev$q[ev$Y == 1]) > max(ev$q[ev$Y == 0])
n_flip  <- sum((ev$q > Q_THRESHOLD) != (ev$Y == 1))

cat(sprintf("  [%s] Platt is monotone within every site fold (min Spearman %.4f)\n",
            ifelse(rank_ok > 0.9999, "OK", "!!"), rank_ok))
cat(sprintf("  [%s] predicted and unpredicted links do not overlap on the calibrated scale\n",
            ifelse(gap_ok, "OK", "!!")))
cat(sprintf("  [%s] thresholding q at %.4f reproduces `prediction` (%d links differ)\n",
            ifelse(n_flip == 0, "OK", "!!"), Q_THRESHOLD, n_flip))

# How far apart are the six fold-specific calibrations? Small spread means the
# score behaves the same way in rocky, dune and pine sites, so no site needs
# special handling. This is information, not a pass/fail test, and the pooled
# Spearman printed with it falls below 1 because this is six models rather than
# one, which is expected.
q_global <- predict(glm(O_l ~ score, family = binomial, data = ev),
                    type = "response")

cat(sprintf("  info calibration varies across sites by at most %.3f in q\n",
            max(abs(ev$q - q_global))))
cat(sprintf("       pooled Spearman %.4f\n",
            cor(ev$score, ev$q, method = "spearman")))

# Links the hard rule flags yet the calibration places below 0.5. This is where
# the threshold discards information: a precision-weighted rule flags them, a
# calibrated reading puts them just on the absent side. Run B treats them
# differently from Run A, which is the point of SI Fig. S9.
cat(sprintf("  note %d links are predicted (Y = 1) yet calibrate below 0.5.\n",
            sum(ev$Y == 1 & ev$q < 0.5)))

# ---- 4. The posterior master equation ----
# Calculated from the master equation the unifies all measurable elements described in the SI. 
# Nothing is hardcoded: every SI section is a setting of the arguments, not a separate branch.
#
#   Section S2  eps_r supplied, count = FALSE   symmetric binary evidence
#   Section S4  eps_r = NULL,   count = FALSE   directional rates from p1 and f
#   Section S5  count = TRUE,   nu = Inf        cumulative binomial
#   Section S6  count = TRUE,   nu finite       heterogeneous p1
#   Section S8  s = 0, pi_Y = q                 model as prior
#
# The binary forms are not an alternative formula. They are the same replicate
# distribution with the count aggregated: P(n = 0) against P(n >= 1) instead of
# P(n = k). Setting count = FALSE coarsens the evidence; it does not change the
# model. Likewise nu = Inf is the limit in which all links share one p1.
#
# eps_r is the one genuine override. Section S2 treats the replicate error as a
# free-standing rate, before it is grounded in rho and eps_l, so no value of p1
# reproduces it. Leave it NULL for everything from Section S4 onwards.
#
# Arguments
#   Y, O_l, n, R      evidence; vectors of equal length
#   eps_Y             model error; scalar, or c(false_neg, false_pos)
#   eps_l, f          local miss rate and false-detection rate
#   p1bar, nu         mean and concentration of p1 across links; nu = Inf for
#                     one shared rate
#   p0                replicate false detection; defaults to f as Table S5
#                     derives, but separable for sensitivity
#   eps_r             optional free-standing replicate rate; scalar or a pair
#   count             TRUE keeps n, FALSE collapses it to O_r = 1[n >= 1]
#   pi_Y, pi_l, pi_r  prior for each truth bit; scalars or vectors. All three
#                     at 0.5 gives 1/8 per category, the uniform prior. A bit
#                     set to 0.5 contributes the same factor to all eight
#                     categories and cancels in the normalisation, which is
#                     why pi_Y = 0.5 means the model enters only through the
#                     likelihood.
#   s                 1 = model as evidence, 0 = model as prior. SI Section S8:
#                     the two are exclusive, using both counts the model twice.
#
# Returns a matrix, one row per link, eight named columns summing to one.

posterior <- function(Y, O_l, n, R,
                      eps_Y = EPS_Y, eps_l = EPS_L, f = F_POS,
                      p1bar = P1, nu = NU, p0 = NULL,
                      eps_r = NULL, count = TRUE,
                      pi_Y = 0.5, pi_l = 0.5, pi_r = 0.5, s = 1) {

  if (is.null(p0)) p0 <- f
  if (length(eps_Y) == 1) eps_Y <- rep(eps_Y, 2)      # c(false neg, false pos)
  if (!is.null(eps_r) && length(eps_r) == 1) eps_r <- rep(eps_r, 2)

  # Beta-binomial mass without the binomial coefficient, which is identical
  # across categories and cancels. nu = Inf gives the binomial limit.
  bb <- function(k, N, m, nu) {
    if (is.infinite(nu)) return(m^k * (1 - m)^(N - k))
    a <- m * nu; b <- (1 - m) * nu
    exp(lbeta(k + a, N - k + b) - lbeta(a, b))
  }

  O_r <- as.integer(n > 0)

  L <- vapply(seq_len(nrow(cats)), function(i) {
    zY <- cats$zY[i]; zl <- cats$zl[i]; zr <- cats$zr[i]

    # --- model. The rate depends on which way the error would run.
    rY  <- if (zY == 1) eps_Y[1] else eps_Y[2]
    f_Y <- ifelse(Y == zY, 1 - rY, rY)^s

    # --- local. A realised link is missed at eps_l; an unrealised one is
    #     recorded at f.
    f_l <- if (zl == 1) ifelse(O_l == 1, 1 - eps_l, eps_l)
           else         ifelse(O_l == 1, f, 1 - f)

    # --- replicates. One distribution, read at three levels of detail.
    #     Heterogeneity applies to p1 only: p0 = f is methodological, so the
    #     non-realisable categories keep a fixed rate (Section S6).
    p_c  <- if (zr == 1) p1bar else p0
    nu_c <- if (zr == 1) nu else Inf

    f_r <- if (!is.null(eps_r)) {
      rate <- if (zr == 1) eps_r[1] else eps_r[2]
      ifelse(O_r == zr, 1 - rate, rate)
    } else if (count) {
      bb(n, R, p_c, nu_c)
    } else {
      p_none <- bb(0, R, p_c, nu_c)
      ifelse(O_r == 1, 1 - p_none, p_none)
    }

    # --- prior, Eq. S6: one probability per truth bit, multiplied.
    prior <- pi_Y^zY * (1 - pi_Y)^(1 - zY) *
             pi_l^zl * (1 - pi_l)^(1 - zl) *
             pi_r^zr * (1 - pi_r)^(1 - zr)

    f_Y * f_l * f_r * prior

  }, numeric(length(Y)))

  L <- matrix(L, nrow = length(Y), dimnames = list(NULL, cats$category))
  L / rowSums(L)
}

# feasibility confidence: realised locally, or realisable somewhere else
feasibility <- function(post) 1 - rowSums(post[, NOT_FEASIBLE, drop = FALSE])

# Maximum contextual confidence. Under asymmetric rates the SI gives kappa in
# TWO branches, because the ceiling depends on which way the local observation
# ran (SI, glossary entry for kappa):
#
#   O_l = 0   (1 - eps_Y)(1 - f)     / ((1 - f)     + eps_l)
#   O_l = 1   (1 - eps_Y)(1 - eps_l) / ((1 - eps_l) + f)
#
# They differ because a non-detection is weak evidence of absence when f is
# small, whereas a detection is strong evidence of presence. With the rates
# fitted here the two are 0.533 and 0.673, so a single number would misstate
# the ceiling for half the dataset: links recorded locally can legitimately
# rise above the O_l = 0 branch, though never above their own.
# The default is O_l = 0, which is the case the SI illustrates throughout and
# the one the accumulation figures use.
kappa <- function(eps_Y, eps_l, f, O_l = 0) {
  ifelse(O_l == 0,
         (1 - eps_Y) * (1 - f)     / ((1 - f)     + eps_l),
         (1 - eps_Y) * (1 - eps_l) / ((1 - eps_l) + f))
}


# ---- 5. Checking the function against the SI ----
# The master function is checked against the numbers printed in the SI, not against a
# second implementation. If it reproduces all of them, the manuscript and the
# code cannot drift apart.

check <- function(label, got, want, tol = 0.05) {
  cat(sprintf("  [%s] %-42s %7.1f   expected %6.1f\n",
              ifelse(abs(got - want) < tol, "OK", "!!"), label, got, want))
}

cat("\nVALIDATION AGAINST THE SI\n")

# Table S4: symmetric rates, binary evidence, uniform prior
p <- posterior(1, 0, n = 1, R = 1, eps_Y = 0.2, eps_l = 0.3, f = 0.3,
               eps_r = 0.1, count = FALSE)
check("Table S4  possibly missing", 100 * p[, "possibly missing"], 50.4)
check("Table S4  recurrent",        100 * p[, "recurrent"],        21.6)
check("Table S4  locally absent",   100 * p[, "locally absent"],   12.6)
check("Table S4  phantom",          100 * p[, "phantom"],           5.6)
check("Table S4  feasibility phi",  100 * feasibility(p),          93.0)

# Section S4: directional rates, rho = 0.15 so p1 = 0.105, R = 5
p <- posterior(1, 0, n = 1, R = 5, eps_Y = 0.2, eps_l = 0.3, f = 0.05,
               p1bar = 0.105, nu = Inf, count = FALSE)
check("Section S4  possibly missing", 100 * p[, "possibly missing"], 39.7)
check("Section S4  phantom",          100 * p[, "phantom"],          21.1)
check("Section S4  feasibility phi",  100 * feasibility(p),          73.6)

# Fig. S4a: cumulative count, detected in every replicate
for (R in c(1, 3, 5)) {
  p <- posterior(1, 0, n = R, R = R, eps_Y = 0.2, eps_l = 0.3, f = 0.05,
                 p1bar = 0.105, nu = Inf)
  check(sprintf("Fig. S4a  n = R = %d", R), 100 * p[, "possibly missing"],
        c(41.2, 54.9, 59.3)[match(R, c(1, 3, 5))])
}

# R = 0: no replicate term, so the categories pair up and split at kappa / 2
p <- posterior(1, 0, n = 0, R = 0, eps_Y = 0.2, eps_l = 0.3, f = 0.05,
               p1bar = 0.105, nu = Inf)
check("Fig. S4   R = 0 gives kappa / 2", 100 * p[, "possibly missing"],
      100 * kappa(0.2, 0.3, 0.05) / 2)
check("kappa at the SI illustrative rates", 100 * kappa(0.2, 0.3, 0.05), 60.8)

# the ceiling for a link not recorded locally: no such link can exceed it,
# however many replicates are added
cat(sprintf("\n  kappa for THIS dataset = %.3f\n", kappa(EPS_Y, EPS_L, F_POS)))


# ---- 6. The runs ----
# Two treatments of the model, crossed with two priors on the other two bits.
#
#   A  model as evidence: Y in the likelihood via eps_Y, and pi_Y = 1/2
#   B  model as prior:    pi_Y = calibrated q, and no model factor
#
# SI Section S8 forbids doing both at once, so these are separate runs.
# Comparing A with B is Fig. S9 on real data.


# --- the degree prior -------------------------------------------------------
# WHAT THIS DOES. Before looking at the evidence for a link, what should we
# believe about it? Degree answers both bits, with no free parameters.
#
#   pi_l  is it realised HERE? Under a configuration model, a pair with
#         degrees d1 and d2 in a network of L links connects at rate d1*d2/L.
#   pi_r  is it realisable ANYWHERE in the replicates? Same per-site chance,
#         R chances instead of one: 1 - (1 - pi_l)^R.
#
# There is no transfer ratio to set. The relationship between the two priors
# is derived from R, not assumed.
#
# Degrees come from the five non-focal sites, so the prior never sees the
# evidence it is about to be combined with. R is the same N_REPLICATES the
# likelihood uses (Section 1), so the prior and the evidence agree on how many
# chances a link had; co-occurrence stays in rho.

links <- obs %>% filter(ground_truth == 1) %>%
  distinct(focal_site, higher_level, lower_level)

regional <- ev %>%
  distinct(focal_site, pollinator, plant) %>%
  left_join(count(links, higher_level, name = "d_pol_all"),
            by = c("pollinator" = "higher_level")) %>%
  left_join(count(links, focal_site, higher_level, name = "d_pol_here"),
            by = c("focal_site", "pollinator" = "higher_level")) %>%
  left_join(count(links, lower_level, name = "d_pla_all"),
            by = c("plant" = "lower_level")) %>%
  left_join(count(links, focal_site, lower_level, name = "d_pla_here"),
            by = c("focal_site", "plant" = "lower_level")) %>%
  left_join(count(links, focal_site, name = "L_here"), by = "focal_site") %>%
  mutate(across(starts_with(c("d_", "L_")), ~ replace_na(.x, 0)),
         d_pol = d_pol_all - d_pol_here,
         d_pla = d_pla_all - d_pla_here,
         L_reg = nrow(links) - L_here,
         pi_l_deg = pmin(d_pol * d_pla / L_reg, 0.99),
         pi_r_deg = 1 - (1 - pi_l_deg)^N_REPLICATES) %>%
  select(focal_site, pollinator, plant, d_pol, d_pla, pi_l_deg, pi_r_deg)

ev <- ev %>% left_join(regional, by = c("focal_site", "pollinator", "plant"))

# --- the four runs ----------------------------------------------------------
# Two things can be varied independently, so we run all four combinations.
#
# AXIS 1: where the model goes.
#   A "evidence"  We use the model's hard call Y, and the likelihood pays a
#                 price eps_Y whenever Y disagrees with a category. pi_Y is
#                 then 1/2, which contributes the same factor to all eight
#                 categories and cancels in the normalisation. The model
#                 speaks once, through the likelihood.
#   B "prior"     We use the calibrated score q instead. pi_Y = q tilts the
#                 prior towards the four model-says-yes categories in
#                 proportion to how confident the model is, and the model
#                 factor is switched off in the likelihood. The model speaks
#                 once, through the prior.
#
#   These cannot be combined. SI Section S8: Y is q thresholded, so using both
#   would count the same model twice. The `s` argument enforces it.
#
#   The practical difference is the 148 links that are predicted (Y = 1) yet
#   calibrate below 0.5. Run A treats them exactly like any other predicted
#   link. Run B treats them as slightly more likely absent than present. This
#   is Fig. S9 on real data.
#
# AXIS 2: what we assume about the other two bits before seeing any evidence.
#   "uniform"  pi_l = pi_r = 1/2. Since each category is one combination of
#              the three bits, this gives (1/2)^3 = 1/8 to every category, so
#              it IS the uniform prior over the eight. Note what uniformity
#              implies: four of the eight categories have z_l = 1, so a
#              uniform prior necessarily believes a candidate link is realised
#              here with probability 1/2, against an observed rate of 0.24.
#              That is not an extra assumption, it is what uniform means here,
#              and it is a reason to run the degree prior alongside.
#   "degree"   pi_l and pi_r from the configuration model above. Two
#              generalists start higher than two specialists. Its mean pi_l is
#              0.23, essentially the observed local rate of 0.24, so on average
#              it is neither conservative nor generous. What it changes is the
#              SPREAD: specialist pairs move down and generalist pairs up,
#              where the uniform prior puts every pair at 1/2.
#
# WHAT THE COMPARISONS ANSWER.
#   A-uniform            the baseline, and the direct counterpart of the
#                        deterministic categorisation
#   A-uniform vs A-degree   how much does ecological prior information move
#                        the answer, holding the model's role fixed?
#   A-uniform vs B-uniform  how much does keeping the model's score instead of
#                        its threshold move the answer, holding the prior
#                        fixed?
#   B-degree             both together, the run using the most inputs
#
# A SECOND AXIS: THE LIKELIHOOD. The four above vary the prior and the model's
# role, all of them carrying heterogeneous p1 (Section S6). Each one also gets a
# twin with heterogeneity removed (Section S5), carrying the p1 refitted without
# it.
#
# Every prior needs its own twin, because nu and the prior do not act
# independently. nu enters the replicate factor for the four z_r = 1 categories
# only, and the posterior is normalised, so how far a change in that factor
# moves the final probabilities depends on how much prior weight sat on those
# categories to begin with. A uniform prior spreads that weight evenly; a degree
# prior concentrates it on well-connected pairs. Testing nu under the uniform
# prior alone would test it where it has the least room to matter, and the
# degree runs are the ones that carry the within-category ranking.
#
# The twins are derived from the same list rather than written out again, so a
# change to a prior cannot reach one twin and miss the other.

base_runs <- list(
  "A-uniform" = list(model_as = "evidence", pi_Y = 0.5,
                     pi_l = 0.5,         pi_r = 0.5),
  "A-degree"  = list(model_as = "evidence", pi_Y = 0.5,
                     pi_l = ev$pi_l_deg, pi_r = ev$pi_r_deg),
  "B-uniform" = list(model_as = "prior",    pi_Y = ev$q,
                     pi_l = 0.5,         pi_r = 0.5),
  "B-degree"  = list(model_as = "prior",    pi_Y = ev$q,
                     pi_l = ev$pi_l_deg, pi_r = ev$pi_r_deg)
)

# only the twins override p1bar and nu; the base runs inherit the globals
hom_runs <- setNames(
  lapply(base_runs, function(cfg) c(cfg, list(p1bar = P1_HOM, nu = Inf))),
  paste0(names(base_runs), " (no nu)"))

run_settings <- c(base_runs, hom_runs)
PRIOR_RUNS <- names(base_runs)     # the four that vary the prior
HOM_RUNS   <- names(hom_runs)      # their heterogeneity-removed twins

# The list element is called `cfg`, not `s`, because `s` is the posterior
# function's own model switch and shadowing it here would be a silent bug.
results <- imap_dfr(run_settings, function(cfg, run_name) {

  post <- posterior(
    Y     = ev$Y,
    O_l   = ev$O_l,
    n     = ev$n,
    R     = ev$R,
    eps_Y = EPS_Y,
    eps_l = EPS_L,
    f     = F_POS,
    # finite nu is heterogeneous p1 (Section S6); a run may override both to
    # remove heterogeneity, and must then supply the p1 refitted without it
    p1bar = if (is.null(cfg$p1bar)) P1 else cfg$p1bar,
    nu    = if (is.null(cfg$nu))    NU else cfg$nu,
    count = TRUE,                # keep the full count, Eq. S5
    pi_Y  = cfg$pi_Y,
    pi_l  = cfg$pi_l,
    pi_r  = cfg$pi_r,
    s     = as.integer(cfg$model_as == "evidence")
  )

  top_i <- max.col(post, ties.method = "first")

  ev %>%
    select(focal_site, pollinator, plant,
           Y, O_l, n, R, camera, det_category,
           # the scope-dependent camera outcomes and in-test flags (Section 1)
           cam_any, cam_other, cam_both,
           watch_here, watch_other, watch_any, watch_both) %>%
    bind_cols(as_tibble(post)) %>%
    mutate(
      run          = run_name,
      model_as     = cfg$model_as,
      phi          = feasibility(post),        # feasibility confidence
      top_category = cats$category[top_i],     # category the posterior favours
      top_conf     = post[cbind(seq_len(nrow(post)), top_i)],
      det_conf     = post[cbind(seq_len(nrow(post)),
                                match(det_category, cats$category))],
      .before = 1
    )
})

write_csv(results, file.path(OUT_DIR, "posteriors_bayesian_example.csv"))

# --- headline table: hard counts against expected counts -------------------
# The deterministic version puts each link in one box; the posterior spreads
# it, so summing a column gives the expected number of links in that category.

cat("\nDETERMINISTIC COUNT vs EXPECTED COUNT (run A-uniform)\n")

one <- filter(results, run == "A-uniform") # B-degree, the most realistic model,
# gives the closest results to the deterministic categorisation

left_join(
  count(one, category = det_category, name = "deterministic"),
  one %>% select(all_of(cats$category)) %>%
    summarise(across(everything(), sum)) %>%
    pivot_longer(everything(), names_to = "category", values_to = "expected"),
  by = "category"
) %>%
  mutate(expected = round(expected, 1)) %>%
  arrange(desc(deterministic)) %>%
  print(n = 8)

# --- where the posterior disagrees with the hard label ---------------------

cat("\nWHERE THE POSTERIOR FAVOURS A DIFFERENT CATEGORY\n")

results %>%
  group_by(run) %>%
  summarise(disagreements = sum(top_category != det_category),
            mean_conf_in_hard_label = round(mean(det_conf), 3),
            .groups = "drop") %>%
  print()

# --- sensitivity to f -------------------------------------------------------
# f is the one rate with no empirical support: it is fixed a priori because
# non-co-occurring pairs, the usual negative control, are excluded from the
# candidate set by construction. So we vary it and report how much moves.
# f enters three places: the local false-positive factor, p0 on the replicate
# axis, and kappa.

sensitivity_f <- map_dfr(seq(0, 0.15, by = 0.01), function(f_try) {
  post <- posterior(ev$Y, ev$O_l, ev$n, ev$R, f = f_try, p0 = f_try)
  tibble(
    f                = f_try,
    kappa            = kappa(EPS_Y, EPS_L, f_try),
    expected_missing = sum(post[, "possibly missing"]),
    expected_phantom = sum(post[, "phantom"]),
    mean_phi         = mean(feasibility(post))
  )
})

cat("\nSENSITIVITY TO f\n")
print(sensitivity_f, n = 16)

# The number worth quoting: how far the headline moves across the whole range.
cat(sprintf("\n  Expected 'possibly missing' ranges %.1f to %.1f as f goes 0 to 0.15.\n",
            min(sensitivity_f$expected_missing),
            max(sensitivity_f$expected_missing)))

summary(sensitivity_f)

# ---- 7. The map ----
# The richest site, one category, shaded by posterior. Same species, same
# ordering and same look as map_richest_site in the deterministic script, so
# the two can be laid side by side. An asterisk marks links the cameras found.

# -- Top-of-scale colour per category, from map_colors in
#    serra_marin_link_classification_clean.R (Section 2). White is the floor
#    everywhere, so each map runs white -> the colour that category carries in
#    the deterministic figure, and the two are read with one key. The published
#    palette splits phantom and possibly forbidden by whether the other
#    sampling method corroborated them; there is no such split here, so both
#    take their no-evidence colour. --
CATEGORY_COLOUR <- c(
  "recurrent"          = "#C05030",   # dark coral
  "model-elusive"      = "#8A3050",   # deep rose
  "possibly missing"   = "#DBA040",   # amber
  "locally absent"     = "#F9C8B0",   # pale peach
  "locally unique"     = "#B0C4DE",   # light blue
  "weakly-supported"   = "#E8A8B8",   # pink
  "phantom"            = "#D5C8F0",   # light lavender  (no-evidence tint)
  "possibly forbidden" = "#5E3DA0"    # dark purple     (no-evidence tint)
)

# the Box 2 key: phantom and possibly forbidden split by camera evidence.
# Section 9's boxplot and Section 13's panel a both read the split from here.
DET_COLOUR <- c(
  "recurrent"                          = "#C05030",
  "locally unique"                     = "#B0C4DE",
  "possibly missing"                   = "#DBA040",
  "phantom — have evidence"            = "#76C7C0",
  "phantom — no evidence"              = "#D5C8F0",
  "model-elusive"                      = "#8A3050",
  "weakly-supported"                   = "#E8A8B8",
  "locally absent"                     = "#F9C8B0",
  "possibly forbidden — have evidence" = "#1F7E72",
  "possibly forbidden — no evidence"   = "#5E3DA0")

# Richest site by SPECIES richness (plants + pollinators), which is the
# criterion the deterministic script uses. Counting links instead happens to
# pick the same site here, but the two are different questions.
richest <- obs %>%
  filter(ground_truth == 1) %>%
  group_by(focal_site) %>%
  summarise(n_species = n_distinct(lower_level) + n_distinct(higher_level),
            .groups = "drop") %>%
  slice_max(n_species, n = 1) %>%
  pull(focal_site)

# Species ordered by overall degree, matching map_rich in the deterministic
# script. Degree is the number of DISTINCT partners pooled across sites, which
# is not the same as counting (site, partner) rows: the latter sums the
# per-site degrees and gives a different order.
deg_pol <- obs %>% filter(ground_truth == 1) %>%
  group_by(higher_level) %>%
  summarise(deg = n_distinct(lower_level), .groups = "drop")
deg_pla <- obs %>% filter(ground_truth == 1) %>%
  group_by(lower_level) %>%
  summarise(deg = n_distinct(higher_level), .groups = "drop")

ital <- function(x) lapply(strsplit(x, " "),
                           function(y) bquote(italic(.(paste(y, collapse = " ")))))

# make_map(run, category)
#
# One map: the chosen site, shaded by the posterior for the chosen category
# under the chosen run. Geometry, typography and species ordering are taken
# from map_rich in the deterministic script, so any two of these panels, or one
# of these and the deterministic map, can sit side by side without rescaling.
#
#   run       one of the names in run_settings ("A-uniform", "A-degree",
#             "B-uniform", "B-degree"). A-uniform is the direct counterpart of
#             the deterministic map.
#   category  one of the eight in cats$category. Sets both the shaded quantity
#             and the top-of-scale colour.
#   site      defaults to the richest site.
#   camera_marks  which links get an asterisk for a camera record.
#             "assigned"  only links the deterministic rule put in THIS
#                         category. The asterisks then read as corroboration of
#                         that category: of the links called possibly missing,
#                         these are the ones the independent method found.
#             "all"       every camera record at the site, whatever category it
#                         was assigned. Use this to see camera coverage as a
#                         backdrop rather than as a verdict on one category.
#             "none"      no asterisks.
#   frame_assigned  outline in black the cells the DETERMINISTIC rule put in
#             this category. Colour is the posterior, spread over every cell,
#             so nothing otherwise shows where the hard rule drew its line.
#             With the frames both readings are visible: a pale framed cell is
#             a link the rule assigned but the posterior doubts, a dark
#             unframed cell one the posterior favours but the rule gave away.
#   limit     top of the colour scale. NULL stops it at the highest posterior
#             actually reached, which is the honest default: kappa caps every
#             posterior, so a 0-to-1 scale would wash the figure out and
#             overstate confidence. Pass a number to hold several maps on one
#             scale, which is what makes them comparable to each other.
#
# Returns the ggplot, with the scale top attached as attr(, "conf_max"), the
# asterisk count as attr(, "n_marked") and the framed count as attr(, "n_framed").
make_map <- function(run      = "A-uniform",
                     category = "possibly missing",
                     site     = richest,
                     results_df = results,
                     camera_marks = c("assigned", "all", "none"),
                     frame_assigned = TRUE,
                     limit    = NULL,
                     # caption = FALSE drops the footnote so the grid itself
                     # renders larger. Use it when the surrounding document
                     # already states the site, scale, frames and marks.
                     caption  = FALSE) {

  camera_marks <- match.arg(camera_marks)

  if (!category %in% cats$category)
    stop("category must be one of: ", paste(cats$category, collapse = ", "))
  if (!run %in% unique(results_df$run))
    stop("run must be one of: ", paste(unique(results_df$run), collapse = ", "))

  d <- results_df %>%
    filter(run == !!run, focal_site == !!site) %>%
    mutate(conf = .data[[category]])

  if (nrow(d) == 0) stop("no rows for run '", run, "' at site '", site, "'")

  # Levels are taken from this site's own rows, because several species tie on
  # degree and a tie is broken by the order the rows arrive in. Ordering
  # globally and then subsetting picks a different winner and shifts the axis.
  pol_levels <- d %>% distinct(pollinator) %>%
    left_join(deg_pol, by = c("pollinator" = "higher_level")) %>%
    arrange(desc(deg)) %>% pull(pollinator)
  pla_levels <- d %>% distinct(plant) %>%
    left_join(deg_pla, by = c("plant" = "lower_level")) %>%
    arrange(desc(deg)) %>% pull(plant)

  # Not reversed on the y axis: ggplot puts the first level at the bottom,
  # which is where the deterministic map puts the highest-degree plant.
  d <- d %>%
    mutate(pollinator = factor(pollinator, levels = pol_levels),
           plant      = factor(plant,      levels = pla_levels))

  conf_max <- if (is.null(limit)) max(d$conf) else limit

  # Which links carry an asterisk. The shaded category sets the scope, so a
  # possibly forbidden map marks a camera record at any of the six sites while
  # a phantom map marks one at the predicted site. Links the scope did not put
  # in the test are simply unmarked, the same as links the cameras watched and
  # did not find; the map cannot tell those two apart, and the corroboration
  # table in Section 6 is where that distinction lives.
  # the SHADED category sets the scope, not each row's own label, since the
  # asterisks are read against the category the map is about
  mark_scope <- unname(VALIDATION_SCOPE[category])
  d$cam_mark <- cam_at_scope(d, category) == 1

  marked <- switch(camera_marks,
    none     = d[0, ],
    all      = filter(d, cam_mark),
    assigned = filter(d, cam_mark, det_category == category)
  )

  cap_marks <- switch(camera_marks,
    none     = "",
    all      = sprintf(". * marks a camera record at %s (%d)",
                       SCOPE_LABEL[mark_scope], nrow(marked)),
    assigned = sprintf(". * marks a camera record at %s among the %d links assigned to this category (%d of them)",
                       SCOPE_LABEL[mark_scope],
                       sum(d$det_category == category), nrow(marked))
  )

  # cells the deterministic rule assigned to this category
  framed <- if (frame_assigned) filter(d, det_category == category) else d[0, ]
  cap_frame <- if (nrow(framed) > 0)
    sprintf(". Black outlines are the %d links the deterministic rule assigned here",
            nrow(framed)) else ""

  p <- ggplot(d, aes(pollinator, plant, fill = conf)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "white", high = unname(CATEGORY_COLOUR[category]),
                        limits = c(0, conf_max),
                        name = sprintf("P(%s)", category)) +
    scale_x_discrete(labels = ital) +
    scale_y_discrete(labels = ital) +
    labs(x = "Pollinator", y = "Plant",
         caption = if (caption)
           sprintf("%s, run %s. Scale stops at %.2f%s%s.",
                   site, run, conf_max, cap_frame, cap_marks) else NULL) +
    theme_minimal() +
    theme(
      axis.text.x  = element_text(size = 16, angle = 90, vjust = 0.5),
      axis.text.y  = element_text(size = 16),
      legend.title = element_text(size = 16, face = "bold"),
      legend.text  = element_text(size = 14),
      panel.grid   = element_blank()
    )

  # Drawn before the asterisks so a mark is never hidden by a frame edge.
  # inherit.aes = FALSE keeps this layer off the fill scale, so the outline is
  # added without a second entry appearing in the legend.
  if (nrow(framed) > 0) {
    p <- p + geom_tile(data = framed, aes(pollinator, plant),
                       inherit.aes = FALSE, fill = NA,
                       colour = "black", linewidth = 0.45)
  }

  if (nrow(marked) > 0) {
    p <- p + geom_text(data = marked, aes(label = "*"),
                       colour = "grey20", size = 5, vjust = 0.72)
  }

  attr(p, "conf_max") <- conf_max
  attr(p, "n_marked") <- nrow(marked)
  attr(p, "n_framed") <- nrow(framed)
  p
}

# --- what the asterisks mark, by category -----------------------------------
# The two marking modes side by side. camera_marks = "all" puts the same
# `marks_all` asterisks on every map, whatever category is shaded;
# camera_marks = "assigned" splits that same total across the categories, so
# the `confirmed` column sums to it. That is the corroboration result: of the
# links the deterministic rule put in each category, how many did the
# independent method find?
#
# `covered` is the column that keeps the rates honest. A link with no camera
# coverage is unmarked for the same reason as a link the cameras watched and
# did not find, and the map cannot tell them apart. rate_covered divides by
# the links the cameras actually watched; rate_assigned divides by all of them
# and therefore understates corroboration wherever coverage is thin.

camera_mark_summary <- function(run = "A-uniform", site = richest,
                                results_df = results) {

  d <- results_df %>% filter(run == !!run, focal_site == !!site)
  if (nrow(d) == 0) stop("no rows for run '", run, "' at site '", site, "'")

  # each category is counted at its own scope, so `confirmed` comes from that
  # scope rather than from the predicted-site column for all eight. `covered`
  # is that scope's in-test count, the honest denominator for its rate.
  d <- d %>%
    mutate(cam_scope = cam_at_scope(d),
           in_test = as.logical(mapply(
             function(k, i) d[[unname(SCOPE_IN_TEST[VALIDATION_SCOPE[k]])]][i],
             det_category, seq_len(n()))))

  d %>%
    group_by(category = det_category) %>%
    summarise(
      assigned  = n(),
      covered   = sum(in_test, na.rm = TRUE),
      confirmed = sum(cam_scope == 1, na.rm = TRUE),
      .groups   = "drop"
    ) %>%
    right_join(tibble(category = cats$category), by = "category") %>%
    mutate(scope = unname(SCOPE_LABEL[VALIDATION_SCOPE[category]])) %>%
    mutate(across(c(assigned, covered, confirmed), ~ replace_na(.x, 0)),
           rate_assigned = confirmed / pmax(assigned, 1),
           rate_covered  = ifelse(covered > 0, confirmed / covered, NA_real_)) %>%
    arrange(desc(rate_covered), desc(confirmed))
}

MARK_RUN <- "A-uniform"
mark_tbl <- camera_mark_summary(MARK_RUN)

# The total below is what camera_marks = "all" puts on every map. The
# "assigned" mode splits that same total across the categories, so `confirmed`
# is what each map marks and the column sums back to it.
cat(sprintf("\nCAMERA CORROBORATION AT %s (run %s): %d records\n",
            richest, MARK_RUN, sum(mark_tbl$confirmed)))

mark_tbl %>%
  mutate(rate_assigned = sprintf("%.1f%%", 100 * rate_assigned),
         rate_covered  = ifelse(is.na(rate_covered), "-",
                                sprintf("%.1f%%", 100 * rate_covered))) %>%
  print(n = 8, width = Inf)

# --- produce the maps -------------------------------------------------------
# Three categories x four runs x three formats = 36 files. Written as a grid
# rather than as repeated blocks so a change to size or marking applies to all
# of them at once, and so no combination can be silently missed or misnamed.
#
# Each map is also left in the session under the name it is saved as, e.g.
# map_bayes_forbidden_A_uniform, for interactive use.

MAP_CATEGORIES <- c("possibly forbidden", "possibly missing", "phantom")
# single maps for the four prior runs. The heterogeneity twins are shown as
# their own four-panel figures instead, which is where they are read against
# the four-panel figure they mirror.
MAP_RUNS       <- PRIOR_RUNS
MAP_FORMATS    <- c("pdf", "svg", "png")
MAP_MARKS      <- "assigned"     # asterisks only on this category's own links
MAP_W          <- 14
MAP_H          <- 7

# short, file-safe stems: category words, and the run name with anything not
# valid in a filename or an object name collapsed to "_"
map_stem <- c("possibly forbidden" = "forbidden",
              "possibly missing"   = "missing",
              "phantom"            = "phantom")

run_stem <- function(x) gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", x))

map_grid <- expand_grid(category = MAP_CATEGORIES, run = MAP_RUNS) %>%
  mutate(object = sprintf("map_bayes_%s_%s",
                          map_stem[category], run_stem(run)))

map_log <- vector("list", nrow(map_grid))

for (i in seq_len(nrow(map_grid))) {
  cat_i <- map_grid$category[i]
  run_i <- map_grid$run[i]
  obj_i <- map_grid$object[i]

  p <- make_map(run = run_i, category = cat_i, camera_marks = MAP_MARKS)
  assign(obj_i, p)                       # available in the session by name

  for (fmt in MAP_FORMATS) {
    save_fig("maps", file.path(OUT_DIR, paste0(obj_i, ".", fmt)), p,
             width = MAP_W, height = MAP_H)
  }

  map_log[[i]] <- tibble(
    object   = obj_i,
    run      = run_i,
    category = cat_i,
    conf_max = attr(p, "conf_max"),
    asterisks = attr(p, "n_marked")
  )
}

map_log <- bind_rows(map_log)

cat(sprintf("\n\nMAPS WRITTEN: %d combinations x %d formats = %d files in %s\n",
            nrow(map_grid), length(MAP_FORMATS),
            nrow(map_grid) * length(MAP_FORMATS), OUT_DIR))
cat(sprintf("site: %s, camera marks: %s\n\n", richest, MAP_MARKS))
# conf_max in the log is where each colour scale tops out, so it differs from
# map to map. Pass limit = <value> to make_map() to hold several on one scale.
map_log %>%
  mutate(conf_max = round(conf_max, 3)) %>%
  arrange(category, match(run, MAP_RUNS)) %>%
  print(n = Inf, width = Inf)

# --- the four runs side by side, for one category ---------------------------
# make_run_panel("phantom") builds one figure holding all four runs, so the
# effect of the prior is read off a single image rather than by flicking
# between files.
#
# The important argument is `shared_limit`. Each map on its own stretches the
# colour ramp to its own maximum, and those maxima differ a lot between runs,
# most of all between the uniform and the degree priors.
# Four panels on four different scales would make an identical shade mean four
# different probabilities, so the default holds every panel on one scale, the
# highest reached by any of them. That also lets the four legends collapse into
# one. Set shared_limit = FALSE only to inspect a single run's internal
# structure, never to compare runs.
#
# Axis labels are drawn once per edge rather than in all four panels: the
# species are identical everywhere, so repeating 46 names four times spends
# most of the figure on text.
#
#   category      one of cats$category
#   runs          which runs, in order; defaults to all four
#   site, camera_marks, frame_assigned, ...  passed through to make_map().
#                 The black frames are identical in every panel, since the
#                 deterministic assignment does not depend on the run, so they
#                 double as a fixed reference against which the shading moves.
#   ncol          2 gives a 2 x 2 block; 1 or 4 give a strip
#   file          output path; NULL uses a name built from the category
#
# Returns the patchwork object, with the shared scale top as attr(, "limit").

library(patchwork)

make_run_panel <- function(category,
                           # the four prior/model runs. The likelihood
                           # sensitivity run gets its own single maps instead,
                           # so this figure stays a 2 x 2 comparison of priors.
                           runs         = PRIOR_RUNS,
                           site         = richest,
                           camera_marks = "assigned",
                           frame_assigned = TRUE,
                           shared_limit = TRUE,
                           # FALSE drops the shared footnote, which gives the
                           # four grids the space it was using
                           caption      = FALSE,
                           ncol         = 2,
                           width = 24, height = 13, dpi = 150,
                           file = NULL,
                           save = TRUE) {

  if (!category %in% cats$category)
    stop("category must be one of: ", paste(cats$category, collapse = ", "))

  # one scale for all panels: the highest posterior any run reaches here
  lim <- if (shared_limit) {
    max(vapply(runs, function(r)
      max(results[[category]][results$run == r & results$focal_site == site]),
      numeric(1)))
  } else NULL

  raw_maps <- lapply(runs, function(r)
    make_map(run = r, category = category, site = site,
             camera_marks = camera_marks, frame_assigned = frame_assigned,
             limit = lim))
  # read attributes BEFORE adding to the plots, since ggplot drops them
  n_marked <- attr(raw_maps[[1]], "n_marked")
  n_framed <- attr(raw_maps[[1]], "n_framed")

  panels <- lapply(seq_along(runs), function(i) {
    p <- raw_maps[[i]]
    # the shared caption below carries site and scale, so drop the per-panel one
    p <- p + labs(title = runs[i], caption = NULL) +
      theme(plot.title = element_text(size = 15, face = "bold", hjust = 0))
    # keep axis text only on the outer edges
    bottom_row <- i > (length(runs) - ncol)
    left_col   <- (i - 1) %% ncol == 0
    if (!bottom_row) p <- p + theme(axis.text.x  = element_blank(),
                                    axis.title.x = element_blank(),
                                    axis.ticks.x = element_blank())
    if (!left_col)   p <- p + theme(axis.text.y  = element_blank(),
                                    axis.title.y = element_blank(),
                                    axis.ticks.y = element_blank())
    p
  })

  cap <- paste0(
    sprintf("%s. Colour is P(%s); all panels share one scale topping at %.2f, so shades are comparable between runs.",
            site, category, if (is.null(lim)) NA_real_ else lim),
    # the frames are the same in every panel: the hard rule does not vary by run
    if (n_framed > 0)
      sprintf(" Black outlines are the %d links the deterministic rule assigned here, identical in all panels.",
              n_framed) else "",
    if (identical(camera_marks, "none")) ""
    else sprintf(" * marks a camera record (%d).", n_marked))

  fig <- wrap_plots(panels, ncol = ncol, guides = "collect") +
    plot_annotation(tag_levels = "a",
                    caption = if (caption) cap else NULL) &
    theme(plot.tag = element_text(size = 16, face = "bold"))

  if (save) {
    if (is.null(file))
      file <- file.path(OUT_DIR,
                        sprintf("panel_runs_%s.png",
                                if (category %in% names(map_stem))
                                  map_stem[[category]]
                                else gsub("[^a-z]+", "_", category)))
    wrote <- save_fig("maps", file, fig, width = width, height = height,
                      dpi = dpi, bg = "white")
    cat(sprintf("  panel %s: %s   (shared scale top %.3f)\n",
                if (wrote) "written" else "not saved",
                file, if (is.null(lim)) NA_real_ else lim))
  }

  attr(fig, "limit") <- lim
  fig
}

# caption = FALSE: these panels go into note_empirical_bayesian_overview.Rmd,
# which states the site, scale, frames and marks in its own prose, so the
# footnote is redundant there and the four grids get the space instead.
#
# Two figures per category: the four prior runs, and their heterogeneity twins
# in the same panel order, so the pair can be read side by side. Each figure
# takes its own shared colour scale, so compare shapes across the pair and
# shades only within a figure.
#
# Figures are printed only in an interactive session. Under Rscript, R would
# send them to its default device and leave a stray Rplots.pdf duplicating the
# files already written.
cat("\n\nFOUR-RUN PANELS\n")
for (k in MAP_CATEGORIES) {
  panel_het <- make_run_panel(k, caption = FALSE)
  panel_hom <- make_run_panel(
    k, runs = HOM_RUNS, caption = FALSE,
    file = file.path(OUT_DIR, sprintf("panel_runs_%s_no_nu.png", map_stem[k])))
  if (interactive()) {
    print(panel_het)        # the four prior runs
    print(panel_hom)        # their heterogeneity twins
  }
}

# Any other combination is one call, for example
#   make_map("B-degree", "phantom")
#   make_map("A-uniform", "possibly forbidden")
# every camera record at the site rather than only this category's:
#   make_map("A-uniform", "phantom", camera_marks = "all")
# and a shared `limit` puts several on one scale:
#   make_map("A-uniform", "possibly missing", limit = 0.6)


# ---- 8. Category distributions across the runs ----
# Two views of the same posteriors, sharing one category colour key taken from
# the maps. Produced twice: once for the four prior/model runs, and once for
# A-uniform against A-uniform (no nu), which isolates the likelihood.
#
#   a  where the mass goes. Summing a posterior column gives the EXPECTED
#      number of links in that category, which is the honest headline number
#      once the hard label is replaced by a distribution. The tick marks the
#      deterministic count, identical in all four panels, so the gap between
#      tick and bar is exactly what each prior redistributes.
#   b  how confident the posterior gets. The spread of P(category) across every
#      link, which says whether a category's mass is a few confident links or
#      many diffuse ones.
#
# On the kappa line in panel b. kappa, the ceiling on confidence, has two
# versions depending on what the local observation said (see kappa() in
# Section 4):
#
#   O_l = 0, link not recorded locally  (1 - eps_Y)(1 - f)     / ((1 - f) + eps_l)
#   O_l = 1, link recorded locally      (1 - eps_Y)(1 - eps_l) / ((1 - eps_l) + f)
#
# The line in panel b is the first. It carries TWO conditions, and points sit to
# the right of it whenever either is relaxed, which is a result rather than a
# violation.
#
#   1. A uniform prior. B replaces the flat pi_Y with the calibrated score and
#      the degree runs add ecological priors, so the line is drawn only in the
#      uniform-prior panels; the others exceed it and should.
#   2. A link NOT recorded locally (O_l = 0). The derivation is the ceiling for
#      a non-detection, where the local factor contributes only eps_l against
#      1 - f. A positive local detection contributes 1 - eps_l against f, a far
#      sharper contrast, so those links can go higher, up to the O_l = 1
#      version of kappa above. The ones that do are recurrent or model-elusive,
#      the two categories with z_l = 1 and z_r = 1.
#
# Each row mixes both local conditions, so the line cannot be drawn per row.
# The axis label states what it bounds instead.

CAT_ORDER <- cats$category          # taxonomy order: predicted four, then not

# the deterministic counts are a property of the labelling, not of a run, so
# the same reference is drawn in every panel
det_counts <- results %>%
  filter(run == names(run_settings)[1]) %>%
  count(category = det_category, name = "deterministic") %>%
  mutate(category = factor(category, levels = rev(CAT_ORDER)))

si_base <- theme_classic(base_size = 10) +
  theme(axis.line        = element_line(colour = "grey40", linewidth = 0.3),
        axis.ticks       = element_line(colour = "grey40", linewidth = 0.3),
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold", size = 9, hjust = 0),
        panel.spacing    = unit(9, "pt"),
        plot.tag         = element_text(size = 13, face = "bold"),
        legend.position  = "none")

# Built as a function so the same two panels serve both the prior comparison
# and the heterogeneity sensitivity, rather than the second being a copy that
# can drift from the first.
#   runs        which runs to show, left to right
#   kappa_runs  panels that get the kappa line: uniform-prior runs only
distribution_figure <- function(runs, stem, width = 11, height = 7,
                                kappa_runs = runs[1]) {

  post_long <- results %>%
    filter(run %in% runs) %>%
    select(run, all_of(CAT_ORDER)) %>%
    pivot_longer(all_of(CAT_ORDER), names_to = "category", values_to = "p") %>%
    mutate(category = factor(category, levels = rev(CAT_ORDER)),
           run      = factor(run, levels = runs))

  expected_tbl <- post_long %>%
    group_by(run, category) %>%
    summarise(expected = sum(p), .groups = "drop") %>%
    left_join(det_counts, by = "category")

  # kappa does not involve p1 or nu, so it bounds the homogeneous run exactly
  # as it bounds A-uniform
  kappa_line <- tibble(run = factor(kappa_runs, levels = runs),
                       k   = kappa(EPS_Y, EPS_L, F_POS))

  p_mass <- ggplot(expected_tbl, aes(expected, category, fill = category)) +
    geom_col(width = 0.72, colour = "grey35", linewidth = 0.2) +
    geom_point(aes(x = deterministic), shape = 124, size = 2.6,
               colour = "grey15") +
    facet_wrap(~ run, nrow = 1) +
    scale_fill_manual(values = CATEGORY_COLOUR) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.06))) +
    labs(x = "Expected number of links   (| = deterministic count)", y = NULL) +
    si_base

  p_spread <- ggplot(post_long, aes(p, category, fill = category)) +
    geom_vline(data = kappa_line, aes(xintercept = k), linetype = "22",
               colour = "grey45", linewidth = 0.35) +
    # outliers carry the story here (the links that pass kappa), so they are
    # drawn large enough to count rather than as faint dust
    geom_boxplot(width = 0.62, colour = "grey35", linewidth = 0.25,
                 outlier.size = 0.55, outlier.colour = "grey30",
                 outlier.alpha = 0.45, outlier.stroke = 0) +
    geom_text(data = kappa_line, aes(x = k, y = 8.72, label = "kappa"),
              parse = TRUE, inherit.aes = FALSE, hjust = -0.2, size = 2.9,
              colour = "grey35") +
    facet_wrap(~ run, nrow = 1) +
    scale_fill_manual(values = CATEGORY_COLOUR) +
    # headroom so the kappa label sits inside the panel rather than clipped
    scale_y_discrete(expand = expansion(add = c(0.6, 1.0))) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    labs(x = expression("P(category) per link"), y = NULL) +
    si_base +
    theme(strip.text = element_blank())    # run names already label panel a

  fig <- (p_mass / p_spread) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 13, face = "bold"))

  save_fig("distributions", file.path(OUT_DIR, paste0(stem, ".pdf")), fig,
           width = width, height = height)
  save_fig("distributions", file.path(OUT_DIR, paste0(stem, ".png")), fig,
           width = width, height = height, dpi = 300)
  invisible(list(fig = fig, expected = expected_tbl))
}

main_dist <- distribution_figure(PRIOR_RUNS, "fig_category_distributions")
if (interactive()) print(main_dist$fig)

cat("\nEXPECTED COUNTS BY RUN (deterministic count in the first column)\n")
main_dist$expected %>%
  mutate(expected = round(expected, 1)) %>%
  select(category, run, deterministic, expected) %>%
  pivot_wider(names_from = run, values_from = expected) %>%
  arrange(desc(deterministic)) %>%
  print(n = 8, width = Inf)

# --- heterogeneity sensitivity, as its own figure ---------------------------
# The same figure for the four twins, in the same panel order, so it can be
# read directly against the one above. Each pair of panels differs by the
# likelihood alone: same prior, same model role, same rates, one carrying
# heterogeneous p1 and the other the single p1 refitted without it. Anything
# that moves between a panel and its counterpart is nu, and nothing else.
hom_dist <- distribution_figure(HOM_RUNS, "fig_category_distributions_no_nu",
                                kappa_runs = HOM_RUNS[1])
if (interactive()) print(hom_dist$fig)

# Paired by prior, since the question is what nu does WITHIN a prior, not which
# prior is closer to the deterministic counts.
cat("\nHETEROGENEITY SENSITIVITY: shift in expected counts when nu is removed\n")
bind_rows(main_dist$expected %>% mutate(nu = "het"),
          hom_dist$expected  %>% mutate(nu = "hom",
                                        run = sub(" \\(no nu\\)$", "", run))) %>%
  mutate(run = as.character(run)) %>%
  select(category, run, nu, deterministic, expected) %>%
  pivot_wider(names_from = nu, values_from = expected) %>%
  mutate(shift = round(hom - het, 1)) %>%
  select(category, run, deterministic, shift) %>%
  pivot_wider(names_from = run, values_from = shift) %>%
  arrange(desc(deterministic)) %>%
  print(n = 8, width = Inf)


# ---- 9. Camera validation: does P(category) predict corroboration? ----
#
# RATIONALE
# The posterior is built from three sources: the model, the direct observation
# at the focal site, and the replicate counts. The cameras are a fourth source
# it never saw. Each category makes a claim about what is happening at the
# focal site, and each claim implies whether an independent method should or
# should not find the link. Testing those implications validates the
# CATEGORIES rather than the arithmetic that produced them.
#
# THE TEST
# One logistic regression per category, over every link a camera watched:
#
#     camera ~ P(category)                       raw
#     camera ~ P(category) + O_l                 direct observation held fixed
#     camera ~ P(category) + O_l + focal_site    and camera placement too
#
# reported as an odds ratio per one standard deviation of that category's
# posterior. The raw model is close to tautological, because the categories are
# defined partly BY O_l, so P(category) largely re-expresses the observation.
# The second model is the real test: among links whose direct observation was
# the same, does the posterior still say which ones the cameras find?
#
# TWO SAMPLES, TWO QUESTIONS
# Those fits use every link the scope watched. Across that whole set a low
# P(category) usually means the link belongs to another category, so what is
# asked is whether the posterior sorts links in a way the cameras agree with.
# A second pass fits the same model to one category's own links alone, which is
# the narrower claim panel d of fig:posterior_zoom makes: among the links the
# deterministic rule already assigns to the category, do the weaker assignments
# carry the camera records?
#
# WHAT VARIES INSIDE ONE CATEGORY
# Nothing in the evidence. A deterministic label fixes Y, O_l and n, and R is
# the same for every link, so the three likelihood factors take one value right
# across the category and only the prior separates the links. Possibly
# forbidden fixes Y = 0, O_l = 0 and n = 0, and the run reported here is
# B-uniform, whose prior is pi_Y = q with pi_l = pi_r = 1/2. Its posterior is
# therefore a strictly decreasing function of the calibrated model score alone.
# Under a flat prior it would be one number for every link and no fit would be
# possible. The within-category odds ratio measures how well the prior orders
# links the evidence cannot separate.
#
# THE MODELS, AS FITTED  (cam_fit_one)
#
#     glm(cam_y ~ Ps + O_l,              family = binomial)
#     glm(cam_y ~ Ps + O_l + focal_site, family = binomial)
#
# The first asks whether the posterior predicts a camera record among links
# whose direct observation is the same, and its odds ratio is the one the
# verdict and the main text quote. The second adds the site and checks that the
# first is not a map of where the cameras happened to be. O_l is carried only
# where it varies: inside one category every link shares it, so the pair there
# is cam_y ~ Ps and cam_y ~ Ps + focal_site.
#
# cam_y is the camera column the scope asks about. Ps is the category's
# posterior, centred and divided by its standard deviation in the sample being
# fitted, so exp(b_Ps) is the odds ratio per standard deviation, and the two
# samples' standard deviations are different numbers.
#
# THE POSTERIOR BEING TESTED
# P(possibly forbidden) is that column of posterior() (Section 4), the category
# whose signature (z_Y, z_l, z_r) is (0, 0, 0): the model says no, the link was
# not recorded here, and it was not recorded in the replicates. For each link
# the function multiplies four factors and normalises:
#
#   L_c    = [(1 - eps_Y2) if Y = 0 else eps_Y2]^s     the model
#            * [(1 - f) if O_l = 0 else f]             this site
#            * f^n (1 - f)^(R - n)                     the replicates
#            * (1 - pi_Y)(1 - pi_l)(1 - pi_r)          the prior
#   P(c|E) = L_c / sum of L over the eight categories
#
# eps_Y2 is the model's false-positive rate and f the rate at which an
# unrealised link is recorded anyway. The replicate factor is the plain
# binomial rather than the beta-binomial: a z_r = 0 category carries p0 = f and
# nu = Inf, so link heterogeneity never reaches it. In B-uniform s = 0 leaves
# the model factor at 1, pi_Y is the calibrated score q, and pi_l = pi_r = 1/2.
#
# VARIABLES
#   camera        outcome, but NOT one column for all eight categories. Each
#                 category is tested at its own scope (VALIDATION_SCOPE, top of
#                 file), because a camera record is evidence about the LINK and
#                 is sought where the label leaves the link's status open:
#                 cam_any for possibly forbidden, cam_other for locally unique,
#                 cam_both for recurrent, and the predicted-site `camera`
#                 column for the other five. The scope also fixes who is in the
#                 test, so the four samples differ in size and rows with
#                 different scopes are not comparable.
#                 What a zero means: the candidate set for a method at a site is
#                 the full plant x pollinator grid of the species THAT METHOD
#                 recorded there, so a link has a camera row only when BOTH
#                 partners appear in that site's camera data. Of the 673 links
#                 without one, 424 lack the pollinator, 158 the plant, 91 both.
#                 So camera = 0 means the cameras caught both species at that
#                 site but never together, which is a real negative; it does NOT
#                 mean a camera was trained on that particular pair. Links the
#                 scope never watched are excluded, since they can neither
#                 confirm nor refute.
#                 Note the selection this implies: a pollinator enters a site's
#                 camera set only if the cameras detected it there at all, so
#                 the graded subset is enriched for camera-detectable species
#                 and coverage ranges from 41% to 82% across sites. That is one
#                 reason focal_site is carried as a covariate below.
#   P(category)   predictor. The posterior for the category under test,
#                 standardised so the odds ratio is per SD and categories with
#                 different spreads stay comparable.
#   O_l           covariate. The direct-observation record, 1/0.
#   focal_site    covariate. Six levels. Cameras were not placed at random, so
#                 a category could look corroborated merely by sitting at
#                 well-watched sites.
#
# PARAMETERS
#   None are fitted here beyond the regression coefficients. This test needs no
#   camera detection rate and no false-positive rate, unlike a calibration
#   check: it asks only whether the posterior ORDERS links correctly, not
#   whether its absolute values are right. The posterior itself still carries
#   eps_l, which was estimated from these same cameras, so the evidence is not
#   fully independent. Holding O_l fixed is what limits that exposure, since
#   eps_l enters through the local axis.
#
# READING THE OUTPUT
#
# "adj" throughout means ADJUSTED FOR O_l, the direct-observation record. Two
# models are fitted, and every column below comes from one of them:
#
#   OR_adj,      lo_adj, hi_adj, p_adj   <-  cam_y ~ Ps + O_l
#   OR_adj_site,                p_adj_site <- cam_y ~ Ps + O_l + focal_site
#
# So the second is the first PLUS site, not site instead of O_l.
#
#   n, confirmed   size of the DETERMINISTIC category within this category's
#                  scope sample, and how many of those the cameras recorded
#                  under that scope. Not the size of the whole category:
#                  possibly forbidden has 941 links in total and 638 here.
#                  Descriptive only: the regressions use the whole sample.
#   OR_adj, p_adj  the decisive columns. Odds ratio per 1 SD of this category's
#                  posterior, with O_l held fixed, and its p-value.
#                  OR > 1  a higher posterior goes with MORE camera records
#                  OR < 1  a higher posterior goes with FEWER camera records
#                  OR = 1  the posterior says nothing the observation had not.
#                  An odds ratio is a multiplier on the odds p/(1-p), not on the
#                  probability, so 1.6 is NOT "1.6 times as likely".
#   pct_avg        the same effect on the probability scale, which is what to
#   pct_1sd        quote in prose. Every link is predicted twice from the
#                  O_l-adjusted model, once at the average posterior (pct_avg)
#                  and once one SD above it (pct_1sd), then averaged across
#                  links. Averaging
#                  is necessary because a fixed odds ratio implies DIFFERENT
#                  probability changes at different starting points, smaller
#                  among locally unobserved links, where camera records are
#                  rare, than among observed ones. Averaging over the links
#                  respects the real mix of O_l and answers "for a typical link
#                  here, how much does the chance of a camera record move?".
#                  Read these together with p_adj: a tiny p with a gap of a few
#                  points is a clean signal in a large sample, not a large
#                  effect.
#   verdict        does the significant effect run the way the category
#                  predicts? The expected direction is set below per category,
#                  from what the category claims ecologically rather than from
#                  its z_l bit. Those differ: possibly missing carries z_l = 0,
#                  yet its whole claim is that the interaction IS present and
#                  was missed, so the cameras should find it MORE often.
#   lo_adj, hi_adj the 95% interval on OR_adj, so the precision of the
#                  decisive estimate is visible beside it.
#   OR_adj_site    OR_adj with focal_site added as well, since camera coverage
#   p_adj_site     runs from 41% to 82% across sites. A category could
#                  otherwise look corroborated merely by sitting at
#                  well-watched sites.
#
# A model without covariates is deliberately NOT reported. The categories are
# defined partly BY O_l, so it largely re-expresses the observation and can
# carry the opposite sign to OR_adj, as possibly missing once did. It invited
# being read against the verdict, which it cannot support. Restoring it means
# adding one glm call to cam_fit_one.

# What each category claims, and therefore what the cameras should show. Read
# each expectation against its scope (VALIDATION_SCOPE, top of file): the
# direction is a claim about the records sought under that scope, not about
# camera records in general.
cam_expectation <- tibble::tribble(
  ~category,             ~expect,     ~rationale,
  "recurrent",           "higher",
  "Predicted and recorded both here and in replicates. Every source agrees the interaction is real, so an independent method should find it at the predicted site and at one of the others.",
  "locally unique",      "lower",
  "Predicted and recorded here but in no replicate. Presence here is already established, so the open question is whether the link is realised elsewhere; a genuinely unique link should be found LESS often at the other five sites. A record there means the label was wrong.",
  "possibly missing",    "higher",
  "Predicted and recorded in replicates but not here. The claim is that the interaction is present and direct observation missed it, so an independent method should recover it more often than for comparable unobserved links.",
  "phantom",             "unclear",
  "Predicted but recorded nowhere. Either a model false positive, in which case the camera finds nothing, or an interaction this method cannot see, in which case it does. The two readings predict opposite outcomes, which is why the prescribed action is an independent method rather than more effort.",
  "model-elusive",       "higher",
  "Recorded here and in replicates but never predicted. The observations already agree it is real and the failure is the model's, so the camera should find it.",
  "weakly-supported",    "lower",
  "Recorded here only, neither predicted nor seen in any replicate. The thinnest positive evidence in the taxonomy, and a single record that may be a false detection, so an independent method should mostly fail to confirm it.",
  "locally absent",      "lower",
  "Not predicted, recorded in replicates, not here. Feasible in the system but not realised at this site, so the camera should not find it here.",
  "possibly forbidden",  "lower",
  "Not predicted and recorded nowhere. Either genuinely impossible or invisible to every method in use, and either way the camera should rarely find it at any site."
) %>%
  dplyr::mutate(scope = unname(VALIDATION_SCOPE[category]))

stopifnot(!any(is.na(cam_expectation$scope)),
          setequal(cam_expectation$category, cats$category))

# One category, one run: three nested models, odds ratio per SD of the
# posterior. `k` is the category, whose posterior is the predictor; `outcome`
# names the camera column its scope tests, so the same fit serves every scope.
cam_fit_one <- function(d, k, outcome = "camera") {
  d$P <- d[[k]]
  d$cam_y <- as.integer(d[[outcome]])

  # Returned when no fit is possible: the posterior is constant across the
  # sample, or the camera outcome is. Same columns as a successful fit, so the
  # stacked report can never come out ragged.
  no_fit <- tibble(b0 = NA_real_, b_Ps = NA_real_, se_Ps = NA_real_,
                   OR_adj = NA_real_, lo_adj = NA_real_, hi_adj = NA_real_,
                   p_adj = NA_real_, OR_adj_site = NA_real_, p_adj_site = NA_real_,
                   pr_avg = NA_real_, pr_1sd = NA_real_)
  if (dplyr::n_distinct(round(d$P, 9)) < 2) return(no_fit)
  if (dplyr::n_distinct(d$cam_y) < 2) return(no_fit)

  d$Ps <- as.numeric(scale(d$P))

  # Two models, each fitted once. The adjusted one decides the verdict and is
  # also what the probability translation below predicts from, so it is kept
  # rather than refitted. A model without covariates is not reported: the
  # categories are defined partly BY O_l, so it largely re-expresses the
  # observation and can even carry the opposite sign.
  # O_l is carried only where it varies. Inside a single category every link
  # shares it, and a constant term would be dropped from the fit anyway.
  ol <- if (dplyr::n_distinct(d$O_l) > 1) " + O_l" else ""
  m_adj  <- glm(as.formula(paste0("cam_y ~ Ps", ol)),
                family = binomial, data = d)
  m_site <- glm(as.formula(paste0("cam_y ~ Ps", ol, " + focal_site")),
                family = binomial, data = d)

  # The odds ratio the manuscript quotes and its test, in one place.
  # summary.glm's four columns are Estimate, Std. Error, z value, Pr(>|z|), so
  # exp(Estimate) IS the "multiplies the odds by" figure, and the p returned
  # here IS the Wald test on that coefficient. Binomial fixes the dispersion at
  # 1, so it is a z test and not a likelihood ratio.
  est <- function(m) {
    co <- summary(m)$coefficients
    if (!"Ps" %in% rownames(co)) return(rep(NA_real_, 4))
    c(exp(co["Ps", 1]),
      exp(co["Ps", 1] - 1.96 * co["Ps", 2]),
      exp(co["Ps", 1] + 1.96 * co["Ps", 2]),
      co["Ps", 4])
  }
  a <- est(m_adj)
  b <- est(m_site)

  # The same effect on the probability scale, which is what a reader without a
  # regression background can act on. An odds ratio is constant by
  # construction, but the probability change it implies is not: the same odds
  # ratio moves the chance less where it starts low (locally unobserved links)
  # than where it starts higher. So rather than quote one stratum, predict every
  # link twice, once at the average posterior and once a standard deviation
  # above it, and average over the links. That respects the actual mix of O_l in
  # the data and answers "for a typical link here, how much does the chance
  # move?".
  d0 <- d; d0$Ps <- 0                       # at the average posterior
  d1 <- d; d1$Ps <- 1                       # one SD above it

  # The coefficients everything else is built from: OR_adj = exp(b_Ps), its
  # interval exp(b_Ps +- 1.96 se_Ps), and where Ps is the only predictor the
  # two chances are plogis(b0) and plogis(b0 + b_Ps).
  co <- summary(m_adj)$coefficients
  has_Ps <- "Ps" %in% rownames(co)

  tibble(b0     = unname(co["(Intercept)", 1]),
         b_Ps   = if (has_Ps) unname(co["Ps", 1]) else NA_real_,
         se_Ps  = if (has_Ps) unname(co["Ps", 2]) else NA_real_,
         OR_adj = a[1], lo_adj = a[2], hi_adj = a[3], p_adj = a[4],
         OR_adj_site = b[1], p_adj_site = b[4],
         pr_avg = mean(predict(m_adj, d0, type = "response")),
         pr_1sd = mean(predict(m_adj, d1, type = "response")))
}

# Each category is tested at its own scope, so each gets its own sample: the
# links the cameras could have recorded under that scope, and the camera
# outcome that scope asks about. The fit still runs over ALL links in that
# sample, not just the ones the deterministic rule assigned to the category,
# because the predictor is the category's posterior over every link.
camera_validation <- function(run_name, results_df = results, alpha = 0.05) {
  run_rows <- results_df %>% filter(run == !!run_name)
  map_dfr(cam_expectation$category, function(k) {
    e  <- cam_expectation %>% filter(category == k)
    oc <- unname(SCOPE_OUTCOME[e$scope])
    wc <- unname(SCOPE_IN_TEST[e$scope])
    d  <- run_rows %>% filter(.data[[wc]])
    bind_cols(
      tibble(category = k, expect = e$expect, scope = e$scope,
             n_in_test             = nrow(d),
             links_in_category     = sum(d$det_category == k),
             confirmed_in_category = sum(d$det_category == k &
                                         as.integer(d[[oc]]) == 1)),
      cam_fit_one(d, k, outcome = oc)
    )
  }) %>%
    mutate(
      # the O_l-adjusted model decides: the posterior must beat the observation
      verdict = case_when(
        is.na(p_adj)                    ~ "not estimable",
        p_adj >= alpha                  ~ "no signal",
        expect == "unclear"             ~ "signal, no direction predicted",
        expect == "higher" & OR_adj > 1 ~ "supported",
        expect == "lower"  & OR_adj < 1 ~ "supported",
        TRUE                            ~ "CONTRADICTED"
      ),
      run = run_name, .before = 1
    )
}

cat("\n\n=====================================================================\n")
cat("CAMERA VALIDATION OF THE CATEGORIES\n")
cat("=====================================================================\n")
# Coverage is now per scope, not one figure: each scope admits the links the
# cameras could have recorded under it, so the four samples differ in size.
cam_cov <- results %>% filter(run == names(run_settings)[1])
n_run   <- nrow(cam_cov)
cat(sprintf("Links assessed: %d. Camera coverage and records, per scope:\n", n_run))
for (sc in names(SCOPE_LABEL)) {
  wc <- unname(SCOPE_IN_TEST[sc]); oc <- unname(SCOPE_OUTCOME[sc])
  inn <- cam_cov[[wc]]
  cat(sprintf("  %-37s in test %4d (%2.0f%%); %4d carry a record\n",
              SCOPE_LABEL[sc], sum(inn), 100 * mean(inn),
              sum(as.integer(cam_cov[[oc]])[inn] == 1, na.rm = TRUE)))
}
cat(sprintf("  %-37s %s\n", "",
            paste("scopes used:",
                  paste(sprintf("%s = %s", names(VALIDATION_SCOPE),
                                SCOPE_LABEL[VALIDATION_SCOPE]), collapse = "; "))))

cam_report <- map_dfr(names(run_settings), camera_validation)

# Printed as one table, 32 rows, one per category per run. Every column is
# either quoted somewhere or feeds the summary below; nothing is carried for
# reference only. Reading order: scope says where the evidence came from,
# n_test how many links that admitted, then the decisive OR_adj with its
# interval and p, then the same effect as a chance of a record, then the
# site-adjusted check, then the verdict built from them. n and confirmed
# describe the deterministic category within that sample, not the regression,
# which uses the whole sample.
# cam_report_out is both printed and written, so the console table and the CSV
# carry the same columns under the same names. Rounding is the only difference
# between them: the CSV keeps full precision.
cam_report_out <- cam_report %>%
  transmute(
    run, category, expect,
    scope     = unname(SCOPE_LABEL[scope]),
    n_test    = n_in_test,                 # links the cameras could have found
    n         = links_in_category,         # of those, assigned to this category
    confirmed = confirmed_in_category,     # of those, carrying a record
    OR_adj, lo_adj, hi_adj, p_adj,         # decisive: O_l held fixed, with CI
    pct_avg   = 100 * pr_avg,              # chance at the average posterior
    pct_1sd   = 100 * pr_1sd,              # chance one SD above it
    OR_adj_site, p_adj_site,               # the same, with site added too
    verdict
  ) %>%
  arrange(match(category, cats$category), match(run, names(run_settings)))

cat("\n  adj = adjusted for O_l, the direct-observation record.\n")
cat("    OR_adj      lo_adj hi_adj p_adj       <-  cam_y ~ Ps + O_l\n")
cat("    OR_adj_site               p_adj_site  <-  cam_y ~ Ps + O_l + focal_site\n\n")

cam_report_out %>%
  mutate(across(c(OR_adj, lo_adj, hi_adj, OR_adj_site), ~ round(.x, 2)),
         across(c(p_adj, p_adj_site), ~ signif(.x, 2)),
         across(c(pct_avg, pct_1sd), ~ round(.x, 1))) %>%
  print(n = Inf, width = Inf)

# The table above is the full record: 32 rows, one per category per run. This
# collapses it to one row per category, which is the version to read first and
# the one to lift into the SI. Two things make the collapse possible. n and
# confirmed describe the deterministic labelling, not the fit, so they are
# identical across runs and are stated once. And each run's contribution to
# the argument is a single number, OR_adj, since that is what the verdict uses.
# The question the summary answers is therefore "does this category behave as
# it claims, and do the four priors agree?", which the wide table can only be
# read down a column to answer.

SIG    <- 0.05
# The verdict counts agreement among the four PRIOR runs. The likelihood
# sensitivity run keeps its column, so its verdicts can be read off directly,
# but it does not count toward the tally: it is a near-copy of A-uniform and
# would inflate the appearance of independent replication.
N_RUNS <- length(PRIOR_RUNS)

stars <- function(p) case_when(is.na(p) ~ "",
                               p < 0.001 ~ "***",
                               p < 0.01  ~ "**",
                               p < SIG   ~ "*",
                               TRUE      ~ "")

# a range across runs, collapsed to one value when the rounded ends agree
rng_txt <- function(x, fmt = "%.0f") {
  a <- sprintf(fmt, min(x)); b <- sprintf(fmt, max(x))
  if (a == b) a else paste0(a, "-", b)
}

cam_by_run <- cam_report %>%
  filter(run %in% PRIOR_RUNS) %>%
  mutate(cell = ifelse(is.na(OR_adj), "--",
                       sprintf("%.2f%s", OR_adj, stars(p_adj)))) %>%
  select(category, run, cell) %>%
  pivot_wider(names_from = run, values_from = cell)

# Eight odds-ratio columns would be unreadable, and the question the twins
# answer is narrow: does removing nu change the CALL? So each twin is compared
# with its own base run and the four comparisons collapse to one column. A call
# is the pair (significant or not, and which way), which is exactly what the
# verdict is built from.
cam_no_nu <- cam_report %>%
  mutate(call = case_when(is.na(p_adj) ~ "na",
                          p_adj >= SIG ~ "none",
                          OR_adj > 1   ~ "up",
                          TRUE         ~ "down"),
         base = sub(" \\(no nu\\)$", "", run)) %>%
  # exactly two rows per (category, base): a run and its twin. They agree when
  # the two calls are the same, so no reshaping is needed.
  group_by(category, base) %>%
  summarise(same = n_distinct(call) == 1, .groups = "drop_last") %>%
  summarise(no_nu = sprintf("%d/%d same", sum(same), n()), .groups = "drop")

cam_summary <- cam_report %>%
  mutate(
    # significant AND running the way the category claims, or against it
    right_way = p_adj < SIG & ((expect == "higher" & OR_adj > 1) |
                               (expect == "lower"  & OR_adj < 1)),
    wrong_way = p_adj < SIG & ((expect == "higher" & OR_adj < 1) |
                               (expect == "lower"  & OR_adj > 1))
  ) %>%
  group_by(category, expect, scope) %>%
  summarise(
    n         = first(links_in_category),
    confirmed = first(confirmed_in_category),
    n_test    = first(n_in_test),
    pct_conf  = round(100 * first(confirmed_in_category) /
                            first(links_in_category)),
    n_sig     = sum(p_adj < SIG & run %in% PRIOR_RUNS,   na.rm = TRUE),
    supports  = sum(right_way    & run %in% PRIOR_RUNS,  na.rm = TRUE),
    against   = sum(wrong_way    & run %in% PRIOR_RUNS,  na.rm = TRUE),
    # of the runs that found a directional effect, how many keep it once
    # camera placement is adjusted for as well
    site_ok   = sum((right_way | wrong_way) & p_adj_site < SIG &
                    run %in% PRIOR_RUNS, na.rm = TRUE),
    # the probability translation, ranged over the runs that found an effect.
    # scalar if(), not ifelse(), because ifelse evaluates both branches and
    # the range of an empty selection would be -Inf
    chance    = local({
      keep <- !is.na(p_adj) & p_adj < SIG & run %in% PRIOR_RUNS
      if (!any(keep)) "--" else
        sprintf("%s -> %s", rng_txt(100 * pr_avg[keep]),
                            rng_txt(100 * pr_1sd[keep]))
    }),
    .groups   = "drop"
  ) %>%
  mutate(
    verdict = case_when(
      expect == "unclear"         ~ sprintf("no direction predicted (%d/%d signal)",
                                            n_sig, N_RUNS),
      against > 0 & supports == 0 ~ sprintf("CONTRADICTED in %d/%d", against, N_RUNS),
      against > 0                 ~ sprintf("mixed: %d for, %d against",
                                            supports, against),
      supports > 0                ~ sprintf("supported in %d/%d", supports, N_RUNS),
      TRUE                        ~ sprintf("no signal (0/%d)", N_RUNS)),
    site = case_when(
      supports + against == 0        ~ "",
      site_ok == supports + against  ~ "holds",
      TRUE ~ sprintf("%d of %d", site_ok, supports + against))
  )

cam_summary_tbl <- cam_summary %>%
  left_join(cam_by_run, by = "category") %>%
  left_join(cam_no_nu,  by = "category") %>%
  mutate(scope = unname(SCOPE_LABEL[scope])) %>%
  select(category, expect, scope, n, confirmed, pct_conf, n_test,
         all_of(PRIOR_RUNS), verdict, site, no_nu,
         `chance range across priors` = chance) %>%
  arrange(match(category, cats$category))

# COLUMNS
#   scope         where this category's evidence is sought (VALIDATION_SCOPE).
#                 It sets both what counts as a camera record and who is in
#                 the test, so the columns below are not comparable across
#                 rows with different scopes.
#   n, confirmed  size of the DETERMINISTIC category within that scope's
#                 sample, and how many of those the cameras recorded under the
#                 scope, with pct_conf the share. Not the size of the whole
#                 category. Identical in every run, so stated once.
#                 Descriptive only: the regressions use the whole sample.
#   n_test        that sample: the links the cameras could have recorded under
#                 this scope. Smallest for recurrent, which needs a link
#                 watched at the predicted site AND at >= 1 other one.
#   run columns   OR_adj, the odds ratio per 1 SD of that category's posterior
#                 with the direct observation held fixed. Above 1, a higher
#                 posterior goes with MORE camera records at that scope.
#                 *** p<0.001   ** p<0.01   * p<0.05
#   verdict       how many runs move the way the category claims. Read it with
#                 expect, which is the ecological claim, not the z_l bit.
#   site          of those runs, how many survive adjusting for camera
#                 placement too. Blank where no run found a direction.
#   no_nu         how many of the four priors give the SAME call once link
#                 heterogeneity is removed. A call is "significant and upward",
#                 "significant and downward", or "no signal", which is what the
#                 verdict is built from. 4/4 means nu changes nothing here.
#   chance range  camera-record chance in percent at the average posterior ->
#   across priors one SD above it, ranged over the significant runs. This is
#                 the figure to quote in prose, not the odds ratio. A single
#                 run's pair is printed by the main-text block below, since
#                 the manuscript quotes one run rather than the range.
cat("\n\nSUMMARY: one row per category, the four runs side by side\n\n")
print(cam_summary_tbl, n = Inf, width = Inf)

# --- the figures quoted in the main text ------------------------------------
# The manuscript quotes one run and one category, so those numbers sit in a
# single cell of the 32-row table above. This block lifts them out, so a
# sentence can be checked against four lines instead of hunting a cell.
# Two denominators are printed deliberately: the scope sample is what the
# regression used, while the main text's percentage is out of every link the
# deterministic rule assigned to the category, watched or not.
MAIN_RUN <- "B-uniform"
MAIN_CAT <- "possibly forbidden"

main_row <- cam_report %>% filter(run == MAIN_RUN, category == MAIN_CAT)
stopifnot(nrow(main_row) == 1)
main_assigned <- sum(results$run == MAIN_RUN & results$det_category == MAIN_CAT)

cat(sprintf("\n\nMAIN-TEXT FIGURES (%s, %s, evidence from %s)\n",
            MAIN_RUN, MAIN_CAT, SCOPE_LABEL[main_row$scope]))
cat(sprintf("  odds multiplier per SD of posterior : %.2f   (p = %.2g, n = %d)\n",
            main_row$OR_adj, main_row$p_adj, main_row$n_in_test))
cat(sprintf("  chance of a camera record           : %.0f%% at the average posterior -> %.0f%% at +1 SD\n",
            100 * main_row$pr_avg, 100 * main_row$pr_1sd))
cat(sprintf("  site-adjusted                       : %.2f   (p = %.2g)\n",
            main_row$OR_adj_site, main_row$p_adj_site))
cat(sprintf("  records: %d of %d in the scope sample (%.1f%%), %d of %d assigned (%.1f%%)\n",
            main_row$confirmed_in_category, main_row$links_in_category,
            100 * main_row$confirmed_in_category / main_row$links_in_category,
            main_row$confirmed_in_category, main_assigned,
            100 * main_row$confirmed_in_category / main_assigned))

# --- the same test inside the category --------------------------------------
# The fit above uses the whole scope sample. This one uses only the links the
# deterministic rule assigns to the category, which is what panel d of
# fig:posterior_zoom shows. One run, the one the main text quotes. O_l is the
# same for all of them, so cam_fit_one drops it and OR_adj is the plain
# cam_y ~ Ps; see WHAT VARIES INSIDE ONE CATEGORY at the head of the section
# for what is left to order the links.
MAIN_SCOPE   <- main_row$scope
MAIN_OUTCOME <- unname(SCOPE_OUTCOME[MAIN_SCOPE])
MAIN_IN_TEST <- unname(SCOPE_IN_TEST[MAIN_SCOPE])

cam_within_links <- results %>%
  filter(run == MAIN_RUN, det_category == MAIN_CAT, .data[[MAIN_IN_TEST]])

# P_avg and P_1sd are the two posteriors the chances are predicted at: the
# sample mean, and one standard deviation above it. Ps is the only predictor
# here, so each chance is a single fitted value and not an average over a mix.
cam_within <- bind_cols(
  tibble(run        = MAIN_RUN,
         category   = MAIN_CAT,
         n          = nrow(cam_within_links),              # assigned and watched
         assigned   = main_assigned,                       # assigned, watched or not
         records    = sum(as.integer(cam_within_links[[MAIN_OUTCOME]])),
         distinct_P = n_distinct(round(cam_within_links[[MAIN_CAT]], 9)),
         P_avg      = mean(cam_within_links[[MAIN_CAT]]),
         sd_P       = sd(cam_within_links[[MAIN_CAT]]),
         P_1sd      = P_avg + sd_P),
  cam_fit_one(cam_within_links, MAIN_CAT, outcome = MAIN_OUTCOME))

cat(sprintf("\n\nWITHIN THE CATEGORY: %s only, %s, n = %d of %d assigned\n",
            MAIN_CAT, SCOPE_LABEL[MAIN_SCOPE], cam_within$n, cam_within$assigned))
cam_within %>%
  mutate(across(c(OR_adj, lo_adj, hi_adj, OR_adj_site), ~ round(.x, 2)),
         across(c(p_adj, p_adj_site), ~ signif(.x, 2)),
         across(c(sd_P, pr_avg, pr_1sd), ~ round(.x, 3))) %>%
  print(width = Inf)

# THE MAIN-TEXT SENTENCE, NUMBER BY NUMBER. This table is where it comes from.
#   "Among the 638 links categorized as possibly forbidden, each standard
#    deviation of possibly forbidden posterior multiplies the odds of a camera
#    record by 0.72 (Wald test, p = 0.002)."
#   638   = n          assigned the category AND watched by a camera
#   0.72  = OR_per_SD  exp(b_Ps), fitted by cam_fit_one's est() above
#   0.002 = p          the Wald z test on b_Ps, Pr(>|z|) from summary.glm
# The sentence that follows it in the manuscript, the chance of a record at the
# average posterior and one SD above it, is `chance`: pr_avg and pr_1sd, which
# are probabilities from predict(type = "response"), not odds.
cam_within_or <- cam_within %>%
  transmute(run, n, records,
            b0        = round(b0, 3),
            b_Ps      = round(b_Ps, 3),
            se_Ps     = round(se_Ps, 3),
            OR_per_SD = sprintf("%.2f (%.2f to %.2f)", OR_adj, lo_adj, hi_adj),
            p         = signif(p_adj, 2),
            P_avg     = round(P_avg, 3),
            P_1sd     = round(P_1sd, 3),
            chance    = sprintf("%.1f%% -> %.1f%%", 100 * pr_avg, 100 * pr_1sd),
            OR_site   = sprintf("%.2f", OR_adj_site),
            p_site    = signif(p_adj_site, 2))
print(cam_within_or, width = Inf)

# --- the comparison in a boxplot ---------------------------------------
# The regression asks whether the posterior moves the chance of a record. This
# asks it the other way round, which is what the eye reads: the links a camera
# caught against the ones it did not. Same links, same run.
cam_box_d <- cam_within_links %>%
  transmute(P   = .data[[MAIN_CAT]],
            cam = factor(as.integer(.data[[MAIN_OUTCOME]]), levels = c(0, 1),
                         labels = c("no record", "camera record")))

# Shapiro-Wilk per group: is the posterior normal within a group? Per group,
# since the question is the within-group shape, not the pooled one.
cam_box_shapiro <- cam_box_d %>%
  group_by(group = cam) %>%
  group_modify(~ {
    s <- shapiro.test(.x$P)
    tibble(n = nrow(.x), W = round(unname(s$statistic), 4),
           p = signif(s$p.value, 2))
  }) %>%
  ungroup()                                      # neither group is normal

# Levene: do the two groups have the same spread? An ANOVA on the absolute
# deviation from the group MEDIAN, which is car::leveneTest's default
# (Brown-Forsythe) and the version that does not assume normality.
cam_box_lev_d <- cam_box_d %>%
  group_by(cam) %>%
  mutate(absdev = abs(P - median(P))) %>%
  ungroup()
cam_box_lev_a <- anova(lm(absdev ~ cam, data = cam_box_lev_d))

cam_box_levene <- tibble(
  test = "Levene, median-centred (Brown-Forsythe)",
  df1  = cam_box_lev_a$Df[1],
  df2  = cam_box_lev_a$Df[2],
  F    = round(cam_box_lev_a$`F value`[1], 3),
  p    = signif(cam_box_lev_a$`Pr(>F)`[1], 2))   # the spreads differ

# Normality fails by construction: the posterior takes a few dozen discrete
# values, so ranks are what the groups can be compared with. Levene bears on
# reading the result as a shift rather than as general dominance.
cam_box_test <- wilcox.test(P ~ cam, data = cam_box_d, conf.int = TRUE)

cam_box_tbl <- cam_box_d %>%
  group_by(group = cam) %>%
  summarise(n = n(), mean = mean(P), sd = sd(P), median = median(P),
            q25 = quantile(P, 0.25), q75 = quantile(P, 0.75), .groups = "drop") %>%
  mutate(across(c(mean, sd, median, q25, q75), ~ round(.x, 3)))

# shift is Hodges-Lehmann: the median posterior difference, no record minus
# camera record, so a positive value is the direction the odds ratio implies.
cam_box_stat <- tibble(
  test  = "Wilcoxon rank sum, two-sided",
  W     = unname(cam_box_test$statistic),
  p     = signif(cam_box_test$p.value, 2),
  shift = round(unname(cam_box_test$estimate), 4),
  lo    = round(cam_box_test$conf.int[1], 4),
  hi    = round(cam_box_test$conf.int[2], 4))

# The same gap in standard deviations: difference in means over the pooled
# within-group SD. Reported beside the rank test, not in place of it.
cam_box_effect <- cam_box_d %>%
  group_by(cam) %>%
  summarise(n = n(), m = mean(P), v = var(P), .groups = "drop") %>%
  summarise(diff_mean = m[1] - m[2],
            sd_pooled = sqrt(sum((n - 1) * v) / (sum(n) - 2)),
            cohens_d  = diff_mean / sd_pooled) %>%
  mutate(across(everything(), ~ round(.x, 4)))

cat(sprintf("\n\nPOSTERIOR BY CAMERA OUTCOME: %s only, %s, n = %d\n",
            MAIN_CAT, MAIN_RUN, nrow(cam_box_d)))
print(cam_box_tbl, width = Inf)
print(cam_box_shapiro, width = Inf)
print(cam_box_levene, width = Inf)
print(cam_box_stat, width = Inf)
print(cam_box_effect, width = Inf)

# Styled as panel c of the zoom figure. The two colours are the Box 2 key's own
# split for this category: green where a camera found the link, purple where
# none did.
CAM_BOX_COLOUR <- c(
  "no record"     = unname(DET_COLOUR[paste(MAIN_CAT, "— no evidence")]),
  "camera record" = unname(DET_COLOUR[paste(MAIN_CAT, "— have evidence")]))
stopifnot(!anyNA(CAM_BOX_COLOUR))

# The bracket over the boxes carries the test; the notches are each median's
# 95% interval, so notches that miss each other say the same thing by eye.
cam_box_y   <- range(cam_box_d$P)
cam_box_br  <- cam_box_y[2] + 0.07 * diff(cam_box_y)
cam_box_lab <- sprintf("Wilcoxon test, p = %s",
                       formatC(cam_box_stat$p, format = "g", digits = 2))

fig_cam_box <- ggplot(cam_box_d, aes(cam, P)) +
  geom_boxplot(aes(fill = cam, colour = cam), notch = TRUE, width = 0.5,
               alpha = 0.75, linewidth = 0.5, staplewidth = 0.3,
               outlier.shape = 21, outlier.size = 1.1, outlier.stroke = 0.3,
               outlier.alpha = 0.45) +
  # the mean, which is what the regression is fitted on
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2,
               fill = "white", colour = "grey25", stroke = 0.4) +
  annotate("segment", x = 1, xend = 2, y = cam_box_br, yend = cam_box_br,
           colour = "grey40", linewidth = 0.3) +
  annotate("segment", x = c(1, 2), xend = c(1, 2), yend = cam_box_br,
           y = cam_box_br - 0.025 * diff(cam_box_y),
           colour = "grey40", linewidth = 0.3) +
  annotate("text", x = 1.5, y = cam_box_br + 0.02 * diff(cam_box_y),
           label = cam_box_lab, size = 2.9, colour = "grey25", vjust = 0) +
  scale_fill_manual(values = CAM_BOX_COLOUR) +
  scale_colour_manual(values = CAM_BOX_COLOUR) +
  scale_x_discrete(labels = function(x)
    sprintf("%s\n(n = %d)", x, cam_box_tbl$n[match(x, cam_box_tbl$group)])) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.14))) +
  labs(x = NULL, y = sprintf("P(%s)", MAIN_CAT)) +
  si_base +
  theme(axis.text          = element_text(size = 8),
        axis.title         = element_text(size = 8))

save_fig("camera_box", file.path(OUT_DIR, "fig_camera_box.pdf"), fig_cam_box,
         width = 3.4, height = 3.2)
save_fig("camera_box", file.path(OUT_DIR, "fig_camera_box.png"), fig_cam_box,
         width = 3.4, height = 3.2, dpi = 300)
if (interactive()) print(fig_cam_box)

# --- the odds against the posterior -----------------------------------------
# The sentence the main text quotes, drawn. Three things are on the panel:
#   the line   the regression itself, exp(b0 + b_Ps Z) at every posterior, with
#              its 95% band. Its slope is b_Ps, the change in LOG odds per one
#              standard deviation of posterior, which here is -0.334. Undo the
#              log and that slope is the number the manuscript quotes:
#              exp(-0.334) = 0.72, the factor the odds are multiplied by for
#              every SD of posterior gained. A slope is constant, so that
#              factor is the same everywhere along the line: the drop from the
#              lowest posterior to the highest is the same 0.72 applied again
#              and again, not a steeper fall at one end. That is why the axis
#              is logarithmic and why the line is straight; on a plain odds or
#              percentage axis the same model curves.
#   the circles the same links counted, with no model: five groups of about 130
#              sorted by posterior, each circle the records divided by the
#              non-records in its group, placed at the group's mean posterior.
#              Grey bars are one standard error either side of that circle.
#   the ticks  every link. Records along the top, the rest along the bottom.
# The circles are the evidence; the line is what the manuscript claims.
cam_odds_d <- cam_within_links %>%
  transmute(P = .data[[MAIN_CAT]], cam_y = as.integer(.data[[MAIN_OUTCOME]])) %>%
  mutate(Ps = (P - mean(P)) / sd(P))

# refitted here so the panel is drawn from a model, not from rounded numbers;
# the check keeps it the same model the table above reports
cam_odds_fit <- glm(cam_y ~ Ps, family = binomial, data = cam_odds_d)
stopifnot(all.equal(unname(coef(cam_odds_fit)),
                    c(cam_within$b0, cam_within$b_Ps), tolerance = 1e-8))

# Is the line straight, or is that an assumption doing the work? A squared term
# answers it without any package: a large p means no curvature to report.
cam_odds_check <- local({
  m2 <- glm(cam_y ~ Ps + I(Ps^2), family = binomial, data = cam_odds_d)
  a  <- anova(cam_odds_fit, m2, test = "LRT")
  tibble(test = "quadratic term, likelihood ratio",
         b_sq = round(unname(coef(m2)[3]), 3),
         chisq = round(a[2, "Deviance"], 3), df = a[2, "Df"],
         p = signif(a[2, "Pr(>Chi)"], 2),
         AIC_line = round(AIC(cam_odds_fit), 2), AIC_curve = round(AIC(m2), 2))
})

CAM_ODDS_BINS <- 5                       # about 130 links each
# The bar is one standard error either side, on the scale the panel is drawn
# on. The standard error of a log odds is sqrt(1/records + 1/non-records), and
# the bar is the odds times exp(+- z se), so z = 1 draws the standard error
# itself. Set CAM_ODDS_Z to 1.96 for a 95% interval: the bar's half-length in
# log odds is z se, so that bar is 1.96 times this one.
# The standard DEVIATION cannot be drawn here. The values in a group are 0s and
# 1s, so their sd is sqrt(p(1-p)), which is 0.28 to 0.40 in these groups and
# puts the lower end at a negative probability, which has no odds. The standard
# error is that sd divided by sqrt(group size).
CAM_ODDS_Z <- 1
cam_odds_bins <- cam_odds_d %>%
  mutate(bin = cut(P, unique(quantile(P, seq(0, 1, length.out = CAM_ODDS_BINS + 1))),
                   include.lowest = TRUE)) %>%
  group_by(bin) %>%
  summarise(n = n(), records = sum(cam_y), P = mean(P), .groups = "drop") %>%
  mutate(odds    = records / (n - records),
         se_log  = sqrt(1 / records + 1 / (n - records)),
         odds_lo = odds * exp(-CAM_ODDS_Z * se_log),
         odds_hi = odds * exp( CAM_ODDS_Z * se_log))
stopifnot(all(cam_odds_bins$records > 0))      # or the odds are zero and unplottable

cat(sprintf("\n\nODDS OF A CAMERA RECORD AGAINST %s POSTERIOR\n", toupper(MAIN_CAT)))
print(cam_odds_bins %>% mutate(across(where(is.double), ~ round(.x, 4))), width = Inf)
print(cam_odds_check, width = Inf)

# the line and its band, on the odds scale
cam_odds_grid <- tibble(P = seq(min(cam_odds_d$P), max(cam_odds_d$P),
                                length.out = 300)) %>%
  mutate(Ps = (P - mean(cam_odds_d$P)) / sd(cam_odds_d$P))
cam_odds_pr <- predict(cam_odds_fit, cam_odds_grid, se.fit = TRUE)
cam_odds_grid <- cam_odds_grid %>%
  mutate(odds = exp(cam_odds_pr$fit),
         lo   = exp(cam_odds_pr$fit - 1.96 * cam_odds_pr$se.fit),
         hi   = exp(cam_odds_pr$fit + 1.96 * cam_odds_pr$se.fit))

fig_cam_odds <- ggplot() +
  geom_ribbon(data = cam_odds_grid, aes(P, ymin = lo, ymax = hi),
              fill = CAM_BOX_COLOUR[["no record"]], alpha = 0.13) +
  geom_line(data = cam_odds_grid, aes(P, odds),
            colour = CAM_BOX_COLOUR[["no record"]], linewidth = 0.7) +
  geom_linerange(data = cam_odds_bins, aes(P, ymin = odds_lo, ymax = odds_hi),
                 colour = "grey45", linewidth = 0.35) +
  geom_point(data = cam_odds_bins, aes(P, odds), shape = 21, size = 2.1,
             fill = "white", colour = "grey20", stroke = 0.5) +
  geom_rug(data = filter(cam_odds_d, cam_y == 1), aes(x = P), sides = "t",
           length = unit(4, "pt"), colour = CAM_BOX_COLOUR[["camera record"]],
           alpha = 0.6, linewidth = 0.3) +
  geom_rug(data = filter(cam_odds_d, cam_y == 0), aes(x = P), sides = "b",
           length = unit(4, "pt"), colour = CAM_BOX_COLOUR[["no record"]],
           alpha = 0.25, linewidth = 0.3) +
  scale_y_log10(breaks = c(0.05, 0.1, 0.2, 0.4),
                labels = c("0.05", "0.10", "0.20", "0.40")) +
  # the manuscript quotes the effect per SD, so the SDs are on the panel
  scale_x_continuous(sec.axis = sec_axis(~ (. - mean(cam_odds_d$P)) / sd(cam_odds_d$P),
                                         name = "Standard deviations",
                                         breaks = -2:1)) +
  labs(x = sprintf("P(%s)", MAIN_CAT),
       y = "Log(odds of a camera record)") +
  si_base +
  # a closed frame, so the two top axes do not read as a half-open box
  theme(axis.line    = element_blank(),
        panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.3),
        axis.text    = element_text(size = 8),
        axis.title   = element_text(size = 8))

save_fig("camera_odds", file.path(OUT_DIR, "fig_camera_odds.pdf"), fig_cam_odds,
         width = 3.9, height = 3.2)
save_fig("camera_odds", file.path(OUT_DIR, "fig_camera_odds.png"), fig_cam_odds,
         width = 3.9, height = 3.2, dpi = 300)
if (interactive()) print(fig_cam_odds)

cam_report
write_csv(cam_report_out, file.path(OUT_DIR, "camera_validation_by_category.csv"))
write_csv(cam_summary_tbl, file.path(OUT_DIR, "camera_validation_summary.csv"))
cat(sprintf("\nWritten: %s\n         %s\n",
            file.path(OUT_DIR, "camera_validation_by_category.csv"),
            file.path(OUT_DIR, "camera_validation_summary.csv")))


# ---- 10. Evidence accumulation on the empirical rates (Fig. 3a applied - consider removing) ----
#
# Figure 3a of the manuscript shows confidence climbing as replicates keep
# recording a link, and stopping at kappa. That figure uses illustrative rates.
# This is the same construction driven by the rates fitted here, so it says
# what replication is actually worth in this system.
#
# CONSTRUCTION
# The evidence is the possibly-missing signature: predicted (Y = 1), not seen
# locally (O_l = 0), and detected in every replicate that could have found it
# (n = R). R is then swept. Curves come from posterior() itself rather than a
# second implementation, so this figure and the analysis cannot drift apart.
#
# WHAT THE SOLID AND DASHED PARTS MEAN
#   solid   R <= 5, which six sites can deliver. This is the study as built.
#   dashed  R > 5, hypothetical extra replicate sites that do not exist.
# The dashed section is the answer to "how many more sites would we need?": the
# closer the solid line already sits to kappa at the design limit, the less
# extra sites can add.
#
# WHAT THE FIGURE SHOWS ON THESE RATES
# How fast the curve climbs is set by how far p1 sits above f: the wider the
# gap, the stronger each recording replicate is as evidence. The value it
# climbs to is kappa, and kappa does not involve p1 at all. The ceiling is a
# property of the model and the local method, not of the sampling design, so
# the way past it is a better model (lower eps_Y) or a better local method
# (lower eps_l), which is exactly the action the taxonomy prescribes. The
# printout below gives the posterior at the design limit, to set against kappa.
#
# COLOURS
# Each category keeps the colour it carries in the maps, which frees linetype
# to mean observed versus hypothetical. The manuscript figure uses linetype to
# pair categories instead, because it has no extrapolation to mark.

R_MAX_DESIGN <- N_REPLICATES   # every other site, the most the design provides
R_SHOW       <- 12     # far enough past saturation to make the plateau obvious

accum <- map_dfr(0:R_SHOW, function(R) {
  p <- posterior(Y = 1, O_l = 0, n = R, R = R)      # detected in every replicate
  tibble(R = R, category = colnames(p), P = as.numeric(p))
})

KAPPA_EMP <- kappa(EPS_Y, EPS_L, F_POS)

# the four categories of Fig. 3a: the two the evidence is deciding between,
# and the two they would become if the local axis had erred
FIG3A_CATS <- c("possibly missing", "phantom", "recurrent", "locally unique")

acc_plot <- accum %>%
  filter(category %in% FIG3A_CATS) %>%
  mutate(category = factor(category, levels = FIG3A_CATS))

# feasibility confidence: realised here, or realisable in the replicates
phi_emp <- accum %>%
  group_by(R) %>%
  summarise(phi = 1 - sum(P[category %in% NOT_FEASIBLE]), .groups = "drop")

# the replicate count at which each category first reaches a target
r_needed <- function(cat, target) {
  s <- acc_plot %>% filter(category == cat, P >= target)
  if (nrow(s) == 0) NA_integer_ else min(s$R)
}
TARGET <- 0.50
R_STAR <- r_needed("possibly missing", TARGET)

cat("\n\nEVIDENCE ACCUMULATION ON THE FITTED RATES\n")
cat(sprintf("  kappa = %.3f, the ceiling for a link not recorded locally\n",
            KAPPA_EMP))
cat(sprintf("  P(possibly missing) reaches %.2f at R = %s, and %.3f at the design limit R = %d\n",
            TARGET, ifelse(is.na(R_STAR), "never", R_STAR),
            acc_plot$P[acc_plot$category == "possibly missing" &
                         acc_plot$R == R_MAX_DESIGN],
            R_MAX_DESIGN))
print(acc_plot %>% filter(R <= 6) %>%
        pivot_wider(names_from = category, values_from = P) %>%
        mutate(across(-R, ~round(.x, 3))) %>% as.data.frame(), row.names = FALSE)

si_base10 <- theme_classic(base_size = 10) +
  theme(axis.line       = element_line(colour = "grey40", linewidth = 0.3),
        axis.ticks      = element_line(colour = "grey40", linewidth = 0.3),
        legend.position = "bottom",
        legend.title    = element_blank(),
        legend.key.width = unit(18, "pt"),
        legend.margin   = margin(t = 0, b = 0))

fig_accum <- ggplot(acc_plot, aes(R, P, colour = category)) +
  # the ceiling, and the design limit
  geom_hline(yintercept = KAPPA_EMP, linetype = "22", colour = "grey45",
             linewidth = 0.4) +
  annotate("text", x = R_SHOW, y = KAPPA_EMP, label = "kappa == 0.533",
           parse = TRUE, hjust = 1, vjust = -0.6, size = 3, colour = "grey35",
           fontface = "bold") +
  geom_vline(xintercept = R_MAX_DESIGN, linetype = "dotted",
             colour = "grey60", linewidth = 0.35) +
  annotate("text", x = R_MAX_DESIGN, y = 0.02, label = "six sites",
           hjust = -0.1, size = 2.8, colour = "grey45") +
  # feasibility confidence, as in the manuscript figure
  geom_line(data = phi_emp, aes(R, phi), inherit.aes = FALSE,
            colour = "#2A9D8F", linewidth = 0.8, linetype = "12") +
  annotate("text", x = R_SHOW, y = 1, label = "feasibility confidence",
           hjust = 1, vjust = 1.6, size = 2.9, colour = "#2A9D8F",
           fontface = "bold") +
  # solid where the design reaches, dashed where it does not
  geom_line(data = ~ filter(.x, R <= R_MAX_DESIGN), linewidth = 0.85) +
  geom_line(data = ~ filter(.x, R >= R_MAX_DESIGN), linewidth = 0.85,
            linetype = "22") +
  scale_colour_manual(values = CATEGORY_COLOUR[FIG3A_CATS],
                      labels = c("possibly missing (1,0,1)", "phantom (1,0,0)",
                                 "recurrent (1,1,1)", "locally unique (1,1,0)")) +
  scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(round(100*x), "%")) +
  scale_x_continuous(breaks = seq(0, R_SHOW, 2)) +
  labs(x = "Replicates recording the link, R",
       y = "Posterior probability",
       # two lines, because one would run past the panel and be clipped
       caption = paste0(
         "Solid: within the six-site design. Dashed: hypothetical extra replicates.\n",
         # plain ASCII: the pdf device cannot encode Greek or subscripts here
         # and silently substitutes dots for them
         "Fitted rates eps_Y = ", round(EPS_Y, 2),
         ", eps_l = ", round(EPS_L, 2),
         ", f = ", F_POS, ", p1 = ", round(P1, 2),
         ", nu = ", round(NU, 2), ".")) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
  si_base10 +
  theme(plot.caption = element_text(hjust = 0, size = 7.5, colour = "grey35",
                                    lineheight = 1.2))

save_fig("accumulation", file.path(OUT_DIR, "fig_accumulation_empirical.pdf"),
         fig_accum, width = 6.5, height = 5)
save_fig("accumulation", file.path(OUT_DIR, "fig_accumulation_empirical.png"),
         fig_accum, width = 6.5, height = 5, dpi = 300)
if (interactive()) print(fig_accum)
cat(sprintf("\nWritten: %s\n",
            file.path(OUT_DIR, "fig_accumulation_empirical.pdf")))


# ---- 11. A per-species view ----
# PURPOSE   Field effort is often planned per species. How many of each plant's
#           candidate links does the posterior place in each category?
# WHAT      Per plant at the richest site, sum each category's posterior over
#           the plant's links (expected count) and give its SD.
# DECISIONS The sum, not the mean share or a count of most-likely categories.
#           B-uniform and B-degree, since the prior moves the posterior far more
#           than where the model enters. nu kept. Rationale and caveats are in
#           the note, section "Where to look, species by species".

SPECIES_RUNS <- c("B-uniform", "B-degree")

per_plant <- results %>%
  filter(run %in% SPECIES_RUNS, focal_site == richest) %>%
  select(run, focal_site, plant, det_category, all_of(CAT_ORDER)) %>%
  pivot_longer(all_of(CAT_ORDER), names_to = "category", values_to = "p") %>%
  group_by(run, focal_site, plant, category) %>%
  summarise(candidates    = n(),
            deterministic = sum(det_category == category),
            expected      = sum(p),
            sd            = sqrt(sum(p * (1 - p))),   # links taken as independent
            share         = expected / candidates,     # average posterior
            .groups = "drop")

write_csv(per_plant,file.path(OUT_DIR, "per_plant_expected_counts.csv"))

# a plant's eight expected counts must add up to its candidate links
sum_gap <- per_plant %>%
  group_by(run, plant) %>%
  summarise(gap = abs(sum(expected) - first(candidates)), .groups = "drop")
cat(sprintf("  [%s] per plant, expected counts sum to the candidate links (max gap %.1e)\n",
            ifelse(max(sum_gap$gap) < 1e-8, "OK", "!!"), max(sum_gap$gap)))

# same ordering rule as make_map: this site's plants by pooled degree
pla_site <- per_plant %>% distinct(plant) %>%
  left_join(deg_pla, by = c("plant" = "lower_level")) %>%
  arrange(desc(deg)) %>% pull(plant)

species_figure <- function(run_name) {
  d <- per_plant %>%
    filter(run == run_name) %>%
    mutate(plant    = factor(plant, levels = pla_site),
           category = factor(category, levels = CAT_ORDER))

  ggplot(d, aes(y = plant)) +
    # whisker is expected +/- SD, cut at zero
    geom_segment(aes(x = pmax(expected - sd, 0), xend = expected + sd,
                     yend = plant), colour = "grey45", linewidth = 0.5) +
    geom_point(aes(x = deterministic), shape = 124, size = 3,
               colour = "grey15") +
    geom_point(aes(x = expected, fill = category), shape = 21, size = 2.4,
               colour = "grey25", stroke = 0.3) +
    # predicted four on the top row, unpredicted four below
    facet_wrap(~ category, nrow = 2, scales = "free_x") +
    scale_fill_manual(values = CATEGORY_COLOUR) +
    scale_y_discrete(labels = ital) +
    scale_x_continuous(limits = c(0, NA),
                       expand = expansion(mult = c(0.02, 0.08))) +
    # plain ASCII: the pdf device cannot encode the plus-minus sign
    labs(title = sprintf("%s, %s", richest, run_name),
         x = "Links per plant: expected +/- SD (dot and whisker), deterministic count (|)",
         y = NULL) +
    si_base +
    theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
          plot.title         = element_text(size = 10, face = "bold"))
}

for (rn in SPECIES_RUNS) {
  fig_sp <- species_figure(rn)
  stem <- file.path(OUT_DIR, paste0("fig_per_plant_", run_stem(rn)))
  save_fig("per_plant", paste0(stem, ".pdf"), fig_sp, width = 12, height = 7)
  save_fig("per_plant", paste0(stem, ".png"), fig_sp, width = 12, height = 7,
           dpi = 300)
  if (interactive()) print(fig_sp)
}

cat("\nEXPECTED LINKS PER PLANT (richest site)\n")
per_plant %>%
  mutate(expected = round(expected, 1),
         category = factor(category, levels = CAT_ORDER)) %>%
  arrange(category) %>%
  select(run, plant, category, expected) %>%
  pivot_wider(names_from = category, values_from = expected) %>%
  arrange(run, match(plant, pla_site)) %>%
  print(n = Inf, width = Inf)

# --- step 1, heatmap: each plant's average posterior ------------------------
# PURPOSE   See every plant's composition at once.
# WHAT      Plants x categories, cell = average posterior over the plant's
#           links (expected count / candidates), so each row sums to 1.
# DECISIONS Each column runs white -> its category colour from the map key, on
#           one intensity scale for all cells, so a row is read across
#           categories. Values printed, as small shares are hard to read by hue
#           and pale category colours never get dark.

share_gap <- per_plant %>% group_by(run, plant) %>%
  summarise(gap = abs(sum(share) - 1), .groups = "drop")
cat(sprintf("  [%s] per plant, average posteriors sum to 1 (max gap %.1e)\n",
            ifelse(max(share_gap$gap) < 1e-8, "OK", "!!"), max(share_gap$gap)))

# cell_text  size of the printed values (mm); smaller for the manuscript panel
share_heatmap <- function(run_name, cell_text = 2.8) {
  top <- max(per_plant$share[per_plant$run == run_name])

  d <- per_plant %>%
    filter(run == run_name) %>%
    mutate(plant    = factor(plant, levels = pla_site),
           category = factor(category, levels = CAT_ORDER),
           # white -> category colour, as in make_map, one intensity scale
           fill = map2_chr(as.character(category), share / top, function(k, v)
             colorRampPalette(c("white", CATEGORY_COLOUR[[k]]))(101)[round(100 * v) + 1]),
           # dark text on light cells, white on dark, by perceived luminance
           lum  = colSums(col2rgb(fill) * c(0.299, 0.587, 0.114)) / 255,
           ink  = if_else(lum < 0.5, "white", "grey15"))

  ggplot(d, aes(category, plant)) +
    geom_tile(aes(fill = fill), colour = "white", linewidth = 0.6) +
    geom_text(aes(label = sprintf("%.2f", share), colour = ink), size = cell_text) +
    scale_fill_identity() +
    scale_colour_identity() +
    scale_x_discrete(position = "top") +
    scale_y_discrete(labels = ital) +
    labs(title = sprintf("%s, %s", richest, run_name), x = NULL, y = NULL) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 10) +
    theme(panel.grid  = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 0, vjust = 0),
          plot.title  = element_text(size = 10, face = "bold"),
          # room for the last angled column label
          plot.margin = margin(5, 60, 5, 5))
}

for (rn in SPECIES_RUNS) {
  fig_hm <- share_heatmap(rn)
  stem <- file.path(OUT_DIR, paste0("fig_per_plant_share_", run_stem(rn)))
  save_fig("per_plant", paste0(stem, ".pdf"), fig_hm, width = 8, height = 5)
  save_fig("per_plant", paste0(stem, ".png"), fig_hm, width = 8, height = 5,
           dpi = 300)
  if (interactive()) print(fig_hm)
}

# --- step 2: one plant, where its posterior mass goes ------------------------
# PURPOSE   For a chosen plant, compare its categories with each other.
# WHAT      The step-1 values for that plant, one row per category, one figure
#           per run.
# DECISIONS One axis for all eight rows, and the same axis in both runs'
#           figures, so categories and runs compare directly. Rationale in the
#           note.

# choose the plants to draw; any plant at the richest site works
FOCAL_PLANTS <- c("Sedum sediforme", "Teucrium capitatum")

stopifnot(all(FOCAL_PLANTS %in% pla_site))

plant_figure <- function(plant_name, run_name) {
  d_all <- per_plant %>% filter(plant == plant_name)
  # shared by both runs, so their figures sit on one scale
  x_max <- max(d_all$expected + d_all$sd, d_all$deterministic)

  d <- d_all %>%
    filter(run == run_name) %>%
    mutate(category = factor(category, levels = rev(CAT_ORDER)))

  ggplot(d, aes(y = category)) +
    geom_segment(aes(x = pmax(expected - sd, 0), xend = expected + sd,
                     yend = category), colour = "grey45", linewidth = 0.5) +
    geom_point(aes(x = deterministic), shape = 124, size = 3.2,
               colour = "grey15") +
    geom_point(aes(x = expected, fill = category), shape = 21, size = 2.8,
               colour = "grey25", stroke = 0.3) +
    scale_fill_manual(values = CATEGORY_COLOUR) +
    scale_x_continuous(limits = c(0, x_max),
                       expand = expansion(mult = c(0.02, 0.06))) +
    labs(title = bquote(italic(.(plant_name)) ~ "at" ~ .(richest) * "," ~
                          .(run_name) * "," ~ .(unique(d$candidates)) ~
                          "candidate links"),
         x = "Links: expected +/- SD (dot and whisker), deterministic count (|)",
         y = NULL) +
    si_base +
    theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
          plot.title         = element_text(size = 10, face = "bold"))
}

for (pl in FOCAL_PLANTS) for (rn in SPECIES_RUNS) {
  fig_pl <- plant_figure(pl, rn)
  stem <- file.path(OUT_DIR, sprintf("fig_plant_%s_%s", run_stem(pl), run_stem(rn)))
  save_fig("plant", paste0(stem, ".pdf"), fig_pl, width = 6.5, height = 4)
  save_fig("plant", paste0(stem, ".png"), fig_pl, width = 6.5, height = 4,
           dpi = 300)
  if (interactive()) print(fig_pl)
}


# ---- 12. Category leakage ----
# PURPOSE   Where does the posterior move each deterministic category once
#           uncertainty is incorporated?
# WHAT      A network of the eight categories. The arrow k -> m carries
#           F(k -> m) = sum over links assigned k of P(m | E), the expected
#           number of links moving; what stays is F(k -> k). All sites.
# DECISIONS Expected links, not counts of changed most-likely categories. All
#           arrows, absolute or relative weights (share of the source category),
#           one width scale per weighting for every run. Layout of
#           the manuscript's taxonomy figure: columns = observed elsewhere,
#           rows = TP, FP | TN, FN, so a move to a neighbour doubts one bit.
#           Arrow colour = source category. Rationale in the note.

library(ggraph)
library(tidygraph)

LEAK_RUNS <- SPECIES_RUNS

# node positions: the taxonomy figure, predicted block above unpredicted
LEAK_W <- 11
leak_nodes <- tibble(
  category = c("locally unique", "recurrent", "phantom", "possibly missing",
               "possibly forbidden", "locally absent", "weakly-supported",
               "model-elusive"),
  row = c(1, 1, 2, 2, 3, 3, 4, 4)) %>%
  left_join(cats, by = "category") %>%
  mutate(x = zr * LEAK_W,
         y = c(9, 6.2, 2.8, 0)[row],
         signature = sprintf("(%d,%d,%d)", zY, zl, zr))

# F(k -> m) for one run, including what stays (k == m)
leak_flows <- function(run_name) {
  results %>%
    filter(run == run_name) %>%
    select(det_category, all_of(CAT_ORDER)) %>%
    pivot_longer(all_of(CAT_ORDER), names_to = "to", values_to = "p") %>%
    group_by(from = det_category, to) %>%
    summarise(w = sum(p), .groups = "drop")
}

# share = F(k -> m) / N_k^det, the share of category k's links moving to m
flows_all <- map_dfr(LEAK_RUNS, ~ leak_flows(.x) %>% mutate(run = .x)) %>%
  group_by(run, from) %>%
  mutate(share = w / sum(w)) %>%
  ungroup()
write_csv(flows_all, file.path(OUT_DIR, "category_leakage_flows.csv"))

# weights  "absolute": expected links moved, which the largest categories
#                       dominate simply by size
#          "relative": share of the source category's links moved, which shows
#                       how stable each category is regardless of size
# The largest moving flow in any run sets each shared width scale.
LEAK_SCALE <- list(
  absolute = list(col = "w",     max = max(flows_all$w[flows_all$from != flows_all$to]),
                  key = c(5, 25, 100), key_lab = c("5", "25", "100"),
                  title = "expected links moved"),
  relative = list(col = "share", max = max(flows_all$share[flows_all$from != flows_all$to]),
                  key = c(0.05, 0.15, 0.3), key_lab = c("5%", "15%", "30%"),
                  title = "share of the category's links moved"))

leakage_network <- function(run_name, weights = c("absolute", "relative")) {
  weights <- match.arg(weights)
  sc <- LEAK_SCALE[[weights]]
  flows <- filter(flows_all, run == run_name) %>%
    mutate(weight = .data[[sc$col]])

  nodes <- leak_nodes %>%
    left_join(flows %>% group_by(category = from) %>% summarise(det = sum(w)),
              by = "category") %>%
    left_join(flows %>% group_by(category = to) %>% summarise(expected = sum(w)),
              by = "category") %>%
    left_join(flows %>% filter(from == to) %>% select(category = from, kept = w),
              by = "category") %>%
    mutate(across(c(det, expected, kept), ~ replace_na(.x, 0)),
           diam   = 5 + 15 * sqrt(det / max(det)),        # mm, area ~ count
           detail = sprintf("%s  ·  %s → %s  ·  %s%% kept",
                            signature, format(round(det), big.mark = ","),
                            format(round(expected), big.mark = ","),
                            round(100 * kept / pmax(det, 1))))

  edges <- flows %>%
    filter(from != to) %>%
    left_join(select(leak_nodes, from = category, x0 = x, y0 = y, r0 = row), by = "from") %>%
    left_join(select(leak_nodes, to = category, x1 = x, y1 = y, r1 = row), by = "to") %>%
    mutate(
      # a move within a column that skips a row bends inward, clear of the
      # nodes it passes; the rest bend slightly left, which separates the two
      # directions of a pair. Positive strength bends left of travel.
      long     = x0 == x1 & abs(r1 - r0) >= 2,
      out_x    = ifelse(x0 == 0, -1, 1),
      down     = sign(y1 - y0),
      strength = round(ifelse(long, out_x * down * ifelse(down < 0, 0.30, 0.42), 0.14), 2),
      src      = from,
      from     = match(src, nodes$category),
      to       = match(to, nodes$category),
      cap_s    = nodes$diam[from],
      cap_e    = nodes$diam[to]) %>%
    arrange(weight)                                    # heavy arrows on top

  g <- tbl_graph(nodes = nodes,
                 edges = select(edges, from, to, weight, src, strength, cap_s, cap_e))

  p <- ggraph(g, layout = "manual", x = nodes$x, y = nodes$y)
  # strength is a layer parameter, so one layer per value; !! fixes s now,
  # otherwise every layer would filter on the loop's last value
  for (s in sort(unique(edges$strength))) {
    p <- p + geom_edge_arc(
      aes(width = weight, colour = src, filter = strength == !!s,
          start_cap = circle(cap_s / 2 + 0.8, "mm"),
          end_cap   = circle(cap_e / 2 + 1.2, "mm")),
      strength = s, alpha = 0.6, lineend = "butt",
      arrow = arrow(length = unit(3, "mm"), type = "closed", angle = 25))
  }

  width_range <- c(0.15, 5)
  key <- tibble(weight = sc$key, label = sc$key_lab,
                x = LEAK_W / 2 - 2.2 + (0:2) * 2.2, y = -2.6)

  # labels on the outer side of each column, clear of the arrows
  MM_PER_UNIT <- 10.5                   # approximate, at the saved size below
  lab <- nodes %>%
    mutate(side = ifelse(zr == 0, -1, 1),
           lx   = x + side * (diam / 2 / MM_PER_UNIT + 0.45),
           hj   = ifelse(side < 0, 1, 0))

  p +
    geom_node_point(aes(size = I(diam), fill = category), shape = 21,
                    colour = "white", stroke = 1.4) +
    geom_text(data = lab, aes(x = lx, y = y + 0.12, label = category, hjust = hj),
              vjust = 0, size = 3.6, fontface = "bold", colour = "#2b2b3a",
              inherit.aes = FALSE) +
    geom_text(data = lab, aes(x = lx, y = y - 0.12, label = detail, hjust = hj),
              vjust = 1, size = 2.6, colour = "#707080", inherit.aes = FALSE) +
    annotate("text", x = c(0, LEAK_W), y = 10.6,
             label = c("not observed elsewhere", "observed elsewhere"),
             size = 3.2, colour = "#8a8a9a") +
    annotate("text", x = -7.1, y = c(7.6, 1.4),
             label = c("predicted", "not predicted"),
             size = 3.2, colour = "#8a8a9a", fontface = "italic", angle = 90) +
    annotate("segment", x = -6.75, xend = -6.75, y = c(5.9, -0.3),
             yend = c(9.3, 3.1), colour = "#d0d0de", linewidth = 0.5) +
    # width key, drawn on the same scale as the arrows
    geom_segment(data = key,
                 aes(x = x - 0.6, xend = x + 0.4, y = y, yend = y,
                     linewidth = I(scales::rescale(weight, width_range, c(0, sc$max)) * 0.75)),
                 colour = "#9a9aae", lineend = "butt", inherit.aes = FALSE) +
    geom_text(data = key, aes(x = x + 0.6, y = y, label = label), hjust = 0,
              size = 2.8, colour = "#707080", inherit.aes = FALSE) +
    annotate("text", x = LEAK_W / 2, y = -1.9, label = sc$title,
             size = 2.8, colour = "#707080") +
    scale_edge_colour_manual(values = CATEGORY_COLOUR, guide = "none") +
    scale_fill_manual(values = CATEGORY_COLOUR, guide = "none") +
    scale_edge_width(range = width_range, limits = c(0, sc$max), guide = "none") +
    coord_fixed(clip = "off", xlim = c(-7.4, LEAK_W + 5.2), ylim = c(-2.9, 10.9)) +
    labs(title = run_name) +
    theme_void(base_size = 11) +
    theme(plot.title  = element_text(face = "bold", colour = "#2b2b3a", hjust = 0.02),
          plot.margin = margin(10, 20, 10, 20))
}

for (rn in LEAK_RUNS) for (wt in c("absolute", "relative")) {
  fig_leak <- leakage_network(rn, weights = wt)
  stem <- file.path(OUT_DIR, sprintf("fig_category_leakage_%s%s", run_stem(rn),
                                     if (wt == "relative") "_relative" else ""))
  # cairo keeps the arrow and dot glyphs the default pdf device drops
  save_fig("leakage", paste0(stem, ".pdf"), fig_leak, width = 10.5, height = 6.9,
           device = cairo_pdf)
  save_fig("leakage", paste0(stem, ".png"), fig_leak, width = 10.5, height = 6.9,
           dpi = 300, bg = "white")
  if (interactive()) print(fig_leak)
}

cat("\nCATEGORY LEAKAGE: share of each deterministic category kept\n")
flows_all %>%
  group_by(run, category = from) %>%
  summarise(kept = sum(w[from == to]) / sum(w), .groups = "drop") %>%
  mutate(kept = round(kept, 2)) %>%
  pivot_wider(names_from = run, values_from = kept) %>%
  arrange(match(category, CAT_ORDER)) %>%
  print()


# ---- 13. Manuscript figure: from the map to one plant and one link ----
# PURPOSE   Panels for the figure that zooms in from the deterministic map:
#           one plant (its heatmap row, then its distribution) and one link
#           (its category map, with camera records).
# WHAT      a  deterministic map, b  heatmap of average posteriors,
#           c  the plant's distribution, d  the link's category map.
#           Saved as pdf, plus anchors.tex: where the plant row and the link
#           cell sit inside each panel, as fractions of the panel file. The
#           TikZ layout (bayesian_figures/fig_posterior_zoom.tex) reads it, so
#           boxes and connectors stay in place when a panel changes.
# DECISIONS One run for every panel. Maps without species names, as in the
#           sketch. The deterministic map uses the Box 2 key, camera tints
#           included. The link is a camera-recorded possibly forbidden link,
#           so panel d shows its asterisk. Panels are saved at their size in
#           the layout, which is then scaled as a whole.

FIG_RUN        <- "B-uniform"
FIG_PLANT      <- "Helichrysum stoechas"
FIG_POLLINATOR <- "Meliscaeva auricollis"
FIG_CATEGORY   <- "possibly forbidden"
FIG_DIR        <- "Bayesian_framework/bayesian_figures/posterior_zoom"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Panel sizes in inches, as placed in the layout. Tops are flush, so a is as
# tall as b, the 0.9 cm gap and d together. d's width is reset below, to the
# width that gives it a's cells.
FIG_SIZE <- list(a = c(3.8, 3.75), b = c(3.4, 2.4), c = c(2.8, 2.4), d = c(5.0, 1.0))

fig_link <- results %>%
  filter(run == FIG_RUN, focal_site == richest,
         plant == FIG_PLANT, pollinator == FIG_POLLINATOR)
stopifnot(nrow(fig_link) == 1, fig_link$det_category == FIG_CATEGORY)
cat(sprintf("\n  figure link: %s x %s, deterministic %s, camera record at %s %s, P(%s) = %.2f under %s\n",
            FIG_PLANT, FIG_POLLINATOR, fig_link$det_category,
            SCOPE_LABEL[VALIDATION_SCOPE[FIG_CATEGORY]],
            ifelse(cam_at_scope(fig_link, FIG_CATEGORY) == 1, "yes", "no"),
            FIG_CATEGORY, fig_link[[FIG_CATEGORY]], FIG_RUN))

# --- panel d in numbers -----------------------------------------------------
# The caption ranks the highlighted link against the other camera-recorded
# links in this plant's row, so the row is printed with its posteriors and a
# mark for the links the cameras found.
fig_row_links <- results %>%
  filter(run == FIG_RUN, focal_site == richest, plant == FIG_PLANT)
fig_row_links$conf <- fig_row_links[[FIG_CATEGORY]]
fig_row_links$cam  <- cam_at_scope(fig_row_links, FIG_CATEGORY) == 1

cat(sprintf("\n  %s at %s: P(%s) per link, * = camera record at %s\n\n",
            FIG_PLANT, richest, FIG_CATEGORY,
            SCOPE_LABEL[VALIDATION_SCOPE[FIG_CATEGORY]]))
fig_row_links %>%
  arrange(conf) %>%
  transmute(pollinator, det_category, P = round(conf, 4),
            cam = ifelse(cam, "*", ""),
            link = ifelse(pollinator == FIG_POLLINATOR, "<- highlighted", "")) %>%
  as.data.frame() %>% print(row.names = FALSE)

# --- the same row for the SI ------------------------------------------------
# Every link panel d shades, with the posterior it is shaded by. camera is a
# record at this category's scope, applied to every row.
fig_row_links %>%
  arrange(desc(conf)) %>%
  transmute(pollinator, det_category, P = conf, camera = cam,
            highlighted = pollinator == FIG_POLLINATOR) %>%
  write_csv(file.path(OUT_DIR, "fig_zoom_row_posteriors.csv"))
cat(sprintf("\n  written: %s  (%d links, %d %s, %d of those camera-recorded, at %s)\n",
            file.path(OUT_DIR, "fig_zoom_row_posteriors.csv"),
            nrow(fig_row_links), sum(fig_row_links$det_category == FIG_CATEGORY),
            FIG_CATEGORY,
            sum(fig_row_links$cam & fig_row_links$det_category == FIG_CATEGORY),
            SCOPE_LABEL[VALIDATION_SCOPE[FIG_CATEGORY]]))

# shared by panels a and d: no species names, small type
# (axis.text.x and .y named, since make_map sets both and would win over axis.text)
fig_map_theme <- theme(axis.text.x      = element_blank(),
                       axis.text.y      = element_blank(),
                       axis.title       = element_text(size = 9),
                       legend.title     = element_text(size = 8, face = "bold"),
                       legend.text      = element_text(size = 7),
                       legend.key.size  = unit(9, "pt"),
                       plot.margin      = margin(4, 4, 4, 4))

# a  the deterministic map, species ordered as in make_map
fig_det_map <- function() {
  d <- results %>%
    filter(run == FIG_RUN, focal_site == richest)
  # the have/no-evidence split follows each category's own scope: possibly
  # forbidden is corroborated from all six sites, phantom from the predicted
  # one, so the two halves of this key are not read under one rule
  d <- d %>%
    mutate(cam_scope = cam_at_scope(d),
           shown = case_when(
             det_category %in% c("phantom", "possibly forbidden") ~
               paste(det_category,
                     ifelse(cam_scope == 1, "— have evidence", "— no evidence")),
             TRUE ~ det_category))
  pol_levels <- d %>% distinct(pollinator) %>%
    left_join(deg_pol, by = c("pollinator" = "higher_level")) %>%
    arrange(desc(deg)) %>% pull(pollinator)
  pla_levels <- d %>% distinct(plant) %>%
    left_join(deg_pla, by = c("plant" = "lower_level")) %>%
    arrange(desc(deg)) %>% pull(plant)
  d <- d %>% mutate(pollinator = factor(pollinator, levels = pol_levels),
                    plant      = factor(plant,      levels = pla_levels),
                    shown      = factor(shown,      levels = names(DET_COLOUR)))

  ggplot(d, aes(pollinator, plant, fill = shown)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = DET_COLOUR, drop = FALSE, name = "Link category") +
    labs(x = "Pollinators", y = "Plants") +
    guides(fill = guide_legend(ncol = 2, title.position = "top")) +
    theme_minimal() +
    theme(panel.grid = element_blank()) +
    fig_map_theme +
    theme(legend.position = "bottom")      # key under the map, clear of the connectors
}

# d  the focal plant's row of the category map, on its own, holding only the
#    links this category assigns. The full map is unreadable at this size, and
#    the row is what the link belongs to. Same pollinator order, frames and
#    asterisks as make_map, and the cells of a, so the strip reads as a row
#    lifted out of it. The fill is scaled over the cells on show.
#    aspect: panel height over width, holding the cells to a's shape. The
#    strip then takes only the height it needs; the rest of the file is white.
fig_row_strip <- function(aspect = NULL) {
  site_rows <- results %>% filter(run == FIG_RUN, focal_site == richest) %>%
    mutate(conf = .data[[FIG_CATEGORY]])
  pol_levels <- site_rows %>% distinct(pollinator) %>%
    left_join(deg_pol, by = c("pollinator" = "higher_level")) %>%
    arrange(desc(deg)) %>% pull(pollinator)

  d <- site_rows %>%
    filter(plant == FIG_PLANT, det_category == FIG_CATEGORY) %>%
    mutate(pollinator = factor(pollinator, levels = pol_levels))
  # asterisks at FIG_CATEGORY's own scope, as make_map does
  d$cam_mark <- cam_at_scope(d, FIG_CATEGORY) == 1

  hi   <- unname(CATEGORY_COLOUR[FIG_CATEGORY])
  # the lowest posterior on show is the focal link's, so the gradient opens on
  # a tint rather than white and leaves no cell blank
  lo   <- colorRampPalette(c("white", hi))(100)[35]
  vals <- sort(unique(d$conf))

  p <- ggplot(d, aes(pollinator, plant, fill = conf)) +
    geom_tile(colour = "black", linewidth = 0.4) +
    # the pollinators the row drops keep their places, so the strip still lines
    # up with a column for column
    scale_x_discrete(drop = FALSE) +
    # scaled over the cells on show, not the row or the map, so they use the
    # whole gradient, and labelled with the few values they take (three here)
    scale_fill_gradient(low = lo, high = hi, limits = range(vals),
                        breaks = if (length(vals) <= 4) vals else waiver(),
                        labels = if (length(vals) <= 4) sprintf("%.3f", vals) else waiver(),
                        name = sprintf("P(%s)", FIG_CATEGORY)) +
    # long enough to read as a gradient, with the three values beside it
    guides(fill = guide_colourbar(barwidth = unit(6, "pt"),
                                  barheight = unit(34, "pt"))) +
    geom_text(data = filter(d, cam_mark),
              aes(label = "*"), colour = "white", size = 3.4, vjust = 0.72) +
    labs(x = NULL, y = NULL) +
    theme_minimal() +
    theme(panel.grid   = element_blank(),
          # as in a, which names no species either
          axis.text.x  = element_blank(),
          axis.text.y  = element_blank(),
          legend.title = element_text(size = 7, face = "bold"),
          legend.text  = element_text(size = 6),
          legend.key.width = unit(6, "pt"),
          # the legend is the tallest thing here, and its own padding is what
          # the lift below has to spend; the sides keep theirs
          legend.margin    = margin(0, 5.5, 0, 5.5),
          # the row and the bar are both centred on what the margins leave, so
          # padding the bottom lifts the pair by half of it, up under the
          # panel letter. Past about 30 pt the bar's title runs off the top.
          plot.margin  = margin(4, 4, 28, 4))
  if (!is.null(aspect)) p <- p + theme(aspect.ratio = aspect)
  p
}

fig_panels <- list(
  a = fig_det_map(),
  b = share_heatmap(FIG_RUN, cell_text = 2.2) +
        labs(title = NULL) +
        theme(axis.text   = element_text(size = 7),
              plot.margin = margin(4, 48, 4, 4)),   # room for the last angled label
  c = plant_figure(FIG_PLANT, FIG_RUN) +
        # the marks are explained in the figure caption, not on the axis
        labs(title = bquote(italic(.(FIG_PLANT))), x = "Expected links") +
        theme(axis.text  = element_text(size = 7),
              axis.title = element_text(size = 7),
              plot.title = element_text(size = 8)),
  d = fig_row_strip()
)

# the plotting area in inches
panel_size <- function(p, size) {
  b <- panel_box(p, size)
  c(w = (b[["R"]] - b[["L"]]) * size[1], h = (b[["T"]] - b[["B"]]) * size[2])
}
# the panel in cell widths: the expanded range, not the level count. The scale
# pads by 0.6 of a cell at each end whatever the count, so a holds 12.2 cells
# down and d, with one row, 2.2.
axis_span <- function(p, axis)
  diff(ggplot_build(p)$layout$panel_params[[1]][[paste0(axis, ".range")]])

# where the panel (the plotting area) sits inside the saved file, as fractions
panel_box <- function(p, size) {
  grDevices::pdf(NULL, width = size[1], height = size[2])
  on.exit(grDevices::dev.off())
  grid::grid.newpage()
  grid::grid.draw(ggplotGrob(p))
  grid::grid.force()
  vps <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
  grid::seekViewport(grep("^panel", vps, value = TRUE)[1])
  ll <- grid::deviceLoc(grid::unit(0, "npc"), grid::unit(0, "npc"), valueOnly = TRUE)
  ur <- grid::deviceLoc(grid::unit(1, "npc"), grid::unit(1, "npc"), valueOnly = TRUE)
  c(L = ll$x / size[1], B = ll$y / size[2], R = ur$x / size[1], T = ur$y / size[2])
}

# the band a discrete level occupies along an axis, as fractions of the panel
level_band <- function(p, axis, level) {
  pp  <- ggplot_build(p)$layout$panel_params[[1]]
  lv  <- pp[[axis]]$get_limits()
  rng <- pp[[paste0(axis, ".range")]]
  i   <- match(level, lv)
  if (is.na(i)) stop(level, " is not on the ", axis, " axis")
  (c(i - 0.5, i + 0.5) - rng[1]) / diff(rng)
}

# fractions of the whole file, for one panel
to_file <- function(box, band, axis)
  if (axis == "x") box[["L"]] + band * (box[["R"]] - box[["L"]]) else
                   box[["B"]] + band * (box[["T"]] - box[["B"]])

# --- d's cells are a's cells ------------------------------------------------
# a is left as it is and d is fitted to it. Same pollinators, so matching a's
# panel width fixes the cell width; the aspect ratio fixes the height, over a
# panel that is 2.2 cells tall for the one row. a and d spend different widths
# outside their panels, so both are measured.
a_panel <- panel_size(fig_panels$a, FIG_SIZE$a)
a_cell  <- c(w = a_panel[["w"]] / axis_span(fig_panels$a, "x"),
             h = a_panel[["h"]] / axis_span(fig_panels$a, "y"))
d_extra <- FIG_SIZE$d[1] - panel_size(fig_panels$d, FIG_SIZE$d)[["w"]]
d_span  <- axis_span(fig_panels$d, "y")

fig_panels$d <- fig_row_strip(aspect = a_cell[["h"]] * d_span / a_panel[["w"]])
FIG_SIZE$d   <- c(a_panel[["w"]] + d_extra, FIG_SIZE$d[2])

d_panel <- panel_size(fig_panels$d, FIG_SIZE$d)
d_cell  <- c(w = d_panel[["w"]] / axis_span(fig_panels$d, "x"),
             h = d_panel[["h"]] / d_span)
cat(sprintf("\n  cells: a %.4f x %.4f in,  d %.4f x %.4f in  (d file %.2f x %.2f)\n",
            a_cell[["w"]], a_cell[["h"]], d_cell[["w"]], d_cell[["h"]],
            FIG_SIZE$d[1], FIG_SIZE$d[2]))

# --- the panels as they will be saved, one at a time ------------------------
# The device gives them its own shape, so proportions are the saved ones only
# in a device of the size printed here.
for (k in names(fig_panels)) {
  cat(sprintf("  panel %s: %.2f x %.2f in\n", k, FIG_SIZE[[k]][1], FIG_SIZE[[k]][2]))
  print(fig_panels[[k]])
}

anchors <- list()
for (k in names(fig_panels)) {
  box <- panel_box(fig_panels[[k]], FIG_SIZE[[k]])
  anchors[paste0(k, names(box))] <- as.list(box)
}
for (k in c("a", "d")) {
  box <- unlist(anchors[paste0(k, c("L", "B", "R", "T"))]); names(box) <- c("L", "B", "R", "T")
  row <- to_file(box, level_band(fig_panels[[k]], "y", FIG_PLANT), "y")
  col <- to_file(box, level_band(fig_panels[[k]], "x", FIG_POLLINATOR), "x")
  anchors[paste0(k, c("RowB", "RowT", "ColL", "ColR"))] <- as.list(c(row, col))
}
box_b <- unlist(anchors[c("bL", "bB", "bR", "bT")]); names(box_b) <- c("L", "B", "R", "T")
anchors[c("bRowB", "bRowT")] <- as.list(to_file(box_b, level_band(fig_panels$b, "y", FIG_PLANT), "y"))

for (k in names(fig_panels)) {
  save_fig("zoom_panels", file.path(FIG_DIR, sprintf("panel_%s.pdf", k)),
           fig_panels[[k]], width = FIG_SIZE[[k]][1], height = FIG_SIZE[[k]][2],
           device = cairo_pdf)
  save_fig("zoom_panels", file.path(FIG_DIR, sprintf("panel_%s.png", k)),
           fig_panels[[k]], width = FIG_SIZE[[k]][1], height = FIG_SIZE[[k]][2],
           dpi = 300, bg = "white")
}

# anchors.tex belongs to the panels, so it is written with them and not alone.
# \fz<panel><anchor>, e.g. \fzaRowB: letters only, as TeX macro names require.
if (saving("zoom_panels")) {
  writeLines(c(
    sprintf("%% written by bayesian_empirical.R, Section 13: %s x %s, %s",
            FIG_PLANT, FIG_POLLINATOR, FIG_RUN),
    sprintf("\\newcommand{\\fz%s}{%.4f}", names(anchors), unlist(anchors))),
    file.path(FIG_DIR, "anchors.tex"))
  cat(sprintf("  written: %s (4 panels, anchors.tex)\n", FIG_DIR))
} else {
  cat("  zoom panels not saved (SAVE_FIG[\"zoom_panels\"])\n")
}


# ---- 14. Main-text Figure 3 on the fitted rates ----
#
# WHAT THE FIGURE IS. The empirical twin of main_accumulation.R, which draws
# the same two panels with illustrative numbers. Here the numbers are the ones
# fitted to this system.
#
# BOTH PANELS FOLLOW ONE HYPOTHETICAL LINK, not a real one and not all of them.
# The link is predicted by the model and was NOT seen at the focal site. What
# differs between the panels is which question is asked about it:
#
#   a  how does confidence grow as more replicates record it?
#      The link is recorded in EVERY one of R replicates, and R runs 0 to 10.
#      Four categories are drawn, plus feasibility confidence, against the
#      ceiling kappa that no amount of replication can pass.
#
#   b  how much does prior belief change the reading of the same evidence?
#      The evidence is fixed (recorded in at least one of the five replicates)
#      and the prior is swept instead. See the comments above panel b.
#
# WHAT IS REAL HERE. Every rate: eps_Y, eps_l, f and p1 are fitted in Sections
# 2 and 3. So is pi_Y, the model's voice, which is the median calibrated score
# among the links the model predicts. The link itself is hypothetical: no
# individual link from the data is plotted.
#
# DECISIONS
#   B-uniform throughout: the model speaks through the prior (s = 0), and the
#   other two beliefs start neutral at 1/2 in panel a.
#   A single curve needs a single score, hence the median q above.
#   The curves come from posterior(), the same function the whole analysis
#   uses, so the figure cannot drift away from the results.
#   The look follows main_accumulation.R exactly: same colours, linetypes,
#   legend, theme and size, with nothing added. R stops at 10 rather than 20,
#   which is far enough to show the curve flatten out.

F3_R       <- 0:10                          # the x-axis of panel a
F3_RDESIGN <- N_REPLICATES                  # 5: every site except the focal one
F3_Q       <- median(ev$q[ev$Y == 1])       # the score of a typical predicted link

# The posterior for our hypothetical link when R replicates all record it.
# Y = 1 predicted, O_l = 0 not seen here, n = R recorded by all of them.
# pi_Y = F3_Q with s = 0 is what makes this the B-uniform reading: the model
# enters through the prior instead of through the likelihood.
f3_post <- function(R)
  posterior(Y = 1, O_l = 0, n = R, R = R, pi_Y = F3_Q, s = 0)

# run it once per value of R and stack the answers: 11 rows, 8 categories
F3_P     <- do.call(rbind, lapply(F3_R, f3_post))
F3_KAPPA <- kappa(EPS_Y, EPS_L, F_POS)      # the ceiling drawn as a dashed line

# The four categories drawn, as two pairs. Within a pair the two categories
# differ only in whether the link is realisable in the replicates, which is why
# each pair shares a colour and is told apart by solid against dashed.
f3_lev  <- c("Possibly missing", "Phantom", "Recurrent", "Locally unique")
f3_key  <- c("Possibly missing 1,0,1", "Phantom 1,0,0",
             "Recurrent 1,1,1",        "Locally unique 1,1,0")
f3_cols <- setNames(c("#E07B39", "#E07B39", "#7C5CBF", "#7C5CBF"), f3_lev)
f3_ltys <- setNames(c("solid", "22", "solid", "22"), f3_lev)
f3_cats <- c("possibly missing", "phantom", "recurrent", "locally unique")

f3_dat_a <- imap_dfr(setNames(f3_cats, f3_lev),
                     ~ tibble(R = F3_R, y = F3_P[, .x], k = .y)) %>%
  mutate(k = factor(k, levels = f3_lev))

f3_phi <- tibble(R = F3_R, y = feasibility(F3_P))

f3_pct   <- function(x) paste0(round(100 * x), "%")
f3_title <- expression(bold("Category ") *
                         bold("(") * bolditalic(hat(Y)) * bold(", ") *
                         bolditalic(L)[bold(l)] * bold(", ") *
                         bolditalic(L)[bold(r)] * bold(")"))

f3_a <- ggplot(f3_dat_a, aes(R, y, colour = k, linetype = k)) +
  geom_hline(yintercept = F3_KAPPA, linetype = "22", colour = "grey45",
             linewidth = 0.4) +
  annotate("text", x = 0, y = F3_KAPPA,
           label = sprintf("kappa == %.2f", F3_KAPPA), parse = TRUE,
           hjust = 0, vjust = -0.6, size = 3, colour = "grey35",
           fontface = "bold") +
  geom_line(data = f3_phi, aes(R, y), inherit.aes = FALSE, colour = "#2A9D8F",
            linewidth = 0.8, linetype = "12") +
  annotate("text", x = max(F3_R), y = 1, label = "feasibility confidence",
           hjust = 1, vjust = 1.6, size = 2.9, colour = "#2A9D8F",
           fontface = "bold") +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = f3_cols, labels = f3_key, name = f3_title) +
  scale_linetype_manual(values = f3_ltys, labels = f3_key, name = f3_title) +
  scale_y_continuous(limits = c(0, 1), labels = f3_pct) +
  scale_x_continuous(breaks = seq(0, max(F3_R), 2)) +
  labs(x = "Replicates recording the link, R", y = "Posterior probability") +
  guides(colour   = guide_legend(nrow = 1, title.position = "left"),
         linetype = guide_legend(nrow = 1, title.position = "left"))

# --- Fig. 3(b) the same evidence, read against different prior beliefs ------
#
# THE SAME ONE HYPOTHETICAL LINK as panel a, and now its evidence never
# changes: the model predicts it, it was NOT seen at the focal site, and it WAS
# seen in at least one of the five replicates.
#
# What changes from left to right is only what we believed BEFORE looking: the
# chance that the link is realisable in the replicates. On the left we expected
# nothing of the pair, as for two specialists; on the right we expected an
# interaction, as for two generalists.
#
# WHAT IT SHOWS. The same evidence and the same rates support a different
# category depending on that belief: phantom on the left, possibly missing in
# the middle, recurrent on the right. Dotted vertical lines mark where the
# leading category changes hands, and the italic words name each stretch.

F3_KFRAC <- 0.9             # the local belief stays just below the replicate
                            # one, so the two move together along the axis
f3_prs   <- seq(0.02, 0.95, length.out = 400)   # the 400 beliefs to try

# Ask the posterior the same question 400 times, once per belief, and stack the
# answers: 400 rows, 8 categories.
#   Y = 1, O_l = 0            the fixed evidence: predicted, not seen here
#   n = 1, R = 5              seen in at least one of the five replicates
#   count = FALSE             use only "seen or not", not how many saw it,
#                             which is the framework as first presented
#   pi_Y = F3_Q, s = 0        the model speaks through the prior, as in panel a
#   pi_l, pi_r                the two beliefs that move along the axis
F3_PB <- do.call(rbind, lapply(f3_prs, function(pr)
  posterior(Y = 1, O_l = 0, n = 1, R = F3_RDESIGN, count = FALSE,
            pi_Y = F3_Q, pi_l = F3_KFRAC * pr, pi_r = pr, s = 0)))

# reshape into the long form ggplot wants: one row per belief per category,
# keeping only the four categories the figure draws
f3_dat_b <- imap_dfr(setNames(f3_cats, f3_lev),
                     ~ tibble(pr = f3_prs, y = F3_PB[, .x], k = .y)) %>%
  mutate(k = factor(k, levels = f3_lev))

# Which category leads, and where the lead changes hands:
#   f3_lead  the top category at each of the 400 beliefs
#   f3_brk   the beliefs where that top category changes: the dotted lines
#   f3_mid   the middle of each stretch between changes: where a label goes
#   f3_labs  the label itself, naming the category that leads there
f3_lead <- f3_cats[max.col(F3_PB[, f3_cats], ties.method = "first")]
f3_brk  <- f3_prs[which(diff(as.integer(factor(f3_lead))) != 0)]
f3_seg  <- c(min(f3_prs), f3_brk, max(f3_prs))
f3_mid  <- (head(f3_seg, -1) + tail(f3_seg, -1)) / 2
f3_labs <- tibble(x = f3_mid, y = 0.95,
                  lab = f3_lead[vapply(f3_mid,
                                       function(v) which.min(abs(f3_prs - v)),
                                       integer(1))])

f3_b <- ggplot(f3_dat_b, aes(pr, y, colour = k, linetype = k)) +
  geom_vline(xintercept = f3_brk, linetype = "dotted", colour = "grey60",
             linewidth = 0.35) +
  geom_line(linewidth = 0.8) +
  geom_text(data = f3_labs, aes(x, y, label = lab), inherit.aes = FALSE,
            size = 2.9, colour = "grey30", fontface = "italic") +
  scale_colour_manual(values = f3_cols, guide = "none") +
  scale_linetype_manual(values = f3_ltys, guide = "none") +
  scale_y_continuous(limits = c(0, 1), labels = f3_pct) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = expression("Prior that the link is realisable in the replicates, " * pi[r]),
       y = "Posterior probability")

f3_base <- theme_classic(base_size = 10) +
  theme(legend.position    = "bottom",
        legend.key.width   = unit(16, "pt"),
        legend.text        = element_text(face = "bold", size = 7.5),
        legend.title       = element_text(size = 8.5, vjust = 0.5),
        legend.margin      = margin(t = 0, b = 0),
        legend.box.spacing = unit(4, "pt"),
        plot.tag           = element_text(size = 16.5, face = "bold"),
        axis.line          = element_line(colour = "grey40", linewidth = 0.3),
        axis.ticks         = element_line(colour = "grey40", linewidth = 0.3))

fig_main3 <- ((f3_a + f3_b) & f3_base) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom")

# the curves themselves, so the note can quote the figure without refitting
bind_rows(
  f3_dat_a %>% transmute(panel = "a", x = R,  category = as.character(k), y),
  f3_phi   %>% transmute(panel = "a", x = R,  category = "feasibility", y),
  f3_dat_b %>% transmute(panel = "b", x = pr, category = as.character(k), y)) %>%
  mutate(run = "B-uniform", pi_Y = F3_Q, kappa = F3_KAPPA) %>%
  write_csv(file.path(OUT_DIR, "fig3_curves.csv"))

F3_DIR <- "Bayesian_framework/bayesian_figures"
save_fig("main_fig3", file.path(F3_DIR, "main_accumulation_empirical.pdf"),
         fig_main3, width = 9.0, height = 3.8)
save_fig("main_fig3", file.path(F3_DIR, "main_accumulation_empirical.png"),
         fig_main3, width = 9.0, height = 3.8, dpi = 300)
if (interactive()) print(fig_main3)

cat(sprintf("\nMAIN FIGURE 3 ON THE FITTED RATES (B-uniform, pi_Y = median q = %.2f)\n",
            F3_Q))
cat(sprintf("  kappa = %.3f, and P(possibly missing) reaches %.3f at R = %d\n",
            F3_KAPPA, F3_P[F3_R == F3_RDESIGN, "possibly missing"], F3_RDESIGN))
tibble(R = F3_R, possibly_missing = F3_P[, "possibly missing"],
       phantom = F3_P[, "phantom"], feasibility = f3_phi$y) %>%
  filter(R %in% c(0, 1, 3, 5, 10)) %>%
  mutate(across(-R, ~ round(100 * .x, 1))) %>%
  print()
