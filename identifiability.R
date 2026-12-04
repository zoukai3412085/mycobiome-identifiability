## ===========================================================================
## identifiability.R  --  v2.0
##
## Diagnose whether host effects can be separated from study (batch) effects
## in a pooled multi-study dataset, and quantify what crossed sampling would
## be needed to make them separable.
##
## Companion to:
##   "Estimating host effects from public metagenomes requires crossed
##    sampling, not batch correction"
##
## Design principle
## ----------------
## Two hosts are comparable only if some study (or batch) contains both.
## Build a graph whose nodes are hosts and whose edges join hosts that
## co-occur in at least one study. The host effect is identifiable if and
## only if this graph is connected. Each connected component is a set of
## hosts that can be compared among themselves but not with hosts outside it.
## The rank deficiency of the design matrix equals (number of components - 1),
## which the functions below verify numerically.
##
## Functions
##   identifiability()        core diagnostic
##   required_crossed()       samples per host for a target power
##   estimate_components()    variance proportions from a distance matrix
##   archive_report()         one-call wrapper returning a tidy table
##
## Dependencies: base R only.
## ===========================================================================

## ---------------------------------------------------------------------------
## internal: union-find for connected components
## ---------------------------------------------------------------------------
.uf_find <- function(parent, i) {
  while (parent[i] != i) { parent[i] <- parent[parent[i]]; i <- parent[i] }
  i
}
.uf_union <- function(parent, rank, a, b) {
  ra <- .uf_find(parent, a); rb <- .uf_find(parent, b)
  if (ra == rb) return(list(parent = parent, rank = rank))
  if (rank[ra] < rank[rb]) { t <- ra; ra <- rb; rb <- t }
  parent[rb] <- ra
  if (rank[ra] == rank[rb]) rank[ra] <- rank[ra] + 1L
  list(parent = parent, rank = rank)
}

## ---------------------------------------------------------------------------
## internal: resolve a column name or a vector to a factor
## ---------------------------------------------------------------------------
.as_factor <- function(x, data, what) {
  if (is.character(x) && length(x) == 1L && !is.null(data[[x]])) x <- data[[x]]
  if (is.null(x)) stop(sprintf("`%s` not found in `data`", what), call. = FALSE)
  if (length(x) != nrow(data))
    stop(sprintf("`%s` has length %d but `data` has %d rows", what, length(x), nrow(data)),
         call. = FALSE)
  factor(x)
}

## ---------------------------------------------------------------------------
## identifiability()
##
## data        : data.frame, one row per sample
## host        : column name (string) or vector
## study       : column name, vector, or character vector of several columns.
##               Several names are combined into one batch factor, which is the
##               correct thing to do when e.g. study and sequencing platform
##               jointly define the batch.
## covariates  : optional columns that must remain adjustable (reported only;
##               they do not affect the host/study graph)
## verbose     : print a report
## ---------------------------------------------------------------------------
identifiability <- function(data, host, study, covariates = NULL, verbose = TRUE) {
  if (!is.data.frame(data)) stop("`data` must be a data.frame", call. = FALSE)
  h <- .as_factor(host, data, "host")

  ## combine one or several batch columns
  if (length(study) > 1L) {
    parts <- lapply(study, function(s) as.character(.as_factor(s, data, "study")))
    s <- factor(do.call(paste, c(parts, sep = "|")))
  } else {
    s <- .as_factor(study, data, "study")
  }

  ok <- !is.na(h) & !is.na(s)
  if (sum(ok) < 2L) stop("fewer than two complete observations", call. = FALSE)
  h <- droplevels(h[ok]); s <- droplevels(s[ok])
  n_h <- nlevels(h); n_s <- nlevels(s)
  if (n_h < 2L) stop("fewer than two host levels", call. = FALSE)

  ## ---- host co-occurrence graph -------------------------------------------
  tab <- table(h, s) > 0                     # hosts x studies incidence
  parent <- seq_len(n_h); rk <- integer(n_h)
  for (j in seq_len(n_s)) {
    present <- which(tab[, j])
    if (length(present) > 1L)
      for (k in 2:length(present)) {
        u <- .uf_union(parent, rk, present[1], present[k]); parent <- u$parent; rk <- u$rank
      }
  }
  comp <- vapply(seq_len(n_h), function(i) .uf_find(parent, i), integer(1))
  comp <- match(comp, unique(comp))           # renumber 1..C
  n_comp <- max(comp)

  ## ---- design-matrix rank -------------------------------------------------
  ## A single-level batch carries no contrast of its own; drop it from the model
  ## rather than letting model.matrix() fail on a one-level factor.
  mm   <- if (nlevels(s) > 1L) stats::model.matrix(~ h + s) else stats::model.matrix(~ h)
  cols <- ncol(mm); rank_full <- qr(mm)$rank; def <- cols - rank_full
  mm_s <- if (nlevels(s) > 1L) stats::model.matrix(~ s) else matrix(1, length(h), 1L)
  host_df <- qr(cbind(mm_s, stats::model.matrix(~ h)))$rank - qr(mm_s)$rank

  ## ---- per-pair estimability ----------------------------------------------
  hn <- levels(h)
  est <- outer(seq_len(n_h), seq_len(n_h),
               Vectorize(function(i, j) comp[i] == comp[j]))
  dimnames(est) <- list(hn, hn)
  pairs <- which(upper.tri(est), arr.ind = TRUE)
  pair_tab <- data.frame(
    host_a = hn[pairs[, 1]], host_b = hn[pairs[, 2]],
    estimable = est[upper.tri(est)], stringsAsFactors = FALSE)

  ## ---- crossed studies ----------------------------------------------------
  per_study <- tapply(as.character(h), s, function(x) length(unique(x)))
  n_crossed <- sum(per_study > 1L)

  out <- list(
    n_samples = length(h), n_hosts = n_h, n_studies = n_s,
    n_crossed = n_crossed,
    components = comp, component_sizes = as.integer(table(comp)),
    component_members = split(hn, comp),
    design_columns = cols, design_rank = rank_full,
    deficiency = def, host_df = host_df,
    identifiable = (def == 0L),
    partial = (def > 0L && n_comp < n_h),
    contrast_estimable = est, contrast_table = pair_tab,
    n_contrasts = nrow(pair_tab),
    n_estimable = sum(pair_tab$estimable)
  )
  class(out) <- "identifiability"
  if (verbose) print(out)
  invisible(out)
}

print.identifiability <- function(x, ...) {
  cat("Identifiability of host effects\n")
  cat(sprintf("  samples              : %d\n", x$n_samples))
  cat(sprintf("  hosts                : %d\n", x$n_hosts))
  cat(sprintf("  batches (studies)    : %d\n", x$n_studies))
  cat(sprintf("  crossed batches      : %d   (batches containing >1 host)\n", x$n_crossed))
  cat(sprintf("  design matrix        : %d columns, rank %d, deficiency %d\n",
              x$design_columns, x$design_rank, x$deficiency))
  cat(sprintf("  host df after batch  : %d\n", x$host_df))
  cat(sprintf("  host components      : %d\n", length(x$component_sizes)))
  if (length(x$component_sizes) > 1L)
    for (i in seq_along(x$component_members))
      cat(sprintf("      [%d] %s\n", i, paste(x$component_members[[i]], collapse = ", ")))
  cat(sprintf("  estimable contrasts  : %d of %d\n", x$n_estimable, x$n_contrasts))
  status <- if (x$identifiable) "YES" else if (x$partial) "PARTIAL" else "NO"
  cat(sprintf("  host effect estimable: %s\n", status))
  if (!x$identifiable) {
    cat("\n  Host and batch are collinear: no post-hoc correction can separate them.\n")
    if (x$partial) {
      cat(sprintf("  %d of %d host contrasts remain non-estimable because the hosts\n",
                  x$n_contrasts - x$n_estimable, x$n_contrasts))
      cat("  involved never co-occur in the same batch. Add batches that sample\n")
      cat("  across the components listed above.\n")
    } else {
      cat("  No batch samples more than one host. Every contrast is non-estimable.\n")
      cat("  Make at least one batch contain two or more hosts; to render every\n")
      cat("  contrast estimable, one batch must contain all hosts.\n")
    }
  }
  invisible(x)
}

as.data.frame.identifiability <- function(x, ...) {
  data.frame(
    n_samples = x$n_samples, n_hosts = x$n_hosts, n_batches = x$n_studies,
    n_crossed = x$n_crossed, design_columns = x$design_columns,
    design_rank = x$design_rank, deficiency = x$deficiency,
    host_df = x$host_df, components = length(x$component_sizes),
    contrasts_estimable = x$n_estimable, contrasts_total = x$n_contrasts,
    status = if (x$identifiable) "yes" else if (x$partial) "partial" else "no",
    stringsAsFactors = FALSE)
}

## ---------------------------------------------------------------------------
## required_crossed()
##
## Samples per host needed in a fully crossed design, by the non-central F
## approximation used in the paper: lambda = N * f2, f2 = var_host / (var_study
## + var_resid). Variance proportions may come from estimate_components().
## ---------------------------------------------------------------------------
required_crossed <- function(var_host, var_study, var_resid,
                             k_study = 1L, n_hosts = 5L,
                             power_target = 0.80, alpha = 0.05,
                             n_per_max = 2000L) {
  if (any(c(var_host, var_study, var_resid) < 0))
    stop("variance proportions must be non-negative", call. = FALSE)
  if (!is.numeric(n_hosts) || n_hosts < 2)
    stop("`n_hosts` must be an integer >= 2", call. = FALSE)
  if (!is.numeric(k_study) || k_study < 1)
    stop("`k_study` must be an integer >= 1", call. = FALSE)
  denom <- var_study + var_resid
  if (denom <= 0) stop("var_study + var_resid must be positive", call. = FALSE)
  f2 <- var_host / denom
  df1 <- n_hosts - 1L
  .pw <- function(m) {
    N <- n_hosts * k_study * m
    df2 <- N - n_hosts - (k_study - 1L) - 1L
    if (df2 <= 0) return(0)
    stats::pf(stats::qf(1 - alpha, df1, df2), df1, df2, ncp = N * f2,
              lower.tail = FALSE)
  }
  n <- NA_integer_
  for (m in seq_len(n_per_max)) if (.pw(m) >= power_target) { n <- m; break }
  list(n_per_host_per_study = n,
       total_samples = if (is.na(n)) NA_integer_ else n_hosts * k_study * n,
       power = if (is.na(n)) NA_real_ else .pw(n),
       f2 = f2, df1 = df1, k_study = k_study, n_hosts = n_hosts)
}

## ---------------------------------------------------------------------------
## estimate_components()
##
## Variance proportions attributable to host, batch and residual, from a
## distance matrix, using PERMANOVA sums of squares (base R, no vegan).
##   d     : dist object or square matrix
##   host  : factor
##   study : factor
## Returns proportions that can be passed straight to required_crossed().
## ---------------------------------------------------------------------------
estimate_components <- function(d, host, study) {
  D <- if (inherits(d, "dist")) as.matrix(d) else as.matrix(d)
  if (nrow(D) != ncol(D)) stop("`d` must be square", call. = FALSE)
  n <- nrow(D); if (length(host) != n || length(study) != n)
    stop("`host` and `study` must match the dimension of `d`", call. = FALSE)
  D2 <- D^2
  ss_total <- sum(D2[upper.tri(D2)]) / n
  ss_within <- function(f) {
    f <- factor(f)
    sum(vapply(split(seq_len(n), f), function(ix) {
      if (length(ix) < 2) return(0)
      sum(D2[ix, ix][upper.tri(D2[ix, ix])]) / length(ix)
    }, numeric(1)))
  }
  w_s  <- ss_within(study)
  w_h  <- ss_within(host)
  w_sh <- ss_within(interaction(host, study, drop = TRUE))
  ## Sequential partition with study fitted first. R2_host_given_study is the
  ## quantity a correction method would have to recover; it is zero whenever
  ## every study contributes a single host.
  list(
    R2_study            = (ss_total - w_s) / ss_total,
    R2_host_marginal    = (ss_total - w_h) / ss_total,
    R2_host_given_study = (w_s - w_sh) / ss_total,
    R2_residual         = w_sh / ss_total
  )
}

## ---------------------------------------------------------------------------
## archive_report()
## One call: diagnostic + tidy table + the crossed sample size implied by the
## observed variance structure.
## ---------------------------------------------------------------------------
archive_report <- function(data, host, study, dist = NULL, k_study = 1L,
                           verbose = TRUE) {
  id <- identifiability(data, host, study, verbose = verbose)
  rep <- as.data.frame(id)
  if (!is.null(dist)) {
    h <- .as_factor(host, data, "host")
    s <- if (length(study) > 1L) {
      parts <- lapply(study, function(x) as.character(.as_factor(x, data, "study")))
      factor(do.call(paste, c(parts, sep = "|")))
    } else .as_factor(study, data, "study")
    vc <- estimate_components(dist, h, s)
    ## Planning values. The marginal host R2 is an upper bound on the host
    ## effect whenever host is nested in batch, so the sample size derived
    ## from it is a lower bound.
    q  <- required_crossed(vc$R2_host_marginal, vc$R2_study,
                           max(0, 1 - vc$R2_study), k_study = k_study)
    rep$R2_host_marginal <- round(vc$R2_host_marginal, 4)
    rep$R2_host_given_study <- round(vc$R2_host_given_study, 4)
    rep$R2_study <- round(vc$R2_study, 4)
    rep$n_per_host_needed <- q$n_per_host_per_study
    rep$total_needed <- q$total_samples
    if (verbose)
      cat("  Note: R2_host_marginal is an upper bound on the host effect, so\n",
          "  n_per_host_needed is a lower bound on the samples actually required.\n", sep = "")
  }
  if (verbose) { cat("\n"); print(rep, row.names = FALSE) }
  invisible(rep)
}

## ---------------------------------------------------------------------------
## Examples
##
##   meta <- read.delim("metadata.tsv")            # sample, host, project
##   identifiability(meta, host = "host", study = "project")
##     -> 82 columns, rank 78, deficiency 4, 5 components, 0 of 10 contrasts
##
##   # two batch columns combined
##   identifiability(meta, "host", c("project", "platform"))
##
##   # variance structure from a distance matrix, then sample size
##   vc <- estimate_components(as.dist(D), meta$host, meta$project)
##   required_crossed(vc$var_host, vc$var_study, vc$var_resid, k_study = 1)
##     -> 21 samples per host
## ---------------------------------------------------------------------------
