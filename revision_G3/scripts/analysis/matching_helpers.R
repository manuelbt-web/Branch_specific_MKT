# =============================================================================
# matching_helpers.R — shared functions for the matched comparisons (V20)
# =============================================================================
# Sourced by point2_stratified_alpha.R and point7_merged.R. Same definitions
# as point7_matching.R (classes, draws), revision_analyses.R (pooled α,
# attainable significance) and the gene-level loaders used in V18–V19.
# =============================================================================
SUPP  <- "../../supplemental_pdf/supplemental_files"
LEVEL <- 0.05
MATING <- c(speltoides = "outcrossing", mutica = "outcrossing", tauschii = "selfing", urartu = "selfing")

# Point 1 definition: smallest two-sided Fisher p reachable with DoS > 0
fisher_margin_one <- function(Pn, Ps, Dn, Ds) {
  m <- Pn + Ps; n <- Dn + Ds; k <- Pn + Dn
  if (m == 0 || n == 0) return(1)
  x <- max(0, k - n):min(k, m)
  d <- dhyper(x, m, n, k)
  p <- vapply(d, function(di) sum(d[d <= di * (1 + 1e-7)]), numeric(1))
  pos <- (k - x) / n > x / m
  if (any(pos)) min(p[pos]) else 1
}
testable <- function(Pn, Ps, Dn, Ds) {
  key <- paste(Pn + Ps, Dn + Ds, Pn + Dn); u <- which(!duplicated(key))
  mp <- mapply(fisher_margin_one, Pn[u], Ps[u], Dn[u], Ds[u])
  mp[match(key, key[u])] < LEVEL
}

# Points 2–3 estimator: α = 1 − NI_TG (Stoletzki & Eyre-Walker 2011)
alpha_tg <- function(Pn, Ps, Dn, Ds) {
  w <- Ps + Ds; ok <- w > 0
  1 - sum((Ds * Pn / w)[ok]) / sum((Ps * Dn / w)[ok])
}

# Classes on the pooled genes of the two groups; draws within joint classes
# vars: matching variables; main = P_N + P_S and D_N + D_S (5 × 5); V21
# sensitivity adds the branch length t (info_T, 5 × 5 × 5)
classify <- function(self, outc, n_q, vars = c("info_P", "info_D")) {
  pooled <- bind_rows(self, outc)
  brk <- lapply(setNames(vars, vars), function(v) unique(quantile(pooled[[v]], seq(0, 1, length.out = n_q + 1), na.rm = TRUE)))
  cl <- function(x) do.call(paste, c(lapply(vars, function(v) cut(x[[v]], brk[[v]], include.lowest = TRUE, labels = FALSE)), sep = "_"))
  list(self = mutate(self, cls = cl(self)), outc = mutate(outc, cls = cl(outc)))
}
draw_matched <- function(self, outc) {
  need <- count(self, cls, name = "k")
  pools <- split(seq_len(nrow(outc)), outc$cls)
  rep_used <- 0L; missing <- 0L; idx <- integer(0)
  for (i in seq_len(nrow(need))) {
    pool <- pools[[need$cls[i]]]; k <- need$k[i]
    if (is.null(pool) || length(pool) == 0) { missing <- missing + k; next }
    if (length(pool) >= k) idx <- c(idx, pool[sample.int(length(pool), k)])
    else { idx <- c(idx, pool[sample.int(length(pool), k, replace = TRUE)]); rep_used <- rep_used + k }
  }
  list(x = outc[idx, ], with_replacement = rep_used, unmatched = missing)
}

# Selfer value vs distribution of matched outcrosser draws, for stats_fun
run_matched <- function(s, o, n_q, stats_fun, R, vars = c("info_P", "info_D")) {
  if ("info_T" %in% vars) { s <- s %>% filter(!is.na(info_T)); o <- o %>% filter(!is.na(info_T)) }
  cls <- classify(s, o, n_q, vars); s <- cls$self; o <- cls$outc
  sv <- stats_fun(s)
  D <- map(seq_len(R), function(r) { m <- draw_matched(s, o)
    c(stats_fun(m$x), with_replacement = m$with_replacement, unmatched = m$unmatched) })
  D <- as_tibble(do.call(rbind, D))
  map_dfr(names(sv), function(st) {
    od <- D[[st]]
    if (all(is.na(od))) return(NULL)
    tibble(classes = paste(rep(n_q, length(vars)), collapse = "x"), matching = paste(vars, collapse = " + "), n_selfer_genes = nrow(s), n_outcrosser_pool = nrow(o),
           statistic = st, selfer_value = unname(sv[st]),
           outcrosser_median = median(od, na.rm = TRUE),
           outcrosser_q025 = unname(quantile(od, 0.025, na.rm = TRUE)),
           outcrosser_q975 = unname(quantile(od, 0.975, na.rm = TRUE)),
           frac_draws_outcrosser_gt_selfer = mean(od > sv[st], na.rm = TRUE),
           frac_draws_outcrosser_lt_selfer = mean(od < sv[st], na.rm = TRUE),
           mean_genes_with_replacement = mean(D$with_replacement), mean_genes_unmatched = mean(D$unmatched))
  })
}

# Per-gene branch lengths (CODEML branch model, V10 rerun)
load_t <- function(sp) read_tsv(file.path("outputs/reevaluation_A_vs_B", sp, "tables", "shortlist_S_per_gene_branch_lengths.tsv"),
                                show_col_types = FALSE) %>%
  filter(usable_branch_model) %>%
  transmute(gene_id, t_focal = t_focal_branch_model, t_path = t_focal_plus_outgroup_branch_model)
