#' Assess Batch and Biological Condition Confounding (v3.2.1)
#'
#' Evaluates both association strength (Cramer's V) and linear design
#' identifiability (design matrix rank and bipartite graph connectivity)
#' between experimental batches and biological conditions.
#'
#' Association strength and design identifiability are evaluated independently.
#' Only rank deficiency or bipartite graph disconnection triggers a CRITICAL
#' risk level. Local missing condition coverage is reported as
#' PARTIALLY_IDENTIFIABLE and does not automatically force CRITICAL.
#'
#' @param batch Vector or factor indicating batch labels.
#' @param condition Vector or factor indicating biological group labels.
#' @param subject_id Optional vector identifying independent subjects/donors.
#'   When provided and \code{experimental_unit} is left as \code{NULL}, the
#'   function defaults to subject-level auditing.
#' @param sample_id Optional vector identifying unique sample barcodes/IDs.
#' @param experimental_unit Character or \code{NULL}. One of \code{"sample"},
#'   \code{"subject"}, or \code{NULL} (default). When \code{NULL}, the unit is
#'   inferred: \code{"subject"} if \code{subject_id} is supplied, otherwise
#'   \code{"sample"}. Explicit values always override inference.
#' @param na_strings Character vector of strings to treat as missing values.
#' @param seed Non-negative integer seed for reproducible hypothesis testing and bootstrap.
#' @param bootstrap Non-negative integer specifying bootstrap replicates for CI
#'   (requires >= 100 to compute).
#' @param conf.level Confidence level for bootstrap interval, within (0, 1).
#' @param verbose Logical, whether to print the formatted audit summary.
#'
#' @return An object of class \code{"batch_confounding_assessment"} containing
#'   metadata, association metrics, identifiability status, and recommended actions.
#'
#' @examples
#' # Balanced design
#' b <- rep(c("B1", "B2"), each = 30)
#' c <- rep(c("Ctrl", "Treat"), times = 30)
#' res <- assess_batch_confounding(b, c, verbose = FALSE)
#' res$decision$risk_level
#'
#' # Complete confounding
#' b2 <- c(rep("B1", 20), rep("B2", 20))
#' c2 <- c(rep("Ctrl", 20), rep("Treat", 20))
#' res2 <- assess_batch_confounding(b2, c2, verbose = FALSE)
#' res2$decision$risk_level
#'
#' @importFrom stats chisq.test fisher.test model.matrix quantile
#' @export
assess_batch_confounding <- function(
  batch,
  condition,
  subject_id        = NULL,
  sample_id         = NULL,
  experimental_unit = NULL,
  na_strings        = c("", "NA", "NaN", "NULL", "N/A", "Unknown", "unknown"),
  seed              = 42L,
  bootstrap         = 0L,
  conf.level        = 0.95,
  verbose           = TRUE
) {
  # ---- Infer experimental_unit safely ----
  if (is.null(experimental_unit)) {
    experimental_unit <- if (!is.null(subject_id)) "subject" else "sample"
  }
  experimental_unit <- match.arg(experimental_unit, c("sample", "subject"))

  # 1. Parameter and length checks
  n_raw <- length(batch)
  if (n_raw < 4L) stop("样本量过少（< 4），无法评估。")
  if (length(condition) != n_raw) stop("batch 与 condition 长度必须一致。")
  if (!is.null(subject_id) && length(subject_id) != n_raw)
    stop("subject_id 长度不一致。")
  if (!is.null(sample_id) && length(sample_id) != n_raw)
    stop("sample_id 长度不一致。")

  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) || !is.finite(seed) ||
      seed != floor(seed) || seed < 0 || seed > .Machine$integer.max - 1L) {
    stop("seed 必须为 [0, .Machine$integer.max - 1] 内的整数。")
  }
  seed <- as.integer(seed)

  if (!is.numeric(bootstrap) || length(bootstrap) != 1L || is.na(bootstrap) ||
      !is.finite(bootstrap) || bootstrap < 0 || bootstrap != floor(bootstrap) ||
      bootstrap > .Machine$integer.max) {
    stop("bootstrap 必须为非负整数。")
  }
  bootstrap <- as.integer(bootstrap)

  if (!is.numeric(conf.level) || length(conf.level) != 1L || is.na(conf.level) ||
      !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1) {
    stop("conf.level 必须在 (0, 1) 内。")
  }

  # 2. Cleaning + missing-value audit
  b  <- .clean_vec(batch, na_strings)
  c  <- .clean_vec(condition, na_strings)
  s  <- if (!is.null(subject_id)) .clean_vec(subject_id, na_strings) else NULL
  id <- if (!is.null(sample_id))  .clean_vec(sample_id,  na_strings) else NULL

  missing_audit <- list(
    batch     = sum(is.na(b)),
    condition = sum(is.na(c)),
    subject   = if (!is.null(s)) sum(is.na(s)) else NA_integer_,
    sample_id = if (!is.null(id)) sum(is.na(id)) else NA_integer_
  )

  valid <- !is.na(b) & !is.na(c)
  if (!is.null(s) && experimental_unit == "subject") valid <- valid & !is.na(s)
  if (!is.null(id)) valid <- valid & !is.na(id)

  n_dropped    <- sum(!valid)
  n_valid_rows <- sum(valid)
  if (n_dropped > 0L) {
    warning(sprintf(
      "过滤了 %d 个含缺失值的记录 (%.1f%%)。",
      n_dropped, 100 * n_dropped / n_raw
    ))
  }
  if (n_valid_rows < 4L) stop("过滤后有效记录数 < 4，无法评估。")

  # sample_id uniqueness: only on final valid records
  sample_audit <- list(has_sample_id = !is.null(id))
  if (!is.null(id)) {
    if (anyDuplicated(id[valid]) > 0L) {
      stop("有效记录中的 sample_id 存在重复，请先核查样本标识。")
    }
    sample_audit$n_retained <- sum(valid)
  }

  # 3. Experimental unit definition
  if (experimental_unit == "subject") {
    if (is.null(s)) stop("experimental_unit = 'subject' 时必须提供 subject_id。")
    dfu <- unique(data.frame(
      subject   = s[valid],
      batch     = b[valid],
      condition = c[valid],
      stringsAsFactors = FALSE
    ))
    if (any(table(dfu$subject) > 1L)) {
      stop(
        "检测到同一 subject 跨越多个 (batch, condition) 组合（重复测量/纵向设计）。\n",
        "本函数不处理此类相关性，请改用混合效应模型。"
      )
    }
    b_fac <- droplevels(factor(dfu$batch))
    c_fac <- droplevels(factor(dfu$condition))
    audit_unit <- "Subject (每个 subject 仅对应单一组合)"
  } else {
    b_fac <- droplevels(factor(b[valid]))
    c_fac <- droplevels(factor(c[valid]))
    audit_unit <- "Sample (默认行级独立假设；不处理重复测量相关性)"
  }

  if (nlevels(b_fac) < 2L || nlevels(c_fac) < 2L) {
    stop("有效 batch 或 condition 水平数 < 2，无法评估。")
  }

  # 4. Contingency table + hypothesis test
  tbl <- table(Batch = b_fac, Condition = c_fac)
  tbl <- tbl[rowSums(tbl) > 0L, colSums(tbl) > 0L, drop = FALSE]
  n   <- sum(tbl)
  r   <- nrow(tbl)
  cc  <- ncol(tbl)
  df_min <- min(r - 1L, cc - 1L)
  if (n < 4L) stop("最终分析单元数 < 4，无法评估。")

  chisq_res  <- suppressWarnings(chisq.test(tbl, correct = FALSE))
  expected   <- chisq_res$expected
  if (any(!is.finite(expected))) expected[!is.finite(expected)] <- 0
  min_exp    <- min(expected)
  chisq_stat <- as.numeric(chisq_res$statistic)

  if (r == 2L && cc == 2L && min_exp < 5) {
    test_method <- "Fisher's exact (2x2)"
    p_val <- .with_seed(seed, fisher.test(tbl)$p.value)
    mc_se <- NA_real_
  } else if (min_exp < 5 || n < 50L) {
    B <- if (n < 100L) 20000L else 10000L
    test_method <- sprintf("Fisher's MC (B=%d)", B)
    p_val <- .with_seed(seed, fisher.test(tbl, simulate.p.value = TRUE, B = B)$p.value)
    mc_se <- sqrt(p_val * (1 - p_val) / B)
  } else {
    test_method <- "Pearson's chi-squared"
    p_val <- chisq_res$p.value
    mc_se <- NA_real_
  }

  # 5. Cramer's V + decision estimand (2x2 uses uncorrected)
  # force_estimand = TRUE keeps the same estimand as the main analysis
  # even if a bootstrap table collapses to 2x2
  calc_v <- function(tab, use_corrected, force_estimand = FALSE) {
    nn <- sum(tab)
    rr <- nrow(tab)
    ccc <- ncol(tab)
    dfm <- min(rr - 1L, ccc - 1L)
    if (dfm <= 0L || nn < 4L) return(NA_real_)
    cs <- tryCatch(
      suppressWarnings(chisq.test(tab, correct = FALSE)$statistic),
      error = function(e) NA_real_
    )
    if (!is.finite(cs)) return(NA_real_)
    v_raw <- sqrt(as.numeric(cs) / (nn * dfm))
    # Only auto-switch to uncorrected for 2x2 when NOT forced (main analysis path)
    if (!use_corrected || (!force_estimand && rr == 2L && ccc == 2L)) {
      return(min(max(v_raw, 0), 1))
    }
    phi2  <- as.numeric(cs) / nn
    phi2c <- max(0, phi2 - (rr - 1L) * (ccc - 1L) / (nn - 1L))
    rc    <- rr - (rr - 1L)^2 / (nn - 1L)
    ccc_c <- ccc - (ccc - 1L)^2 / (nn - 1L)
    den   <- min(rc - 1, ccc_c - 1)
    if (!is.finite(den) || den <= 0) return(NA_real_)
    min(max(sqrt(phi2c / den), 0), 1)
  }

  v_uncorrected <- calc_v(tbl, use_corrected = FALSE)
  v_corrected   <- calc_v(tbl, use_corrected = TRUE)
  use_corr_flag <- !(r == 2L && cc == 2L)
  v_for_decision <- if (use_corr_flag) v_corrected else v_uncorrected
  estimand_label <- if (use_corr_flag) "cramers_v_corrected" else "cramers_v_uncorrected"

  # 6. Bootstrap CI — fixed: no return() inside replicate
  v_ci <- c(NA_real_, NA_real_)
  boot_audit <- list(
    requested    = bootstrap,
    valid        = 0L,
    success_rate = NA_real_,
    estimand     = estimand_label
  )
  if (bootstrap >= 100L) {
    v_boot <- .with_seed(seed + 1L, {
      replicate(bootstrap, {
        idx <- sample.int(n, replace = TRUE)
        tb  <- table(droplevels(b_fac[idx]), droplevels(c_fac[idx]))
        invalid <- (
          nrow(tb) < 2L || ncol(tb) < 2L || sum(tb) < 4L ||
          any(rowSums(tb) == 0L) || any(colSums(tb) == 0L)
        )
        if (invalid) {
          NA_real_
        } else {
          calc_v(tb, use_corrected = use_corr_flag, force_estimand = TRUE)
        }
      })
    })
    valid_boot <- v_boot[is.finite(v_boot)]
    boot_audit$valid <- length(valid_boot)
    boot_audit$success_rate <- length(valid_boot) / bootstrap
    if (length(valid_boot) >= 100L && boot_audit$success_rate >= 0.8) {
      v_ci <- quantile(
        valid_boot,
        c((1 - conf.level) / 2, 1 - (1 - conf.level) / 2),
        names = FALSE
      )
    } else {
      warning(sprintf(
        "Bootstrap 有效率仅 %.1f%% (%d/%d)，置信区间未计算。",
        100 * boot_audit$success_rate,
        length(valid_boot), bootstrap
      ))
    }
  } else if (bootstrap > 0L) {
    warning("bootstrap < 100，跳过 CI 计算。")
  }

  # 7. Design matrix + bipartite graph + local coverage
  design <- model.matrix(~ b_fac + c_fac)
  qr_d   <- qr(design)
  is_full_rank <- qr_d$rank == ncol(design)
  bp <- .bipartite_components(tbl)

  batch_coverage <- rowSums(tbl > 0L)
  # Renamed: batches that contain only a single condition
  single_condition_batches <- names(batch_coverage)[batch_coverage == 1L]
  partial_missing_batches  <- names(batch_coverage)[
    batch_coverage > 1L & batch_coverage < cc]
  sparse_cells <- sum(tbl > 0L & tbl < 3L)

  # 8. Dual-dimension decision engine
  thresh <- switch(
    as.character(min(df_min, 3L)),
    "1" = c(low = 0.10, mod = 0.30, high = 0.50),
    "2" = c(low = 0.07, mod = 0.21, high = 0.35),
    "3" = c(low = 0.06, mod = 0.17, high = 0.29)
  )

  association_strength <- if (!is.finite(v_for_decision)) {
    "UNKNOWN"
  } else if (v_for_decision >= thresh["high"]) {
    "HIGH"
  } else if (v_for_decision >= thresh["mod"]) {
    "MODERATE"
  } else if (v_for_decision >= thresh["low"]) {
    "LOW"
  } else {
    "NEGLIGIBLE"
  }

  identifiability <- if (!is_full_rank || !bp$connected) {
    "NON_IDENTIFIABLE"
  } else if (length(single_condition_batches) > 0L) {
    "PARTIALLY_IDENTIFIABLE"
  } else if (length(partial_missing_batches) > 0L || sparse_cells > 0L || n < 50L) {
    "IDENTIFIABLE_WITH_LIMITATIONS"
  } else {
    "IDENTIFIABLE"
  }

  risk_level <- switch(
    identifiability,
    "NON_IDENTIFIABLE"              = "CRITICAL",
    "PARTIALLY_IDENTIFIABLE"        = "HIGH",
    "IDENTIFIABLE_WITH_LIMITATIONS" = if (association_strength == "HIGH") "MODERATE" else "LOW",
    "IDENTIFIABLE"                  = if (association_strength == "HIGH") {
                                        "MODERATE"
                                      } else if (association_strength == "MODERATE") {
                                        "LOW"
                                      } else {
                                        "NEGLIGIBLE"
                                      },
    "UNKNOWN"
  )

  if (risk_level == "CRITICAL") {
    recommended_action <- paste(
      "设计不可识别（秩亏或二部图不连通）。",
      "严禁去批次后直接比较分组，请改用独立队列 Meta 分析或重新设计。"
    )
    prohibited_actions <- c(
      "ComBat", "ComBat-seq", "removeBatchEffect",
      "RUV 后直接做差异分析"
    )
  } else if (identifiability == "PARTIALLY_IDENTIFIABLE") {
    recommended_action <- sprintf(
      "部分批次仅有单一分组 (%s)。仅能从完整批次内估计分组效应，必须在模型中保留 batch。",
      paste(single_condition_batches, collapse = ", ")
    )
    prohibited_actions <- c("ComBat 后合并全数据集做差异推断")
  } else if (risk_level == "MODERATE") {
    recommended_action <- paste(
      "高度关联但加性设计仍可识别。",
      "差异分析必须在模型中包含 ~ batch + condition；去批次仅限可视化。"
    )
    prohibited_actions <- c("基于去批次表达矩阵直接做统计检验")
  } else if (risk_level == "LOW") {
    recommended_action <- paste(
      "轻度关联或存在局部样本稀疏。",
      "差异分析建议保留 batch 协变量，常规去批次可用于可视化。"
    )
    prohibited_actions <- character(0)
  } else {
    recommended_action <- "近似正交且设计完整。常规去批次与线性协变量校正均可安全使用。"
    prohibited_actions <- character(0)
  }

  # 9. Structured return
  result <- list(
    metadata = list(
      version           = "3.2.1",
      n_raw             = n_raw,
      n_valid_rows      = n_valid_rows,
      n_analysis_units  = n,
      n_dropped_missing = n_dropped,
      audit_unit        = audit_unit,
      experimental_unit = experimental_unit,
      missing_audit     = missing_audit,
      sample_audit      = sample_audit
    ),
    association = list(
      contingency_table = tbl,
      cramers_v         = v_uncorrected,
      corrected_v       = v_corrected,
      v_for_decision    = v_for_decision,
      ci                = v_ci,
      conf_level        = conf.level,
      strength          = association_strength,
      p_value           = p_val,
      monte_carlo_se    = mc_se,
      test_method       = test_method,
      min_expected      = min_exp
    ),
    identifiability = list(
      is_full_rank              = is_full_rank,
      graph_connected           = bp$connected,
      n_components              = bp$n_components,
      components_desc           = bp$desc,
      single_condition_batches  = single_condition_batches,
      partial_missing_batches   = partial_missing_batches,
      sparse_cells_lt3          = sparse_cells,
      status                    = identifiability
    ),
    decision = list(
      risk_level         = risk_level,
      recommended_action = recommended_action,
      prohibited_actions = prohibited_actions
    ),
    audit = list(
      seed      = seed,
      bootstrap = boot_audit
    )
  )
  class(result) <- "batch_confounding_assessment"

  if (verbose) print(result)
  invisible(result)
}

#' Print Method for Batch Confounding Assessment
#'
#' @param x An object of class \code{"batch_confounding_assessment"}.
#' @param ... Additional arguments (ignored).
#' @return \code{x}, invisibly.
#' @export
print.batch_confounding_assessment <- function(x, ...) {
  cat("=== Batch Confounding Assessment v3.2.1 ===\n")
  cat(sprintf(
    "审计单位: %s | 原始行=%d, 有效行=%d, 分析单元=%d\n",
    x$metadata$audit_unit, x$metadata$n_raw,
    x$metadata$n_valid_rows, x$metadata$n_analysis_units
  ))
  print(x$association$contingency_table)
  cat(sprintf(
    "\n决策 V值: %.4f (未修正=%.4f, 修正=%.4f) → 关联强度: %s\n",
    x$association$v_for_decision, x$association$cramers_v,
    x$association$corrected_v, x$association$strength
  ))
  if (!is.na(x$association$ci[1L])) {
    cat(sprintf(
      "%.0f%% CI  : [%.4f, %.4f] (有效率 %.0f%%)\n",
      100 * x$association$conf_level,
      x$association$ci[1L], x$association$ci[2L],
      100 * x$audit$bootstrap$success_rate
    ))
  }
  cat(sprintf(
    "可识别性: %s (满秩=%s, 图连通=%s)\n",
    x$identifiability$status, x$identifiability$is_full_rank,
    x$identifiability$graph_connected
  ))
  if (length(x$identifiability$single_condition_batches) > 0L) {
    cat("单条件批次:", paste(x$identifiability$single_condition_batches, collapse = ", "), "\n")
  }
  cat(sprintf("风险等级: %s\n", x$decision$risk_level))
  cat("建议操作:", x$decision$recommended_action, "\n")
  if (length(x$decision$prohibited_actions) > 0L) {
    cat("严禁操作:", paste(x$decision$prohibited_actions, collapse = "; "), "\n")
  }
  cat("=========================================\n")
  invisible(x)
}
