#' Audit Batch Confounding Directly from a Seurat Object
#'
#' Extracts cell-level metadata from a Seurat object (v4/v5) and enforces
#' donor-level (\code{experimental_unit = "subject"}) assessment to avoid
#' cell-count inflation.
#'
#' Requires the Seurat package only at runtime; the package itself does not
#' depend on Seurat.
#'
#' @param seurat_obj A Seurat object containing \code{meta.data}.
#' @param batch_col Column name in \code{meta.data} for batch labels.
#' @param condition_col Column name in \code{meta.data} for biological groups.
#' @param donor_col Column name in \code{meta.data} for independent donor/patient IDs.
#' @param ... Additional arguments passed to \code{\link{assess_batch_confounding}}.
#'
#' @return An object of class \code{"batch_confounding_assessment"}.
#' @export
audit_seurat_batch <- function(seurat_obj, batch_col, condition_col, donor_col, ...) {
  if (!inherits(seurat_obj, "Seurat")) {
    stop("输入对象必须是 Seurat 实例。")
  }
  # Use public metadata accessor only; fail clearly if unavailable
  meta <- tryCatch(
    seurat_obj[[]],
    error = function(e) {
      stop(
        "无法通过公开接口 seurat_obj[[]] 读取元数据。",
        "请确认 Seurat 版本支持该接口，或手动提取 meta.data 后调用 assess_batch_confounding()。"
      )
    }
  )
  req_cols <- c(batch_col, condition_col, donor_col)
  if (!all(req_cols %in% colnames(meta))) {
    stop(
      "Seurat meta.data 缺少指定列: ",
      paste(setdiff(req_cols, colnames(meta)), collapse = ", ")
    )
  }
  assess_batch_confounding(
    batch             = meta[[batch_col]],
    condition         = meta[[condition_col]],
    subject_id        = meta[[donor_col]],
    sample_id         = rownames(meta),
    experimental_unit = "subject",
    ...
  )
}

#' Audit Batch Confounding Directly from a SingleCellExperiment Object
#'
#' Extracts \code{colData} from a SingleCellExperiment (or SummarizedExperiment)
#' object and evaluates confounding at the donor/subject level.
#'
#' Requires the SummarizedExperiment / SingleCellExperiment packages only at
#' runtime; the package itself does not depend on them.
#'
#' @param sce_obj A SingleCellExperiment or SummarizedExperiment object.
#' @param batch_col Column name in \code{colData} for batch labels.
#' @param condition_col Column name in \code{colData} for biological groups.
#' @param donor_col Column name in \code{colData} for independent donor/patient IDs.
#' @param ... Additional arguments passed to \code{\link{assess_batch_confounding}}.
#'
#' @return An object of class \code{"batch_confounding_assessment"}.
#' @export
audit_sce_batch <- function(sce_obj, batch_col, condition_col, donor_col, ...) {
  if (!methods::is(sce_obj, "SummarizedExperiment")) {
    stop("输入对象必须是 SingleCellExperiment 或 SummarizedExperiment 实例。")
  }
  meta <- as.data.frame(SummarizedExperiment::colData(sce_obj))
  req_cols <- c(batch_col, condition_col, donor_col)
  if (!all(req_cols %in% colnames(meta))) {
    stop(
      "colData 缺少指定列: ",
      paste(setdiff(req_cols, colnames(meta)), collapse = ", ")
    )
  }
  assess_batch_confounding(
    batch             = meta[[batch_col]],
    condition         = meta[[condition_col]],
    subject_id        = meta[[donor_col]],
    sample_id         = rownames(meta),
    experimental_unit = "subject",
    ...
  )
}

# prepare_paired_audit is intentionally NOT exported in v3.2.1.
# Profile mode changes the meaning of the design matrix and must not be
# treated as a formal paired-design solution. Kept as internal helper only.
.prepare_paired_audit_internal <- function(
  meta,
  batch_col,
  condition_col,
  subject_col,
  mode = c("profile", "split")
) {
  mode <- match.arg(mode)
  req_cols <- c(batch_col, condition_col, subject_col)
  if (!all(req_cols %in% colnames(meta))) {
    stop(
      "元数据缺少必要列: ",
      paste(setdiff(req_cols, colnames(meta)), collapse = ", ")
    )
  }
  df <- meta[, req_cols, drop = FALSE]
  colnames(df) <- c("batch", "condition", "subject")
  df <- df[!is.na(df$batch) & !is.na(df$condition) & !is.na(df$subject), , drop = FALSE]

  if (mode == "profile") {
    agg_b <- tapply(
      as.character(df$batch), df$subject,
      function(x) paste(sort(unique(x)), collapse = "+")
    )
    agg_c <- tapply(
      as.character(df$condition), df$subject,
      function(x) paste(sort(unique(x)), collapse = "+")
    )
    out <- data.frame(
      subject_id        = names(agg_b),
      batch_profile     = as.character(agg_b),
      condition_profile = as.character(agg_c),
      stringsAsFactors  = FALSE
    )
    message(sprintf(
      "[Profile 模式] 已将 %d 条样本记录折叠为 %d 个独立患者画像。",
      nrow(df), nrow(out)
    ))
    return(out)
  }

  split_list <- split(df, df$condition)
  out_list <- lapply(names(split_list), function(cond_name) {
    sub_df <- unique(split_list[[cond_name]])
    if (any(duplicated(sub_df$subject))) {
      warning(sprintf(
        "分组 [%s] 内仍有同一患者跨越多个批次，建议先核查技术重复。",
        cond_name
      ))
    }
    sub_df
  })
  names(out_list) <- names(split_list)
  message(sprintf(
    "[Split 模式] 已按分组拆分为 %d 个独立子集：%s",
    length(out_list), paste(names(out_list), collapse = ", ")
  ))
  out_list
}
