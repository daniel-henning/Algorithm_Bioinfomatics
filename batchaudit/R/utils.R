# Internal helper functions (not exported)
# batchaudit v3.2.0

.clean_vec <- function(x, na_strings) {
  x_chr <- trimws(as.character(x))
  x_chr[is.na(x) | tolower(x_chr) %in% tolower(na_strings)] <- NA_character_
  x_chr
}

.with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  force(expr)
}

.bipartite_components <- function(tbl) {
  nr <- nrow(tbl)
  nc <- ncol(tbl)
  visited <- rep(FALSE, nr + nc)
  comps <- list()
  for (start in seq_len(nr + nc)) {
    if (visited[start]) next
    queue <- start
    visited[start] <- TRUE
    members <- integer(0)
    while (length(queue) > 0L) {
      node <- queue[1L]
      queue <- queue[-1L]
      members <- c(members, node)
      nb <- if (node <= nr) {
        nr + which(tbl[node, ] > 0L)
      } else {
        which(tbl[, node - nr] > 0L)
      }
      new_nb <- nb[!visited[nb]]
      if (length(new_nb) > 0L) {
        visited[new_nb] <- TRUE
        queue <- c(queue, new_nb)
      }
    }
    comps[[length(comps) + 1L]] <- members
  }
  list(
    connected    = length(comps) == 1L,
    n_components = length(comps),
    desc = vapply(comps, function(m) {
      sprintf(
        "[batches: %s | conditions: %s]",
        paste(rownames(tbl)[m[m <= nr]], collapse = ","),
        paste(colnames(tbl)[m[m > nr] - nr], collapse = ",")
      )
    }, character(1L))
  )
}
