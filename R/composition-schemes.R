.opal_composition_input <- function(x, upper, model_edges, tol, default_width = NULL) {
  meta <- c("fishery", "year", "month", "ts")
  out <- list()
  add <- function(info, counts, edges) {
    if (!is.numeric(counts) || any(!is.finite(counts)) || any(counts < 0))
      stop("Composition counts must be finite and nonnegative.", call. = FALSE)
    if (length(edges) != length(counts) + 1L ||
        any(!is.finite(edges)) || any(diff(edges) <= 0))
      stop("Composition edges must be finite and strictly increasing.", call. = FALSE)
    out[[length(out) + 1L]] <<- list(info = info, counts = counts, edges = edges,
                                   input_row = length(out) + 1L)
  }
  frames <- if (is.data.frame(x)) list(x) else x
  if (!is.list(frames) || !all(vapply(frames, is.data.frame, logical(1))))
    stop("Composition input must be a data frame or list of data frames.", call. = FALSE)
  if (!is.null(upper) && length(upper) != 1L && length(upper) != length(frames))
    stop("upper_edge must have length one or one value per input data frame.",
         call. = FALSE)
  native <- is.data.frame(x) && !all(c("bin_lower", "bin_upper", "count") %in% names(x))
  for (j in seq_along(frames)) {
    d <- as.data.frame(frames[[j]])
    if (!all(meta %in% names(d)))
      stop("Composition input requires fishery, year, month, and ts.", call. = FALSE)
    if (all(c("bin_lower", "bin_upper", "count") %in% names(d))) {
      keys <- intersect(c("fishery", "ts", "source"), names(d))
      if (!nrow(d)) next
      group <- do.call(paste, c(lapply(d[keys], as.character), sep = "\r"))
      for (key in unique(group)) {
        rows <- which(group == key)
        rows <- rows[order(d$bin_lower[rows])]
        lo <- d$bin_lower[rows]
        hi <- d$bin_upper[rows]
        if (!is.numeric(lo) || !is.numeric(hi) || any(!is.finite(c(lo, hi))) ||
            any(hi <= lo) || (length(lo) > 1L &&
              any(abs(hi[-length(hi)] - lo[-1L]) > tol)))
          stop("Long composition edges must be finite, increasing and contiguous.", call. = FALSE)
        add(d[rows[1L], intersect(c(meta, "source"), names(d)), drop = FALSE],
            d$count[rows], c(lo, tail(hi, 1L)))
      }
      native <- FALSE
    } else {
      cols <- setdiff(names(d), c(meta, "source"))
      lower <- suppressWarnings(as.numeric(cols))
      if (!length(lower) || any(!is.finite(lower)) || anyDuplicated(lower))
        stop("Wide composition bin names must be unique finite lower edges.", call. = FALSE)
      ord <- order(lower)
      lower <- lower[ord]
      end <- if (is.null(upper)) attr(d, "upper_edge") else
        if (length(upper) == 1L) upper[[1L]] else upper[[j]]
      matches <- length(lower) == length(model_edges) - 1L &&
        all(abs(lower - head(model_edges, -1L)) <= tol)
      if (is.null(end)) {
        end <- if (is.null(default_width)) tail(model_edges, 1L) else
          tail(lower, 1L) + default_width
      }
      if (!is.numeric(end) || length(end) != 1L || !is.finite(end))
        stop("upper_edge must be one finite number per wide data frame.", call. = FALSE)
      edges <- c(lower, end)
      native <- native && matches && abs(end - tail(model_edges, 1L)) <= tol
      counts <- as.matrix(d[, cols[ord], drop = FALSE])
      if ((length(counts) && !is.numeric(counts)) ||
          any(!is.finite(counts)) || any(counts < 0))
        stop("Composition counts must be finite and nonnegative.", call. = FALSE)
      if (any(diff(edges) <= 0))
        stop("Composition edges must be finite and strictly increasing.", call. = FALSE)
      for (i in seq_len(nrow(d)))
        add(d[i, intersect(c(meta, "source"), names(d)), drop = FALSE],
            as.numeric(counts[i, ]), edges)
    }
  }
  list(rows = out, native = native)
}

.opal_pool_composition <- function(x, lo, hi) {
  if (lo > 1L) x[lo] <- sum(x[seq_len(lo)])
  if (hi < length(x)) x[hi] <- sum(x[hi:length(x)])
  x[lo:hi]
}

.opal_composition_grid_width <- function(edges, source_edges, tol) {
  offsets <- abs(c(edges, tail(source_edges, 1L)) - source_edges[1L])
  eps <- max(tol, .Machine$double.eps * max(1, offsets) * 16)
  offsets <- offsets[offsets > eps]
  if (!length(offsets)) return(min(diff(source_edges)))
  grid <- offsets[1L]
  for (value in offsets[-1L]) {
    a <- max(grid, value)
    b <- min(grid, value)
    while (b > eps) {
      remainder <- a %% b
      if (remainder <= eps || b - remainder <= eps) {
        a <- b
        break
      }
      a <- b
      b <- remainder
    }
    grid <- a
  }
  width <- min(diff(source_edges))
  grid / max(1, ceiling(grid / width - eps / width))
}

.opal_composition_registry <- function(rows, source_edges, model_edges,
                                       minbin, maxbin, tails, tol,
                                       prefix, allow_misaligned = FALSE,
                                       native_matrix = NULL) {
  registry <- matrices <- list()
  native_mapping <- logical()
  scheme <- integer(length(rows))
  width <- diff(source_edges)
  for (i in seq_along(rows)) {
    row <- rows[[i]]
    edges <- row$edges
    f <- row$info$fishery
    native <- length(edges) == length(model_edges) &&
      all(abs(edges - model_edges) <= tol)
    if (native) edges <- edges[minbin[f]:(maxbin[f] + 1L)]
    # Snap model-aligned boundaries without changing the recorded observed edges.
    matrix_edges <- edges
    if (prefix == "lf") {
      nearest <- vapply(edges, function(e) source_edges[which.min(abs(source_edges - e))],
                        numeric(1))
      aligned <- abs(edges - nearest) <= tol
      matrix_edges[aligned] <- nearest[aligned]
    }
    same <- which(vapply(registry, function(e)
      length(e) == length(edges) && all(abs(e - edges) <= tol), logical(1)))
    # Identical displayed edges can represent different weight tail operators:
    # native observations retain the old finite intermediate weight grid.
    if (prefix == "wf") same <- same[native_mapping[same] == native]
    if (length(same)) {
      scheme[i] <- same[1L]
      next
    }
    s <- length(registry) + 1L
    if (prefix == "lf") {
      bad <- !aligned
      if (any(bad)) {
        grid <- .opal_composition_grid_width(edges, source_edges, tol)
        split_edges <- edges[bad & edges > source_edges[1L] &
                               edges < tail(source_edges, 1L)]
        share <- if (length(split_edges)) max(vapply(split_edges, function(e) {
          p <- ((e - source_edges[1L]) %% width[1L]) / width[1L]
          min(p, 1 - p)
        }, numeric(1))) else 0
        affected <- which(vapply(rows, function(r)
          length(r$edges) == length(row$edges) &&
            all(abs(r$edges - row$edges) <= tol), logical(1)))
        fisheries <- unique(vapply(rows[affected], function(r) r$info$fishery, numeric(1)))
        input_rows <- vapply(rows[affected], function(r) r$input_row, integer(1))
        msg <- paste0("LF scheme ", s, ", fisheries ", paste(fisheries, collapse = ","),
                      ", rows ", paste(input_rows, collapse = ","), ": misaligned edges ",
                      paste(signif(edges[bad], 10), collapse = ","),
                      "; maximum split share ", signif(share, 5),
                      "; suggested largest grid width dividing offsets: ", signif(grid, 10),
                      ". Check bin labeling/units or use a finer model grid",
                      if (any(edges < source_edges[1L] - tol |
                              edges > tail(source_edges, 1L) + tol))
                        " and extend its range to contain all observed edges" else "",
                      ". Changing mean/sd len_mid selectivity scaling means par_sel is not transferable.")
        if (!allow_misaligned) stop(msg, call. = FALSE)
        warning(msg, call. = FALSE)
      }
      if (any(diff(edges) < min(width) - tol))
        warning("LF scheme ", s, " has observed bins narrower than the model grid.",
                call. = FALSE)
    } else {
      if (tail(edges, 1L) <= source_edges[1L] ||
          edges[1L] >= tail(source_edges, 1L)) {
        warning("WF scheme ", s, " is entirely outside the model weight range.",
                call. = FALSE)
      }
      narrower <- vapply(seq_len(length(edges) - 1L), function(k) {
        overlap <- head(source_edges, -1L) < edges[k + 1L] &
          tail(source_edges, -1L) > edges[k]
        any(diff(edges)[k] < width[overlap] - tol)
      }, logical(1))
      if (any(narrower))
        warning("WF scheme ", s, " has observed bins narrower than overlapping source bins.",
                call. = FALSE)
    }
    if (native && !is.null(native_matrix)) {
      m <- native_matrix
      lo <- minbin[f]
      hi <- maxbin[f]
      if (tails == "accumulate") {
        if (lo > 1L) m[lo, ] <- colSums(m[seq_len(lo), , drop = FALSE])
        if (hi < nrow(m)) m[hi, ] <- colSums(m[hi:nrow(m), , drop = FALSE])
      }
      m <- m[lo:hi, , drop = FALSE]
    } else {
      if (tails == "accumulate") {
        matrix_edges[1L] <- min(matrix_edges[1L], source_edges[1L])
        matrix_edges[length(matrix_edges)] <- max(tail(matrix_edges, 1L),
                                                  tail(source_edges, 1L))
      }
      m <- rebin_matrix(source_edges, matrix_edges)
    }
    registry[[s]] <- edges
    matrices[[s]] <- m
    native_mapping[s] <- native
    scheme[i] <- s
  }
  list(scheme_edges = registry, rebin_s = matrices, scheme = scheme,
       native_i = vapply(rows, function(r) length(r$edges) == length(model_edges) &&
         all(abs(r$edges - model_edges) <= tol), logical(1)),
       nbins_i = as.integer(vapply(rows, function(r) {
         f <- r$info$fishery
         as.integer(if (length(r$edges) == length(model_edges) &&
             all(abs(r$edges - model_edges) <= tol)) maxbin[f] - minbin[f] + 1L
         else length(r$counts))
       }, integer(1))))
}

.opal_prepare_compositions <- function(data, input, prefix, keep, switch, minbin,
                                      maxbin, adjust, cap, add, tails, tol,
                                      allow_misaligned = FALSE) {
  is_lf <- prefix == "lf"
  lower <- seq(if (is_lf) data$len_bin_start else data$wt_bin_start,
               by = if (is_lf) data$len_bin_width else data$wt_bin_width,
               length.out = if (is_lf) data$n_len else data$n_wt)
  width <- if (is_lf) data$len_bin_width else data$wt_bin_width
  model_edges <- c(lower, tail(lower, 1L) + width)
  len_lower <- seq(data$len_bin_start, by = data$len_bin_width, length.out = data$n_len)
  len_edges <- c(len_lower, tail(len_lower, 1L) + data$len_bin_width)
  source_edges <- if (is_lf) len_edges else data$lw_a * len_edges^data$lw_b
  if (any(!is.finite(source_edges)) || any(diff(source_edges) <= 0))
    stop("Model composition edges must be finite and increasing.", call. = FALSE)
  if (is.null(minbin)) minbin <- rep(1L, data$n_fishery)
  if (is.null(maxbin)) maxbin <- rep(as.integer(length(lower)), data$n_fishery)
  if (is.null(adjust)) adjust <- rep(1, data$n_fishery)
  if (length(minbin) != data$n_fishery || length(maxbin) != data$n_fishery ||
      anyNA(c(minbin, maxbin)) || any(minbin < 1 | minbin != floor(minbin)) ||
      any(maxbin > length(lower) | maxbin != floor(maxbin)) || any(maxbin < minbin))
    stop("minbin/maxbin must be valid per-fishery bin indices.", call. = FALSE)
  minbin <- as.integer(minbin)
  maxbin <- as.integer(maxbin)
  if (length(adjust) != data$n_fishery || any(!is.finite(adjust)) || any(adjust <= 0))
    stop("Variance adjustments must be finite and positive.", call. = FALSE)
  if (length(add) != 1L || !is.finite(add) || add < 0)
    stop("addtocomp must be finite and nonnegative.", call. = FALSE)
  if (!is.null(cap) && (length(cap) != 1L || !is.finite(cap) || cap <= 0))
    stop("Composition cap must be positive and finite.", call. = FALSE)
  rows <- input$rows
  fishery <- vapply(rows, function(r) r$info$fishery, numeric(1))
  if (any(!is.finite(fishery)) || any(fishery != floor(fishery)) ||
      any(fishery < 1 | fishery > data$n_fishery))
    stop("Composition fisheries must be valid model indices.", call. = FALSE)
  use <- vapply(rows, function(r) sum(r$counts) > 0, logical(1))
  if (!is.null(keep)) use <- use & fishery %in% keep
  rows <- rows[use]
  fishery <- as.integer(fishery[use])
  n <- vapply(rows, function(r) sum(r$counts), numeric(1))
  raw_prop <- Map(function(r, size) r$counts / size, rows, n)
  if (!is.null(cap)) n <- pmin(n, cap)
  n <- n / adjust[fishery]
  n_int <- as.integer(floor(n + 0.5))
  fisheries <- sort(unique(fishery))
  group <- factor(fishery, levels = fisheries)
  row_fi <- split(seq_along(rows), group)
  flat_order <- unlist(row_fi, use.names = FALSE)
  legacy_matrix <- if (is_lf) NULL else rebin_matrix(source_edges, model_edges)
  registry <- .opal_composition_registry(rows[flat_order], source_edges, model_edges,
    minbin, maxbin, tails, tol, prefix, allow_misaligned, legacy_matrix)
  processed <- lapply(seq_along(rows), function(i) {
    r <- rows[[i]]
    p <- raw_prop[[i]]
    native <- length(r$edges) == length(model_edges) &&
      all(abs(r$edges - model_edges) <= tol)
    if (native) p <- .opal_pool_composition(p, minbin[fishery[i]], maxbin[fishery[i]])
    p <- p + add
    p / sum(p) * n[i]
  })
  obs <- lapply(row_fi, function(indices) {
    z <- processed[indices]
    if (length(unique(lengths(z))) == 1L) {
      m <- do.call(rbind, z)
      dimnames(m) <- NULL
      m
    } else z
  })
  names(obs) <- NULL
  set <- function(name, value) data[[paste0(prefix, "_", name)]] <<- value
  set("switch", as.integer(switch))
  raw <- if (!length(raw_prop)) matrix(numeric(), 0L, length(lower)) else
    if (length(unique(lengths(raw_prop))) == 1L) do.call(rbind, raw_prop) else raw_prop
  if (is.matrix(raw)) {
    dimnames(raw) <- NULL
    if (input$native) colnames(raw) <- as.character(lower)
  }
  set("obs_in", raw)
  set("n", n)
  set("n_int", n_int)
  set("fishery", fishery)
  set("fishery_f", fisheries)
  set("n_f", as.integer(table(group)))
  year <- as.integer(vapply(rows, function(r) r$info$ts, numeric(1)))
  set("year", year)
  set("season", rep(1L, length(rows)))
  set("n_fi", split(n, group))
  set("n_int_fi", split(n_int, group))
  set("year_fi", split(year, group))
  set("row_fi", row_fi)
  set("minbin", minbin)
  set("maxbin", maxbin)
  set("var_adjust", adjust)
  set("addtocomp", add)
  set("tails", tails)
  set("edge_tol", tol)
  for (field in names(registry)) set(field, registry[[field]])
  set("obs_data", list(obs = obs))
  set("obs_flat", as.numeric(unlist(processed[flat_order], use.names = FALSE)))
  set("obs_ints", as.integer(unlist(lapply(flat_order, function(i)
    .opal_integerize_composition(processed[[i]], n_int[i])$counts), use.names = FALSE)))
  set("obs_prop", as.numeric(unlist(lapply(processed[flat_order], function(x) {
    p <- x / sum(x)
    p <- p + add
    p / sum(p)
  }), use.names = FALSE)))
  set("nbins", if (length(registry$nbins_i)) registry$nbins_i[1L] else 0L)
  zero <- n_int == 0L
  set("dm_zero_n_f", tabulate(fishery[zero], data$n_fishery))
  set("dm_zero_weight_f", vapply(seq_len(data$n_fishery), function(f)
    sum(n[zero & fishery == f]), numeric(1)))
  data[[paste0("n_", prefix)]] <- as.integer(length(rows))
  if (is_lf) {
    data$len_lower <- lower
    data$len_upper <- lower + width
    data$len_mid <- lower + width / 2
    data$removal_switch_f <- rep(0L, data$n_fishery)
    data$lf_obs <- data$lf_obs_vec <- data$lf_nbins_f <- NULL
  } else {
    data$wt_lower <- lower
    data$wt_upper <- lower + width
    data$wt_mid <- lower + width / 2
    data$wt_bin_edges <- model_edges
    data$wf_rebin_matrix <- legacy_matrix
  }
  # For a direct call. opal_setup()'s adapter sets the option and reports from
  # its final data list itself.
  if (is.null(getOption("opal.dm_report_fisheries"))) {
    .opal_dm_rounding_message(data, prefix, capped = !is.null(cap))
  }
  if (tails == "truncate" && as.integer(switch) > 0L) {
    pooled <- logical(length(rows))
    pooled[flat_order] <- registry$native_i
    .opal_truncate_warning(data, prefix, lapply(rows, `[[`, "counts"), pooled,
                           getOption("opal.setup_fleets"))
  }
  data
}

# The warning `setup_truncate_tails`, one per component (#380): with
# "truncate" the end bins hold the fish outside the size range in the data
# (.opal_pool_composition()), not in the prediction. `counts` are the used
# samples in input order, `pooled` says which are on the model's own grid (only
# those are pooled). `fleets` are opal_setup()'s names, NA for a fleet that is
# not fitted; NULL for a direct call, which names fisheries by number.
.opal_truncate_warning <- function(data, prefix, counts, pooled, fleets = NULL) {
  text <- .opal_informing(if (length(counts)) {
    fishery <- data[[paste0(prefix, "_fishery")]]
    name <- fleets %||% paste("fishery", seq_len(data$n_fishery))
    .opal_truncate_text(prefix, .opal_truncate_fish(data, prefix, counts, pooled), fishery, name,
                        !is.na(name[fishery]) & .opal_fishery_fitted(data, prefix, fishery),
                        direct = is.null(fleets))
  })
  if (!is.null(text)) .opal_warn("setup_truncate_tails", text)
  invisible(NULL)
}

# The fish of each sample (a column) below the size range, above it, and all.
.opal_truncate_fish <- function(data, prefix, counts, pooled) {
  fishery <- data[[paste0(prefix, "_fishery")]]
  vapply(seq_along(counts), function(i) {
    x <- counts[[i]]
    bin <- seq_along(x)
    lo <- data[[paste0(prefix, "_minbin")]][fishery[i]]
    hi <- data[[paste0(prefix, "_maxbin")]][fishery[i]]
    c(if (pooled[i]) c(sum(x[bin < lo]), sum(x[bin > hi])) else c(0, 0), sum(x))
  }, numeric(3))
}

# The text of the warning, or NULL without fish outside the range. `fish` is as
# .opal_truncate_fish() returns it, `fishery` the number and `fitted` whether the
# likelihood uses it, by sample; `name` is by fishery. `direct`: a call of
# prep_lf_data() or prep_wf_data() by the user, who has their arguments.
.opal_truncate_text <- function(prefix, fish, fishery, name, fitted, direct) {
  outside <- fitted & fish[1L, ] + fish[2L, ] > 0
  if (!any(outside)) return(NULL)
  named <- sort(unique(fishery[outside]))
  share <- vapply(named, function(f) {
    of <- fishery == f
    100 * sum(fish[1:2, of]) / sum(fish[3L, of])
  }, numeric(1))
  share <- ifelse(round(share, 1) == 0, "<0.1", format(round(share, 1), trim = TRUE, drop0trailing = TRUE))
  ends <- if (direct) paste0(prefix, c("_minbin", "_maxbin")) else c("min_size", "max_size")
  ends <- ends[c(any(fish[1L, outside] > 0), any(fish[2L, outside] > 0))]
  type <- if (prefix == "lf") "length" else "weight"
  argument <- if (direct) paste0(prefix, "_tails") else "tails"
  accumulate <- if (direct) sprintf("%s = \"accumulate\"", argument) else paste0(
    sprintf("\n    cfg <- weights(cfg, \"%s_composition\", tails = \"accumulate\")", type),
    if (length(unique(fishery[fitted])) > 1L) "  # for all fleets")
  paste0(
    if (prefix == "lf") "Length" else "Weight", " compositions with ", argument,
    " = \"truncate\": the data hold fish outside the size range set by ",
    paste(ends, collapse = " and "),
    ". They are added to the nearest end bin in the data but left out of the prediction, ",
    "which can bias the fit, biomass included.\nShare of fish outside the range: ",
    paste0(name[named], " (", share, "%)", collapse = ", "), ". Ways out:",
    "\n* add these fish to the end bins of the prediction too (the default):",
    if (direct) " ", accumulate,
    "\n* or leave these fish out of the data: set their counts to 0",
    if (!direct) " in cfg$data$compositions",
    ", so that the sample size is that of the fish inside the range",
    if (!direct) ", then run\n    cfg$data <- opal_data(cfg$data)  # drops samples with no fish left")
}

# The same for an unchanged import: its stored fields hold the proportions by
# bin before pooling (`obs_in`). `var_adjust` has one value per fishery, so the
# shares do not need it. Without `row_fi` the flat order is by fishery, as in
# .opal_legacy_comp_rows().
.opal_truncate_warning_stored <- function(data, prefix, fleets) {
  field <- function(name) data[[paste0(prefix, "_", name)]]
  stored <- .opal_informing({
    if (identical(field("tails"), "truncate") && isTRUE(field("switch") > 0) &&
        !is.null(field("native_i"))) {
      p <- field("obs_in")
      if (is.matrix(p)) p <- lapply(seq_len(nrow(p)), function(i) p[i, ])
      pooled <- logical(length(p))
      pooled[unlist(field("row_fi") %||% split(seq_along(p), field("fishery")))] <- field("native_i")
      list(counts = Map(`*`, p, field("n")), pooled = pooled)
    }
  })
  if (is.null(stored)) return(invisible(NULL))
  .opal_truncate_warning(data, prefix, stored$counts, stored$pooled, fleets)
}

# A fleet is named for the fish its samples lose when at least this fraction of
# its fitted samples (those not left out) lose more than 5% of their fish. The
# help of prep_lf_data(), prep_wf_data() and weights(), and CONFIG-SPEC, say
# "a quarter".
.opal_dm_rounding_samples <- 0.25

# What rounding to whole counts does to the Dirichlet-multinomial's samples of
# one component (prefix "lf" or "wf"), from the prepared fields, read as
# get_length_like() and get_weight_like() read them, with opal_model()'s
# fallbacks for lists that lack a field. One row per fitted fleet that is
# affected: at least .opal_dm_rounding_samples of its samples that are not left
# out lose more than 5% of their fish to rounding (the fish in bins that hold
# fish before it and none after it), or a sample's size rounds to 0. NULL when
# the component is not Dirichlet-multinomial or has no samples (as
# .opal_composition_samples()), no fleet is affected, or the fields are missing
# or do not fit together: the check never stops a preparation or a setup.
.opal_dm_rounding <- function(data, prefix) {
  tryCatch(.opal_dm_rounding_read(data, prefix), error = function(e) NULL)
}

.opal_dm_rounding_read <- function(data, prefix) {
  field <- function(name) data[[paste0(prefix, "_", name)]]
  if (!identical(as.integer(field("switch")), 3L) ||
      !isTRUE(data[[paste0("n_", prefix)]] > 0)) {
    return(NULL)
  }
  # Samples in the flat order: fleet by fleet.
  n_f <- field("n_f")
  fishery <- rep(as.integer(field("fishery_f")), n_f)
  n_fi <- field("n_fi") %||% split(field("n"), field("fishery"))
  n <- as.numeric(unlist(n_fi, use.names = FALSE))
  n_int <- unlist(field("n_int_fi"), use.names = FALSE) %||% floor(n + 0.5)
  schemes <- !is.null(field("rebin_s")) && !is.null(field("scheme")) &&
    !is.null(field("nbins_i"))
  nbins <- if (schemes) field("nbins_i") else
    (field("maxbin") - field("minbin") + 1L)[fishery]
  x <- field("obs_flat")
  ints <- field("obs_ints")
  if (!length(x) || length(ints) != length(x) || sum(nbins) != length(x) ||
      length(nbins) != length(fishery) || length(n) != length(fishery) ||
      length(n_int) != length(fishery) || anyNA(n) || anyNA(n_int)) {
    return(NULL)
  }
  sample <- rep(seq_along(nbins), nbins)
  # The observations on the likelihood's bins (tails pooled), with `addtocomp`
  # taken out again. This assumes the value the list states was the one added;
  # a list without it is read with the default, 1e-8. A field that states more
  # than was added must not make empty bins count against the lost ones.
  add <- field("addtocomp") %||% 1e-08
  p <- pmax(x / rowsum(x, sample)[sample, 1L] * (1 + nbins[sample] * add) - add, 0)
  lost <- unname(rowsum(p * (ints == 0L), sample)[, 1L] / rowsum(p, sample)[, 1L])
  lost[n_int == 0] <- NA_real_
  keep <- which(.opal_fishery_fitted(data, prefix, fishery))
  if (!length(keep)) return(NULL)
  rows <- split(keep, fishery[keep])
  out <- data.frame(
    fishery = as.integer(names(rows)),
    samples = lengths(rows),
    median_n = vapply(rows, function(i) stats::median(n[i]), numeric(1)),
    # Of the samples not left out: how many lose more than 5%, and the median
    # loss of those. Exactly 5% does not count, on rounding error neither, so
    # the tolerance is 1e-8.
    share_above = vapply(rows, function(i) {
      mean(lost[i][!is.na(lost[i])] > 0.05 + 1e-8)
    }, numeric(1)),
    median_lost = vapply(rows, function(i) {
      stats::median(lost[i][which(lost[i] > 0.05 + 1e-8)])
    }, numeric(1)),
    left_out = vapply(rows, function(i) sum(n_int[i] == 0), integer(1)),
    row.names = NULL)
  # A fleet whose samples are all left out has no share (NaN).
  out$above <- !is.na(out$share_above) & out$share_above >= .opal_dm_rounding_samples
  out <- out[out$above | out$left_out > 0L, , drop = FALSE]
  if (nrow(out)) out else NULL
}

# The message `setup_dm_integerization`, one per component; it says only what
# applies to the fleets it names (#369). `fleets` holds what the ways out need
# of a configuration, one row per fleet (.opal_adapter_dm_message()); NULL for a
# direct call, which names fleets by number and the ways out by the preparation
# function's arguments, and has `capped`: whether a cap was given.
#
# The printed calls run as printed, in order, and only those that change
# something are printed. weights() writes the sample sizes and adds the theta
# rows that are missing (fixed under the legacy preset), so parameter_values()
# comes after it; a fixed theta shared with other fleets is estimated for all
# of them, as one share label needs. weights() cannot restore sizes that were
# scaled or capped before an import (the tables hold the result), so for an
# import the message says to correct the counts.
.opal_dm_rounding_message <- function(data, prefix, fleets = NULL, capped = FALSE) {
  text <- .opal_informing(.opal_dm_rounding_text(data, prefix, fleets, capped))
  if (!is.null(text)) .opal_inform("setup_dm_integerization", text)
  invisible(NULL)
}

.opal_dm_rounding_text <- function(data, prefix, fleets, capped) {
  d <- .opal_dm_rounding(data, prefix)
  if (is.null(d)) return(NULL)
  direct <- is.null(fleets)
  type <- if (prefix == "lf") "length" else "weight"
  named <- d$fishery
  name <- if (direct) paste("fishery", named) else fleets$name[named]
  number <- function(x) {
    vapply(x, function(v) format(signif(v, 3), scientific = FALSE), character(1))
  }
  # What the numbers are is said once, before the list.
  detail <- paste0(
    number(d$median_n),
    ifelse(d$above, paste0("; ", number(100 * d$share_above), "%, ",
                           number(100 * d$median_lost), "%"), ""),
    ifelse(d$left_out > 0L, sprintf("; %d of %d samples left out", d$left_out, d$samples), ""))
  legend <- paste0(
    "median sample size",
    if (any(d$above)) "; samples that lose more than 5% of their fish, their median loss")
  adjust <- data[[paste0(prefix, "_var_adjust")]][named]
  capped <- if (direct) capped else fleets$capped[named]
  scaled <- any(adjust > 1, na.rm = TRUE) || any(capped)
  adjusted <- any(adjust != 1, na.rm = TRUE)
  count <- "use the number of fish measured as the sample size"
  if (direct) {
    measured <- sprintf(
      "%s, with %s_var_adjust 1 for these fisheries%s, and estimate log_%s_tau only for fitted fisheries with samples (NA in the map for the others)",
      count, prefix, if (any(capped)) paste0(" and no ", prefix, "_cap") else "", prefix)
    # Without the Dirichlet-multinomial an estimated tau has no information.
    multinomial <- sprintf("%s_switch = \"multinomial\", with log_%s_tau fixed in the map (NA)",
                           prefix, prefix)
  } else {
    quoted <- function(x) {
      x <- encodeString(x, quote = "\"")
      if (length(x) > 1L) paste0("c(", paste(x, collapse = ", "), ")") else x
    }
    comp <- paste0(type, "_composition")
    # One cap per component on this engine. It is removed where it holds a size
    # of a fleet named below the fish measured (now, or once var_adjust is 1).
    # An import's fish measured may be more than its tables hold: any cap goes.
    binds <- FALSE
    cap <- fleets$table_cap[1]
    if (!is.na(cap)) {
      field <- function(f) data[[paste0(prefix, "_", f)]]
      of <- rep(as.integer(field("fishery_f")), field("n_f"))
      n <- unlist(field("n_fi") %||% split(field("n"), field("fishery")), use.names = FALSE)
      # The cap applies before var_adjust.
      size <- n * field("var_adjust")[of]
      binds <- fleets$import[1] ||
        any(size[of %in% named] >= cap - 1e-8, na.rm = TRUE)
    }
    sizes <- adjusted || !all(fleets$theta_row[named])
    theta <- named[!fleets$estimated[named]]
    if (length(theta)) {
      labels <- fleets$share[theta]
      theta <- sort(union(theta, which(fleets$share %in% labels[!is.na(labels)])))
    }
    calls <- c(
      if (binds) sprintf(
        "cfg <- weights(cfg, \"%s\", n_cap = NA)  # removes the cap for all fleets, also those not named",
        comp),
      if (sizes) sprintf(
        "cfg <- weights(cfg, \"%s\", target = %s, distribution = \"dirichlet_multinomial\", var_adjust = 1)",
        comp, quoted(name)),
      if (length(theta)) paste0(
        sprintf("cfg <- parameter_values(cfg, \"%s_comp_theta\", target = %s, estimate = TRUE)",
                type, quoted(fleets$name[theta])),
        if (!all(theta %in% named)) "  # with the fleets that share theta"))
    measured <- paste0(
      count,
      if (fleets$import[1]) " (first, if sizes were scaled or capped before the import, make each sample's counts in cfg$data$compositions sum to it)",
      if (length(theta)) ", and estimate theta",
      if (length(calls) == 2L) " (run both" else if (length(calls) > 2L) " (run all, in order",
      if (length(calls) > 1L) paste0(if ((binds || adjusted) && length(theta)) ": one alone does not help", ")"),
      paste0("\n    ", calls, collapse = "")[length(calls) > 0L])
    multinomial <- sprintf("cfg <- weights(cfg, \"%s\", distribution = \"multinomial\")", comp)
  }
  # "Can": opal cannot see whether the counts were scaled down before it got them.
  ways <- c(
    measured,
    if (any(d$above)) paste0(
      "combine ", type, " bins of the composition data",
      # prep_wf_data() takes the last bin of wide data to be `wt_bin_width` wide.
      if (direct && prefix == "wf") ", with wf_upper_edge the upper edge of the last bin",
      " (can help", if (scaled) ", but no cure where var_adjust or a cap has scaled the sizes down", ")"),
    paste0(
      "or use the multinomial",
      if (adjusted) paste0(", which ", if (direct) paste0(prefix, "_"), "var_adjust is meant for"),
      if (direct) ": " else ":\n    ", multinomial))
  paste0(
    toupper(prefix), " Dirichlet-multinomial rounding: counts are rounded to whole numbers. ",
    if (any(d$above)) "Where bins that hold fish round to 0, the fitted distribution can be too narrow. ",
    if (any(d$left_out > 0L)) "Samples whose size rounds to 0 are left out of the fit. ",
    "Affected (", legend, "): ", paste0(name, " (", detail, ")", collapse = ", "),
    ". Ways out:", paste0("\n* ", ways, collapse = ""))
}
