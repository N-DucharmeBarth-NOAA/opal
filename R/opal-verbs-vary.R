# vary() and its patterns (#244) -----------------------------------------------------------
#
# dev/CONFIG-SPEC.md sections 5.5, 5.6 and 6.2: blocks, seasons, deviations,
# mirrors and partition-specific versions are patterns of `version_map`
# (DESIGN.md section 5.5). The `by` constructors return an "opal_by" object
# and write nothing; vary() writes the rows.

.opal_by <- function(type, ...) structure(list(type = type, ...), class = "opal_by")

#' Patterns for vary()
#'
#' Constructors of the `by` argument of [vary()]. Each returns an `opal_by`
#' object and writes nothing; [vary()] writes the rows.
#'
#' * `by_blocks(breaks)`: time blocks starting at model years `breaks` (the
#'   first year of each block after the first); one version per block.
#' * `by_seasons()`: one version per step within the model year (e.g. four
#'   quarterly versions when `dt = 0.25`).
#' * `by_devs(type, years, effect)`: deviations on the target's versions, one
#'   per step (in `years` only, when given).
#' * `by_mirror(of)`: the target uses the versions of another target.
#' * `by_partitions(groups)`: one version per partition group.
#'
#' @param breaks Model years at which a new block starts, increasing, after
#'   the first model year and up to the last.
#' @param type `"iid"`, `"random_walk"`, `"ar1"`, or `"none"` to remove
#'   deviations.
#' @param years Model years with deviations; `NULL` for every year.
#' @param effect `"fixed"` (penalised) or `"random"` (integrated out).
#' @param of The target (fleet, index or pool) whose versions to use.
#' @param groups Partition groups (see [partition()]).
#' @return An `opal_by` object.
#' @family configuration verbs
#' @seealso [vary()]
#' @examples
#' by_blocks(c(1990, 2005))
#' by_seasons()
#' by_mirror("longline")
#' @name vary-patterns
NULL

#' @rdname vary-patterns
#' @export
by_blocks <- function(breaks) {
  if (!.opal_verb_whole(breaks) || !length(breaks) || is.unsorted(breaks, strictly = TRUE)) {
    .opal_verb_value("by_blocks", "breaks", "increasing whole model years")
  }
  .opal_by("blocks", breaks = as.integer(breaks))
}

#' @rdname vary-patterns
#' @export
by_seasons <- function() .opal_by("seasons")

#' @rdname vary-patterns
#' @export
by_devs <- function(type = "iid", years = NULL, effect = "fixed") {
  type <- .opal_verb_option("by_devs", type, "deviation type", .opal_structure_options$deviation)
  effect <- .opal_verb_option("by_devs", effect, "effect", .opal_structure_options$effect)
  if (!is.null(years) && (!.opal_verb_whole(years) || !length(years))) {
    .opal_verb_value("by_devs", "years", "whole model years, or NULL for every year")
  }
  .opal_by("devs", deviation = type, years = if (is.null(years)) NULL else as.integer(years),
           effect = effect)
}

#' @rdname vary-patterns
#' @export
by_mirror <- function(of) {
  .opal_by("mirror", of = .opal_verb_string("by_mirror", of, "of"))
}

#' @rdname vary-patterns
#' @export
by_partitions <- function(groups) {
  if (!is.character(groups) || !length(groups) || anyNA(groups) || anyDuplicated(groups) ||
      .opal_default_group %in% groups) {
    .opal_verb_value("by_partitions", "groups", sprintf(
      "distinct partition group names other than \"%s\"", .opal_default_group))
  }
  .opal_by("partitions", groups = groups)
}

#' @rdname vary-patterns
#' @param x An `opal_by` object.
#' @param ... Unused.
#' @export
print.opal_by <- function(x, ...) {
  detail <- switch(x$type,
                   blocks = sprintf("blocks from %s", paste(x$breaks, collapse = ", ")),
                   seasons = "one version per step in the year",
                   devs = sprintf("%s deviations (%s effect)%s", x$deviation, x$effect,
                                  if (is.null(x$years)) "" else
                                    sprintf(" in %s", .opal_enumerate(x$years))),
                   mirror = sprintf("mirror of '%s'", x$of),
                   partitions = sprintf("one version per group: %s",
                                        .opal_enumerate(x$groups, quote = TRUE)))
  cat(sprintf("<opal_by> %s\n", detail))
  invisible(x)
}

#' Vary a quantity: blocks, seasons, deviations, mirrors, partitions
#'
#' `vary()` writes the versions of a quantity that a target uses and the map
#' saying which version applies at each step and partition (CONFIG-SPEC
#' sections 5.5 and 5.6): time blocks, seasonal versions, deviations, a
#' mirror of another target, or partition-specific versions. Each pattern is
#' rows of `cfg$versions`, `cfg$version_map` and `cfg$parameters`, which can
#' also be edited directly.
#'
#' **Rows written** (origin `"user"`). The target's *base version* is the
#' version of its `version_map` row for group `"all"` with `step = NA`, else
#' of its first row. New versions copy the base version's `versions` row and
#' its `parameters` rows (deviation rows included), renamed. A version that
#' no `version_map` row uses any more is removed, with its `parameters` rows.
#' `by_blocks()`, `by_seasons()` and `by_partitions()` need a target that uses one
#' version of its own (not several, not shared by a mirror); they name new
#' versions after the target (`<name>`; the base version's name for a
#' population quantity), and combining patterns is a direct edit of
#' `version_map`.
#' * `by_blocks(breaks)`: versions `"<name>_<first year of the block>"`, one
#'   per block; the target's group-`"all"` rows of `version_map` are replaced
#'   by one row per step.
#' * `by_seasons()`: versions `"<name>_s<k>"`, `k` the step within the year;
#'   one `version_map` row per step.
#' * `by_partitions(groups)`: versions `"<name>_<group>"`; the target's rows
#'   for those groups are replaced by one row per group (`step = NA`). The
#'   group-`"all"` rows stay as the default for other partitions.
#' * `by_mirror(of)`: the target's rows are replaced by copies of `of`'s rows
#'   (every group and step), so both use the same versions; the target's own
#'   versions are removed when nothing else uses them. For selectivity, when
#'   the mirrored version is active the target's other component is switched
#'   off, as [form()] does (stage 1a runs one component per fleet).
#' * `by_devs(type, years, effect)`: `deviation` and `effect` of every version
#'   the target uses, and per version `<quantity>_deviation` rows (one per
#'   step in `years`, `index` = step, `init` 0, estimated, `random` =
#'   `effect == "random"`) and one `<quantity>_deviation_sd` row (0.2;
#'   estimated for random effects, fixed for penalised (`"fixed"`) ones),
#'   replacing existing deviation rows.
#'
#' On this version of the engine a quantity has one version per target and
#' no deviations (except mirrors, which run); other patterns are kept and
#' `opal_setup()` (#243) reports the stage that adds them (stage 5 selectivity,
#' stage 8 catchability, growth and M).
#'
#' @param cfg An [opal_config()] object.
#' @param quantity A versioned quantity (CONFIG-SPEC section 7.2), e.g.
#'   `"selectivity_length"`, `"catchability"`, `"natural_mortality"`.
#' @param target The fleet (selectivity), index series (catchability) or
#'   pool (stock-recruit); `NULL` for population quantities. With
#'   `by_mirror()` several targets may be given: each mirrors `of`, as
#'   repeated calls do.
#' @param by A pattern: [by_blocks()], [by_seasons()], [by_devs()], [by_mirror()] or
#'   [by_partitions()].
#' @return The configuration.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   fleets = data.frame(fleet = c("longline", "purse_seine"),
#'                       type = "fishery", units = "t"),
#'   catch = data.frame(fleet = rep(c("longline", "purse_seine"), each = 3),
#'                      year = rep(2001:2003, 2),
#'                      value = c(120, 135, 110, 50, 60, 55), units = "t"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2003, month = 5, value = c(1.2, 1, 0.9),
#'                        sd_log = 0.2))
#' cfg <- opal_config(dat, dt = 0.25, catch_method = "harvest_rate")
#' # Quarterly catchability of the longline index.
#' cfg <- vary(cfg, "catchability", "longline_cpue", by = by_seasons())
#' cfg$versions[cfg$versions$quantity == "catchability", ]
#' # The purse seine uses the longline's selectivity.
#' cfg <- vary(cfg, "selectivity_length", "purse_seine", by = by_mirror("longline"))
#' cfg$version_map[cfg$version_map$quantity == "selectivity_length", ]
#' # Several fleets mirror one.
#' dat3 <- opal_data(
#'   catch = data.frame(fleet = rep(c("a", "b", "c"), each = 3), year = rep(2001:2003, 3),
#'                      value = c(120, 135, 110, 50, 60, 55, 30, 20, 25), units = "t"))
#' cfg3 <- opal_config(dat3, dt = 1, catch_method = "harvest_rate")
#' cfg3 <- vary(cfg3, "selectivity_length", c("b", "c"), by = by_mirror("a"))
#' cfg3$version_map[cfg3$version_map$quantity == "selectivity_length", ]
#' @export
vary <- function(cfg, quantity, target = NULL, by) {
  verb <- "vary"
  .opal_verb_cfg(cfg, verb)
  quantity <- .opal_verb_quantity(verb, quantity)
  if (missing(by) || !inherits(by, "opal_by")) {
    .opal_abort("verb_by", "vary(): `by` must be by_blocks(), by_seasons(), by_devs(), by_mirror() or by_partitions().")
  }
  kind <- .opal_quantities[[quantity]]$target
  # Several targets: a mirror of one target, applied to each in turn (the
  # same configuration as repeated calls). Other patterns copy one target's
  # versions and are written per target.
  if (length(target) > 1L) {
    if (is.na(kind)) {
      .opal_verb_value(verb, "target", sprintf("NULL for %s, a population quantity", quantity))
    }
    if (by$type != "mirror") {
      .opal_verb_value(verb, "target", sprintf(
        "one %s name for by_%s(); several targets take by_mirror() only (call vary() for each)",
        c(fleet = "fleet", index = "index series", pool = "spawning pool")[[kind]],
        by$type))
    }
    if (!is.na(kind) && is.character(target) && anyDuplicated(target)) {
      .opal_verb_value(verb, "target", "distinct targets")
    }
    for (one in target) cfg <- vary(cfg, quantity, one, by)
    return(cfg)
  }
  if (is.na(kind)) {
    if (!is.null(target)) .opal_verb_value(verb, "target", sprintf("NULL for %s, a population quantity", quantity))
    target <- NA_character_
    if (by$type == "mirror") .opal_verb_value(verb, "by", "a pattern other than by_mirror() for a population quantity")
  } else {
    label <- c(fleet = "fleet", index = "index series", pool = "spawning pool")[[kind]]
    known <- switch(kind, fleet = .opal_config_fleets(cfg), index = .opal_config_indices(cfg),
                    pool = .opal_config_pools(cfg))
    if (is.null(target)) .opal_verb_value(verb, "target", sprintf("one %s name", label))
    target <- .opal_verb_string(verb, target, "target")
    .opal_verb_targets(verb, target, label, known)
  }
  vm <- cfg$version_map
  mine <- vm$quantity == quantity &
    (if (is.na(target)) is.na(vm$target) else (!is.na(vm$target) & vm$target == target))
  if (!any(mine)) {
    .opal_abort("verb_no_rows", sprintf(
      "vary(): no %s version applies to %s; add one with form()%s.", quantity,
      if (is.na(target)) "the population" else sprintf("'%s'", target),
      if (is.na(kind)) " or with opal_config(biology = biology(...))" else ""))
  }
  rows <- vm[mine, , drop = FALSE]
  base_row <- which(rows$group == .opal_default_group & is.na(rows$step))
  base <- rows$version[if (length(base_row)) base_row[1] else 1L]
  # Blocks, seasons and partitions copy one version: the target must use
  # one version of its own. New versions are named after the target.
  if (by$type %in% c("blocks", "seasons", "partitions")) {
    used <- unique(rows$version)
    users <- unique(vm$target[vm$quantity == quantity & vm$version %in% used])
    others <- if (is.na(target)) character() else setdiff(users[!is.na(users)], target)
    if (length(used) > 1L || length(others)) {
      .opal_verb_value(verb, "target", sprintf(
        "a target that uses one version of its own for by_%s(); %s uses %s %s%s (edit `version_map` directly to combine patterns)",
        by$type, if (is.na(target)) "the population" else sprintf("'%s'", target),
        if (length(used) == 1L) "version" else "versions", .opal_enumerate(used, quote = TRUE),
        if (length(others)) sprintf(", shared with %s", .opal_enumerate(others, quote = TRUE)) else ""))
    }
  }
  stem <- if (is.na(target)) base else target
  calendar <- cfg$calendar
  n_step <- nrow(calendar)
  map_rows <- function(step, group, version) {
    n <- length(version)
    .opal_data_frame(list(quantity = rep(quantity, n), target = rep(target, n),
                          step = rep_len(as.integer(step), n), month = rep(NA_integer_, n),
                          group = rep_len(group, n),
                          version = version, origin = rep("user", n)), n)
  }

  if (by$type == "devs") {
    steps <- if (is.null(by$years)) NULL else which(calendar$year %in% by$years)
    if (!is.null(by$years) && !length(steps)) {
      .opal_verb_value("by_devs", "years", sprintf("model years in %d-%d", calendar$year[1],
                                                calendar$year[n_step]))
    }
    return(.opal_write_deviations(cfg, quantity, unique(rows$version), by$deviation, by$effect,
                                  NULL, steps))
  }

  if (by$type == "mirror") {
    of <- by$of
    if (identical(of, target)) {
      .opal_abort("verb_mirror_self", sprintf("by_mirror(): '%s' cannot mirror '%s' (circular).",
                                              target, of))
    }
    .opal_verb_targets(verb, of, label, known)
    theirs <- vm[vm$quantity == quantity & !is.na(vm$target) & vm$target == of, , drop = FALSE]
    if (!nrow(theirs)) {
      .opal_abort("verb_no_rows", sprintf("vary(): no %s version applies to '%s'.", quantity, of))
    }
    # Already sharing versions: mirroring again is a no-op, but pointing a
    # target back at its own version through another (or sharing only some
    # versions) is a loop.
    shared <- intersect(theirs$version, rows$version)
    if (length(shared) && (!setequal(theirs$version, rows$version) || any(shared == target))) {
      .opal_abort("verb_mirror_self", sprintf("by_mirror(): '%s' cannot mirror '%s' (circular).",
                                              target, of))
    }
    new <- theirs
    new$target <- rep(target, nrow(new))
    new$origin <- rep("user", nrow(new))
    row.names(new) <- NULL
    cfg$version_map <- .opal_replace_rows(vm, mine, new)
    cfg <- .opal_drop_unused_versions(cfg, quantity, unique(rows$version))
    # One active selectivity component per fleet in stage 1a.
    return(.opal_stage1a_one_component(cfg, quantity, target, verb))
  }

  if (by$type == "partitions") {
    .opal_verb_targets("by_partitions", by$groups, "partition group", .opal_config_groups(cfg))
    names <- paste0(stem, "_", by$groups)
    cfg <- .opal_copy_version(cfg, quantity, base, names)
    vm <- cfg$version_map
    mine <- vm$quantity == quantity & vm$group %in% by$groups &
      (if (is.na(target)) is.na(vm$target) else (!is.na(vm$target) & vm$target == target))
    after <- .opal_last_row(vm$quantity == quantity &
                              (if (is.na(target)) is.na(vm$target) else
                                (!is.na(vm$target) & vm$target == target)))
    cfg$version_map <- .opal_replace_rows(vm, mine, map_rows(NA_integer_, by$groups, names),
                                          after)
    return(.opal_drop_unused_versions(cfg, quantity, unique(rows$version)))
  }

  # Blocks and seasons: one version_map row per step, group "all".
  if (by$type == "blocks") {
    years <- calendar$year
    if (any(by$breaks <= years[1] | by$breaks > years[n_step])) {
      .opal_verb_value("by_blocks", "breaks", sprintf(
        "model years after the first (%d) and up to the last (%d)", years[1], years[n_step]))
    }
    starts <- c(years[1], by$breaks)
    names <- paste0(stem, "_", starts)
    which_version <- names[findInterval(years, starts)]
  } else {
    per_year <- max(calendar$step_in_year)
    names <- paste0(stem, "_s", seq_len(per_year))
    which_version <- names[calendar$step_in_year]
  }
  cfg <- .opal_copy_version(cfg, quantity, base, names)
  vm <- cfg$version_map
  mine <- vm$quantity == quantity & vm$group == .opal_default_group &
    (if (is.na(target)) is.na(vm$target) else (!is.na(vm$target) & vm$target == target))
  cfg$version_map <- .opal_replace_rows(vm, mine, map_rows(seq_len(n_step),
                                                           .opal_default_group, which_version))
  .opal_drop_unused_versions(cfg, quantity, unique(rows$version))
}

# Copies version `from` of `quantity` (its versions row and parameters rows)
# to the versions `names`, after the source's rows.
.opal_copy_version <- function(cfg, quantity, from, names) {
  v <- cfg$versions
  if (any(v$quantity == quantity & v$version %in% names)) {
    clash <- names[names %in% v$version[v$quantity == quantity]]
    .opal_verb_value("vary", "by", sprintf(
      "a pattern whose versions do not exist yet ('%s' is a %s version)", clash[1], quantity))
  }
  src <- which(v$quantity == quantity & v$version == from)
  if (!length(src)) {
    .opal_abort("setup_reference", sprintf(
      "`version_map` refers to %s version '%s', which does not exist.", quantity, from))
  }
  rows <- v[rep(src[1], length(names)), , drop = FALSE]
  rows$version <- names
  rows$origin <- rep("user", length(names))
  row.names(rows) <- NULL
  cfg$versions <- .opal_replace_rows(v, rep(FALSE, nrow(v)), rows, src[1])
  p <- cfg$parameters
  i <- which(p$quantity == quantity & p$version %in% from)
  if (length(i)) {
    copies <- do.call(rbind, lapply(names, function(name) {
      r <- p[i, , drop = FALSE]
      r$version <- rep(name, nrow(r))
      r$origin <- rep("user", nrow(r))
      r
    }))
    row.names(copies) <- NULL
    cfg$parameters <- .opal_replace_rows(p, rep(FALSE, nrow(p)), copies, i[length(i)])
  }
  cfg
}

# Removes versions of `quantity` among `candidates` that no version_map row
# uses, with their parameters rows.
.opal_drop_unused_versions <- function(cfg, quantity, candidates) {
  vm <- cfg$version_map
  used <- unique(vm$version[vm$quantity == quantity])
  unused <- setdiff(candidates, used)
  if (!length(unused)) return(cfg)
  v <- cfg$versions
  cfg$versions <- .opal_replace_rows(v, v$quantity == quantity & v$version %in% unused,
                                     v[0, , drop = FALSE])
  p <- cfg$parameters
  cfg$parameters <- .opal_replace_rows(p, p$quantity == quantity & p$version %in% unused,
                                       p[0, , drop = FALSE])
  cfg
}
