# What the new engine does not run -----------------------------------------------------
#
# opal_setup() refuses a configuration that needs a later stage (R/opal-setup-stage.R). This
# file is for what goes past it: nothing that the engine would leave out, or read as if every
# partition had it, may give a number. The builder of the inputs lists what the tables of a
# configuration ask for and the engine's tables do not carry (`inputs$not_run`), and
# .opal_engine() stops on that list and on tables that it would read wrongly.

# What `cfg` asks for that the engine's tables do not carry, as texts.
.opal_engine_not_run <- function(cfg) {
  other_group <- function(table) table$group != .opal_default_group
  # The groups that have every partition, "all" and any other.
  whole <- Filter(function(members) all(cfg$partitions$partition %in% members),
                  .opal_group_members(cfg))
  whole <- names(whole)
  tm <- cfg$timing
  sp <- cfg$spawning
  r <- cfg$recruitment
  lik <- cfg$likelihood
  vm <- cfg$version_map
  versions <- cfg$versions
  runs <- c("selectivity_length", "selectivity_age", "catchability", "stock_recruit",
            .opal_engine_biology_quantities)
  used <- match(.opal_key(vm$quantity, vm$version), .opal_key(versions$quantity, versions$version))
  form <- versions$form[used]
  # A version of form "none" asks for nothing.
  quantities <- unique(vm$quantity[!(vm$quantity %in% c(runs, "movement")) & !(form %in% "none")])
  # Forms of a later stage, of the quantities that the engine has.
  later_form <- vapply(seq_len(nrow(vm)), function(i) {
    entry <- .opal_form(vm$quantity[i], form[i])
    vm$quantity[i] %in% runs && !is.null(entry) && !identical(entry$stage, "1a")
  }, logical(1))
  later_form <- unique(sprintf("the %s form \"%s\"", vm$quantity, form)[later_form])
  # Those with an entry of their own are left out.
  components <- setdiff(intersect(lik$component, names(.opal_reserved_components)), "initial_catch")
  # NA is the only area: a fleet in one that the stock is not in, or in one of several.
  areas <- unique(cfg$partitions$area)
  fleet_areas <- setdiff(cfg$data$fleets$area, NA)
  # The order of its rows says nothing.
  outputs <- cfg$outputs[order(match(cfg$outputs$quantity, .opal_structure_options$outputs)), ]
  found <- c(
    "movement" = any(tm$process == "movement") || any(vm$quantity == "movement"),
    "spawning before the end of the step" = any(tm$fraction[tm$process == "spawning"] != 1),
    "spawning shares by partition, or several spawning pools" =
      nrow(sp) != 1L || !all(sp$group %in% whole) || !all(sp$share %in% 1),
    "spawning output other than the spawning potential" = any(sp$output != "spawning_potential"),
    # Also rows of one time that differ in their group (stages 11a and 11b).
    "several settlements in a step, by time or by partition group" = nrow(r) > 1L,
    "recruits that settle later than at the end of the step of their spawning" =
      !all(r$delay %in% 0L) || !all(r$fraction %in% 1),
    "recruitment deviations other than one per step" = !all(r$deviations %in% "per_step"),
    "fleets in areas" = length(fleet_areas) > 0L &&
      (length(areas) != 1L || !identical(fleet_areas, areas)),
    "intervals of observations, spawning or movement" =
      any(!is.na(tm$fraction_end[tm$process != "catch"])),
    "biology at the time of an event" =
      any(.opal_setting(cfg, "biology_timing") %in% c("exact", "interpolated")) &&
      any(tm$fraction[tm$process %in% c("catch", "index", "composition")] != 0),
    "versions within a step" = any(!is.na(vm$month)),
    "versions of the initial cycle" = any(vm$step %in% 0L),
    "deviations of a version" = any(versions$deviation != "none") ||
      any(cfg$parameters$parameter %in% .opal_deviation_parameters()),
    "random effects of a version" = any(versions$effect == "random"),
    "the likelihood of an initial catch" = any(lik$component == "initial_catch"),
    "likelihood rows of a partition group" = any(other_group(lik)),
    # Until #303.
    "outputs other than the default" = !.opal_outputs_are_default(outputs))
  c(names(found)[found %in% TRUE],
    if (length(quantities)) paste("the quantity", .opal_enumerate(quantities, quote = TRUE)),
    later_form,
    sprintf("the likelihood component '%s'", components),
    sprintf("the composition distribution '%s'",
            intersect(lik$distribution, names(.opal_reserved_distributions))),
    .opal_engine_parameters_not_run(cfg, whole))
}

# Those of `parameters` that are reserved for a later stage.
.opal_engine_later_parameters <- function(parameters) {
  names <- unique(parameters)
  names[vapply(names, function(name) isTRUE(.opal_setup_parameter_spec(name)$reserved), NA)]
}

# The parameters of the deviations of versions.
.opal_deviation_parameters <- function() {
  paste0(rep(.opal_form_quantities(), each = 2L), c("_deviation", "_deviation_sd"))
}

# The same for the rows of `parameters`, without those of versions that nothing uses. `whole`:
# the groups that have every partition.
.opal_engine_parameters_not_run <- function(cfg, whole) {
  pt <- .opal_setup_in_use(cfg)$parameters
  spec <- .opal_parameter_spec[match(pt$parameter, .opal_parameter_spec$parameter), ]
  later <- c(.opal_engine_later_parameters(pt$parameter),
             intersect("initial_depletion", pt$parameter))
  # The engine reads a value without its group. Of two values that differ in the group only, it
  # would read the first.
  value <- .opal_key(pt$quantity, pt$parameter, pt$version, pt$target, pt$index)
  of_group <- !(pt$group %in% whole) | duplicated(value)
  # A constant of the model stays at its value, and the bins of weight samples with it.
  constant <- spec$source %in% "data" & pt$estimate %in% TRUE
  c(sprintf("the parameter '%s'", setdiff(later, .opal_deviation_parameters())),
    sprintf("the parameter '%s' of a partition group", unique(pt$parameter[of_group])),
    sprintf("an estimate of the parameter '%s'", unique(pt$parameter[constant])))
}

# An error when `inputs` need something that the engine does not run, or would read wrongly:
# as if it held for every partition, or as "not fished" where a table is damaged. .opal_engine()
# calls it, so that no path to the engine misses it; an evaluation of the tape does not. Tables
# that hand-made inputs of the tests leave out are not looked at, unless another table names a
# row of them.
.opal_engine_check <- function(inputs) {
  not_run <- unique(c(inputs$not_run, .opal_engine_tables_not_run(inputs)))
  if (length(not_run)) {
    stop("internal: the engine does not run ", .opal_enumerate(not_run, 10L), ".", call. = FALSE)
  }
  n <- nrow(inputs$partitions)
  .opal_engine_check_sets(inputs$biology, "biology", inputs$partition_sets, n)
  .opal_engine_check_sets(inputs$selectivity, "selectivity", inputs$partition_sets, n)
  .opal_engine_check_cover(inputs$biology, "biology", inputs$partition_sets, n)
  .opal_engine_check_numbers(inputs)
  .opal_engine_check_accumulators(inputs)
  .opal_engine_check_schemes(inputs)
  .opal_engine_check_samples(inputs)
}

.opal_engine_tables_not_run <- function(inputs) {
  areas <- unique(inputs$partitions$area)
  v <- inputs$version_index
  # Quantities of a fleet or the stock whose version the engine reads for partition 1.
  by_partition <- function(quantity) {
    at <- unique(v[v$quantity == quantity, c("target", "from_step")])
    version <- .opal_engine_versions_by_partition(v, quantity, at$target, at$from_step,
                                                  nrow(inputs$partitions))
    # A partition without a version differs from the others.
    !identical(version, matrix(version[, 1L], nrow(version), ncol(version)))
  }
  s <- inputs$selectivity
  by_length <- !is.na(s$at_length)
  # A partition without either is taken alike at every age, beside both.
  mixed <- intersect(s$selectivity[by_length], s$selectivity[!by_length & !is.na(s$at_age)])
  values <- inputs$version_values
  found <- c(
    # Each fleet would fish in all of them.
    "several areas" = length(areas) > 1L,
    "versions of catchability by partition" = by_partition("catchability"),
    "versions of the stock-recruit curve by partition" = by_partition("stock_recruit"),
    "several versions of the stock-recruit curve" =
      sum(inputs$versions$quantity == "stock_recruit") > 1L,
    "values of a version for a partition group" =
      anyDuplicated(values[c("version", "parameter", "index")]) > 0L,
    "selectivity at length and at age together" = any(by_length & !is.na(s$at_age)),
    "a fleet with selectivity at length for some partitions and at age for others" =
      length(mixed) > 0L,
    "initial states other than the equilibrium" =
      !all(inputs$options$initial_state %in% "equilibrium"))
  c(names(found)[found %in% TRUE],
    if (.opal_engine_length_weight_changes(inputs)) .opal_engine_weight_bins_change)
}

# An error when a set that the rows of the table `name` name is not one of `partition_sets`, is
# empty or has a partition that the model does not.
.opal_engine_check_set_numbers <- function(table, name, partition_sets, n_partition) {
  if (!NROW(table)) return(invisible())
  if (!is.numeric(table$partition_set)) {
    stop("internal: `", name, "` has no column `partition_set` of numbers.", call. = FALSE)
  }
  for (k in unique(table$partition_set)) {
    wrong <- if (is.na(k)) "NA" else if (!(k %in% seq_along(partition_sets))) {
      paste0(k, ", which `partition_sets` does not have")
    } else if (!length(partition_sets[[k]])) {
      paste0(k, ", which has no partition")
    } else if (!all(partition_sets[[k]] %in% seq_len(n_partition))) {
      paste0(k, ", which has a partition that the model does not have")
    }
    if (!is.null(wrong)) {
      stop("internal: a row of `", name, "` has the `partition_set` ", wrong, ".", call. = FALSE)
    }
  }
}

# The partitions of each row of `table`, whose column `name` has the numbers: a row for each
# `number` and `partition`.
.opal_engine_partitions_of_numbers <- function(table, name, partition_sets) {
  members <- partition_sets[table$partition_set]
  list(number = rep(table[[name]], lengths(members)),
       partition = unlist(members, use.names = FALSE))
}

# The sets of partitions of one number of `biology` or `selectivity` do not overlap, and rows
# of one number differ. A partition that no row of a number of `selectivity` names is not fished
# by the fleet.
.opal_engine_check_sets <- function(table, name, partition_sets, n_partition) {
  if (is.null(table)) return(invisible())
  .opal_engine_check_set_numbers(table, name, partition_sets, n_partition)
  versions <- do.call(paste, table[setdiff(names(table), "partition_set")])
  if (anyDuplicated(versions)) {
    stop("internal: two rows of `", name, "` ", table[[name]][anyDuplicated(versions)],
         " have the same versions.", call. = FALSE)
  }
  x <- .opal_engine_partitions_of_numbers(table, name, partition_sets)
  twice <- anyDuplicated(.opal_key(x$number, x$partition))
  if (twice) {
    stop("internal: partition ", x$partition[twice], " has two rows of `", name, "` ",
         x$number[twice], ".", call. = FALSE)
  }
}

# An error when a number of `table` leaves a partition out. For `biology` the engine checks it,
# for `selectivity` the builder.
.opal_engine_check_cover <- function(table, name, partition_sets, n_partition) {
  x <- .opal_engine_partitions_of_numbers(table, name, partition_sets)
  numbers <- unique(table[[name]])
  wanted <- list(number = rep(numbers, each = n_partition),
                 partition = rep(seq_len(n_partition), length(numbers)))
  missing <- which(!(.opal_key(wanted$number, wanted$partition) %in%
                       .opal_key(x$number, x$partition)))[1L]
  if (!is.na(missing)) {
    stop("internal: partition ", wanted$partition[missing], " has no row of `", name, "` ",
         wanted$number[missing], ".", call. = FALSE)
  }
}

# Every number of `biology`, `selectivity` and `partition_sets` that another table names has a
# row. Without this a fleet whose number has none would take no fish. NA where an event needs
# no biology, and in a catch-weighted accumulator, whose selectivity is that of the removals.
.opal_engine_check_numbers <- function(inputs) {
  events <- inputs$events
  accumulators <- inputs$accumulators
  check <- function(by, table, number) {
    wrong <- setdiff(number, inputs[[table]][[table]])
    if (length(wrong)) {
      stop("internal: `", by, "` names `", table, "` ", wrong[1L], ", which has no row.",
           call. = FALSE)
    }
  }
  check("events", "biology",
        events$biology[!(events$kind %in% c("ageing", "settlement", "terminal"))])
  check("composition_records", "biology", inputs$composition_records$biology)
  check("removals", "selectivity", inputs$removals$selectivity)
  check("index_records", "selectivity", inputs$index_records$selectivity)
  check("accumulators", "selectivity",
        accumulators$selectivity[!(accumulators$form %in% "catch_weighted")])
  check("initial_removals", "selectivity", inputs$initial_removals$selectivity)
  # The catchability of an index record is a version, of that quantity.
  known <- inputs$versions$version[inputs$versions$quantity == "catchability"]
  wrong <- setdiff(inputs$index_records$catchability, known)
  if (length(wrong)) {
    stop("internal: `index_records` names the version ", wrong[1L], " of catchability, which ",
         "`versions` does not have.", call. = FALSE)
  }
  for (by in c("composition_records", "settlement")) {
    .opal_engine_check_set_numbers(inputs[[by]], by, inputs$partition_sets,
                                   nrow(inputs$partitions))
  }
}

# An error for a sample none of whose partitions is fished by its fleet: its prediction would be
# nothing but the constant, equal in every bin. By the tables, not by the numbers.
.opal_engine_check_samples <- function(inputs) {
  records <- inputs$composition_records
  accumulators <- inputs$accumulators
  if (!NROW(records)) return(invisible())
  n <- nrow(inputs$partitions)
  s <- .opal_engine_partitions_of_numbers(inputs$selectivity, "selectivity",
                                          inputs$partition_sets)
  fished <- split(s$partition, s$number)
  # Fleets that take from every partition, as all do today, need no more.
  if (all(lengths(fished) == n)) return(invisible())
  for (k in which(!duplicated(.opal_key(records$accumulator, records$partition_set)))) {
    a <- match(records$accumulator[k], accumulators$accumulator)
    number <- if (accumulators$form[a] == "catch_weighted") {
      inputs$removals$selectivity[inputs$removals$accumulator %in% records$accumulator[k]]
    } else {
      accumulators$selectivity[a]
    }
    covers <- inputs$partition_sets[[records$partition_set[k]]]
    # An accumulator without a removal stays 0 (R18).
    if (length(number) && !any(covers %in% unlist(fished[as.character(number)]))) {
      set <- names(inputs$partition_sets)[records$partition_set[k]]
      set <- if (isTRUE(nzchar(set))) dQuote(set, FALSE) else paste(covers, collapse = ", ")
      stop("internal: a composition sample covers the partitions ", set,
           ", none of which its fleet '", accumulators$fleet[a], "' fishes.", call. = FALSE)
    }
  }
}

# Whether a partition has more than one length-weight relationship in `biology` while there are
# weight samples, whose bins are made with one.
.opal_engine_length_weight_changes <- function(inputs) {
  if (!any(inputs$composition_records$type %in% "weight")) return(FALSE)
  members <- inputs$partition_sets[inputs$biology$partition_set]
  of <- split(rep(inputs$biology$length_weight, lengths(members)), unlist(members))
  any(vapply(of, function(version) length(unique(version)) > 1L, NA))
}

# An error when the removals of one catch-weighted accumulator have different numbers of
# `selectivity` and one of these has a curve at length that is applied after the numbers are
# at length (R58): the accumulator would hold numbers before and after selectivity, or needs
# two curves.
.opal_engine_check_accumulators <- function(inputs) {
  if (inputs$options$length_within_age != "selected") return(invisible())
  s <- inputs$selectivity
  curved <- s$selectivity[!is.na(s$at_length)]
  of <- split(inputs$removals$selectivity, inputs$removals$accumulator)
  for (a in names(of)) {
    if (length(unique(of[[a]])) > 1L && any(of[[a]] %in% curved)) {
      stop("internal: the removals of accumulator ", a, " have different selectivity versions.",
           call. = FALSE)
    }
  }
}

# Every scheme that a sample names is there, and one with a matrix for each length-weight
# relationship has every partition once: fish of the others would be in no bin.
.opal_engine_check_schemes <- function(inputs) {
  n <- nrow(inputs$partitions)
  for (s in unique(inputs$composition_records$scheme)) {
    if (!(s %in% seq_along(inputs$schemes))) {
      stop("internal: `composition_records` names `schemes` ", s, ", which has no entry.",
           call. = FALSE)
    }
    rebin <- inputs$schemes[[s]]$rebin
    if (!is.list(rebin)) next
    members <- unlist(lapply(rebin, `[[`, "partitions"))
    if (!identical(sort(as.integer(members)), seq_len(n))) {
      stop("internal: the matrices of `schemes` ", s, " do not have every partition once.",
           call. = FALSE)
    }
  }
}
