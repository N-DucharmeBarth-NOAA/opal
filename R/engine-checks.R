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
  tm <- cfg$timing
  sp <- cfg$spawning
  r <- cfg$recruitment
  pt <- cfg$parameters
  lik <- cfg$likelihood
  vm <- cfg$version_map
  versions <- cfg$versions
  runs <- c("selectivity_length", "selectivity_age", "catchability", "stock_recruit",
            .opal_engine_biology_quantities)
  quantities <- unique(vm$quantity[!(vm$quantity %in% c(runs, "movement"))])
  # Rows of a version may be of a group: .opal_engine_check() sees them in `version_values`.
  versioned <- pt$quantity %in% .opal_form_quantities()
  area <- cfg$data$fleets$area
  of_deviation <- pt$parameter %in% paste0(rep(.opal_form_quantities(), each = 2L),
                                           c("_deviation", "_deviation_sd"))
  found <- c(
    "movement" = any(tm$process == "movement") || any(vm$quantity == "movement"),
    "spawning before the end of the step" = any(tm$fraction[tm$process == "spawning"] != 1),
    "spawning shares by partition, or several spawning pools" =
      nrow(sp) != 1L || any(other_group(sp)) || !all(sp$share %in% 1),
    "spawning output other than the spawning potential" = any(sp$output != "spawning_potential"),
    "several settlements in a step" = nrow(r) > 1L,
    "recruits that settle later than at the end of the step of their spawning" =
      !all(r$delay %in% 0L) || !all(r$fraction %in% 1),
    "recruitment deviations other than one per step" = !all(r$deviations %in% "per_step"),
    # In one area only (a decision of 2026-12-28): with one area it is this one.
    "fleets in areas" = any(!is.na(area)) &&
      !identical(unique(area), unique(cfg$partitions$area)),
    "intervals of observations, spawning or movement" =
      any(!is.na(tm$fraction_end[tm$process != "catch"])),
    "biology at the time of an event" =
      any(.opal_setting(cfg, "biology_timing") %in% c("exact", "interpolated")) &&
      any(tm$fraction[tm$process %in% c("catch", "index", "composition")] != 0),
    "versions within a step" = any(!is.na(vm$month)),
    "versions of the initial cycle" = any(vm$step %in% 0L),
    "deviations of a version" = any(versions$deviation != "none") || any(of_deviation),
    "random effects of a version" = any(versions$effect == "random"),
    "the likelihood of an initial catch" = any(lik$component == "initial_catch"),
    "likelihood rows of a partition group" = any(other_group(lik)))
  c(names(found)[found %in% TRUE],
    if (length(quantities)) paste("the quantity", .opal_enumerate(quantities, quote = TRUE)),
    sprintf("the parameter '%s' of a partition group",
            unique(pt$parameter[other_group(pt) & !versioned])))
}

# An error when `inputs` need something that the engine does not run, or would read as if it
# held for every partition. .opal_engine() calls it, so that no path to the engine misses it.
# Tables that hand-made inputs of the tests leave out are not looked at.
.opal_engine_check <- function(inputs) {
  not_run <- c(inputs$not_run, .opal_engine_tables_not_run(inputs))
  if (length(not_run)) {
    stop("internal: the engine does not run ", .opal_enumerate(not_run, 10L), ".", call. = FALSE)
  }
  n <- nrow(inputs$partitions)
  .opal_engine_check_sets(inputs$biology, "biology", inputs$partition_sets, n)
  .opal_engine_check_sets(inputs$selectivity, "selectivity", inputs$partition_sets, n)
}

.opal_engine_tables_not_run <- function(inputs) {
  areas <- unique(inputs$partitions$area)
  v <- inputs$version_index
  # Quantities of a fleet or the stock whose version the engine reads for partition 1.
  shared <- v[v$quantity %in% c("catchability", "stock_recruit"), , drop = FALSE]
  shared <- unique(shared[c("quantity", "target", "from_step", "version")])
  by_partition <- shared$quantity[duplicated(shared[c("quantity", "target", "from_step")])]
  s <- inputs$selectivity
  by_length <- !is.na(s$at_length)
  mixed <- intersect(s$selectivity[by_length], s$selectivity[!by_length])
  values <- inputs$version_values
  found <- c(
    # Each fleet would fish in all of them.
    "several areas" = length(areas) > 1L,
    "versions of catchability by partition" = "catchability" %in% by_partition,
    "several versions of the stock-recruit curve" =
      sum(inputs$versions$quantity == "stock_recruit") > 1L,
    "values of a version for a partition group" =
      anyDuplicated(values[c("version", "parameter", "index")]) > 0L,
    "selectivity at length and at age together" = any(by_length & !is.na(s$at_age)),
    "a fleet with selectivity at length for some partitions and at age for others" =
      length(mixed) > 0L,
    "compositions of one sex" = any(!is.na(inputs$composition_records$sex)),
    "initial states other than the equilibrium" =
      !all(inputs$options$initial_state %in% "equilibrium"))
  names(found)[found %in% TRUE]
}

# The sets of partitions of one number of `biology` or `selectivity` do not overlap, and rows
# of one number differ. Those of `biology` cover every partition. A partition that no row of
# `selectivity` names is not fished by the fleet.
.opal_engine_check_sets <- function(table, name, partition_sets, n_partition) {
  # One row per number for all partitions: nothing to look at.
  if (is.null(table) || (n_partition == 1L && !anyDuplicated(table[[name]]))) return(invisible())
  versions <- do.call(paste, table[setdiff(names(table), "partition_set")])
  if (anyDuplicated(versions)) {
    stop("internal: two rows of `", name, "` ", table[[name]][anyDuplicated(versions)],
         " have the same versions.", call. = FALSE)
  }
  for (number in unique(table[[name]])) {
    members <- unlist(partition_sets[table$partition_set[table[[name]] == number]])
    if (anyDuplicated(members)) {
      stop("internal: partition ", members[anyDuplicated(members)], " has two rows of `", name,
           "` ", number, ".", call. = FALSE)
    }
    missing <- setdiff(seq_len(n_partition), members)
    if (name == "biology" && length(missing)) {
      stop("internal: partition ", missing[1L], " has no row of `biology` ", number, ".",
           call. = FALSE)
    }
  }
}
