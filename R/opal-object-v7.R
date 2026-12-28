# The object of the new engine, contract v7 (#301) ---------------------------------------
#
# dev/ENGINE-SPEC.md R2 to R9 and section 11. An object made with
# opal_obj(opal_setup(cfg, engine = "event_walk")) differs from one of 0.2.0's engine in what
# it holds: the configuration (`config`) and the engine's inputs (`engine_inputs`) in place
# of the data list (`data`). Everything else has the same name and place in both, and
# R/opal-object.R works on both. This file has what is particular to v7: how the object is
# made, what its identity covers, the signature of the engine and the tape.

# What the object keeps at the top. `engine_inputs` is without them, so that each is stored
# once; .opal_engine_inputs_at() puts them back for the engine.
.opal_inputs_at_top <- c("parameters", "map", "random", "bounds", "phases")

.opal_obj_from_setup_v7 <- function(setup, control, makeadfun_args, metadata) {
  .opal_obj_check_arguments(metadata, makeadfun_args)
  cfg <- setup$config
  cfg$legacy <- .opal_drop_nonportable(cfg$legacy)
  inputs <- setup$engine_inputs
  if (inputs$options$lambda_penalty < 1) {
    warning("A penalty lambda below 1 weakens the penalty on catch that cannot be taken.",
            call. = FALSE)
  }
  content <- c(
    list(config = cfg, engine_inputs = inputs[setdiff(names(inputs), .opal_inputs_at_top)]),
    inputs[c("parameters", "map", "random")],
    list(bounds = .opal_optimiser_bounds(inputs)))
  .opal_obj_new(
    .opal_model_metadata("event_walk"), content, control = control, phases = inputs$phases,
    makeadfun_args = makeadfun_args, metadata = metadata,
    configuration = list(setup = c(.opal_plot_tables(cfg), .opal_b0_start(cfg)),
                         # Not in the identity: a new table of outputs makes no result stale.
                         outputs_id = .opal_obj_hash(cfg$outputs)))
}

# `x`, the record that an import keeps of 0.2.0's inputs, without what cannot be saved: the
# pointer in the attribute "problems" of a table read with readr. The new engine does not
# read the record, and with 0.2.0's opal_obj() drops that attribute itself.
.opal_drop_nonportable <- function(x) {
  if (!is.list(x) || !.opal_contains_nonportable(x)) return(x)
  x <- x[!vapply(x, function(y) !is.list(y) && .opal_contains_nonportable(y), TRUE)]
  x[] <- lapply(x, .opal_drop_nonportable)
  x
}

# The bounds of the elements of the tape's vector, in its order: fixed effects by parameter,
# and within one by level of its map, each with the bounds of the first element of the level.
# The engine's table also has the fixed elements and the random effects.
.opal_optimiser_bounds <- function(inputs) {
  fixed <- setdiff(names(inputs$parameters), inputs$random)
  position <- lapply(stats::setNames(fixed, fixed), function(name) {
    map <- inputs$map[[name]]
    if (is.null(map)) return(seq_along(inputs$parameters[[name]]))
    first <- which(!is.na(map) & !duplicated(map))
    first[order(as.integer(map)[first])]
  })
  name <- rep(fixed, lengths(position))
  row <- match(.opal_key(name, unlist(position)),
               .opal_key(inputs$bounds$parameter, inputs$bounds$position))
  names <- .opal_expand_parameter_names(name)
  list(lower = stats::setNames(inputs$bounds$lower[row], names),
       upper = stats::setNames(inputs$bounds$upper[row], names))
}

# Identity ------------------------------------------------------------------------------

# What of a v7 object says which model it is (R5).
.opal_identity_target_v7 <- function(x) {
  c(list(model = .opal_model_identity(x$model),
         config = .opal_obj_hash_kept(.opal_identity_config(x[["config"]])),
         engine_inputs = .opal_obj_hash_kept(x[["engine_inputs"]])),
    x[c("parameters", "map", "random", "makeadfun_args", "bounds")])
}

# The configuration without what does not change the model: how it is fitted (phases), what
# is reported (outputs), who wrote a row (origin), and the record of an import (legacy). What
# the engine uses of these is in `engine_inputs`.
.opal_identity_config <- function(cfg) {
  cfg <- unclass(cfg)
  cfg[c("outputs", "phases", "legacy")] <- NULL
  cfg$parameters[c("phase", "origin")] <- NULL
  cfg
}

# The hash of a large element, which is asked for at every validation and rarely changes: the
# hashes of the last values are kept for the session. identical() is quick, because the
# element of an object that was only passed on is the same one in memory. What identical()
# calls equal must have one hash, whatever was asked for before: .opal_one_form() sees to that.
.opal_hash_state <- new.env(parent = emptyenv())
.opal_hash_state$kept <- list()

.opal_obj_hash_kept <- function(x) {
  for (k in .opal_hash_state$kept) {
    if (identical(k$value, x, num.eq = FALSE, single.NA = FALSE, attrib.as.set = FALSE)) {
      return(k$hash)
    }
  }
  hash <- .opal_obj_hash(.opal_one_form(x))
  # Four: both elements of two objects, as in a comparison.
  .opal_hash_state$kept <- utils::head(c(list(list(value = x, hash = hash)),
                                         .opal_hash_state$kept), 4L)
  hash
}

# `x` with one form for what R can store in two: automatic row names (as a vector or only
# their number) and text that is not ASCII (as UTF-8 or in the encoding of the system).
.opal_one_form <- function(x) {
  if (is.list(x)) {
    for (i in seq_along(x)) if (!is.null(x[[i]])) x[[i]] <- .opal_one_form(x[[i]])
  } else if (is.character(x)) {
    x <- enc2utf8(x)
  }
  # Setting row names 1, 2, ... keeps only their number.
  if (!is.null(attributes(x))) attributes(x) <- lapply(attributes(x), .opal_one_form)
  x
}

# Signature -----------------------------------------------------------------------------

# The checksum of the engine's code: the functions that .opal_engine_objective() reaches, and
# those that it takes from a table (the forms and the composition likelihoods), which its text
# does not name. An object keeps the one it was made with, and says when the engine has
# changed since. Made once per session.
.opal_signature_state <- new.env(parent = emptyenv())

.opal_engine_signature <- function() {
  if (is.null(.opal_signature_state$value)) {
    .opal_signature_state$value <- .opal_engine_signature_now()
  }
  .opal_signature_state$value
}

.opal_engine_signature_now <- function() {
  code <- .opal_reached_functions(c(
    list(.opal_engine_objective = .opal_engine_objective),
    .opal_engine_form_functions(), .opal_engine_density_functions()))
  # deparse() writes 100000 or 1e+05 by this option.
  old <- options(scipen = 0L)
  on.exit(options(old), add = TRUE)
  text <- vapply(code[order(names(code), method = "radix")], .opal_function_text, "")
  .opal_text_checksum_lf(paste(names(text), text, sep = "\n", collapse = "\n"))
}

# The functions of the forms by quantity and form: what the engine reads of the registry.
.opal_engine_form_functions <- function() {
  out <- list()
  for (quantity in .opal_form_quantities()) {
    for (form in names(.opal_forms[[quantity]]$forms)) {
      f <- .opal_form_function(quantity, form, "engine")
      if (!is.null(f)) out[[paste("form", quantity, form)]] <- f
    }
  }
  out
}

# The density of each distribution of compositions.
.opal_engine_density_functions <- function() {
  out <- lapply(.opal_composition_likelihoods, `[[`, "density")
  stats::setNames(out, paste("density", names(out)))
}

# `start`, a named list of functions, and every function of opal that they call or pass on,
# directly or through others.
.opal_reached_functions <- function(start) {
  opal <- topenv()
  out <- list()
  todo <- start
  while (length(todo)) {
    name <- names(todo)[1L]
    out[[name]] <- todo[[1L]]
    used <- .opal_code_names(todo[[1L]])
    todo <- todo[-1L]
    new <- setdiff(used, c(names(out), names(todo)))
    new <- new[vapply(new, exists, TRUE, envir = opal, mode = "function", inherits = FALSE)]
    todo <- c(todo, mget(new, envir = opal, mode = "function"))
  }
  out
}

# The names in the code of `f` that can be functions of its package: what is called, and what
# is used without being an argument or a variable of `f` (a function given to lapply()).
.opal_code_names <- function(f) {
  called <- used <- own <- character()
  visit <- function(e) {
    if (is.symbol(e)) {
      used <<- c(used, as.character(e))
    } else if (is.pairlist(e)) {
      own <<- c(own, names(e))
      for (i in seq_along(e)) visit(e[[i]])
    } else if (is.call(e)) {
      head <- if (is.symbol(e[[1L]])) as.character(e[[1L]]) else ""
      if (nzchar(head)) called <<- c(called, head) else visit(e[[1L]])
      if (head %in% c("<-", "<<-", "=", "for") && is.symbol(e[[2L]])) {
        own <<- c(own, as.character(e[[2L]]))
      }
      # The name after `$` is that of an element.
      for (i in seq_along(e)[-1L]) if (!(head == "$" && i == 3L)) visit(e[[i]])
    }
  }
  visit(formals(f))
  visit(body(f))
  setdiff(unique(c(called, setdiff(used, own))), "")
}

# As .opal_text_checksum(), with LF line ends on every system: that one writes CRLF on
# Windows, and the signatures of v6 objects depend on it.
.opal_text_checksum_lf <- function(text) {
  file <- tempfile(fileext = ".txt")
  on.exit(unlink(file), add = TRUE)
  writeBin(charToRaw(enc2utf8(paste0(text, "\n"))), file)
  unname(tools::md5sum(file))
}

# Tape ----------------------------------------------------------------------------------

# The engine's inputs of the object with the parameters, map and random set of one tape.
# The constants that depend on the map (`priors`, the bias adjustments, the deviation map) stay
# those of the object: a phase or a profile fixes elements in its map, and the priors of these
# still count (R9).
.opal_engine_inputs_at <- function(x, parameters, map, random) {
  c(x[["engine_inputs"]], list(parameters = parameters, map = map, random = random))
}

.opal_make_tape_v7 <- function(x, parameters, map, random, silent) {
  inputs <- .opal_engine_inputs_at(x, parameters, map, random)
  .opal_mark_new_runtime(do.call(.opal_engine_object, c(
    list(inputs = inputs, objective = .opal_engine_objective, silent = silent),
    x$makeadfun_args)))
}

# opal_update() -------------------------------------------------------------------------

# What changes the model has to be changed in the configuration, whose tables would else no
# longer describe it (R6). The advice for each refused argument of opal_update().
.opal_update_refused <- c(
  data = "make the configuration again with opal_config()",
  parameters = "set starting values with parameter_values(init = )",
  map = "choose what is estimated with parameter_values(estimate = )",
  random = "set the column `random` of `cfg$parameters`",
  bounds = "set bounds with parameter_values(lower = , upper = )",
  priors = "set priors with priors()",
  lambdas = "set weights with weights()")

# `supplied`: the names of the arguments given, also those given as NULL.
.opal_update_check_v7 <- function(supplied) {
  refused <- intersect(names(.opal_update_refused), supplied)
  if (!length(refused)) return(invisible())
  condition <- .opal_condition("update_configured", sprintf(paste(
    "opal_update(): %s cannot be changed on an object of the new engine: its configuration",
    "would no longer describe the model. In the configuration, %s. Then run opal_setup() again",
    "and make a new object with opal_obj()."), .opal_enumerate(paste0("`", refused, "`"), 10L),
    .opal_enumerate(.opal_update_refused[refused], 10L)))
  condition$argument <- refused
  stop(condition)
}
