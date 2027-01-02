# The object of the new engine, contract v7 (#301) ---------------------------------------
#
# dev/ENGINE-SPEC.md R2 to R9 and section 11. An object made with
# opal_obj(opal_setup(cfg, engine = "event_walk")) differs from one of 0.2.0's engine in what
# it holds: the configuration (`config`) and the engine's inputs (`engine_inputs`) in place
# of the data list (`data`). Everything else has the same name and place in both, and
# R/opal-object.R works on both. This file has what is particular to v7: how the object is
# made, what its identity covers, the signature of the engine and the tape.

# What the object holds of the engine's inputs: parameters, map, random set and bounds as
# elements of their own, and `engine_inputs` without these, so that each is stored once.
# .opal_engine_inputs_at() puts back what the engine reads of them. The object takes the phases
# apart, because opal_update() can change them.
.opal_model_from_inputs <- function(inputs) {
  at_top <- c("parameters", "map", "random", "bounds", "phases")
  c(list(engine_inputs = inputs[setdiff(names(inputs), at_top)]),
    # The names are mostly 0.2.0's, the places and scales are not: init_from() must know them.
    list(parameters = structure(inputs$parameters, engine = "event_walk")),
    inputs[c("map", "random")],
    list(bounds = .opal_optimiser_bounds(inputs)))
}

.opal_obj_from_setup_v7 <- function(setup, control, makeadfun_args, metadata) {
  .opal_obj_check_arguments(metadata, makeadfun_args)
  cfg <- setup$config
  cfg$legacy <- .opal_drop_nonportable(cfg$legacy)
  inputs <- setup$engine_inputs
  if (inputs$options$lambda_penalty < 1) {
    warning("A penalty lambda below 1 weakens the penalty on catch that cannot be taken.",
            call. = FALSE)
  }
  .opal_obj_new(
    .opal_model_metadata("event_walk"),
    c(list(config = cfg), .opal_model_from_inputs(inputs)),
    control = control, phases = inputs$phases, makeadfun_args = makeadfun_args,
    metadata = metadata,
    configuration = list(setup = c(.opal_plot_tables(cfg), .opal_b0_start(cfg)),
                         # Not in the identity: a new table of outputs makes no result
                         # stale.
                         outputs_id = .opal_outputs_id(cfg)))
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

# `x`, a list of tables, with every data.table as a data frame, and with what readr adds to a
# table taken off: the columns' types and a pointer, which cannot be saved. Every other table stays exactly as it is, the order of its
# attributes too, because an import knows its unchanged tables by their hash.
.opal_drop_readr <- function(x) {
  # A data.table has a pointer too.
  if (inherits(x, "data.table")) x <- .opal_plain_tables(x)
  if (inherits(x, "spec_tbl_df")) {
    attr(x, "spec") <- attr(x, "problems") <- NULL
    class(x) <- setdiff(class(x), "spec_tbl_df")
  }
  for (i in which(vapply(unclass(x), is.list, TRUE))) {
    y <- .opal_drop_readr(x[[i]])
    if (!identical(y, x[[i]])) x[[i]] <- y
  }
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
    .opal_one_form(.opal_unmarked(
      x[c("parameters", "map", "random", "makeadfun_args", "bounds")])),
    # Only a point of a profile has it.
    if (!is.null(x$pinned)) list(pinned = .opal_one_form(x$pinned)))
}

# `x` without the mark on its parameter list (.opal_model_from_inputs()): it says what the list
# is and changes no model, and objects stored before there was one do not have it.
.opal_unmarked <- function(x) {
  attr(x$parameters, "engine") <- NULL
  x
}

# The configuration without what does not change the model: how it is fitted (phases), what
# is reported (outputs), who wrote a row (origin), the record of an import (legacy), and the
# class and row names of the tables. What the engine uses of these is in `engine_inputs`.
.opal_identity_config <- function(cfg) {
  cfg <- unclass(cfg)
  cfg[c("outputs", "phases", "legacy")] <- NULL
  cfg$parameters[c("phase", "origin")] <- NULL
  .opal_plain_tables(cfg)
}

# `x`, a table or a list of tables, with every table as a plain data frame with row names
# 1, 2, ...: whether it is a tibble, say, changes no model. The columns stay as they are.
.opal_plain_tables <- function(x) {
  if (is.data.frame(x)) {
    # All at once, because a hash sees the order of the attributes.
    attributes(x) <- list(names = names(x), row.names = seq_len(nrow(x)), class = "data.frame")
  }
  if (is.list(x)) x[] <- lapply(x, .opal_plain_tables)
  x
}

# The hash of a large element, which is asked for at every validation and rarely changes: the
# hashes of the last values are kept for the session. identical() is quick, because the
# element of an object that was only passed on is the same one in memory.
#
# identical() calls some values equal that R stores, and so hashes, in two forms. The kept hash
# of one could then be given for the other, while a new session finds another hash and takes
# the model for changed. So the hash is that of one form: .opal_one_form().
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

# The checksum of the engine's code: what makes its inputs from a configuration, what
# .opal_engine_objective() reaches, and the functions that it takes from a table (the forms and
# the composition likelihoods), which its text does not name; with the tables that this code
# reads. An object keeps the one it was made with, and says when the engine has changed since.
# Made once per session.
.opal_signature_state <- new.env(parent = emptyenv())

.opal_engine_signature <- function() {
  if (is.null(.opal_signature_state$value)) {
    .opal_signature_state$value <- .opal_engine_signature_now()
  }
  .opal_signature_state$value
}

.opal_engine_signature_now <- function() .opal_code_checksum(.opal_engine_code_roots())

# The checksum of `start`, a named list of functions, and of what they reach (.opal_reached_code()).
.opal_code_checksum <- function(start) {
  code <- .opal_reached_code(start)
  # deparse() writes 100000 or 1e+05 by this option.
  old <- options(scipen = 0L)
  on.exit(options(old), add = TRUE)
  text <- vapply(code[order(names(code), method = "radix")], function(x) {
    if (is.function(x)) .opal_function_text(x) else .opal_obj_hash(.opal_one_form(x))
  }, "")
  .opal_text_checksum_lf(paste(names(text), text, sep = "\n", collapse = "\n"))
}

# Where the engine's code starts.
.opal_engine_code_roots <- function() {
  c(list(.opal_engine_inputs = .opal_engine_inputs,
         .opal_model_from_inputs = .opal_model_from_inputs,
         .opal_engine_objective = .opal_engine_objective),
    .opal_engine_form_functions(), .opal_engine_density_functions())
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
# directly or through others; and the tables and other values of opal that these read, without
# the functions in them. A table with functions that the engine uses, or with their names,
# needs a line in .opal_engine_code_roots().
.opal_reached_code <- function(start) {
  opal <- topenv()
  without_functions <- function(x) {
    if (!is.list(x)) return(x)
    x <- x[!vapply(x, is.function, TRUE)]
    x[] <- lapply(x, without_functions)
    x
  }
  out <- list()
  todo <- start
  while (length(todo)) {
    name <- names(todo)[1L]
    x <- todo[[1L]]
    todo <- todo[-1L]
    # An environment keeps values of the session.
    if (is.environment(x)) next
    out[[name]] <- if (is.function(x)) x else without_functions(x)
    if (!is.function(x)) next
    new <- setdiff(.opal_code_names(x), c(names(out), names(todo)))
    new <- new[vapply(new, exists, TRUE, envir = opal, inherits = FALSE)]
    todo <- c(todo, mget(new, envir = opal))
  }
  out
}

# The names in the code of `f` that can be objects of its package: what it calls, and what it
# uses without having made it (`own`: its arguments and variables). For
#   function(x) { a <- lapply(x, g); h(a$b) }
# these are `{`, `<-`, `lapply`, `h`, `$` and, given to lapply(), `g`; not `x`, `a` or `b`.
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
# What the table `outputs` asks for is not in the stored inputs either: it changes no model (R5).
.opal_engine_inputs_at <- function(x, parameters, map, random) {
  c(x[["engine_inputs"]],
    list(parameters = parameters, map = map, random = random,
         outputs = .opal_engine_outputs(x[["config"]], x[["engine_inputs"]])))
}

# The same with the object's own starting values, map and random set.
.opal_object_inputs <- function(x) .opal_engine_inputs_at(x, x$parameters, x$map, x$random)

# Stops when this version of opal would make other inputs of the object's configuration than the
# object holds: the engine would read them wrongly, or run on numbers that opal has corrected
# since. The configuration is the source; the inputs follow from it. The signature covers the
# code that makes them, so only an object whose signature differs can be concerned, and for one
# with the same inputs the warning about that is enough. An object of another contract, which
# opal_read(strict = FALSE) gives for inspection, belongs to another engine.
.opal_check_engine_inputs <- function(x) {
  .opal_obj_same_contract(x)
  if (.opal_signature_matches(x$model$signature, .opal_engine_signature())) return(invisible())
  # A later version of opal can have given the tables another meaning: these inputs would be
  # wrong. The other checks of opal_setup() are left out, since only the inputs are compared.
  newer <- .opal_newer_config_format(x[["config"]])
  if (!is.null(newer)) .opal_abort("setup_config_format", newer)
  # opal_setup() has given the messages when the object was made.
  now <- tryCatch(suppressMessages(suppressWarnings({
    .opal_configured_model(x)
  })), error = function(e) conditionMessage(e))
  # The parameters of a point of a profile are those of its fit.
  if (!is.null(x[["pinned"]])) x$parameters <- x[["pinned"]]$configured
  if (is.list(now) && .opal_same_values(.opal_unmarked(unclass(x)[names(now)]),
                                         .opal_unmarked(now))) {
    return(invisible())
  }
  .opal_abort("engine_inputs_changed", paste0(
    "This object was made with another version of opal's new engine, and ",
    if (is.list(now)) "this version makes other inputs of its configuration" else
      paste0("inputs for this version cannot be made of its configuration (", now, ")"),
    ". Set the model up again and make a new object: ",
    "x <- opal_obj(opal_setup(x$config, engine = \"event_walk\")). Give `control`, ",
    "`makeadfun_args` and `metadata` again if you used them, and fit the new object if this ",
    "one was fitted.", .opal_point_advice(x),
    " opal_read(file) without rebuild = TRUE still gives the stored object."))
}

# Whether `a` and `b`, values or lists of them, are the same but for the last digits of the
# numbers, in which two computers can differ. No number of a vector may differ by more than
# `tolerance` times the largest one: not an average, as all.equal() takes, in which one changed
# number of many is lost; and not relative to the number itself, because what should be 0 can be
# 2e-16 on one computer and 0 on another (the location of a prior, say). For a vector that is
# all such rounding the largest one counts as at least 0.01.
.opal_same_values <- function(a, b, tolerance = 1e-12) {
  if (identical(a, b)) return(TRUE)
  attributes_by_name <- function(x) attributes(x)[sort(names(attributes(x)))]
  if (typeof(a) != typeof(b) || length(a) != length(b) ||
      !identical(attributes_by_name(a), attributes_by_name(b))) {
    return(FALSE)
  }
  if (is.list(a)) {
    return(all(vapply(seq_along(a), function(i) {
      .opal_same_values(.subset2(a, i), .subset2(b, i), tolerance)
    }, TRUE)))
  }
  if (!is.double(a)) return(FALSE)
  a <- as.vector(a)
  b <- as.vector(b)
  finite <- is.finite(a) & is.finite(b)
  # NA, NaN, Inf and -Inf are the same only as themselves.
  identical(a[!finite], b[!finite]) &&
    all(abs(a - b)[finite] <= tolerance * max(0.01, abs(a)[finite], abs(b)[finite]))
}

# The tape of an object of the new engine. With random effects their Hessian is taped here too:
# RTMB would tape it at the first value, under the settings of that moment.
.opal_make_tape_v7 <- function(x, parameters, map, random, silent) {
  inputs <- .opal_engine_inputs_at(x, parameters, map, random)
  # The reported quantities are not on this tape, but on that of RTMB::sdreport().
  model <- .opal_objective_for_reports()
  # A model without random effects has no such Hessian, whatever the option says.
  save_memory <- !.opal_any_random(random, map) || .opal_save_memory()
  .opal_with_tape_settings({
    object <- .opal_mark_new_runtime(do.call(.opal_engine_object, c(
      list(inputs = inputs, objective = model$objective, silent = silent),
      x$makeadfun_args)))
    if (!save_memory) .opal_message_memory(object)
    .opal_runtime_tape_hessian_checked(object)
    model$report()
    object$env$opal_report_outputs <- model$report
    object
  }, save_memory)
}

# Evaluates `code` with or without TMB's compression of the Hessian of random effects (#411), and
# puts all settings of TMB back, also after an error or an interruption (R8):
# RTMB::MakeADFun(silent = TRUE) changes some of them too. Compressed, the memory of that tape does
# not grow with the number of random effects, and it is made in less time; a gradient takes 1.5
# to 3 times as long.
.opal_with_tape_settings <- function(code, save_memory = .opal_save_memory()) {
  force(save_memory)
  old <- TMB::config(DLL = "RTMB")
  on.exit(do.call(TMB::config, c(old, list(DLL = "RTMB"))))
  TMB::config(tmbad.sparse_hessian_compress = as.integer(save_memory), DLL = "RTMB")
  code
}

# The option `opal.save_memory`: a choice of computing that no object stores.
.opal_save_memory <- function() {
  save <- getOption("opal.save_memory", TRUE)
  if (!is.logical(save) || length(save) != 1L || is.na(save)) {
    .opal_abort("memory_option", "The option `opal.save_memory` must be TRUE or FALSE.")
  }
  save
}

# Evaluates `code` with the saving of memory on, whatever the option says: for a runtime whose
# Hessian is not used, or hardly.
.opal_saving_memory <- function(code) {
  old <- options(opal.save_memory = TRUE)
  on.exit(options(old))
  code
}

# The bytes that the Hessian of `n` random effects takes without the compression, for a tape of
# `operations`: 239 and 282 bytes for each pair of the two were measured on two models (#411).
.opal_hessian_bytes <- function(operations, n) 250 * operations * n

# Said before the Hessian of a model is taped without the compression, when a fit will take more
# than 4 GB: once in a session, and again only when a model needs over a tenth more than was said,
# so that a grid or a profile does not repeat it for each member. A fit, which makes the tapes again, held three times the
# estimate for the Hessian on Opakapaka (4.4 against 1.4 GB).
.opal_message_memory <- function(object, limit = 4) {
  n <- length(object$env$random)
  if (!n) return(invisible(NULL))
  operations <- nrow(RTMB::GetTape(object)$data.frame())
  gb <- 3 * .opal_hessian_bytes(operations, n) / 1e9
  if (gb <= limit || gb <= 1.1 * .opal_cache_state$memory_said) return(invisible(NULL))
  kept <- .opal_cache_limit()
  .opal_cache_state$memory_said <- gb
  .opal_inform("memory_estimate", sprintf(paste(
    "The option opal.save_memory is FALSE: with its %d random effects a fit of this model will need",
    "about %s GB of memory, and several starts, profiles and grids more%s. Each R process needs its",
    "own. options(opal.save_memory = TRUE) saves most of it."), n, format(signif(gb, 2)),
    if (kept == 0) "" else paste(", since the session keeps", if (is.infinite(kept)) {
      "every built model"
    } else {
      paste("up to", kept, if (kept == 1) "built model" else "built models")
    })))
}

# opal_update() -------------------------------------------------------------------------

# What changes the model has to be changed in the configuration, whose tables would else no
# longer describe it (R6). The advice for each refused argument of opal_update().
.opal_update_refused <- c(
  data = "make the configuration again with opal_config()",
  parameters = "change values with parameter_values(init = )",
  map = "choose what is estimated with parameter_values(estimate = )",
  random = "set the column `random` of `cfg$parameters`",
  bounds = "set bounds with parameter_values(lower = , upper = )",
  priors = "set priors with priors()",
  lambdas = "set weights with weights()")

# Another start needs no other model, and parameter_values() can give one: the default priors of
# the default preset are centred on the starting values.
.opal_update_start_advice <- paste(
  " Only to start a fit elsewhere, use opal_fit(x, start = ), with a vector like",
  "opal_rtmb(x)$par: the model stays the same. Under the default preset,",
  "parameter_values(init = ) also moves the default prior of the parameter, which is another",
  "model.")

# `supplied`: the names of the arguments given, also those given as NULL.
.opal_update_check_v7 <- function(supplied, x) {
  refused <- intersect(names(.opal_update_refused), supplied)
  if (!length(refused)) return(invisible())
  condition <- .opal_condition("update_configured", sprintf(paste(
    "opal_update(): %s cannot be changed on an object of the new engine: its configuration",
    "would no longer describe the model. Instead, %s. Then run opal_setup() again",
    "and make a new object with opal_obj().%s%s"), .opal_enumerate(paste0("`", refused, "`"), 10L),
    .opal_enumerate(.opal_update_refused[refused], 10L),
    if ("parameters" %in% refused) .opal_update_start_advice else "",
    .opal_point_advice(x)))
  condition$argument <- refused
  stop(condition)
}
