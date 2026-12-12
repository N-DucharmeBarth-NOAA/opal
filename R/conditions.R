# Classed conditions for the configuration interface (#238) --------------------

# Every message of the setup-message catalogue (dev/CONFIG-SPEC.md section 9)
# is raised with its id as a class, `opal_<id>`, plus `opal_condition`, so
# callers and tests can catch one message by id. The id is also stored in
# the condition as `id`. Text is in the user's terms: tables, rows, fleets
# and indices, never array positions.

.opal_condition <- function(id, text, kind = c("error", "warning", "message")) {
  kind <- match.arg(kind)
  if (kind == "message" && !grepl("\n$", text)) text <- paste0(text, "\n")
  structure(list(message = text, call = NULL, id = id),
            class = c(paste0("opal_", id), "opal_condition", kind, "condition"))
}

.opal_abort <- function(id, text) stop(.opal_condition(id, text, "error"))

.opal_warn <- function(id, text) warning(.opal_condition(id, text, "warning"))

.opal_inform <- function(id, text) message(.opal_condition(id, text, "message"))

# A short list of values for a message: "a, b and c", or the first `max`
# values and how many more. `quote` puts single quotes around each value;
# `conjunction` joins the last value ("or" for a list of options).
.opal_enumerate <- function(x, max = 5L, quote = FALSE, conjunction = "and") {
  x <- unique(as.character(x))
  n <- length(x)
  if (n == 0L) return("")
  if (quote) x <- paste0("'", x, "'")
  if (n == 1L) return(x)
  if (n > max) return(paste0(paste(x[seq_len(max)], collapse = ", "),
                             " ", conjunction, " ", n - max, " more"))
  paste0(paste(x[-n], collapse = ", "), " ", conjunction, " ", x[n])
}
