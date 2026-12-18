# Engine slots of selectivity rows written in natural units (#337), for tests
# that evaluate the engine's curves at a configuration's starts.
sel_engine <- function(cfg, rows) {
  ctx <- .opal_sel_context(cfg, rows)
  .opal_sel_to_engine(rows$init, ctx$kind, ctx$mu, ctx$s)
}
