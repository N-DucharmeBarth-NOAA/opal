# Regenerate tests/testthat/_fixtures/hash-portability.rds. Run from the
# repository root under R <= 4.5 (the fixture checks that a payload written
# there hashes equally under R >= 4.6; see .opal_obj_canonical()).
pkgload::load_all()
stopifnot(getRversion() < "4.6.0")
# Loaded from the package data, the names of this data frame carry the
# growable bit, which R <= 4.5 serializes; do not copy or subset it.
cpue <- io_yft_data$cpue_data
payload <- list(cpue = cpue, matrix = matrix(1:6, 2), factor = factor(c("x", "y")),
                null = NULL, nested = list(cpue = cpue))
stopifnot(!identical(.opal_obj_hash(payload), .opal_obj_hash(payload, legacy = TRUE)))
saveRDS(list(
  payload = payload,
  checksum = .opal_obj_hash(payload),
  legacy_checksum = .opal_obj_hash(payload, legacy = TRUE),
  r_version = as.character(getRversion())
), "tests/testthat/_fixtures/hash-portability.rds", version = 3)
