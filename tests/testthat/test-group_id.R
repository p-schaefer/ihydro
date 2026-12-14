# The IDs of unnested catchment groups (unn_group) come from the group's
# links: reproducible, and the user's random number stream is not touched.

test_that(".group_id() depends on the members only, not their order", {
  id <- ihydro:::.group_id(c("12.1", "3", "40"))
  expect_identical(id, ihydro:::.group_id(c("40", "12.1", "3")))
  expect_identical(id, ihydro:::.group_id(c(3, "40", "12.1", "3")))
  expect_match(id, "^[a-p]{12}$") # letters only: never read back as a number
})

test_that(".group_id() gives other members another ID", {
  expect_false(identical(
    ihydro:::.group_id(c("12.1", "3")),
    ihydro:::.group_id(c("12.10", "3")) # link IDs are text: 12.1 is not 12.10
  ))
  expect_false(identical(
    ihydro:::.group_id(c("1", "2")),
    ihydro:::.group_id(c("1", "2", "3"))
  ))
})

test_that(".group_id() is stable across versions and platforms", {
  # A change here renames the weight layers (<scheme>_unn_group<id>), so weight
  # files made before would no longer be found: change it only on purpose.
  expect_identical(ihydro:::.group_id(c("1", "2", "3")), "bclhfgicjcgm")
})

test_that(".group_id() leaves the random number stream alone", {
  set.seed(42)
  before <- .Random.seed
  ihydro:::.group_id(c("1", "2"))
  expect_identical(.Random.seed, before)
})

test_that("unnesting a network twice gives the same groups and IDs", {
  fx <- .site_network_fixture()
  first <- ihydro:::.unnest_catchments(fx$hydro)
  set.seed(1)
  before <- .Random.seed
  second <- ihydro:::.unnest_catchments(fx$hydro)
  expect_identical(.Random.seed, before)
  expect_identical(second, first)
  expect_true(all(grepl("^[a-p]{12}$", first$unn_group)))
  # each ID is the hash of its group's links
  by_group <- split(first$link_id, first$unn_group)
  expect_identical(
    vapply(by_group, ihydro:::.group_id, character(1), USE.NAMES = FALSE),
    names(by_group)
  )
  # and the stored table holds the same
  stored <- ihydro::read_ihydro(fx$hydro, "unnest_catchment")
  expect_setequal(paste(stored$link_id, stored$unn_group), paste(first$link_id, first$unn_group))
})
