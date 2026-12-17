# minitails 0.0.1

* Initial commit of minitails.
* Provides a lightweight alternative to ninetails without the
  machine learning component.

## Bug fixes

* minitails no longer needs ninetails installed. `merge_nonA_tables()`,
  `reclassify_ninetails_data()` and `plot_panel_characteristics()` called
  ninetails functions, and `correct_residue_data()` loaded the built-in
  whitelists from the ninetails installation. The whitelists now ship with
  minitails (`inst/extdata/whitelists`).
* `read_class_single()` and `read_class_multiple()` work again. They called
  `correct_labels()`, which was missing from the package.
* `plot_tail_distribution(value_to_show = "mode")` works again. It called
  `get_mode()`, which was missing from the package.
* `plot_panel_characteristics()` error messages no longer end with "FALSE"
  (`.call` typo).
* DESCRIPTION declares all packages used in `Imports`, so minitails installs
  and passes `R CMD check` on a clean library.

## Tests

* Unit tests (testthat 3e) cover all exported functions and internal helpers.
  Fixtures are small in-memory data frames (`tests/testthat/helper-fixtures.R`),
  no external files needed.
