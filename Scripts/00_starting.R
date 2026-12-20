

install.packages("devtools")
install.packages("roxygen2")

devtools::document()
devtools::check()

unlink("man/hello.Rd")

usethis::use_build_ignore("Scripts")

devtools::document()
devtools::check()

usethis::use_data_raw("example_data")

usethis::use_vignette("haldaneR_workflow")

devtools::build_vignettes()
devtools::document()
devtools::check()


usethis::use_readme_md()
