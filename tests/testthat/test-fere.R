###### 1. Grouped Data Preparation Tests ####

###### 1.1. Shared FE/RE Test Data ####

make_fere_data = function() {

    set.seed(2026)

    dat = expand.grid(
        firm = 1:12,
        year = 2020:2024,
        employee = 1:3
    )

    dat = dat[
        order(dat$firm, dat$year, dat$employee),
    ]

    row.names(dat) = NULL

    n = nrow(dat)

    dat$x1 = rnorm(n)
    dat$x2 = rnorm(n)
    dat$w = runif(n, 0.5, 2)

    firm_effect = rnorm(12)

    dat$y =
        1 +
        0.7 * dat$x1 -
        0.3 * dat$x2 +
        firm_effect[dat$firm] +
        rnorm(n)

    dat
}


###### 1.2. Single-Way and Multi-Way Grouping ####

testthat::test_that(
    "FE/RE preparation supports multiple grouping dimensions",
    {

        dat = make_fere_data()

        for (effects in list(
            "firm",
            c("firm", "year"),
            c("firm", "year", "employee")
        )) {

            prepared = .econ_fere_prepare(
                y ~ x1 + x2,
                data = dat,
                effects = effects
            )

            testthat::expect_equal(prepared$nobs, 180L)

            testthat::expect_identical(
                names(prepared$group_codes),
                effects
            )

            testthat::expect_equal(
                length(prepared$n_groups),
                length(effects)
            )

            testthat::expect_false(prepared$panel)
        }
    }
)


###### 1.3. Panel Structure and Balance ####

testthat::test_that(
    "Explicit panel structure matches plm",
    {

        dat = make_fere_data()

        dat = dat[
            dat$employee == 1L,
        ]

        row.names(dat) = NULL

        prepared = .econ_fere_prepare(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            panel_id = "firm",
            time = "year"
        )

        testthat::expect_true(prepared$panel)
        testthat::expect_true(prepared$panel_info$balanced)
        testthat::expect_equal(prepared$nobs, 60L)

        reference = plm::pdata.frame(
            dat,
            index = c("firm", "year")
        )

        testthat::expect_identical(
            prepared$panel_info$balanced,
            plm::is.pbalanced(reference)
        )

        reduced = dat[-c(3, 15, 27), ]

        prepared_reduced = .econ_fere_prepare(
            y ~ x1 + x2,
            data = reduced,
            effects = "firm",
            panel_id = "firm",
            time = "year"
        )

        testthat::expect_false(
            prepared_reduced$panel_info$balanced
        )

        testthat::expect_equal(
            prepared_reduced$nobs,
            57L
        )
    }
)


###### 1.4. Duplicate Index Handling ####

testthat::test_that(
    "Repeated group-time observations are allowed unless panel declared",
    {

        dat = make_fere_data()

        grouped = .econ_fere_prepare(
            y ~ x1,
            data = dat,
            effects = c("firm", "year"),
            time = "year"
        )

        testthat::expect_equal(
            grouped$nobs,
            180L
        )

        testthat::expect_error(
            .econ_fere_prepare(
                y ~ x1,
                data = dat,
                effects = "firm",
                panel_id = "firm",
                time = "year"
            ),
            "Duplicate panel_id-time"
        )
    }
)


###### 1.5. Missing Data and Index Alignment ####

testthat::test_that(
    "FE/RE preparation aligns missing values correctly",
    {

        dat = make_fere_data()

        dat$firm[5] = NA
        dat$x1[8] = NA
        dat$y[15] = NA

        prepared = .econ_fere_prepare(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        testthat::expect_equal(prepared$nobs, 177L)

        testthat::expect_identical(
            prepared$omitted,
            c(5L, 8L, 15L)
        )

        testthat::expect_false(anyNA(prepared$index))
        testthat::expect_false(anyNA(prepared$X))
        testthat::expect_false(anyNA(prepared$y))

        testthat::expect_identical(
            unname(prepared$y),
            unname(dat$y[prepared$used])
        )
    }
)


###### 1.6. Weights and Subsets ####

testthat::test_that(
    "FE/RE preparation preserves estimation weights",
    {

        dat = make_fere_data()

        prepared = .econ_fere_prepare(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights_expr = quote(w),
            subset_expr = quote(year >= 2023)
        )

        selected = dat$year >= 2023

        testthat::expect_equal(prepared$nobs, 72L)

        testthat::expect_equal(
            unname(prepared$weights),
            unname(dat$w[selected])
        )

        testthat::expect_equal(
            nrow(prepared$X),
            length(prepared$weights)
        )
    }
)


###### 1.7. Invalid Grouping Specifications ####

testthat::test_that(
    "FE/RE preparation rejects invalid identifiers",
    {

        dat = make_fere_data()

        testthat::expect_error(
            .econ_fere_prepare(
                y ~ x1,
                data = dat,
                effects = "unknown"
            ),
            "'effects'"
        )

        testthat::expect_error(
            .econ_fere_prepare(
                y ~ x1,
                data = dat,
                effects = c("firm", "firm")
            ),
            "'effects'"
        )

        testthat::expect_error(
            .econ_fere_prepare(
                y ~ x1,
                data = dat,
                effects = "firm",
                panel_id = "firm"
            ),
            "requires a 'time'"
        )

        dat$firm = NA_integer_

        testthat::expect_error(
            .econ_fere_prepare(
                y ~ x1,
                data = dat,
                effects = "firm"
            ),
            "No complete observations"
        )
    }
)


###### 1.8. Missing Data Action ####

testthat::test_that(
    "FE/RE preparation respects na.fail",
    {

        dat = make_fere_data()
        dat$firm[1] = NA

        testthat::expect_error(
            .econ_fere_prepare(
                y ~ x1,
                data = dat,
                effects = "firm",
                na.action = stats::na.fail
            ),
            "Missing values"
        )
    }
)