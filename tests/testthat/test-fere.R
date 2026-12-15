#### 1. Grouped Data Preparation Tests ####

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


#### 2. Single-Way Linear Fixed Effects Tests ####

###### 2.1. Comparison With Dummy-Variable OLS ####

testthat::test_that(
    "Single-way FE matches dummy-variable OLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            model = "lm",
            estimator = "fe"
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        variables = c("x1", "x2")

        testthat::expect_s3_class(
            fit,
            "econ_fere"
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            unname(residuals(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            nobs(fit),
            nobs(ref)
        )

        testthat::expect_equal(
            fit$sigma,
            summary(ref)$sigma,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit$df_absorbed,
            length(unique(dat$firm))
        )

        testthat::expect_equal(
            fit$rank_total,
            ref$rank
        )
    }
)

###### 2.2. Balanced Panel Comparison With plm ####

testthat::test_that(
    "Balanced panel FE matches plm",
    {

        dat = make_fere_data()

        dat = dat[
            dat$employee == 1L,
        ]

        row.names(dat) = NULL

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            panel_id = "firm",
            time = "year"
        )

        ref = plm::plm(
            y ~ x1 + x2,
            data = dat,
            index = c("firm", "year"),
            model = "within",
            effect = "individual"
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(vcov(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            unname(as.numeric(residuals(ref))),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_true(
            fit$panel_info$balanced
        )
    }
)

###### 2.3. Unbalanced Panel Comparison With plm ####

testthat::test_that(
    "Unbalanced panel FE matches plm",
    {

        dat = make_fere_data()

        dat = dat[
            dat$employee == 1L,
        ]

        dat = dat[-c(3, 15, 27), ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            panel_id = "firm",
            time = "year"
        )

        ref = plm::plm(
            y ~ x1 + x2,
            data = dat,
            index = c("firm", "year"),
            model = "within",
            effect = "individual"
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(vcov(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_false(
            fit$panel_info$balanced
        )

        testthat::expect_identical(
            fit$used,
            seq_len(nrow(dat))
        )

        testthat::expect_equal(
            nobs(fit),
            nrow(dat)
        )
    }
)

###### 2.4. Comparison With fixest ####

testthat::test_that(
    "Single-way FE coefficients match fixest",
    {

        testthat::skip_if_not_installed("fixest")

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        ref = fixest::feols(
            y ~ x1 + x2 | firm,
            data = dat,
            vcov = "iid"
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            unname(residuals(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            nobs(fit),
            nobs(ref)
        )
    }
)

###### 2.5. Weighted Fixed Effects ####

testthat::test_that(
    "Weighted FE matches weighted dummy-variable OLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            unname(residuals(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            fit$weights,
            dat$w
        )
    }
)

###### 2.6. Absorbed and Collinear Regressors ####

testthat::test_that(
    "FE correctly identifies absorbed and collinear regressors",
    {

        dat = make_fere_data()

        dat$firm_constant = dat$firm * 2

        dat$x_duplicate = dat$x1 * 2

        fit = econ_fere(
            y ~ x1 + x2 + firm_constant + x_duplicate,
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        variables = c("x1", "x2")

        testthat::expect_true(
            "(Intercept)" %in% fit$absorbed
        )

        testthat::expect_true(
            "firm_constant" %in% fit$absorbed
        )

        testthat::expect_true(
            "x_duplicate" %in% fit$collinear
        )

        testthat::expect_true(
            is.na(coef(fit)[["firm_constant"]])
        )

        testthat::expect_true(
            is.na(coef(fit)[["x_duplicate"]])
        )

        testthat::expect_equal(
            coef(fit)[variables],
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit)[variables, variables],
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_true(
            all(is.na(vcov(fit)["firm_constant", ]))
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            fit$rank,
            2L
        )
    }
)

###### 2.7. Missing Values and Subsetting ####

testthat::test_that(
    "FE preserves estimation samples with weights and subsets",
    {

        dat = make_fere_data()

        dat$x1[7] = NA

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            subset = year >= 2021
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w,
            subset = year >= 2021
        )

        expected_used = which(
            dat$year >= 2021 &
                complete.cases(
                    dat[, c("y", "x1", "x2", "w")]
                )
        )

        testthat::expect_identical(
            fit$used,
            expected_used
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref)[c("x1", "x2")],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            nobs(fit),
            nobs(ref)
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )
    }
)

###### 2.8. Zero Observation Weights ####

testthat::test_that(
    "FE handles zero weights within positive-weight groups",
    {

        dat = make_fere_data()

        dat$w[c(1, 5, 20)] = 0

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            nobs(fit),
            nobs(ref)
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            fit$nobs_total,
            nrow(dat)
        )
    }
)

###### 2.9. Model Offsets ####

testthat::test_that(
    "FE correctly accounts for model offsets",
    {

        dat = make_fere_data()

        dat$offset_value = dat$x2 * 0.3

        fit = econ_fere(
            y ~ x1 + x2 + offset(offset_value),
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm) +
                offset(offset_value),
            data = dat
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref)[c("x1", "x2")],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            unname(residuals(ref)),
            tolerance = 1e-8
        )
    }
)

###### 2.10. Recovery of Group Fixed Effects ####

testthat::test_that(
    "Recovered fixed effects reproduce fitted values",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        reconstructed = as.numeric(
            as.matrix(
                dat[, c("x1", "x2")]
            ) %*%
                coef(fit)
        ) +
            unname(
                fit$fixed.effects[
                    as.character(dat$firm)
                ]
            )

        testthat::expect_equal(
            reconstructed,
            unname(fitted(fit)),
            tolerance = 1e-8
        )

        weighted_residual_sums = rowsum(
            matrix(
                residuals(fit) * dat$w,
                ncol = 1L
            ),
            group = dat$firm
        )

        testthat::expect_equal(
            as.numeric(weighted_residual_sums),
            rep(
                0,
                length(unique(dat$firm))
            ),
            tolerance = 1e-8
        )
    }
)

###### 2.11. Fixed-Effects-Only Models ####

testthat::test_that(
    "FE supports models without estimable slopes",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ 1,
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ factor(firm),
            data = dat
        )

        testthat::expect_length(
            coef(fit),
            0L
        )

        testthat::expect_equal(
            fit$rank,
            0L
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            dim(vcov(fit)),
            c(0L, 0L)
        )
    }
)

###### 2.12. Unsupported Estimator Specifications ####

testthat::test_that(
    "FE/RE rejects estimator combinations not yet implemented",
    {

        dat = make_fere_data()

        testthat::expect_error(
            econ_fere(
                y ~ x1,
                data = dat,
                effects = "firm",
                model = "logit"
            ),
            "Only model"
        )

        testthat::expect_error(
            econ_fere(
                y ~ x1,
                data = dat,
                effects = "firm",
                estimator = "cre"
            ),
            "Only estimators"
        )

        testthat::expect_error(
            econ_fere(
                y ~ x1,
                data = dat,
                effects = "firm",
                vcov = "HC6"
            ),
            "Currently supported covariance"
        )

        testthat::expect_error(
            econ_fere(
                y ~ x1,
                data = dat,
                effects = "firm",
                cluster = firm
            ),
            "not a clustered covariance estimator"
        )
    }
)

###### 2.13. Invalid Group Weights ####

testthat::test_that(
    "FE rejects groups without positive observation weights",
    {

        dat = make_fere_data()

        dat$w[dat$firm == 1L] = 0

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w
            ),
            "positive.*total observation weight"
        )
    }
)


#### 3. Two-Way and Multi-Way Fixed Effects Tests ####

###### 3.1. Two-Way FE Comparison With OLS ####

testthat::test_that(
    "Two-way FE matches dummy-variable OLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year")
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat
        )

        variables = c("x1", "x2")

        testthat::expect_s3_class(
            fit,
            "econ_fere"
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            unname(residuals(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            fit$rank_total,
            ref$rank
        )

        testthat::expect_equal(
            fit$df_absorbed,
            16L
        )

        testthat::expect_equal(
            df.residual(fit),
            162L
        )

        testthat::expect_true(
            fit$within_converged
        )

        testthat::expect_true(
            fit$within_error <= 1e-12
        )
    }
)


###### 3.2. Two-Way Panel FE Comparison With plm ####

testthat::test_that(
    "Two-way panel FE matches plm",
    {

        dat = make_fere_data()

        dat = dat[
            dat$employee == 1L,
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            panel_id = "firm",
            time = "year"
        )

        ref = plm::plm(
            y ~ x1 + x2,
            data = dat,
            index = c("firm", "year"),
            model = "within",
            effect = "twoways"
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(vcov(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_true(
            fit$panel_info$balanced
        )

        testthat::expect_equal(
            nobs(fit),
            60L
        )
    }
)


###### 3.3. Three-Way Fixed Effects ####

testthat::test_that(
    "Three-way FE matches dummy-variable OLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            )
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                factor(employee),
            data = dat
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit$rank_total,
            ref$rank
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            fit$df_absorbed,
            18L
        )

        testthat::expect_identical(
            names(fit$fixed.effects),
            c("firm", "year", "employee")
        )
    }
)


###### 3.4. Weighted and Unbalanced Multi-Way FE ####

testthat::test_that(
    "Weighted unbalanced multi-way FE matches weighted OLS",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3, 15, 28, 47, 81, 102),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            ),
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                factor(employee),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            unname(residuals(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            nobs(fit),
            nrow(dat)
        )

        testthat::expect_identical(
            fit$used,
            seq_len(nrow(dat))
        )

        testthat::expect_true(
            fit$within_converged
        )
    }
)


###### 3.5. Comparison With fixest ####

testthat::test_that(
    "Weighted three-way FE matches fixest",
    {

        testthat::skip_if_not_installed(
            "fixest"
        )

        dat = make_fere_data()

        dat = dat[
            -c(3, 15, 28, 47, 81, 102),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            ),
            weights = w
        )

        ref = fixest::feols(
            y ~ x1 + x2 |
                firm + year + employee,
            data = dat,
            weights = ~w,
            vcov = "iid"
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-7
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-7
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            unname(residuals(ref)),
            tolerance = 1e-7
        )

        testthat::expect_equal(
            nobs(fit),
            nobs(ref)
        )
    }
)


###### 3.6. Nested Fixed Effects ####

testthat::test_that(
    "Nested fixed effects do not inflate absorbed rank",
    {

        dat = make_fere_data()

        dat$region =
            (dat$firm - 1L) %/% 3L + 1L

        fit_two = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year")
        )

        fit_nested = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "region"
            )
        )

        testthat::expect_equal(
            coef(fit_nested),
            coef(fit_two),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit_nested),
            vcov(fit_two),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit_nested$df_absorbed,
            fit_two$df_absorbed
        )

        testthat::expect_equal(
            df.residual(fit_nested),
            df.residual(fit_two)
        )

        testthat::expect_equal(
            unname(fitted(fit_nested)),
            unname(fitted(fit_two)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit_nested$df_absorbed,
            16L
        )
    }
)


###### 3.7. Disconnected Fixed-Effects Structures ####

testthat::test_that(
    "Disconnected fixed effects use the correct absorbed rank",
    {

        dat = make_fere_data()

        keep =
            (dat$firm <= 6L & dat$year <= 2021L) |
            (dat$firm > 6L & dat$year >= 2022L)

        dat = dat[keep, ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year")
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit$df_absorbed,
            15L
        )

        testthat::expect_equal(
            fit$rank_total,
            ref$rank
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )
    }
)


###### 3.8. Absorbed Multi-Way Regressors ####

testthat::test_that(
    "Multi-way FE identifies jointly absorbed regressors",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3, 15, 28, 47, 81, 102),
        ]

        dat$firm_constant = dat$firm * 2

        dat$year_constant = dat$year - 2020

        dat$joint_constant =
            dat$firm_constant +
            dat$year_constant

        fit = econ_fere(
            y ~ x1 + x2 +
                firm_constant +
                year_constant +
                joint_constant,
            data = dat,
            effects = c("firm", "year"),
            weights = w
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w
        )

        absorbed_variables = c(
            "firm_constant",
            "year_constant",
            "joint_constant"
        )

        variables = c("x1", "x2")

        testthat::expect_true(
            all(
                absorbed_variables %in%
                    fit$absorbed
            )
        )

        testthat::expect_true(
            all(
                is.na(
                    coef(fit)[absorbed_variables]
                )
            )
        )

        testthat::expect_equal(
            coef(fit)[variables],
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit)[variables, variables],
            vcov(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )
    }
)


###### 3.9. Recovery of Multi-Way Fixed Effects ####

testthat::test_that(
    "Multi-way fixed effects reproduce fitted values",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3, 15, 28, 47),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            ),
            weights = w
        )

        fe_contribution = Reduce(
            "+",
            lapply(
                fit$effects,
                function(name) {

                    unname(
                        fit$fixed.effects[[name]][
                            as.character(dat[[name]])
                        ]
                    )
                }
            )
        )

        reconstructed = as.numeric(
            as.matrix(
                dat[, c("x1", "x2")]
            ) %*%
                coef(fit)
        ) + fe_contribution

        testthat::expect_equal(
            reconstructed,
            unname(fitted(fit)),
            tolerance = 1e-8
        )

        for (name in fit$effects) {

            weighted_residual_sums = rowsum(
                matrix(
                    residuals(fit) * dat$w,
                    ncol = 1L
                ),
                group = dat[[name]]
            )

            testthat::expect_equal(
                as.numeric(weighted_residual_sums),
                rep(
                    0,
                    length(unique(dat[[name]]))
                ),
                tolerance = 1e-8
            )
        }
    }
)


###### 3.10. Multi-Way FE With Zero Weights ####

testthat::test_that(
    "Multi-way FE matches weighted OLS with zero weights",
    {

        dat = make_fere_data()

        dat$w[c(1, 5, 20, 45)] = 0

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            nobs(fit),
            nobs(ref)
        )

        testthat::expect_equal(
            fit$nobs_total,
            nrow(dat)
        )
    }
)


###### 3.11. Multi-Way Fixed-Effects-Only Models ####

testthat::test_that(
    "Multi-way FE supports models without estimable slopes",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ 1,
            data = dat,
            effects = c("firm", "year")
        )

        ref = stats::lm(
            y ~ factor(firm) +
                factor(year),
            data = dat
        )

        testthat::expect_length(
            coef(fit),
            0L
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            fit$df_absorbed,
            16L
        )

        testthat::expect_equal(
            dim(vcov(fit)),
            c(0L, 0L)
        )
    }
)


###### 3.12. Multi-Way Convergence Validation ####

testthat::test_that(
    "Multi-way FE reports non-convergence",
    {

        dat = make_fere_data()

        prepared = .econ_fere_prepare(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year")
        )

        testthat::expect_error(
            .econ_fere_within_multi(
                prepared = prepared,
                max_iter = 1L
            ),
            "did not converge"
        )

        transformed = .econ_fere_within_multi(
            prepared = prepared
        )

        testthat::expect_true(
            transformed$converged
        )

        testthat::expect_true(
            transformed$max_error <= 1e-12
        )

        testthat::expect_true(
            transformed$iterations >= 1L
        )
    }
)


###### 3.13. Invalid Multi-Way Group Weights ####

testthat::test_that(
    "Multi-way FE rejects zero-weight groups",
    {

        dat = make_fere_data()

        dat$w[dat$year == 2020L] = 0

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w
            ),
            "positive.*total observation weight"
        )
    }
)


###### 3.14. Absorbed Rank Comparison ####

testthat::test_that(
    "Scalable absorbed rank matches dense QR",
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

            group_codes = prepared$group_codes

            D = do.call(
                cbind,
                lapply(
                    group_codes,
                    function(g) {

                        outer(
                            g,
                            seq_len(max(g)),
                            FUN = "=="
                        ) * 1
                    }
                )
            )

            reference_rank = qr(
                D,
                tol = 1e-10,
                LAPACK = FALSE
            )$rank

            absorbed_rank = .econ_fere_absorbed_rank(
                group_codes = group_codes,
                positive = prepared$weights > 0
            )

            testthat::expect_equal(
                absorbed_rank,
                reference_rank
            )
        }
    }
)


#### 4. High-Dimensional Fixed Effects Tests ####

###### 4.1. Graph-Based Two-Way Rank ####

testthat::test_that(
    "Graph-based rank handles connected and disconnected groups",
    {

        connected = list(
            firm = c(1L, 1L, 2L, 2L),
            year = c(1L, 2L, 1L, 2L)
        )

        disconnected = list(
            firm = c(1L, 1L, 2L, 2L, 3L),
            year = c(1L, 2L, 1L, 2L, 3L)
        )

        testthat::expect_equal(
            .econ_fere_absorbed_rank(
                group_codes = connected,
                positive = rep(TRUE, 4L)
            ),
            3L
        )

        testthat::expect_equal(
            .econ_fere_absorbed_rank(
                group_codes = disconnected,
                positive = rep(TRUE, 5L)
            ),
            4L
        )
    }
)


###### 4.2. Positive-Weight Graph Connectivity ####

testthat::test_that(
    "Zero-weight observations do not connect fixed effects",
    {

        group_codes = list(
            firm = c(1L, 1L, 2L),
            year = c(1L, 2L, 2L)
        )

        testthat::expect_equal(
            .econ_fere_absorbed_rank(
                group_codes = group_codes,
                positive = c(TRUE, TRUE, TRUE)
            ),
            3L
        )

        testthat::expect_equal(
            .econ_fere_absorbed_rank(
                group_codes = group_codes,
                positive = c(TRUE, FALSE, TRUE)
            ),
            2L
        )
    }
)


###### 4.3. Nonconsecutive Active Group Codes ####

testthat::test_that(
    "Absorbed rank correctly recodes active groups",
    {

        group_codes = list(
            firm = c(1L, 2L, 3L, 3L),
            year = c(1L, 1L, 1L, 2L)
        )

        positive = c(
            TRUE,
            FALSE,
            TRUE,
            TRUE
        )

        testthat::expect_equal(
            .econ_fere_absorbed_rank(
                group_codes = group_codes,
                positive = positive
            ),
            3L
        )
    }
)


###### 4.4. Sparse Indicator Matrix Construction ####

testthat::test_that(
    "Multi-way indicators are stored sparsely",
    {

        dat = make_fere_data()

        prepared = .econ_fere_prepare(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            )
        )

        D = .econ_fere_sparse_indicators(
            group_codes = prepared$group_codes,
            group_counts = prepared$n_groups
        )

        testthat::expect_s4_class(
            D,
            "sparseMatrix"
        )

        testthat::expect_equal(
            nrow(D),
            nrow(dat)
        )

        testthat::expect_equal(
            ncol(D),
            sum(prepared$n_groups)
        )

        testthat::expect_equal(
            Matrix::nnzero(D),
            nrow(dat) * 3L
        )

        testthat::expect_equal(
            as.numeric(Matrix::rowSums(D)),
            rep(3, nrow(dat))
        )

        testthat::expect_equal(
            .econ_fere_absorbed_rank(
                group_codes = prepared$group_codes,
                positive = prepared$weights > 0
            ),
            18L
        )
    }
)


###### 4.5. Sparse Rank With Nested Effects ####

testthat::test_that(
    "Sparse rank accounts for nested fixed effects",
    {

        dat = make_fere_data()

        dat$region =
            (dat$firm - 1L) %/% 3L + 1L

        prepared = .econ_fere_prepare(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "region"
            )
        )

        D = .econ_fere_sparse_indicators(
            group_codes = prepared$group_codes,
            group_counts = prepared$n_groups
        )

        dense_rank = qr(
            as.matrix(D),
            tol = 1e-10,
            LAPACK = FALSE
        )$rank

        sparse_rank = .econ_fere_absorbed_rank(
            group_codes = prepared$group_codes,
            positive = prepared$weights > 0
        )

        testthat::expect_equal(
            sparse_rank,
            dense_rank
        )

        testthat::expect_equal(
            sparse_rank,
            16L
        )
    }
)


###### 4.6. Wide Sparse Indicator Matrices ####

testthat::test_that(
    "Sparse absorbed rank supports more groups than observations",
    {

        group_codes = list(
            firm = c(1L, 1L, 2L, 2L),
            year = c(1L, 2L, 1L, 2L),
            individual = seq_len(4L)
        )

        absorbed_rank = .econ_fere_absorbed_rank(
            group_codes = group_codes,
            positive = rep(TRUE, 4L)
        )

        testthat::expect_equal(
            absorbed_rank,
            4L
        )
    }
)


###### 4.7. Singleton Groups ####

testthat::test_that(
    "Singleton groups match the dummy-variable OLS reference",
    {

        dat = make_fere_data()

        singleton = dat[1L, , drop = FALSE]

        singleton$firm = 999L

        extended = rbind(
            dat,
            singleton
        )

        fit = econ_fere(
            y ~ x1 + x2,
            data = extended,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = extended
        )

        original_fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            coef(fit),
            coef(original_fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(original_fit)
        )

        testthat::expect_equal(
            unname(tail(residuals(fit), 1L)),
            0,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit$df_absorbed,
            original_fit$df_absorbed + 1L
        )

        testthat::expect_equal(
            nobs(fit),
            nrow(extended)
        )
    }
)


###### 4.8. Multi-Way Singleton Groups ####

testthat::test_that(
    "Multi-way FE correctly retains singleton observations",
    {

        dat = make_fere_data()

        singleton = dat[1L, , drop = FALSE]

        singleton$firm = 999L

        extended = rbind(
            dat,
            singleton
        )

        fit = econ_fere(
            y ~ x1 + x2,
            data = extended,
            effects = c("firm", "year")
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = extended
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref)[variables, variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            unname(tail(residuals(fit), 1L)),
            0,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            nobs(fit),
            nrow(extended)
        )
    }
)


###### 4.9. High-Dimensional Two-Way Fixed Effects ####

testthat::test_that(
    "High-dimensional two-way FE matches fixest",
    {

        testthat::skip_if_not_installed(
            "fixest"
        )

        set.seed(2026)

        n_firms = 1500L
        n_years = 5L

        dat = expand.grid(
            firm = seq_len(n_firms),
            year = seq_len(n_years)
        )

        n = nrow(dat)

        dat$x1 = rnorm(n)
        dat$x2 = rnorm(n)

        firm_effect = rnorm(n_firms)
        year_effect = rnorm(n_years)

        dat$y =
            1 +
            0.8 * dat$x1 -
            0.4 * dat$x2 +
            firm_effect[dat$firm] +
            year_effect[dat$year] +
            rnorm(n)

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year")
        )

        ref = fixest::feols(
            y ~ x1 + x2 | firm + year,
            data = dat,
            vcov = "iid"
        )

        # This specification exceeds the former
        # five-million-element dense rank limit.

        dense_cells =
            as.double(n) *
            (n_firms + n_years)

        testthat::expect_true(
            dense_cells > 5e6
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-7
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(vcov(ref)),
            tolerance = 1e-7,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-7
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            unname(residuals(ref)),
            tolerance = 1e-7
        )

        testthat::expect_equal(
            fit$df_absorbed,
            n_firms + n_years - 1L
        )

        testthat::expect_equal(
            df.residual(fit),
            n - n_firms - n_years + 1L - 2L
        )

        testthat::expect_equal(
            nobs(fit),
            n
        )

        testthat::expect_true(
            fit$within_converged
        )
    }
)


###### 4.10. High-Dimensional Three-Way Fixed Effects ####

testthat::test_that(
    "High-dimensional three-way FE matches fixest",
    {

        testthat::skip_if_not_installed(
            "fixest"
        )

        set.seed(2026)

        n_firms = 500L
        n_years = 4L
        n_departments = 3L

        dat = expand.grid(
            firm = seq_len(n_firms),
            year = seq_len(n_years),
            department = seq_len(n_departments)
        )

        n = nrow(dat)

        dat$x1 = rnorm(n)
        dat$x2 = rnorm(n)
        dat$w = runif(n, 0.5, 2)

        firm_effect = rnorm(n_firms)
        year_effect = rnorm(n_years)
        department_effect = rnorm(n_departments)

        dat$y =
            1 +
            0.8 * dat$x1 -
            0.4 * dat$x2 +
            firm_effect[dat$firm] +
            year_effect[dat$year] +
            department_effect[dat$department] +
            rnorm(n)

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "department"
            ),
            weights = w
        )

        ref = fixest::feols(
            y ~ x1 + x2 |
                firm + year + department,
            data = dat,
            weights = ~w,
            vcov = "iid"
        )

        expected_rank =
            n_firms +
            n_years +
            n_departments - 2L

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-7
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(vcov(ref)),
            tolerance = 1e-7,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)),
            tolerance = 1e-7
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            unname(residuals(ref)),
            tolerance = 1e-7
        )

        testthat::expect_equal(
            fit$df_absorbed,
            expected_rank
        )

        testthat::expect_equal(
            df.residual(fit),
            n - expected_rank - 2L
        )

        testthat::expect_equal(
            nobs(fit),
            n
        )

        testthat::expect_true(
            fit$within_converged
        )
    }
)


#### 5. Linear Random Effects Tests ####

###### 5.1. Random-Effects Test Data ####

make_fere_re_data = function() {

    set.seed(2026)

    n_groups = 80L
    n_periods = 6L

    dat = expand.grid(
        year = 2020:2025,
        firm = seq_len(n_groups)
    )

    n = nrow(dat)

    dat$x1 = rnorm(n)
    dat$x2 = rnorm(n)

    group_covariate = rnorm(n_groups)

    group_effect = rnorm(
        n_groups,
        sd = 1.5
    )

    dat$z = group_covariate[dat$firm]

    dat$y =
        1.5 +
        0.8 * dat$x1 -
        0.4 * dat$x2 +
        0.6 * dat$z +
        group_effect[dat$firm] +
        rnorm(n)

    dat
}

###### 5.2. Balanced Panel Comparison With plm ####

testthat::test_that(
    "Balanced random effects match plm Swamy-Arora",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            panel_id = "firm",
            time = "year",
            model = "lm",
            estimator = "re"
        )

        ref = plm::plm(
            y ~ x1 + x2,
            data = dat,
            index = c("firm", "year"),
            model = "random",
            effect = "individual",
            random.method = "swar",
            random.dfcor = 3
        )

        ref_components = plm::ercomp(ref)

        testthat::expect_s3_class(
            fit,
            "econ_fere"
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(vcov(ref)),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            fit$variance.components,
            ref_components$sigma2,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fit$theta),
            rep(
                unname(ref_components$theta),
                nrow(dat)
            ),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            nobs(fit),
            nobs(ref)
        )

        testthat::expect_true(
            fit$panel_info$balanced
        )

        testthat::expect_equal(
            fit$estimator,
            "re"
        )

        testthat::expect_equal(
            fit$random.method,
            "swar"
        )
    }
)

###### 5.3. Unbalanced Panel Comparison With plm ####

testthat::test_that(
    "Unbalanced random effects match plm Swamy-Arora",
    {

        dat = make_fere_re_data()

        dat = dat[
            -seq.int(
                from = 3L,
                to = nrow(dat),
                by = 7L
            ),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            panel_id = "firm",
            time = "year",
            estimator = "re"
        )

        ref = plm::plm(
            y ~ x1 + x2,
            data = dat,
            index = c("firm", "year"),
            model = "random",
            effect = "individual",
            random.method = "swar",
            random.dfcor = 3
        )

        ref_components = plm::ercomp(ref)

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(vcov(ref)),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            fit$variance.components,
            ref_components$sigma2,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fit$theta),
            as.numeric(ref_components$theta),
            tolerance = 1e-8
        )

        testthat::expect_false(
            fit$panel_info$balanced
        )

        testthat::expect_equal(
            nobs(fit),
            nrow(dat)
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_identical(
            fit$used,
            seq_len(nrow(dat))
        )

        testthat::expect_true(
            length(unique(fit$theta)) > 1L
        )
    }
)

###### 5.4. Group-Invariant Regressors ####

testthat::test_that(
    "Random effects retain group-invariant regressors",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        ref = plm::plm(
            y ~ x1 + x2 + z,
            data = dat,
            index = c("firm", "year"),
            model = "random",
            effect = "individual",
            random.method = "swar",
            random.dfcor = 3
        )

        ref_components = plm::ercomp(ref)

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(vcov(ref)),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            fit$variance.components,
            ref_components$sigma2,
            tolerance = 1e-8
        )

        testthat::expect_true(
            is.finite(coef(fit)[["z"]])
        )

        testthat::expect_true(
            is.finite(coef(fit)[["(Intercept)"]])
        )

        testthat::expect_false(
            fit$panel
        )

        testthat::expect_equal(
            fit$df_absorbed,
            0L
        )
    }
)

###### 5.5. Grouped Data Without Panel Metadata ####

testthat::test_that(
    "Random effects do not require a panel declaration",
    {

        dat = make_fere_re_data()

        fit_grouped = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        fit_panel = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            panel_id = "firm",
            time = "year",
            estimator = "re"
        )

        testthat::expect_equal(
            coef(fit_grouped),
            coef(fit_panel),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            vcov(fit_grouped),
            vcov(fit_panel),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            fit_grouped$variance.components,
            fit_panel$variance.components,
            tolerance = 1e-10
        )

        testthat::expect_false(
            fit_grouped$panel
        )

        testthat::expect_true(
            fit_panel$panel
        )

        testthat::expect_null(
            fit_grouped$panel_info
        )
    }
)

###### 5.6. Independent Dense GLS Comparison ####

testthat::test_that(
    "Random-effects FGLS matches direct GLS",
    {

        dat = make_fere_re_data()

        dat = dat[
            dat$firm <= 12L,
        ]

        dat = dat[
            -c(3L, 15L, 27L),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        X = stats::model.matrix(
            y ~ x1 + x2,
            data = dat
        )

        y = dat$y

        N = nrow(dat)

        sigma2_idios =
            fit$variance.components[["idios"]]

        sigma2_id =
            fit$variance.components[["id"]]

        D = outer(
            dat$firm,
            unique(dat$firm),
            FUN = "=="
        ) * 1

        Omega =
            sigma2_idios * diag(N) +
            sigma2_id * tcrossprod(D)

        Omega_X = solve(
            Omega,
            X
        )

        Omega_y = solve(
            Omega,
            y
        )

        reference_coef = as.numeric(
            solve(
                crossprod(X, Omega_X),
                crossprod(X, Omega_y)
            )
        )

        reference_residuals =
            y -
            as.numeric(
                X %*% reference_coef
            )

        reference_scale = as.numeric(
            crossprod(
                reference_residuals,
                solve(
                    Omega,
                    reference_residuals
                )
            )
        ) / (
            N - ncol(X)
        )

        reference_vcov =
            reference_scale *
            solve(
                crossprod(X, Omega_X)
            )

        testthat::expect_equal(
            unname(coef(fit)),
            reference_coef,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(reference_vcov),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            reference_residuals,
            tolerance = 1e-8
        )
    }
)

###### 5.7. Recovery of Random Effects ####

testthat::test_that(
    "Recovered random effects reproduce conditional fitted values",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        X = stats::model.matrix(
            y ~ x1 + x2 + z,
            data = dat
        )

        reference_marginal = as.numeric(
            X %*% coef(fit)
        )

        reference_conditional =
            reference_marginal +
            unname(
                fit$random.effects[
                    as.character(dat$firm)
                ]
            )

        testthat::expect_equal(
            unname(fitted(fit)),
            reference_marginal,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fit$fitted.conditional),
            reference_conditional,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fit$residuals.conditional),
            dat$y - reference_conditional,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(residuals(fit)),
            dat$y - reference_marginal,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            length(fit$random.effects),
            length(unique(dat$firm))
        )

        testthat::expect_true(
            all(fit$theta >= 0 & fit$theta < 1)
        )

        testthat::expect_true(
            fit$rho >= 0 && fit$rho < 1
        )
    }
)

###### 5.8. Zero Random-Effect Variance ####

testthat::test_that(
    "Zero random-effect variance reduces to pooled OLS",
    {

        dat = expand.grid(
            year = seq_len(6L),
            firm = seq_len(30L)
        )

        dat$x1 = rep(
            c(-2, -1, 0, 0, 1, 2),
            times = 30L
        )

        dat$z = dat$firm / 30

        epsilon = rep(
            c(1, -2, 1, 1, -2, 1),
            times = 30L
        )

        dat$y =
            1 +
            0.8 * dat$x1 +
            0.6 * dat$z +
            epsilon

        fit = econ_fere(
            y ~ x1 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        ref = stats::lm(
            y ~ x1 + z,
            data = dat
        )

        testthat::expect_equal(
            fit$variance.components[["id"]],
            0
        )

        testthat::expect_true(
            fit$variance.components.info$sigma2_id_raw < 0
        )

        testthat::expect_equal(
            fit$theta,
            rep(0, nrow(dat))
        )

        testthat::expect_equal(
            fit$rho,
            0
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            unname(fit$random.effects),
            rep(0, 30L)
        )

        testthat::expect_equal(
            fit$fitted.conditional,
            fit$fitted.marginal,
            tolerance = 1e-8
        )
    }
)

###### 5.9. Random Effects With Missing Data and Subsets ####

testthat::test_that(
    "Random effects preserve missing-data and subset alignment",
    {

        dat = make_fere_re_data()

        dat$x1[c(8L, 15L, 37L)] = NA

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            estimator = "re",
            subset = year >= 2022
        )

        expected_used = which(
            dat$year >= 2022 &
                complete.cases(
                    dat[, c("y", "x1", "x2")]
                )
        )

        ref_data = dat[
            expected_used,
        ]

        ref = plm::plm(
            y ~ x1 + x2,
            data = ref_data,
            index = c("firm", "year"),
            model = "random",
            effect = "individual",
            random.method = "swar",
            random.dfcor = 3
        )

        testthat::expect_identical(
            fit$used,
            expected_used
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(vcov(ref)),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            nobs(fit),
            nrow(ref_data)
        )

        testthat::expect_equal(
            length(residuals(fit)),
            nrow(ref_data)
        )
    }
)

###### 5.10. Random Effects With Model Offsets ####

testthat::test_that(
    "Random-effects offsets match an adjusted-response model",
    {

        dat = make_fere_re_data()

        dat$offset_value =
            dat$x2 * 0.25

        dat$adjusted_y =
            dat$y - dat$offset_value

        fit = econ_fere(
            y ~ x1 + x2 +
                offset(offset_value),
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        ref = econ_fere(
            adjusted_y ~ x1 + x2,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit$variance.components,
            ref$variance.components,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(fitted(fit)),
            unname(fitted(ref)) +
                dat$offset_value,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            residuals(fit),
            residuals(ref),
            tolerance = 1e-8
        )
    }
)

###### 5.11. Collinear Random-Effects Regressors ####

testthat::test_that(
    "Random effects preserve collinear coefficient semantics",
    {

        dat = make_fere_re_data()

        dat$x_duplicate =
            2 * dat$x1

        fit = econ_fere(
            y ~ x1 + x2 + x_duplicate,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        variables = c(
            "(Intercept)",
            "x1",
            "x2"
        )

        testthat::expect_true(
            is.na(
                coef(fit)[["x_duplicate"]]
            )
        )

        testthat::expect_equal(
            coef(fit)[variables],
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            vcov(fit)[variables, variables],
            vcov(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit$variance.components,
            ref$variance.components,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_true(
            "x_duplicate" %in% fit$collinear
        )
    }
)

###### 5.12. Random-Intercept-Only Models ####

testthat::test_that(
    "Random effects support intercept-only models",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ 1,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        ###### Calculate Reference Variance Components ####

        N = nrow(dat)

        G = length(unique(dat$firm))

        T = N / G

        group_means = ave(
            dat$y,
            dat$firm,
            FUN = mean
        )

        unique_group_means = as.numeric(
            tapply(
                dat$y,
                dat$firm,
                mean
            )
        )

        grand_mean = mean(dat$y)

        rss_within = sum(
            (dat$y - group_means)^2
        )

        rss_between = T * sum(
            (unique_group_means - grand_mean)^2
        )

        sigma2_idios = rss_within / (N - G)

        sigma2_id = max(
            0,
            (
                rss_between / (G - 1L) -
                    sigma2_idios
            ) / T
        )

        reference_components = c(
            idios = sigma2_idios,
            id = sigma2_id
        )


        ###### Calculate Reference Quasi-Demeaning ####

        reference_theta = 1 - sqrt(
            sigma2_idios /
                (
                    sigma2_idios +
                        T * sigma2_id
                )
        )


        ###### Calculate Reference GLS Regression ####

        reference_data = data.frame(
            y_transformed = dat$y -
                reference_theta * group_means,
            intercept_transformed = rep(
                1 - reference_theta,
                N
            )
        )

        ref = stats::lm(
            y_transformed ~ 0 +
                intercept_transformed,
            data = reference_data
        )


        ###### Validate Random-Effects Results ####

        testthat::expect_equal(
            unname(coef(fit)),
            unname(coef(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(vcov(ref)),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            fit$variance.components,
            reference_components,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit$theta,
            rep(reference_theta, N),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(coef(fit)),
            grand_mean,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit$rank,
            1L
        )

        testthat::expect_equal(
            df.residual(fit),
            N - 1L
        )

        testthat::expect_equal(
            nobs(fit),
            N
        )
    }
)

###### 5.13. Random-Effects Input Validation ####

testthat::test_that(
    "Random effects reject unsupported or unidentified specifications",
    {

        dat = make_fere_re_data()

        dat$w = seq_len(nrow(dat))

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                estimator = "re",
                weights = w
            ),
            "Observation-weighted random effects"
        )

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                estimator = "re"
            ),
            "Only single-way random effects"
        )

        one_group = dat[
            dat$firm == 1L,
        ]

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = one_group,
                effects = "firm",
                estimator = "re"
            ),
            "at least two groups"
        )

        singleton_data = dat[
            dat$year == 2020L,
        ]

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = singleton_data,
                effects = "firm",
                estimator = "re"
            ),
            "require within-group observations"
        )

        dat$group_factor = factor(
            dat$firm
        )

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2 + group_factor,
                data = dat,
                effects = "firm",
                estimator = "re"
            ),
            "Insufficient between degrees of freedom"
        )
    }
)


#### 6. Robust and Clustered Covariance Tests ####

###### 6.1. Single-Way FE HC Covariance ####

testthat::test_that(
    "Single-way FE HC covariance matches dummy-variable OLS",
    {

        dat = make_fere_data()

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        variables = c("x1", "x2")

        for (type in c("HC0", "HC1")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            testthat::expect_equal(
                vcov(fit),
                V_ref[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                coef(fit),
                coef(ref)[variables],
                tolerance = 1e-8
            )

            testthat::expect_identical(
                fit$vcov_type,
                type
            )
        }
    }
)


###### 6.2. Weighted FE HC Covariance ####

testthat::test_that(
    "Weighted FE HC covariance matches weighted OLS",
    {

        dat = make_fere_data()

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c("HC0", "HC1")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            testthat::expect_equal(
                vcov(fit),
                V_ref[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                df.residual(fit),
                df.residual(ref)
            )
        }
    }
)


###### 6.3. Multi-Way FE HC Covariance ####

testthat::test_that(
    "Multi-way FE HC covariance matches weighted OLS",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                factor(employee),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c("HC0", "HC1")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c(
                    "firm",
                    "year",
                    "employee"
                ),
                weights = w,
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            testthat::expect_equal(
                vcov(fit),
                V_ref[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                df.residual(fit),
                df.residual(ref)
            )
        }
    }
)


###### 6.4. HC1 Degrees-of-Freedom Correction ####

testthat::test_that(
    "FE HC1 accounts for absorbed degrees of freedom",
    {

        dat = make_fere_data()

        for (effects in list(
            "firm",
            c("firm", "year"),
            c("firm", "year", "employee")
        )) {

            fit_hc0 = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = effects,
                vcov = "HC0"
            )

            fit_hc1 = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = effects,
                vcov = "HC1"
            )

            correction =
                nobs(fit_hc0) /
                df.residual(fit_hc0)

            testthat::expect_equal(
                vcov(fit_hc1),
                correction * vcov(fit_hc0),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                df.residual(fit_hc0),
                nobs(fit_hc0) -
                    fit_hc0$rank_total
            )
        }
    }
)


###### 6.5. Single-Way FE CR0 Covariance ####

testthat::test_that(
    "Single-way FE CR0 matches clustered dummy-variable OLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR0",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        V_ref = sandwich::vcovCL(
            ref,
            cluster = dat$firm,
            type = "HC0",
            cadjust = FALSE
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            vcov(fit),
            V_ref[variables, variables],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            fit$cluster,
            dat$firm
        )

        testthat::expect_equal(
            fit$n_clusters,
            length(unique(dat$firm))
        )
    }
)


###### 6.6. Weighted Multi-Way FE CR0 Covariance ####

testthat::test_that(
    "Weighted multi-way FE CR0 matches clustered OLS",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w,
            vcov = "CR0",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat,
            weights = w
        )

        V_ref = sandwich::vcovCL(
            ref,
            cluster = dat$firm,
            type = "HC0",
            cadjust = FALSE
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            vcov(fit),
            V_ref[variables, variables],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_equal(
            fit$n_clusters,
            length(unique(dat$firm))
        )
    }
)


###### 6.7. CR0 Comparison With clubSandwich ####

testthat::test_that(
    "FE CR0 matches clubSandwich",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR0",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        V_ref = clubSandwich::vcovCR(
            ref,
            cluster = dat$firm,
            type = "CR0"
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            vcov(fit),
            V_ref[variables, variables],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )
    }
)


###### 6.8. Cluster and Fixed-Effect Dimensions ####

testthat::test_that(
    "Clustering need not coincide with fixed effects",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR0",
            cluster = year
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        V_ref = sandwich::vcovCL(
            ref,
            cluster = dat$year,
            type = "HC0",
            cadjust = FALSE
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            vcov(fit),
            V_ref[variables, variables],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            fit$n_clusters,
            length(unique(dat$year))
        )

        testthat::expect_equal(
            fit$cluster,
            dat$year
        )
    }
)


###### 6.9. Cluster Sample Alignment ####

testthat::test_that(
    "Cluster alignment respects missing values and subsets",
    {

        dat = make_fere_data()

        dat$x1[c(7L, 25L)] = NA

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            subset = year >= 2021,
            vcov = "CR0",
            cluster = firm
        )

        expected_used = which(
            dat$year >= 2021 &
                complete.cases(
                    dat[, c("y", "x1", "x2", "w")]
                )
        )

        reference_data = dat[
            expected_used,
        ]

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = reference_data,
            weights = w
        )

        V_ref = sandwich::vcovCL(
            ref,
            cluster = reference_data$firm,
            type = "HC0",
            cadjust = FALSE
        )

        variables = c("x1", "x2")

        testthat::expect_identical(
            fit$used,
            expected_used
        )

        testthat::expect_equal(
            fit$cluster,
            dat$firm[expected_used]
        )

        testthat::expect_equal(
            vcov(fit),
            V_ref[variables, variables],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )
    }
)


###### 6.10. Zero Observation Weights ####

testthat::test_that(
    "Robust FE covariance excludes zero-weight observations",
    {

        dat = make_fere_data()

        dat$w[c(1L, 5L, 20L)] = 0

        positive_data = dat[
            dat$w > 0,
        ]

        for (type in c("HC0", "HC1", "CR0")) {

            if (type == "CR0") {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    weights = w,
                    vcov = type,
                    cluster = firm
                )

                ref = econ_fere(
                    y ~ x1 + x2,
                    data = positive_data,
                    effects = "firm",
                    weights = w,
                    vcov = type,
                    cluster = firm
                )

            } else {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    weights = w,
                    vcov = type
                )

                ref = econ_fere(
                    y ~ x1 + x2,
                    data = positive_data,
                    effects = "firm",
                    weights = w,
                    vcov = type
                )
            }

            testthat::expect_equal(
                coef(fit),
                coef(ref),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                vcov(fit),
                vcov(ref),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                nobs(fit),
                nobs(ref)
            )
        }
    }
)


###### 6.11. Absorbed and Collinear Coefficients ####

testthat::test_that(
    "Robust FE covariance preserves aliased coefficients",
    {

        dat = make_fere_data()

        dat$firm_constant = dat$firm * 2

        dat$x_duplicate = dat$x1 * 2

        fit = econ_fere(
            y ~ x1 + x2 +
                firm_constant +
                x_duplicate,
            data = dat,
            effects = "firm",
            vcov = "HC1"
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "HC1"
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            vcov(fit)[variables, variables],
            vcov(ref),
            tolerance = 1e-8
        )

        testthat::expect_true(
            all(is.na(
                vcov(fit)["firm_constant", ]
            ))
        )

        testthat::expect_true(
            all(is.na(
                vcov(fit)["x_duplicate", ]
            ))
        )

        testthat::expect_identical(
            rownames(vcov(fit)),
            names(coef(fit))
        )
    }
)


###### 6.12. Random-Effects HC Covariance ####

testthat::test_that(
    "RE HC covariance matches independently transformed OLS",
    {

        dat = make_fere_re_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        classical_fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        sigma2_idios =
            classical_fit$variance.components[["idios"]]

        sigma2_id =
            classical_fit$variance.components[["id"]]

        group_sizes = ave(
            rep(1, nrow(dat)),
            dat$firm,
            FUN = sum
        )

        theta = 1 - sqrt(
            sigma2_idios /
                (
                    sigma2_idios +
                        group_sizes * sigma2_id
                )
        )

        reference_data = data.frame(
            y_star = dat$y -
                theta * ave(dat$y, dat$firm),
            intercept_star = 1 - theta,
            x1_star = dat$x1 -
                theta * ave(dat$x1, dat$firm),
            x2_star = dat$x2 -
                theta * ave(dat$x2, dat$firm),
            z_star = dat$z -
                theta * ave(dat$z, dat$firm)
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1_star +
                x2_star +
                z_star,
            data = reference_data
        )

        for (type in c("HC0", "HC1")) {

            fit = econ_fere(
                y ~ x1 + x2 + z,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            testthat::expect_equal(
                unname(vcov(fit)),
                unname(V_ref),
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                coef(fit),
                coef(classical_fit),
                tolerance = 1e-10
            )
        }
    }
)


###### 6.13. Random-Effects CR0 Comparison With plm ####

testthat::test_that(
    "RE CR0 matches plm Arellano covariance",
    {

        dat = make_fere_re_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            panel_id = "firm",
            time = "year",
            estimator = "re",
            vcov = "CR0",
            cluster = firm
        )

        ref = plm::plm(
            y ~ x1 + x2 + z,
            data = dat,
            index = c("firm", "year"),
            model = "random",
            random.method = "swar",
            random.dfcor = 3
        )

        V_ref = plm::vcovHC(
            ref,
            method = "arellano",
            type = "HC0",
            cluster = "group"
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(vcov(fit)),
            unname(V_ref),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            fit$n_clusters,
            length(unique(dat$firm))
        )
    }
)


###### 6.14. Fixed-Effects-Only Robust Covariance ####

testthat::test_that(
    "Robust covariance supports FE-only models",
    {

        dat = make_fere_data()

        for (type in c("HC0", "HC1")) {

            fit = econ_fere(
                y ~ 1,
                data = dat,
                effects = "firm",
                vcov = type
            )

            testthat::expect_length(
                coef(fit),
                0L
            )

            testthat::expect_equal(
                dim(vcov(fit)),
                c(0L, 0L)
            )
        }
    }
)


###### 6.15. Covariance Specification Validation ####

testthat::test_that(
    "FE/RE validates covariance and clustering specifications",
    {

        dat = make_fere_data()

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR0"
            ),
            "requires a cluster variable"
        )

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "HC0",
                cluster = firm
            ),
            "not a clustered covariance estimator"
        )

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "unknown"
            ),
            "Currently supported covariance"
        )

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR0",
                cluster = c(1L, 2L)
            ),
            "one atomic"
        )

        dat$single_cluster = 1L

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR0",
                cluster = single_cluster
            ),
            "at least two clusters"
        )

        dat$cluster_id = dat$firm

        dat$cluster_id[1L] = NA

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR0",
                cluster = cluster_id
            ),
            "Missing cluster IDs"
        )
    }
)

###### 6.16. Single-Way FE Leverage ####

testthat::test_that(
    "Single-way FE leverage matches dummy-variable OLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        components = .econ_fere_vcov_adapter(
            object = fit
        )

        leverage = .econ_fere_leverage(
            object = fit,
            components = components
        )

        testthat::expect_equal(
            leverage$leverage,
            unname(stats::hatvalues(ref)),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            sum(leverage$leverage),
            fit$rank_total,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            sum(leverage$absorbed),
            fit$df_absorbed,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            sum(leverage$regression),
            fit$rank,
            tolerance = 1e-8
        )

        testthat::expect_true(
            all(
                leverage$leverage >= 0 &
                    leverage$leverage <= 1
            )
        )
    }
)

###### 6.17. Weighted Single-Way FE Leverage ####

testthat::test_that(
    "Weighted FE leverage matches weighted OLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        components = .econ_fere_vcov_adapter(
            object = fit
        )

        leverage = .econ_fere_leverage(
            object = fit,
            components = components
        )

        testthat::expect_equal(
            leverage$leverage,
            unname(stats::hatvalues(ref)),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        reference_absorbed =
            dat$w / ave(
                dat$w,
                dat$firm,
                FUN = sum
            )

        testthat::expect_equal(
            leverage$absorbed,
            reference_absorbed,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            sum(leverage$leverage),
            ref$rank,
            tolerance = 1e-8
        )
    }
)

###### 6.18. Multi-Way FE Leverage ####

testthat::test_that(
    "Multi-way FE leverage matches weighted dummy-variable OLS",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            ),
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                factor(employee),
            data = dat,
            weights = w
        )

        components = .econ_fere_vcov_adapter(
            object = fit
        )

        leverage = .econ_fere_leverage(
            object = fit,
            components = components
        )

        testthat::expect_equal(
            leverage$leverage,
            unname(stats::hatvalues(ref)),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            sum(leverage$absorbed),
            fit$df_absorbed,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            sum(leverage$leverage),
            fit$rank_total,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            sum(leverage$regression),
            fit$rank,
            tolerance = 1e-8
        )
    }
)

###### 6.19. Single-Way FE Adjusted HC Covariance ####

testthat::test_that(
    "Single-way FE adjusted HC covariance matches OLS",
    {

        dat = make_fere_data()

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        variables = c("x1", "x2")

        hc_types = c(
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )

        for (type in hc_types) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            testthat::expect_equal(
                vcov(fit),
                V_ref[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                coef(fit),
                coef(ref)[variables],
                tolerance = 1e-8
            )

            testthat::expect_identical(
                fit$vcov_type,
                type
            )
        }
    }
)

###### 6.20. Weighted FE Adjusted HC Covariance ####

testthat::test_that(
    "Weighted FE adjusted HC covariance matches weighted OLS",
    {

        dat = make_fere_data()

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c(
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            testthat::expect_equal(
                vcov(fit),
                V_ref[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                df.residual(fit),
                df.residual(ref)
            )
        }
    }
)

###### 6.21. Multi-Way FE Adjusted HC Covariance ####

testthat::test_that(
    "Multi-way adjusted HC covariance matches weighted OLS",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        variables = c("x1", "x2")

        specifications = list(
            list(
                effects = c("firm", "year"),
                formula = y ~ x1 + x2 +
                    factor(firm) +
                    factor(year)
            ),
            list(
                effects = c(
                    "firm",
                    "year",
                    "employee"
                ),
                formula = y ~ x1 + x2 +
                    factor(firm) +
                    factor(year) +
                    factor(employee)
            )
        )

        for (specification in specifications) {

            ref = stats::lm(
                formula = specification$formula,
                data = dat,
                weights = w
            )

            for (type in c(
                "HC2",
                "HC3",
                "HC4",
                "HC4m",
                "HC5"
            )) {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = specification$effects,
                    weights = w,
                    vcov = type
                )

                V_ref = sandwich::vcovHC(
                    ref,
                    type = type
                )

                testthat::expect_equal(
                    vcov(fit),
                    V_ref[variables, variables],
                    tolerance = 1e-8,
                    ignore_attr = TRUE
                )
            }
        }
    }
)

###### 6.22. Nested FE Leverage Adjustments ####

testthat::test_that(
    "Redundant nested effects do not change adjusted HC covariance",
    {

        dat = make_fere_data()

        dat$region =
            (dat$firm - 1L) %/% 3L + 1L

        for (type in c(
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c(
                    "firm",
                    "year",
                    "region"
                ),
                weights = w,
                vcov = type
            )

            ref = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type
            )

            testthat::expect_equal(
                vcov(fit),
                vcov(ref),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                fit$rank_total,
                ref$rank_total
            )
        }
    }
)

###### 6.23. Disconnected FE Leverage Adjustments ####

testthat::test_that(
    "Disconnected fixed effects use full-model leverage",
    {

        dat = make_fere_data()

        keep =
            (dat$firm <= 6L & dat$year <= 2021L) |
            (dat$firm > 6L & dat$year >= 2022L)

        dat = dat[keep, ]

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat
        )

        variables = c("x1", "x2")

        for (type in c(
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            testthat::expect_equal(
                vcov(fit),
                V_ref[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )
        }
    }
)

###### 6.24. Random-Effects Leverage ####

testthat::test_that(
    "RE leverage matches the quasi-demeaned regression",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        reference_data = data.frame(
            y_star = fit$y_transformed,
            intercept_star = fit$x_transformed[
                , "(Intercept)"
            ],
            x1_star = fit$x_transformed[, "x1"],
            x2_star = fit$x_transformed[, "x2"],
            z_star = fit$x_transformed[, "z"]
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1_star +
                x2_star +
                z_star,
            data = reference_data
        )

        components = .econ_fere_vcov_adapter(
            object = fit
        )

        leverage = .econ_fere_leverage(
            object = fit,
            components = components
        )

        testthat::expect_equal(
            leverage$leverage,
            unname(stats::hatvalues(ref)),
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            sum(leverage$leverage),
            fit$rank,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            leverage$absorbed,
            rep(0, nrow(dat))
        )
    }
)

###### 6.25. Random-Effects Adjusted HC Covariance ####

testthat::test_that(
    "RE adjusted HC covariance matches transformed OLS",
    {

        dat = make_fere_re_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        classical_fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        sigma2_idios =
            classical_fit$variance.components[["idios"]]

        sigma2_id =
            classical_fit$variance.components[["id"]]

        group_sizes = ave(
            rep(1, nrow(dat)),
            dat$firm,
            FUN = sum
        )

        theta = 1 - sqrt(
            sigma2_idios /
                (
                    sigma2_idios +
                        group_sizes * sigma2_id
                )
        )

        reference_data = data.frame(
            y_star = dat$y -
                theta * ave(dat$y, dat$firm),
            intercept_star = 1 - theta,
            x1_star = dat$x1 -
                theta * ave(dat$x1, dat$firm),
            x2_star = dat$x2 -
                theta * ave(dat$x2, dat$firm),
            z_star = dat$z -
                theta * ave(dat$z, dat$firm)
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1_star +
                x2_star +
                z_star,
            data = reference_data
        )

        for (type in c(
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ x1 + x2 + z,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            testthat::expect_equal(
                unname(vcov(fit)),
                unname(V_ref),
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                coef(fit),
                coef(classical_fit),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                residuals(fit),
                residuals(classical_fit),
                tolerance = 1e-10
            )
        }
    }
)

###### 6.26. Zero Weights and Adjusted HC Covariance ####

testthat::test_that(
    "Adjusted HC covariance excludes zero-weight observations",
    {

        dat = make_fere_data()

        dat$w[c(1L, 5L, 20L)] = 0

        positive_data = dat[
            dat$w > 0,
        ]

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = positive_data,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c(
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            testthat::expect_equal(
                vcov(fit),
                V_ref[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                nobs(fit),
                nrow(positive_data)
            )
        }
    }
)

###### 6.27. Aliased Coefficients and Adjusted HC ####

testthat::test_that(
    "Adjusted HC covariance preserves aliased coefficients",
    {

        dat = make_fere_data()

        dat$firm_constant = dat$firm * 2

        dat$x_duplicate = dat$x1 * 2

        variables = c("x1", "x2")

        for (type in c(
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ x1 + x2 +
                    firm_constant +
                    x_duplicate,
                data = dat,
                effects = "firm",
                vcov = type
            )

            ref = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = type
            )

            testthat::expect_equal(
                vcov(fit)[variables, variables],
                vcov(ref),
                tolerance = 1e-8
            )

            testthat::expect_true(
                all(is.na(
                    vcov(fit)["firm_constant", ]
                ))
            )

            testthat::expect_true(
                all(is.na(
                    vcov(fit)["x_duplicate", ]
                ))
            )

            testthat::expect_identical(
                rownames(vcov(fit)),
                names(coef(fit))
            )
        }
    }
)

###### 6.28. Perfect-Leverage Observations ####

testthat::test_that(
    "Adjusted HC covariance rejects perfect-leverage observations",
    {

        dat = make_fere_data()

        singleton = dat[1L, , drop = FALSE]

        singleton$firm = 999L

        extended = rbind(
            dat,
            singleton
        )

        fit = econ_fere(
            y ~ x1 + x2,
            data = extended,
            effects = "firm",
            vcov = "classical"
        )

        components = .econ_fere_vcov_adapter(
            object = fit
        )

        leverage = .econ_fere_leverage(
            object = fit,
            components = components
        )

        testthat::expect_equal(
            unname(tail(leverage$leverage, 1L)),
            1,
            tolerance = 1e-8
        )

        for (type in c(
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            testthat::expect_error(
                econ_fere(
                    y ~ x1 + x2,
                    data = extended,
                    effects = "firm",
                    vcov = type
                ),
                "leverage near one"
            )

            testthat::expect_error(
                econ_fere(
                    y ~ x1 + x2,
                    data = extended,
                    effects = c("firm", "year"),
                    vcov = type
                ),
                "leverage near one"
            )
        }

        testthat::expect_no_error(
            econ_fere(
                y ~ x1 + x2,
                data = extended,
                effects = "firm",
                vcov = "HC0"
            )
        )

        testthat::expect_no_error(
            econ_fere(
                y ~ x1 + x2,
                data = extended,
                effects = "firm",
                vcov = "HC1"
            )
        )
    }
)

###### 6.29. Multi-Way Leverage Allocation Limit ####

testthat::test_that(
    "Multi-way leverage protects against excessive allocations",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year")
        )

        testthat::expect_error(
            .econ_fere_leverage_multi(
                group_codes = fit$group_codes,
                weights = fit$weights,
                absorbed_rank = fit$df_absorbed,
                max_cells = 1L
            ),
            "dense projection size limit"
        )
    }
)

###### 6.30. FE-Only Adjusted HC Covariance ####

testthat::test_that(
    "Adjusted HC covariance supports models without slopes",
    {

        dat = make_fere_data()

        for (type in c(
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ 1,
                data = dat,
                effects = "firm",
                vcov = type
            )

            testthat::expect_length(
                coef(fit),
                0L
            )

            testthat::expect_equal(
                dim(vcov(fit)),
                c(0L, 0L)
            )
        }
    }
)

###### 6.31. Covariance Selection Preserves Model Estimates ####

testthat::test_that(
    "HC covariance selection does not modify model estimates",
    {

        dat = make_fere_data()

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w,
            vcov = "classical"
        )

        for (type in c(
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type
            )

            testthat::expect_equal(
                coef(fit),
                coef(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fitted(fit),
                fitted(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                residuals(fit),
                residuals(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fit$fixed.effects,
                ref$fixed.effects,
                tolerance = 1e-10
            )
        }
    }
)

###### 6.32. Single-Way FE Cluster Corrections ####

testthat::test_that(
    "FE cluster corrections match dummy-variable OLS",
    {

        dat = make_fere_data()

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        variables = c("x1", "x2")

        for (type in c("CR0", "CR1", "CR1S")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = type,
                cluster = firm
            )

            V_ref = clubSandwich::vcovCR(
                ref,
                cluster = dat$firm,
                type = type
            )

            testthat::expect_equal(
                vcov(fit),
                V_ref[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                coef(fit),
                coef(ref)[variables],
                tolerance = 1e-8
            )

            testthat::expect_identical(
                fit$vcov_type,
                type
            )
        }
    }
)

###### 6.33. Weighted Multi-Way FE Cluster Corrections ####

testthat::test_that(
    "Weighted multi-way FE cluster corrections match WLS",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c("CR0", "CR1", "CR1S")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type,
                cluster = firm
            )

            V_ref = clubSandwich::vcovCR(
                ref,
                cluster = dat$firm,
                type = type
            )

            testthat::expect_equal(
                vcov(fit),
                V_ref[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                df.residual(fit),
                df.residual(ref)
            )

            testthat::expect_equal(
                fit$n_clusters,
                length(unique(dat$firm))
            )
        }
    }
)

###### 6.34. CR1p Full-Rank Correction ####

testthat::test_that(
    "FE CR1p uses the full estimable model rank",
    {

        dat = make_fere_data()

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR1p",
            cluster = cluster_id
        )

        fit_cr0 = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR0",
            cluster = cluster_id
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        V_ref = clubSandwich::vcovCR(
            ref,
            cluster = dat$cluster_id,
            type = "CR1p"
        )

        variables = c("x1", "x2")

        G = length(unique(dat$cluster_id))

        p = ref$rank

        correction =
            G / (G - p)

        testthat::expect_equal(
            vcov(fit),
            V_ref[variables, variables],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            vcov(fit),
            correction * vcov(fit_cr0),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            fit$rank_total,
            p
        )

        testthat::expect_true(
            G > p
        )
    }
)

###### 6.35. CR1p Invalid Cluster Count ####

testthat::test_that(
    "CR1p rejects insufficient clusters",
    {

        dat = make_fere_data()

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR1p",
                cluster = firm
            ),
            "G > p",
            fixed = TRUE
        )

        testthat::expect_no_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR1",
                cluster = firm
            )
        )

        testthat::expect_no_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR1S",
                cluster = firm
            )
        )
    }
)

###### 6.36. Fully Nested Fixed Effects ####

testthat::test_that(
    "Cluster nesting identifies fully nested fixed effects",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR0",
            cluster = firm
        )

        nesting = .econ_fere_cluster_nesting(
            object = fit
        )

        testthat::expect_identical(
            nesting$nested,
            c(firm = TRUE)
        )

        testthat::expect_identical(
            nesting$nested_effects,
            "firm"
        )

        testthat::expect_length(
            nesting$nonnested_effects,
            0L
        )

        testthat::expect_equal(
            nesting$nested_rank,
            fit$df_absorbed
        )

        testthat::expect_equal(
            nesting$nonnested_rank,
            0L
        )
    }
)

###### 6.37. Nonnested Fixed Effects ####

testthat::test_that(
    "Cluster nesting identifies crossed fixed effects",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR0",
            cluster = year
        )

        nesting = .econ_fere_cluster_nesting(
            object = fit
        )

        testthat::expect_identical(
            nesting$nested,
            c(firm = FALSE)
        )

        testthat::expect_equal(
            nesting$nested_rank,
            0L
        )

        testthat::expect_equal(
            nesting$nonnested_rank,
            fit$df_absorbed
        )
    }
)

###### 6.38. Multi-Way Cluster Nesting ####

testthat::test_that(
    "Multi-way nesting accounts for overlapping indicator spaces",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            vcov = "CR0",
            cluster = firm
        )

        nesting = .econ_fere_cluster_nesting(
            object = fit
        )

        D_full = stats::model.matrix(
            ~ factor(firm) + factor(year),
            data = dat
        )

        D_nested = stats::model.matrix(
            ~ 0 + factor(firm),
            data = dat
        )

        reference_full_rank =
            qr(D_full)$rank

        reference_nested_rank =
            qr(D_nested)$rank

        testthat::expect_identical(
            nesting$nested,
            c(
                firm = TRUE,
                year = FALSE
            )
        )

        testthat::expect_equal(
            nesting$nested_rank,
            reference_nested_rank
        )

        testthat::expect_equal(
            nesting$nonnested_rank,
            reference_full_rank -
                reference_nested_rank
        )

        testthat::expect_equal(
            nesting$nested_rank +
                nesting$nonnested_rank,
            fit$df_absorbed
        )
    }
)

###### 6.39. Stata-Style Nested FE Correction ####

testthat::test_that(
    "Stata-style covariance excludes fully nested absorbed rank",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "stata",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        V_cr0 = sandwich::vcovCL(
            ref,
            cluster = dat$firm,
            type = "HC0",
            cadjust = FALSE
        )

        variables = c("x1", "x2")

        N = nrow(dat)

        G = length(unique(dat$firm))

        K = length(variables)

        reference_correction =
            (G / (G - 1)) *
            ((N - 1) / (N - K))

        reference_vcov =
            reference_correction *
            V_cr0[variables, variables]

        components = .econ_fere_vcov_adapter(
            object = fit
        )

        correction = .econ_fere_cluster_correction(
            object = fit,
            components = components,
            type = "stata"
        )

        testthat::expect_equal(
            vcov(fit),
            reference_vcov,
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            correction$rank_correction,
            K
        )

        testthat::expect_equal(
            correction$correction,
            reference_correction,
            tolerance = 1e-10
        )
    }
)

###### 6.40. Stata-Style Nonnested FE Correction ####

testthat::test_that(
    "Stata-style nonnested FE covariance matches full OLS correction",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            vcov = "stata",
            cluster = year
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        V_ref = sandwich::vcovCL(
            ref,
            cluster = dat$year,
            type = "HC1",
            cadjust = TRUE
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            vcov(fit),
            V_ref[variables, variables],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        fit_cr1s = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            vcov = "CR1S",
            cluster = year
        )

        testthat::expect_equal(
            vcov(fit),
            vcov(fit_cr1s),
            tolerance = 1e-10
        )
    }
)

###### 6.41. Stata-Style Multi-Way FE Correction ####

testthat::test_that(
    "Multi-way Stata-style correction uses incremental absorbed rank",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w,
            vcov = "stata",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat,
            weights = w
        )

        V_cr0 = sandwich::vcovCL(
            ref,
            cluster = dat$firm,
            type = "HC0",
            cadjust = FALSE
        )

        variables = c("x1", "x2")

        N = nrow(dat)

        G = length(unique(dat$firm))

        p =
            length(variables) +
            length(unique(dat$year)) - 1L

        reference_correction =
            (G / (G - 1)) *
            ((N - 1) / (N - p))

        testthat::expect_equal(
            vcov(fit),
            reference_correction *
                V_cr0[variables, variables],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        components = .econ_fere_vcov_adapter(
            object = fit
        )

        correction = .econ_fere_cluster_correction(
            object = fit,
            components = components,
            type = "stata"
        )

        testthat::expect_equal(
            correction$rank_correction,
            p
        )

        testthat::expect_equal(
            correction$nesting$nonnested_rank,
            length(unique(dat$year)) - 1L
        )
    }
)

###### 6.42. Redundant Nested Fixed Effects ####

testthat::test_that(
    "Redundant nested effects do not change cluster corrections",
    {

        dat = make_fere_data()

        dat$region =
            (dat$firm - 1L) %/% 3L + 1L

        for (type in c("CR1", "CR1S", "stata")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c(
                    "firm",
                    "year",
                    "region"
                ),
                weights = w,
                vcov = type,
                cluster = region
            )

            ref = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type,
                cluster = region
            )

            testthat::expect_equal(
                vcov(fit),
                vcov(ref),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                fit$rank_total,
                ref$rank_total
            )
        }
    }
)

###### 6.43. Random-Effects Cluster Corrections ####

testthat::test_that(
    "RE cluster corrections match transformed OLS",
    {

        dat = make_fere_re_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        classical_fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        sigma2_idios =
            classical_fit$variance.components[["idios"]]

        sigma2_id =
            classical_fit$variance.components[["id"]]

        group_sizes = ave(
            rep(1, nrow(dat)),
            dat$firm,
            FUN = sum
        )

        theta = 1 - sqrt(
            sigma2_idios /
                (
                    sigma2_idios +
                        group_sizes * sigma2_id
                )
        )

        reference_data = data.frame(
            y_star = dat$y -
                theta * ave(dat$y, dat$firm),
            intercept_star = 1 - theta,
            x1_star = dat$x1 -
                theta * ave(dat$x1, dat$firm),
            x2_star = dat$x2 -
                theta * ave(dat$x2, dat$firm),
            z_star = dat$z -
                theta * ave(dat$z, dat$firm)
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1_star +
                x2_star +
                z_star,
            data = reference_data
        )

        for (type in c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "stata"
        )) {

            fit = econ_fere(
                y ~ x1 + x2 + z,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type,
                cluster = firm
            )

            if (type == "stata") {

                V_ref = sandwich::vcovCL(
                    ref,
                    cluster = dat$firm,
                    type = "HC1",
                    cadjust = TRUE
                )

            } else {

                V_ref = clubSandwich::vcovCR(
                    ref,
                    cluster = dat$firm,
                    type = type
                )
            }

            testthat::expect_equal(
                unname(vcov(fit)),
                unname(as.matrix(V_ref)),
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                coef(fit),
                coef(classical_fit),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                residuals(fit),
                residuals(classical_fit),
                tolerance = 1e-10
            )
        }
    }
)

###### 6.44. Random-Effects Correction Factors ####

testthat::test_that(
    "RE finite-sample corrections use transformed regression rank",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re",
            vcov = "CR0",
            cluster = firm
        )

        components = .econ_fere_vcov_adapter(
            object = fit
        )

        N = nrow(dat)

        G = length(unique(dat$firm))

        p = fit$rank

        expected = c(
            CR0 = 1,
            CR1 = G / (G - 1),
            CR1p = G / (G - p),
            CR1S = (
                G / (G - 1)
            ) * (
                (N - 1) / (N - p)
            ),
            stata = (
                G / (G - 1)
            ) * (
                (N - 1) / (N - p)
            )
        )

        for (type in names(expected)) {

            correction = .econ_fere_cluster_correction(
                object = fit,
                components = components,
                type = type
            )

            testthat::expect_equal(
                correction$correction,
                expected[[type]],
                tolerance = 1e-10
            )

            testthat::expect_equal(
                correction$rank_correction,
                p
            )
        }
    }
)

###### 6.45. Cluster Corrections With Zero Weights ####

testthat::test_that(
    "Cluster corrections exclude zero-weight observations",
    {

        dat = make_fere_data()

        dat$w[c(1L, 5L, 20L)] = 0

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        positive_data = dat[
            dat$w > 0,
        ]

        for (type in c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "stata"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                vcov = type,
                cluster = cluster_id
            )

            ref = econ_fere(
                y ~ x1 + x2,
                data = positive_data,
                effects = "firm",
                weights = w,
                vcov = type,
                cluster = cluster_id
            )

            testthat::expect_equal(
                vcov(fit),
                vcov(ref),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                nobs(fit),
                nobs(ref)
            )

            testthat::expect_equal(
                fit$n_clusters,
                ref$n_clusters
            )
        }
    }
)

###### 6.46. Zero-Weight Cluster Nesting ####

testthat::test_that(
    "Zero-weight observations do not invalidate cluster nesting",
    {

        dat = make_fere_data()

        dat$cluster_id = dat$firm

        dat$w[1L] = 0

        dat$cluster_id[1L] =
            max(dat$firm) + 1L

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            vcov = "stata",
            cluster = cluster_id
        )

        nesting = .econ_fere_cluster_nesting(
            object = fit
        )

        testthat::expect_true(
            nesting$nested[["firm"]]
        )

        testthat::expect_equal(
            fit$n_clusters,
            length(unique(dat$firm))
        )

        testthat::expect_equal(
            nesting$nonnested_rank,
            0L
        )

        testthat::expect_equal(
            nesting$nested_rank,
            fit$df_absorbed
        )
    }
)

###### 6.47. Cluster Corrections and Sample Alignment ####

testthat::test_that(
    "Cluster corrections preserve estimation-sample alignment",
    {

        dat = make_fere_data()

        dat$x1[c(7L, 25L)] = NA

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        expected_used = which(
            dat$year >= 2021 &
                complete.cases(
                    dat[, c("y", "x1", "x2", "w")]
                )
        )

        reference_data = dat[
            expected_used,
        ]

        for (type in c(
            "CR1",
            "CR1p",
            "CR1S",
            "stata"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                subset = year >= 2021,
                vcov = type,
                cluster = cluster_id
            )

            ref = econ_fere(
                y ~ x1 + x2,
                data = reference_data,
                effects = "firm",
                weights = w,
                vcov = type,
                cluster = cluster_id
            )

            testthat::expect_identical(
                fit$used,
                expected_used
            )

            testthat::expect_equal(
                fit$cluster,
                dat$cluster_id[expected_used]
            )

            testthat::expect_equal(
                vcov(fit),
                vcov(ref),
                tolerance = 1e-8
            )
        }
    }
)

###### 6.48. Cluster Corrections and Aliased Coefficients ####

testthat::test_that(
    "Cluster corrections preserve aliased coefficient semantics",
    {

        dat = make_fere_data()

        dat$firm_constant = dat$firm * 2

        dat$x_duplicate = dat$x1 * 2

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        variables = c("x1", "x2")

        for (type in c(
            "CR1",
            "CR1p",
            "CR1S",
            "stata"
        )) {

            fit = econ_fere(
                y ~ x1 + x2 +
                    firm_constant +
                    x_duplicate,
                data = dat,
                effects = "firm",
                vcov = type,
                cluster = cluster_id
            )

            ref = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = type,
                cluster = cluster_id
            )

            testthat::expect_equal(
                vcov(fit)[variables, variables],
                vcov(ref),
                tolerance = 1e-8
            )

            testthat::expect_true(
                all(is.na(
                    vcov(fit)["firm_constant", ]
                ))
            )

            testthat::expect_true(
                all(is.na(
                    vcov(fit)["x_duplicate", ]
                ))
            )

            testthat::expect_equal(
                fit$rank_total,
                ref$rank_total
            )
        }
    }
)

###### 6.49. Cluster Correction Input Validation ####

testthat::test_that(
    "New cluster covariance estimators validate cluster inputs",
    {

        dat = make_fere_data()

        dat$single_cluster = 1L

        dat$missing_cluster = dat$firm

        dat$missing_cluster[1L] = NA

        for (type in c(
            "CR1",
            "CR1p",
            "CR1S",
            "stata"
        )) {

            testthat::expect_error(
                econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type
                ),
                "requires a cluster variable"
            )

            testthat::expect_error(
                econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type,
                    cluster = single_cluster
                ),
                "at least two clusters"
            )

            testthat::expect_error(
                econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type,
                    cluster = missing_cluster
                ),
                "Missing cluster IDs"
            )
        }
    }
)

###### 6.50. FE-Only Cluster Covariance ####

testthat::test_that(
    "Cluster covariance supports FE-only models",
    {

        dat = make_fere_data()

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        for (type in c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "stata"
        )) {

            fit = econ_fere(
                y ~ 1,
                data = dat,
                effects = "firm",
                vcov = type,
                cluster = cluster_id
            )

            testthat::expect_length(
                coef(fit),
                0L
            )

            testthat::expect_equal(
                dim(vcov(fit)),
                c(0L, 0L)
            )
        }
    }
)

###### 6.51. Cluster Covariance Preserves Model Estimates ####

testthat::test_that(
    "Cluster corrections do not modify model estimates",
    {

        dat = make_fere_data()

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w,
            vcov = "classical"
        )

        for (type in c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "stata"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type,
                cluster = cluster_id
            )

            testthat::expect_equal(
                coef(fit),
                coef(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fitted(fit),
                fitted(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                residuals(fit),
                residuals(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fit$fixed.effects,
                ref$fixed.effects,
                tolerance = 1e-10
            )
        }
    }
)

###### 6.52. Single-Way FE CR2 Covariance ####

testthat::test_that(
    "FE CR2 matches dummy-variable OLS with nested clusters",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR2",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        V_ref = clubSandwich::vcovCR(
            ref,
            cluster = dat$firm,
            type = "CR2"
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            vcov(fit),
            as.matrix(V_ref)[variables, variables],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )

        testthat::expect_identical(
            fit$vcov_type,
            "CR2"
        )
    }
)

###### 6.53. Weighted Single-Way FE CR2 ####

testthat::test_that(
    "Weighted FE CR2 matches weighted dummy-variable OLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            vcov = "CR2",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        V_ref = clubSandwich::vcovCR(
            ref,
            cluster = dat$firm,
            type = "CR2",
            target = rep(1, nrow(dat)),
            inverse_var = FALSE
        )

        variables = c("x1", "x2")

        testthat::expect_equal(
            vcov(fit),
            as.matrix(V_ref)[variables, variables],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_equal(
            coef(fit),
            coef(ref)[variables],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(fit),
            df.residual(ref)
        )
    }
)

###### 6.54. Single-Way FE CR2 and CR3 With Crossed Clusters ####

testthat::test_that(
    "FE CR2 and CR3 match OLS with crossed clusters",
    {

        dat = make_fere_data()

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                vcov = type,
                cluster = year
            )

            V_ref = clubSandwich::vcovCR(
                ref,
                cluster = dat$year,
                type = type,
                target = rep(1, nrow(dat)),
                inverse_var = FALSE
            )

            testthat::expect_equal(
                vcov(fit),
                as.matrix(V_ref)[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                coef(fit),
                coef(ref)[variables],
                tolerance = 1e-8
            )

            testthat::expect_equal(
                fit$n_clusters,
                length(unique(dat$year))
            )

            testthat::expect_identical(
                fit$vcov_type,
                type
            )
        }
    }
)

###### 6.55. Weighted Multi-Way FE CR2 and CR3 ####

testthat::test_that(
    "Multi-way FE adjusted cluster covariance matches WLS",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type,
                cluster = employee
            )

            V_ref = clubSandwich::vcovCR(
                ref,
                cluster = dat$employee,
                type = type,
                target = rep(1, nrow(dat)),
                inverse_var = FALSE
            )

            testthat::expect_equal(
                vcov(fit),
                as.matrix(V_ref)[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                fit$rank_total,
                ref$rank
            )

            testthat::expect_equal(
                df.residual(fit),
                df.residual(ref)
            )
        }
    }
)

###### 6.56. Three-Way FE Advanced Cluster Covariance ####

testthat::test_that(
    "Three-way FE CR2 and CR3 match dummy-variable OLS",
    {

        dat = make_fere_data()

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                factor(employee),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c(
                    "firm",
                    "year",
                    "employee"
                ),
                weights = w,
                vcov = type,
                cluster = cluster_id
            )

            V_ref = clubSandwich::vcovCR(
                ref,
                cluster = dat$cluster_id,
                type = type,
                target = rep(1, nrow(dat)),
                inverse_var = FALSE
            )

            testthat::expect_equal(
                vcov(fit),
                as.matrix(V_ref)[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                fit$rank_total,
                ref$rank
            )
        }
    }
)

###### 6.57. Redundant Nested Fixed Effects ####

testthat::test_that(
    "Redundant fixed effects preserve CR2 and CR3 covariance",
    {

        dat = make_fere_data()

        dat$region =
            (dat$firm - 1L) %/% 3L + 1L

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c(
                    "firm",
                    "year",
                    "region"
                ),
                weights = w,
                vcov = type,
                cluster = employee
            )

            ref = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type,
                cluster = employee
            )

            testthat::expect_equal(
                vcov(fit),
                vcov(ref),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                fit$rank_total,
                ref$rank_total
            )
        }
    }
)

###### 6.58. Disconnected Fixed Effects ####

testthat::test_that(
    "CR2 and CR3 support disconnected fixed-effect structures",
    {

        dat = make_fere_data()

        keep =
            (dat$firm <= 6L & dat$year <= 2021L) |
            (dat$firm > 6L & dat$year >= 2022L)

        dat = dat[keep, ]

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type,
                cluster = employee
            )

            V_ref = clubSandwich::vcovCR(
                ref,
                cluster = dat$employee,
                type = type,
                target = rep(1, nrow(dat)),
                inverse_var = FALSE
            )

            testthat::expect_equal(
                vcov(fit),
                as.matrix(V_ref)[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                fit$rank_total,
                ref$rank
            )
        }
    }
)

###### 6.59. Random-Effects CR2 and CR3 Covariance ####

testthat::test_that(
    "RE CR2 and CR3 match independently transformed OLS",
    {

        dat = make_fere_re_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        classical_fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        sigma2_idios =
            classical_fit$variance.components[["idios"]]

        sigma2_id =
            classical_fit$variance.components[["id"]]

        group_sizes = ave(
            rep(1, nrow(dat)),
            dat$firm,
            FUN = sum
        )

        theta = 1 - sqrt(
            sigma2_idios /
                (
                    sigma2_idios +
                        group_sizes * sigma2_id
                )
        )

        reference_data = data.frame(
            y_star = dat$y -
                theta * ave(dat$y, dat$firm),
            intercept_star = 1 - theta,
            x1_star = dat$x1 -
                theta * ave(dat$x1, dat$firm),
            x2_star = dat$x2 -
                theta * ave(dat$x2, dat$firm),
            z_star = dat$z -
                theta * ave(dat$z, dat$firm)
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1_star +
                x2_star +
                z_star,
            data = reference_data
        )

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2 + z,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type,
                cluster = firm
            )

            V_ref = clubSandwich::vcovCR(
                ref,
                cluster = dat$firm,
                type = type,
                target = rep(1, nrow(dat)),
                inverse_var = FALSE
            )

            testthat::expect_equal(
                unname(vcov(fit)),
                unname(as.matrix(V_ref)),
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                coef(fit),
                coef(classical_fit),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                residuals(fit),
                residuals(classical_fit),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fitted(fit),
                fitted(classical_fit),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fit$variance.components,
                classical_fit$variance.components,
                tolerance = 1e-10
            )
        }
    }
)

###### 6.60. Random Effects With Zero Group Variance ####

testthat::test_that(
    "RE with zero random variance reproduces pooled CR2 and CR3",
    {

        dat = expand.grid(
            year = seq_len(6L),
            firm = seq_len(30L)
        )

        dat$x1 = rep(
            c(-2, -1, 0, 0, 1, 2),
            times = 30L
        )

        dat$z = dat$firm / 30

        epsilon = rep(
            c(1, -2, 1, 1, -2, 1),
            times = 30L
        )

        dat$y =
            1 +
            0.8 * dat$x1 +
            0.6 * dat$z +
            epsilon

        ref = stats::lm(
            y ~ x1 + z,
            data = dat
        )

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + z,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type,
                cluster = firm
            )

            V_ref = clubSandwich::vcovCR(
                ref,
                cluster = dat$firm,
                type = type,
                target = rep(1, nrow(dat)),
                inverse_var = FALSE
            )

            testthat::expect_equal(
                fit$variance.components[["id"]],
                0
            )

            testthat::expect_equal(
                coef(fit),
                coef(ref),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                vcov(fit),
                as.matrix(V_ref),
                tolerance = 1e-8,
                ignore_attr = TRUE
            )
        }
    }
)

###### 6.61. Independent CR3 Jackknife Comparison ####

testthat::test_that(
    "FE CR3 matches leave-one-cluster-out slope differences",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            vcov = "CR3",
            cluster = year
        )

        full_fit = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        beta_full = stats::coef(
            full_fit
        )[variables]

        clusters = unique(dat$year)

        differences = vapply(
            clusters,
            function(g) {

                reduced_data = dat[
                    dat$year != g,
                ]

                reduced_fit = stats::lm(
                    y ~ x1 + x2 + factor(firm),
                    data = reduced_data,
                    weights = w
                )

                stats::coef(
                    reduced_fit
                )[variables] -
                    beta_full
            },
            numeric(length(variables))
        )

        V_ref = tcrossprod(
            differences
        )

        dimnames(V_ref) = list(
            variables,
            variables
        )

        testthat::expect_equal(
            vcov(fit),
            V_ref,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            coef(fit),
            beta_full,
            tolerance = 1e-8
        )
    }
)

###### 6.62. CR3 With Nested Fixed Effects ####

testthat::test_that(
    "CR3 rejects singular nested fixed-effect adjustments",
    {

        dat = make_fere_data()

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR3",
                cluster = firm
            ),
            "CR3 requires nonsingular cluster adjustments"
        )

        dat$region =
            (dat$firm - 1L) %/% 3L + 1L

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR3",
                cluster = region
            ),
            "CR3 requires nonsingular cluster adjustments"
        )

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                vcov = "CR3",
                cluster = firm
            ),
            "CR3 requires nonsingular cluster adjustments"
        )

        testthat::expect_no_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR2",
                cluster = firm
            )
        )

        testthat::expect_no_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = "CR2",
                cluster = region
            )
        )

        testthat::expect_no_error(
            econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                vcov = "CR2",
                cluster = firm
            )
        )
    }
)

###### 6.63. Cluster-Specific Slope Identification ####

testthat::test_that(
    "CR3 detects slopes identified by only one cluster",
    {

        dat = make_fere_data()

        dat$cluster_specific =
            ifelse(
                dat$year == 2020L,
                dat$x1,
                0
            )

        fit = econ_fere(
            y ~ x1 + x2 + cluster_specific,
            data = dat,
            effects = "firm",
            vcov = "classical"
        )

        testthat::expect_true(
            is.finite(
                coef(fit)[["cluster_specific"]]
            )
        )

        testthat::expect_error(
            econ_fere(
                y ~ x1 + x2 + cluster_specific,
                data = dat,
                effects = "firm",
                vcov = "CR3",
                cluster = year
            ),
            "CR3 requires nonsingular cluster adjustments"
        )
    }
)

###### 6.64. Advanced Cluster Allocation Limit ####

testthat::test_that(
    "Advanced cluster covariance protects against large allocations",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            vcov = "CR0",
            cluster = employee
        )

        components = .econ_fere_vcov_adapter(
            object = fit
        )

        testthat::expect_error(
            .econ_fere_cr_reference(
                object = fit,
                components = components,
                max_cells = 1L
            ),
            "dense matrix size limit"
        )
    }
)

###### 6.65. Advanced Cluster Reference Regression ####

testthat::test_that(
    "Advanced cluster reference preserves coefficients and rank",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            ),
            weights = w,
            vcov = "CR0",
            cluster = firm
        )

        components = .econ_fere_vcov_adapter(
            object = fit
        )

        reference = .econ_fere_cr_reference(
            object = fit,
            components = components
        )

        testthat::expect_s3_class(
            reference$model,
            "lm"
        )

        testthat::expect_equal(
            reference$model$rank,
            fit$rank_total
        )

        testthat::expect_equal(
            unname(coef(reference$model)[
                reference$slope_positions
            ]),
            unname(coef(fit)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(residuals(reference$model)),
            unname(residuals(fit)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            df.residual(reference$model),
            df.residual(fit)
        )

        testthat::expect_equal(
            reference$cluster,
            fit$cluster
        )

        testthat::expect_equal(
            reference$weights,
            fit$weights
        )
    }
)

###### 6.66. Advanced Cluster Covariance With Zero Weights ####

testthat::test_that(
    "CR2 and CR3 exclude zero-weight observations",
    {

        dat = make_fere_data()

        dat$w[c(1L, 5L, 20L)] = 0

        positive_data = dat[
            dat$w > 0,
        ]

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = positive_data,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                vcov = type,
                cluster = year
            )

            V_ref = clubSandwich::vcovCR(
                ref,
                cluster = positive_data$year,
                type = type,
                target = rep(1, nrow(positive_data)),
                inverse_var = FALSE
            )

            testthat::expect_equal(
                vcov(fit),
                as.matrix(V_ref)[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_equal(
                nobs(fit),
                nrow(positive_data)
            )

            testthat::expect_equal(
                fit$n_clusters,
                length(unique(positive_data$year))
            )
        }
    }
)


###### 6.67. Advanced Cluster Sample Alignment ####

testthat::test_that(
    "CR2 and CR3 preserve missing-data and subset alignment",
    {

        dat = make_fere_data()

        dat$x1[c(7L, 25L)] = NA

        expected_used = which(
            dat$year >= 2021 &
                complete.cases(
                    dat[, c("y", "x1", "x2", "w")]
                )
        )

        reference_data = dat[
            expected_used,
        ]

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = reference_data,
            weights = w
        )

        variables = c("x1", "x2")

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                subset = year >= 2021,
                vcov = type,
                cluster = year
            )

            V_ref = clubSandwich::vcovCR(
                ref,
                cluster = reference_data$year,
                type = type,
                target = rep(1, nrow(reference_data)),
                inverse_var = FALSE
            )

            testthat::expect_identical(
                fit$used,
                expected_used
            )

            testthat::expect_equal(
                fit$cluster,
                dat$year[expected_used]
            )

            testthat::expect_equal(
                vcov(fit),
                as.matrix(V_ref)[variables, variables],
                tolerance = 1e-8,
                ignore_attr = TRUE
            )
        }
    }
)


###### 6.68. Advanced Cluster Covariance With Offsets ####

testthat::test_that(
    "FE and RE advanced cluster covariance handles offsets",
    {

        for (estimator in c("fe", "re")) {

            dat = if (estimator == "fe") {

                make_fere_data()

            } else {

                make_fere_re_data()
            }

            dat$offset_value =
                0.25 * dat$x2

            dat$adjusted_y =
                dat$y - dat$offset_value

            cluster_id = dat$year

            for (type in c("CR2", "CR3")) {

                fit = econ_fere(
                    y ~ x1 + x2 +
                        offset(offset_value),
                    data = dat,
                    effects = "firm",
                    estimator = estimator,
                    vcov = type,
                    cluster = cluster_id
                )

                ref = econ_fere(
                    adjusted_y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    estimator = estimator,
                    vcov = type,
                    cluster = cluster_id
                )

                testthat::expect_equal(
                    coef(fit),
                    coef(ref),
                    tolerance = 1e-8
                )

                testthat::expect_equal(
                    vcov(fit),
                    vcov(ref),
                    tolerance = 1e-8
                )

                testthat::expect_equal(
                    residuals(fit),
                    residuals(ref),
                    tolerance = 1e-8
                )
            }
        }
    }
)

###### 6.69. Advanced Cluster Covariance With Aliases ####

testthat::test_that(
    "CR2 and CR3 preserve absorbed and aliased coefficients",
    {

        dat = make_fere_data()

        dat$firm_constant = dat$firm * 2

        dat$x_duplicate = dat$x1 * 2

        variables = c("x1", "x2")

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2 +
                    firm_constant +
                    x_duplicate,
                data = dat,
                effects = "firm",
                vcov = type,
                cluster = year
            )

            ref = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                vcov = type,
                cluster = year
            )

            testthat::expect_equal(
                vcov(fit)[variables, variables],
                vcov(ref),
                tolerance = 1e-8
            )

            testthat::expect_true(
                all(is.na(
                    vcov(fit)["firm_constant", ]
                ))
            )

            testthat::expect_true(
                all(is.na(
                    vcov(fit)["x_duplicate", ]
                ))
            )

            testthat::expect_equal(
                fit$rank_total,
                ref$rank_total
            )

            testthat::expect_identical(
                rownames(vcov(fit)),
                names(coef(fit))
            )
        }
    }
)


###### 6.70. Random-Effects Advanced Cluster Aliases ####

testthat::test_that(
    "RE CR2 and CR3 preserve aliased coefficients",
    {

        dat = make_fere_re_data()

        dat$x_duplicate = 2 * dat$x1

        variables = c(
            "(Intercept)",
            "x1",
            "x2"
        )

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2 + x_duplicate,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type,
                cluster = firm
            )

            ref = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type,
                cluster = firm
            )

            testthat::expect_equal(
                vcov(fit)[variables, variables],
                vcov(ref),
                tolerance = 1e-8
            )

            testthat::expect_true(
                all(is.na(
                    vcov(fit)["x_duplicate", ]
                ))
            )

            testthat::expect_equal(
                fit$rank,
                ref$rank
            )
        }
    }
)


###### 6.71. FE-Only Advanced Cluster Covariance ####

testthat::test_that(
    "CR2 and CR3 support empty slope covariance matrices",
    {

        dat = make_fere_data()

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ 1,
                data = dat,
                effects = "firm",
                vcov = type,
                cluster = year
            )

            testthat::expect_length(
                coef(fit),
                0L
            )

            testthat::expect_equal(
                dim(vcov(fit)),
                c(0L, 0L)
            )
        }
    }
)

###### 6.72. Advanced Cluster Input Validation ####

testthat::test_that(
    "CR2 and CR3 validate clustering specifications",
    {

        dat = make_fere_data()

        dat$single_cluster = 1L

        dat$missing_cluster = dat$year

        dat$missing_cluster[1L] = NA

        for (type in c("CR2", "CR3")) {

            testthat::expect_error(
                econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type
                ),
                "requires a cluster variable"
            )

            testthat::expect_error(
                econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type,
                    cluster = single_cluster
                ),
                "at least two clusters"
            )

            testthat::expect_error(
                econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type,
                    cluster = missing_cluster
                ),
                "Missing cluster IDs"
            )
        }
    }
)


###### 6.73. Advanced Cluster Covariance Preserves Estimates ####

testthat::test_that(
    "CR2 and CR3 do not modify FE model estimates",
    {

        dat = make_fere_data()

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w,
            vcov = "classical"
        )

        for (type in c("CR2", "CR3")) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type,
                cluster = employee
            )

            testthat::expect_equal(
                coef(fit),
                coef(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fitted(fit),
                fitted(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                residuals(fit),
                residuals(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fit$fixed.effects,
                ref$fixed.effects,
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fit$rank_total,
                ref$rank_total
            )
        }
    }
)

###### 6.74. Complete Linear FE/RE Covariance Family ####

testthat::test_that(
    "All existing EconR linear covariance types are available",
    {

        covariance_types = c(
            "classical",
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5",
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        cluster_types = c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        for (estimator in c("fe", "re")) {

            dat = if (estimator == "fe") {

                make_fere_data()

            } else {

                make_fere_re_data()
            }

            dat$cluster_id = interaction(
                dat$firm,
                dat$year,
                drop = TRUE
            )

            classical_fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                estimator = estimator
            )

            for (type in covariance_types) {

                if (type %in% cluster_types) {

                    fit = econ_fere(
                        y ~ x1 + x2,
                        data = dat,
                        effects = "firm",
                        estimator = estimator,
                        vcov = type,
                        cluster = cluster_id
                    )

                } else {

                    fit = econ_fere(
                        y ~ x1 + x2,
                        data = dat,
                        effects = "firm",
                        estimator = estimator,
                        vcov = type
                    )
                }

                V = vcov(fit)

                testthat::expect_equal(
                    coef(fit),
                    coef(classical_fit),
                    tolerance = 1e-10
                )

                testthat::expect_equal(
                    dim(V),
                    c(
                        length(coef(fit)),
                        length(coef(fit))
                    )
                )

                testthat::expect_true(
                    all(is.finite(V))
                )

                testthat::expect_equal(
                    V,
                    t(V),
                    tolerance = 1e-8
                )

                testthat::expect_identical(
                    fit$vcov_type,
                    type
                )
            }
        }
    }
)


#### 7. Statistical Inference Tests ####

###### 7.1. Classical Single-Way FE Inference ####

testthat::test_that(
    "Classical FE inference matches dummy-variable OLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        variables = c("x1", "x2")

        actual = .econ_fere_inference(
            object = fit
        )

        expected = summary(ref)$coefficients[
            variables,
            ,
            drop = FALSE
        ]

        testthat::expect_identical(
            names(actual),
            c(
                "term",
                "estimate",
                "std.error",
                "statistic",
                "df",
                "p.value"
            )
        )

        testthat::expect_identical(
            actual$term,
            variables
        )

        testthat::expect_equal(
            actual$estimate,
            unname(expected[, 1L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$std.error,
            unname(expected[, 2L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$statistic,
            unname(expected[, 3L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$p.value,
            unname(expected[, 4L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$df,
            rep(
                df.residual(ref),
                length(variables)
            )
        )

        testthat::expect_equal(
            stats::confint(fit),
            stats::confint(ref)[
                variables,
                ,
                drop = FALSE
            ],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )
    }
)


###### 7.2. Classical Weighted Multi-Way FE Inference ####

testthat::test_that(
    "Weighted multi-way FE inference matches WLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            ),
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                factor(employee),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        actual = .econ_fere_inference(
            object = fit
        )

        expected = summary(ref)$coefficients[
            variables,
            ,
            drop = FALSE
        ]

        testthat::expect_equal(
            actual$estimate,
            unname(expected[, 1L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$std.error,
            unname(expected[, 2L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$statistic,
            unname(expected[, 3L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$p.value,
            unname(expected[, 4L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$df,
            rep(
                df.residual(ref),
                length(variables)
            )
        )

        testthat::expect_equal(
            stats::confint(fit),
            stats::confint(ref)[
                variables,
                ,
                drop = FALSE
            ],
            tolerance = 1e-8,
            ignore_attr = TRUE
        )
    }
)

###### 7.3. Classical Random-Effects Inference ####

testthat::test_that(
    "Classical RE inference matches transformed OLS",
    {

        dat = make_fere_re_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        sigma2_idios =
            fit$variance.components[["idios"]]

        sigma2_id =
            fit$variance.components[["id"]]

        group_sizes = ave(
            rep(1, nrow(dat)),
            dat$firm,
            FUN = sum
        )

        theta = 1 - sqrt(
            sigma2_idios /
                (
                    sigma2_idios +
                        group_sizes * sigma2_id
                )
        )

        reference_data = data.frame(
            y_star = dat$y -
                theta * ave(dat$y, dat$firm),
            intercept_star = 1 - theta,
            x1_star = dat$x1 -
                theta * ave(dat$x1, dat$firm),
            x2_star = dat$x2 -
                theta * ave(dat$x2, dat$firm),
            z_star = dat$z -
                theta * ave(dat$z, dat$firm)
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1_star +
                x2_star +
                z_star,
            data = reference_data
        )

        actual = .econ_fere_inference(
            object = fit
        )

        expected = summary(ref)$coefficients

        testthat::expect_equal(
            actual$estimate,
            unname(expected[, 1L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$std.error,
            unname(expected[, 2L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$statistic,
            unname(expected[, 3L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$p.value,
            unname(expected[, 4L]),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$df,
            rep(
                df.residual(ref),
                length(coef(fit))
            )
        )

        testthat::expect_equal(
            unname(stats::confint(fit)),
            unname(stats::confint(ref)),
            tolerance = 1e-8
        )
    }
)

###### 7.4. Heteroskedasticity-Robust FE Inference ####

testthat::test_that(
    "FE HC inference matches weighted dummy-variable OLS",
    {

        dat = make_fere_data()

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        hc_types = c(
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )

        for (type in hc_types) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            expected_estimate =
                coef(ref)[variables]

            expected_se = sqrt(
                diag(V_ref)[variables]
            )

            expected_statistic =
                expected_estimate /
                expected_se

            expected_df =
                df.residual(ref)

            expected_p = 2 * stats::pt(
                abs(expected_statistic),
                df = expected_df,
                lower.tail = FALSE
            )

            actual = .econ_fere_inference(
                object = fit
            )

            testthat::expect_equal(
                actual$std.error,
                unname(expected_se),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$statistic,
                unname(expected_statistic),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$df,
                rep(
                    expected_df,
                    length(variables)
                )
            )

            testthat::expect_equal(
                actual$p.value,
                unname(expected_p),
                tolerance = 1e-8
            )
        }
    }
)


###### 7.5. Heteroskedasticity-Robust RE Inference ####

testthat::test_that(
    "RE HC inference uses transformed regression degrees of freedom",
    {

        dat = make_fere_re_data()

        classical_fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        reference_data = data.frame(
            y_star = classical_fit$y_transformed,
            intercept_star = classical_fit$x_transformed[
                , "(Intercept)"
            ],
            x1_star = classical_fit$x_transformed[, "x1"],
            x2_star = classical_fit$x_transformed[, "x2"],
            z_star = classical_fit$x_transformed[, "z"]
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1_star +
                x2_star +
                z_star,
            data = reference_data
        )

        for (type in c(
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ x1 + x2 + z,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )

            expected_se = sqrt(
                diag(V_ref)
            )

            expected_statistic =
                coef(ref) / expected_se

            expected_p = 2 * stats::pt(
                abs(expected_statistic),
                df = df.residual(ref),
                lower.tail = FALSE
            )

            actual = .econ_fere_inference(
                object = fit
            )

            testthat::expect_equal(
                actual$std.error,
                unname(expected_se),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$statistic,
                unname(expected_statistic),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$df,
                rep(
                    df.residual(ref),
                    length(coef(fit))
                )
            )

            testthat::expect_equal(
                actual$p.value,
                unname(expected_p),
                tolerance = 1e-8
            )
        }
    }
)

###### 7.6. Cluster-Robust FE Inference ####

testthat::test_that(
    "FE cluster inference uses cluster-adjusted degrees of freedom",
    {

        dat = make_fere_data()

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        G = length(
            unique(dat$cluster_id)
        )

        for (type in c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR3",
            "stata"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                vcov = type,
                cluster = cluster_id
            )

            if (type == "stata") {

                V_ref = sandwich::vcovCL(
                    ref,
                    cluster = dat$cluster_id,
                    type = "HC1",
                    cadjust = TRUE
                )

            } else {

                V_ref = clubSandwich::vcovCR(
                    ref,
                    cluster = dat$cluster_id,
                    type = type,
                    target = rep(1, nrow(dat)),
                    inverse_var = FALSE
                )
            }

            expected_se = sqrt(
                diag(V_ref)[variables]
            )

            expected_statistic =
                coef(ref)[variables] /
                expected_se

            expected_p = 2 * stats::pt(
                abs(expected_statistic),
                df = G - 1,
                lower.tail = FALSE
            )

            actual = .econ_fere_inference(
                object = fit
            )

            testthat::expect_equal(
                actual$std.error,
                unname(expected_se),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$statistic,
                unname(expected_statistic),
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$df,
                rep(G - 1, length(variables))
            )

            testthat::expect_equal(
                actual$p.value,
                unname(expected_p),
                tolerance = 1e-8
            )
        }
    }
)


###### 7.7. Cluster-Robust RE Inference ####

testthat::test_that(
    "RE cluster inference uses positive-weight cluster counts",
    {

        dat = make_fere_re_data()

        G = length(
            unique(dat$firm)
        )

        for (type in c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR3",
            "stata"
        )) {

            fit = econ_fere(
                y ~ x1 + x2 + z,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type,
                cluster = firm
            )

            actual = .econ_fere_inference(
                object = fit
            )

            expected_se = sqrt(
                diag(vcov(fit))
            )

            expected_statistic =
                coef(fit) / expected_se

            expected_p = 2 * stats::pt(
                abs(expected_statistic),
                df = G - 1,
                lower.tail = FALSE
            )

            testthat::expect_equal(
                actual$std.error,
                unname(expected_se),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                actual$statistic,
                unname(expected_statistic),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                actual$df,
                rep(
                    G - 1,
                    length(coef(fit))
                )
            )

            testthat::expect_equal(
                actual$p.value,
                unname(expected_p),
                tolerance = 1e-10
            )
        }
    }
)

###### 7.8. Single-Way FE CR2 Inference ####

testthat::test_that(
    "FE CR2 Satterthwaite inference matches clubSandwich",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR2",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        variables = c("x1", "x2")

        expected = clubSandwich::coef_test(
            ref,
            vcov = "CR2",
            cluster = dat$firm,
            test = "Satterthwaite",
            coefs = variables
        )

        actual = .econ_fere_inference(
            object = fit
        )

        testthat::expect_equal(
            actual$std.error,
            as.numeric(expected$SE),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$statistic,
            as.numeric(expected$tstat),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$df,
            as.numeric(expected$df_Satt),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$p.value,
            as.numeric(expected$p_Satt),
            tolerance = 1e-8
        )

        testthat::expect_true(
            all(actual$df > 0)
        )

        expected_ci = clubSandwich::conf_int(
            ref,
            vcov = "CR2",
            cluster = dat$firm,
            test = "Satterthwaite",
            coefs = variables,
            level = 0.95
        )

        actual_ci = stats::confint(fit)

        testthat::expect_equal(
            unname(actual_ci[, 1L]),
            as.numeric(expected_ci$CI_L),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(actual_ci[, 2L]),
            as.numeric(expected_ci$CI_U),
            tolerance = 1e-8
        )
    }
)


###### 7.9. Weighted Multi-Way FE CR2 Inference ####

testthat::test_that(
    "Weighted multi-way FE CR2 inference matches clubSandwich",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w,
            vcov = "CR2",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        V_ref = clubSandwich::vcovCR(
            ref,
            cluster = dat$firm,
            type = "CR2",
            target = rep(1, nrow(dat)),
            inverse_var = FALSE
        )

        expected = clubSandwich::coef_test(
            ref,
            vcov = V_ref,
            test = "Satterthwaite",
            coefs = variables
        )

        actual = .econ_fere_inference(
            object = fit
        )

        testthat::expect_equal(
            actual$std.error,
            as.numeric(expected$SE),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$statistic,
            as.numeric(expected$tstat),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$df,
            as.numeric(expected$df_Satt),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$p.value,
            as.numeric(expected$p_Satt),
            tolerance = 1e-8
        )

        expected_ci = clubSandwich::conf_int(
            ref,
            vcov = V_ref,
            coefs = variables,
            level = 0.95
        )

        actual_ci = stats::confint(fit)

        testthat::expect_equal(
            unname(actual_ci[, 1L]),
            as.numeric(expected_ci$CI_L),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(actual_ci[, 2L]),
            as.numeric(expected_ci$CI_U),
            tolerance = 1e-8
        )
    }
)


###### 7.10. Random-Effects CR2 Inference ####

testthat::test_that(
    "RE CR2 Satterthwaite inference matches transformed OLS",
    {

        dat = make_fere_re_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re",
            vcov = "CR2",
            cluster = firm
        )

        reference_data = data.frame(
            y_star = fit$y_transformed,
            intercept_star = fit$x_transformed[
                , "(Intercept)"
            ],
            x1_star = fit$x_transformed[, "x1"],
            x2_star = fit$x_transformed[, "x2"],
            z_star = fit$x_transformed[, "z"]
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1_star +
                x2_star +
                z_star,
            data = reference_data
        )

        V_ref = clubSandwich::vcovCR(
            ref,
            cluster = dat$firm,
            type = "CR2",
            target = rep(1, nrow(dat)),
            inverse_var = FALSE
        )

        expected = clubSandwich::coef_test(
            ref,
            vcov = V_ref,
            test = "Satterthwaite"
        )

        actual = .econ_fere_inference(
            object = fit
        )

        testthat::expect_equal(
            actual$std.error,
            as.numeric(expected$SE),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$statistic,
            as.numeric(expected$tstat),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$df,
            as.numeric(expected$df_Satt),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$p.value,
            as.numeric(expected$p_Satt),
            tolerance = 1e-8
        )

        expected_ci = clubSandwich::conf_int(
            ref,
            vcov = V_ref,
            level = 0.95
        )

        actual_ci = stats::confint(fit)

        testthat::expect_equal(
            unname(actual_ci[, 1L]),
            as.numeric(expected_ci$CI_L),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(actual_ci[, 2L]),
            as.numeric(expected_ci$CI_U),
            tolerance = 1e-8
        )
    }
)

###### 7.11. FE Inference With Aliased Coefficients ####

testthat::test_that(
    "FE inference preserves absorbed and collinear coefficients",
    {

        dat = make_fere_data()

        dat$firm_constant = dat$firm * 2

        dat$x_duplicate = dat$x1 * 2

        for (type in c(
            "classical",
            "HC3",
            "CR2"
        )) {

            if (type == "CR2") {

                fit = econ_fere(
                    y ~ x1 + x2 +
                        firm_constant +
                        x_duplicate,
                    data = dat,
                    effects = "firm",
                    vcov = type,
                    cluster = firm
                )

                ref = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type,
                    cluster = firm
                )

            } else {

                fit = econ_fere(
                    y ~ x1 + x2 +
                        firm_constant +
                        x_duplicate,
                    data = dat,
                    effects = "firm",
                    vcov = type
                )

                ref = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type
                )
            }

            actual = .econ_fere_inference(
                object = fit
            )

            expected = .econ_fere_inference(
                object = ref
            )

            aliases = actual$term %in% c(
                "firm_constant",
                "x_duplicate"
            )

            testthat::expect_true(
                all(is.na(
                    actual$estimate[aliases]
                ))
            )

            testthat::expect_true(
                all(is.na(
                    actual$std.error[aliases]
                ))
            )

            testthat::expect_true(
                all(is.na(
                    actual$statistic[aliases]
                ))
            )

            testthat::expect_true(
                all(is.na(
                    actual$df[aliases]
                ))
            )

            testthat::expect_true(
                all(is.na(
                    actual$p.value[aliases]
                ))
            )

            testthat::expect_equal(
                actual[!aliases, ],
                expected,
                tolerance = 1e-8,
                ignore_attr = TRUE
            )

            testthat::expect_true(
                all(is.na(
                    stats::confint(fit)[
                        aliases,
                        ,
                        drop = FALSE
                    ]
                ))
            )
        }
    }
)


###### 7.12. RE Inference With Aliased Coefficients ####

testthat::test_that(
    "RE inference preserves collinear coefficient semantics",
    {

        dat = make_fere_re_data()

        dat$x_duplicate = 2 * dat$x1

        fit = econ_fere(
            y ~ x1 + x2 + x_duplicate,
            data = dat,
            effects = "firm",
            estimator = "re",
            vcov = "CR2",
            cluster = firm
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            estimator = "re",
            vcov = "CR2",
            cluster = firm
        )

        actual = .econ_fere_inference(
            object = fit
        )

        expected = .econ_fere_inference(
            object = ref
        )

        aliases =
            actual$term == "x_duplicate"

        testthat::expect_true(
            all(is.na(
                actual[
                    aliases,
                    c(
                        "estimate",
                        "std.error",
                        "statistic",
                        "df",
                        "p.value"
                    )
                ]
            ))
        )

        testthat::expect_equal(
            actual[!aliases, ],
            expected,
            tolerance = 1e-8,
            ignore_attr = TRUE
        )

        testthat::expect_true(
            all(is.na(
                stats::confint(
                    fit,
                    parm = "x_duplicate"
                )
            ))
        )
    }
)


###### 7.13. FE-Only Statistical Inference ####

testthat::test_that(
    "FE-only models return empty coefficient inference",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ 1,
            data = dat,
            effects = "firm"
        )

        actual = .econ_fere_inference(
            object = fit
        )

        testthat::expect_s3_class(
            actual,
            "data.frame"
        )

        testthat::expect_equal(
            nrow(actual),
            0L
        )

        testthat::expect_equal(
            ncol(actual),
            6L
        )

        testthat::expect_equal(
            dim(stats::confint(fit)),
            c(0L, 2L)
        )

        testthat::expect_length(
            .econ_fere_inference_df(fit),
            0L
        )
    }
)

###### 7.14. Confidence Interval Levels ####

testthat::test_that(
    "FE confidence intervals support different confidence levels",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        for (level in c(
            0.80,
            0.90,
            0.95,
            0.99
        )) {

            actual = stats::confint(
                fit,
                level = level
            )

            expected = stats::confint(
                ref,
                parm = variables,
                level = level
            )

            testthat::expect_equal(
                unname(actual),
                unname(expected),
                tolerance = 1e-8
            )

            testthat::expect_identical(
                rownames(actual),
                variables
            )

            testthat::expect_true(
                all(actual[, 1L] <= actual[, 2L])
            )
        }
    }
)


###### 7.15. Confidence Interval Coefficient Selection ####

testthat::test_that(
    "Confidence intervals preserve coefficient selection and order",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        all_ci = stats::confint(fit)

        testthat::expect_equal(
            stats::confint(
                fit,
                parm = "x1"
            ),
            all_ci[
                "x1",
                ,
                drop = FALSE
            ]
        )

        testthat::expect_equal(
            stats::confint(
                fit,
                parm = c("x2", "x1")
            ),
            all_ci[
                c("x2", "x1"),
                ,
                drop = FALSE
            ]
        )

        testthat::expect_equal(
            stats::confint(
                fit,
                parm = 2L
            ),
            all_ci[
                2L,
                ,
                drop = FALSE
            ]
        )

        testthat::expect_equal(
            stats::confint(
                fit,
                parm = c(2L, 1L)
            ),
            all_ci[
                c(2L, 1L),
                ,
                drop = FALSE
            ]
        )

        testthat::expect_equal(
            stats::confint(
                fit,
                parm = character(0)
            ),
            all_ci[
                integer(0),
                ,
                drop = FALSE
            ]
        )
    }
)


###### 7.16. Invalid Confidence Interval Specifications ####

testthat::test_that(
    "Confidence intervals reject invalid specifications",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        for (level in list(
            0,
            1,
            -0.5,
            1.5,
            NA_real_,
            Inf,
            c(0.90, 0.95),
            "0.95"
        )) {

            testthat::expect_error(
                stats::confint(
                    fit,
                    level = level
                ),
                "level"
            )
        }

        testthat::expect_error(
            stats::confint(
                fit,
                parm = "unknown"
            ),
            "Unknown coefficient name"
        )

        for (parm in list(
            0L,
            -1L,
            3L,
            1.5,
            NA_integer_,
            Inf
        )) {

            testthat::expect_error(
                stats::confint(
                    fit,
                    parm = parm
                ),
                "Invalid coefficient positions"
            )
        }

        testthat::expect_error(
            stats::confint(
                fit,
                parm = TRUE
            ),
            "parm"
        )
    }
)

###### 7.17. Zero-Weight Cluster Degrees of Freedom ####

testthat::test_that(
    "Cluster inference excludes zero-weight-only clusters",
    {

        dat = make_fere_data()

        dat$cluster_id = dat$firm

        dat$w[1L] = 0

        dat$cluster_id[1L] = 999L

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            vcov = "CR1",
            cluster = cluster_id
        )

        actual = .econ_fere_inference(
            object = fit
        )

        G = length(
            unique(
                dat$cluster_id[dat$w > 0]
            )
        )

        testthat::expect_equal(
            fit$n_clusters,
            G
        )

        testthat::expect_equal(
            actual$df,
            rep(
                G - 1,
                length(coef(fit))
            )
        )

        testthat::expect_true(
            length(unique(dat$cluster_id)) > G
        )

        testthat::expect_equal(
            nobs(fit),
            sum(dat$w > 0)
        )
    }
)


###### 7.18. Zero Standard Errors ####

testthat::test_that(
    "Inference handles zero standard errors explicitly",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        modified = fit

        modified$coefficients["x1"] = 1

        modified$coefficients["x2"] = 0

        modified$vcov[,] = 0

        actual = .econ_fere_inference(
            object = modified
        )

        testthat::expect_equal(
            actual$std.error,
            c(0, 0)
        )

        testthat::expect_equal(
            actual$statistic[1L],
            Inf
        )

        testthat::expect_true(
            is.na(actual$statistic[2L])
        )

        testthat::expect_equal(
            actual$p.value[1L],
            0
        )

        testthat::expect_true(
            is.na(actual$p.value[2L])
        )

        testthat::expect_equal(
            unname(stats::confint(modified)),
            matrix(
                c(1, 0, 1, 0),
                nrow = 2L,
                ncol = 2L
            )
        )
    }
)


###### 7.19. Invalid Coefficient Variances ####

testthat::test_that(
    "Inference detects invalid covariance diagonal elements",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        modified = fit

        modified$vcov[1L, 1L] = -1

        testthat::expect_warning(
            {
                actual = .econ_fere_inference(
                    object = modified
                )
            },
            regexp = "invalid covariance diagonal"
        )

        testthat::expect_true(
            is.na(actual$std.error[1L])
        )

        testthat::expect_true(
            is.na(actual$statistic[1L])
        )

        testthat::expect_true(
            is.na(actual$p.value[1L])
        )

        testthat::expect_true(
            is.finite(actual$std.error[2L])
        )
    }
)

###### 7.20. Complete Linear FE/RE Inference Family ####

testthat::test_that(
    "All linear FE/RE covariance types support coefficient inference",
    {

        covariance_types = c(
            "classical",
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5",
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        cluster_types = c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        for (estimator in c("fe", "re")) {

            dat = if (estimator == "fe") {

                make_fere_data()

            } else {

                make_fere_re_data()
            }

            dat$cluster_id = interaction(
                dat$firm,
                dat$year,
                drop = TRUE
            )

            for (type in covariance_types) {

                if (type %in% cluster_types) {

                    fit = econ_fere(
                        y ~ x1 + x2,
                        data = dat,
                        effects = "firm",
                        estimator = estimator,
                        vcov = type,
                        cluster = cluster_id
                    )

                } else {

                    fit = econ_fere(
                        y ~ x1 + x2,
                        data = dat,
                        effects = "firm",
                        estimator = estimator,
                        vcov = type
                    )
                }

                actual = .econ_fere_inference(
                    object = fit
                )

                intervals = stats::confint(
                    fit
                )

                K = length(coef(fit))

                testthat::expect_equal(
                    nrow(actual),
                    K
                )

                testthat::expect_identical(
                    actual$term,
                    names(coef(fit))
                )

                testthat::expect_equal(
                    actual$estimate,
                    unname(coef(fit)),
                    tolerance = 1e-10
                )

                testthat::expect_equal(
                    actual$std.error,
                    unname(sqrt(diag(vcov(fit)))),
                    tolerance = 1e-10
                )

                testthat::expect_true(
                    all(
                        is.finite(actual$df) &
                            actual$df > 0
                    )
                )

                testthat::expect_true(
                    all(
                        is.finite(actual$p.value) &
                            actual$p.value >= 0 &
                            actual$p.value <= 1
                    )
                )

                testthat::expect_equal(
                    dim(intervals),
                    c(K, 2L)
                )

                testthat::expect_true(
                    all(
                        intervals[, 1L] <= actual$estimate &
                            intervals[, 2L] >= actual$estimate
                    )
                )
            }
        }
    }
)

###### 7.21. Classical Single-Way FE Joint Significance ####

testthat::test_that(
    "Classical FE Wald test matches nested OLS comparison",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        full = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        restricted = stats::lm(
            y ~ factor(firm),
            data = dat
        )

        expected = stats::anova(
            restricted,
            full
        )

        actual = .econ_fere_model_test(
            object = fit
        )

        testthat::expect_equal(
            actual$fstatistic,
            expected$F[2L],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df1,
            expected$Df[2L]
        )

        testthat::expect_equal(
            actual$f.df2,
            df.residual(full)
        )

        testthat::expect_equal(
            actual$f.p.value,
            expected[["Pr(>F)"]][2L],
            tolerance = 1e-8
        )

        testthat::expect_identical(
            actual$method,
            "Classical F"
        )

        testthat::expect_equal(
            actual$statistic,
            actual$fstatistic * actual$f.df1,
            tolerance = 1e-10
        )
    }
)


###### 7.22. Weighted Multi-Way FE Joint Significance ####

testthat::test_that(
    "Weighted multi-way FE Wald test matches nested WLS",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            ),
            weights = w
        )

        full = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                factor(employee),
            data = dat,
            weights = w
        )

        restricted = stats::lm(
            y ~ factor(firm) +
                factor(year) +
                factor(employee),
            data = dat,
            weights = w
        )

        expected = stats::anova(
            restricted,
            full
        )

        actual = .econ_fere_model_test(
            object = fit
        )

        testthat::expect_equal(
            actual$fstatistic,
            expected$F[2L],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df1,
            expected$Df[2L]
        )

        testthat::expect_equal(
            actual$f.df2,
            df.residual(full)
        )

        testthat::expect_equal(
            actual$f.p.value,
            expected[["Pr(>F)"]][2L],
            tolerance = 1e-8
        )
    }
)


###### 7.23. Classical Random-Effects Joint Significance ####

testthat::test_that(
    "Classical RE Wald test matches transformed regression",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        reference_data = data.frame(
            y_star = fit$y_transformed,
            intercept_star = fit$x_transformed[
                , "(Intercept)"
            ],
            x1_star = fit$x_transformed[, "x1"],
            x2_star = fit$x_transformed[, "x2"],
            z_star = fit$x_transformed[, "z"]
        )

        full = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1_star +
                x2_star +
                z_star,
            data = reference_data
        )

        restricted = stats::lm(
            y_star ~ 0 + intercept_star,
            data = reference_data
        )

        expected = stats::anova(
            restricted,
            full
        )

        actual = .econ_fere_model_test(
            object = fit
        )

        testthat::expect_equal(
            actual$fstatistic,
            expected$F[2L],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df1,
            3L
        )

        testthat::expect_equal(
            actual$f.df2,
            df.residual(full)
        )

        testthat::expect_equal(
            actual$f.p.value,
            expected[["Pr(>F)"]][2L],
            tolerance = 1e-8
        )

        testthat::expect_identical(
            colnames(actual$constraints),
            names(coef(fit))
        )

        testthat::expect_true(
            all(
                actual$constraints[, "(Intercept)"] == 0
            )
        )
    }
)

###### 7.24. Heteroskedasticity-Robust FE Wald Tests ####

testthat::test_that(
    "All FE HC Wald tests match robust OLS calculations",
    {

        dat = make_fere_data()

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        beta = coef(ref)[variables]

        q = length(variables)

        for (type in c(
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )[variables, variables]

            expected_wald = as.numeric(
                crossprod(
                    beta,
                    solve(V_ref, beta)
                )
            )

            expected_f =
                expected_wald / q

            expected_p = stats::pf(
                expected_f,
                df1 = q,
                df2 = df.residual(ref),
                lower.tail = FALSE
            )

            actual = .econ_fere_model_test(
                object = fit
            )

            testthat::expect_equal(
                actual$statistic,
                expected_wald,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$fstatistic,
                expected_f,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$f.df1,
                q
            )

            testthat::expect_equal(
                actual$f.df2,
                df.residual(ref)
            )

            testthat::expect_equal(
                actual$f.p.value,
                expected_p,
                tolerance = 1e-8
            )

            testthat::expect_identical(
                actual$method,
                "Robust Wald F"
            )
        }
    }
)


###### 7.25. Heteroskedasticity-Robust RE Wald Tests ####

testthat::test_that(
    "All RE HC Wald tests match transformed regression",
    {

        dat = make_fere_re_data()

        classical_fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        reference_data = data.frame(
            y_star = classical_fit$y_transformed,
            intercept_star = classical_fit$x_transformed[
                , "(Intercept)"
            ],
            x1 = classical_fit$x_transformed[, "x1"],
            x2 = classical_fit$x_transformed[, "x2"],
            z = classical_fit$x_transformed[, "z"]
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1 +
                x2 +
                z,
            data = reference_data
        )

        variables = c("x1", "x2", "z")

        beta = coef(ref)[variables]

        q = length(variables)

        for (type in c(
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            fit = econ_fere(
                y ~ x1 + x2 + z,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type
            )

            V_ref = sandwich::vcovHC(
                ref,
                type = type
            )[variables, variables]

            expected_f = as.numeric(
                crossprod(
                    beta,
                    solve(V_ref, beta)
                )
            ) / q

            expected_p = stats::pf(
                expected_f,
                df1 = q,
                df2 = df.residual(ref),
                lower.tail = FALSE
            )

            actual = .econ_fere_model_test(
                object = fit
            )

            testthat::expect_equal(
                actual$fstatistic,
                expected_f,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$f.df1,
                q
            )

            testthat::expect_equal(
                actual$f.df2,
                df.residual(ref)
            )

            testthat::expect_equal(
                actual$f.p.value,
                expected_p,
                tolerance = 1e-8
            )
        }
    }
)

###### 7.26. Cluster-Robust FE Wald Tests ####

testthat::test_that(
    "FE cluster Wald tests use cluster denominator degrees of freedom",
    {

        dat = make_fere_data()

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        variables = c("x1", "x2")

        beta = coef(ref)[variables]

        G = length(
            unique(dat$cluster_id)
        )

        for (type in c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR3",
            "stata"
        )) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                vcov = type,
                cluster = cluster_id
            )

            if (type == "stata") {

                V_ref = sandwich::vcovCL(
                    ref,
                    cluster = dat$cluster_id,
                    type = "HC1",
                    cadjust = TRUE
                )

            } else {

                V_ref = clubSandwich::vcovCR(
                    ref,
                    cluster = dat$cluster_id,
                    type = type,
                    target = rep(1, nrow(dat)),
                    inverse_var = FALSE
                )
            }

            V_ref = as.matrix(V_ref)[
                variables,
                variables,
                drop = FALSE
            ]

            expected_wald = as.numeric(
                crossprod(
                    beta,
                    solve(V_ref, beta)
                )
            )

            expected_f =
                expected_wald / length(variables)

            expected_p = stats::pf(
                expected_f,
                df1 = length(variables),
                df2 = G - 1,
                lower.tail = FALSE
            )

            actual = .econ_fere_model_test(
                object = fit
            )

            testthat::expect_equal(
                actual$statistic,
                expected_wald,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$fstatistic,
                expected_f,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$f.df1,
                length(variables)
            )

            testthat::expect_equal(
                actual$f.df2,
                G - 1
            )

            testthat::expect_equal(
                actual$f.p.value,
                expected_p,
                tolerance = 1e-8
            )

            testthat::expect_identical(
                actual$method,
                "Cluster Wald F"
            )
        }
    }
)


###### 7.27. Cluster-Robust RE Wald Tests ####

testthat::test_that(
    "RE cluster Wald tests use cluster-adjusted inference",
    {

        dat = make_fere_re_data()

        classical_fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        reference_data = data.frame(
            y_star = classical_fit$y_transformed,
            intercept_star = classical_fit$x_transformed[
                , "(Intercept)"
            ],
            x1 = classical_fit$x_transformed[, "x1"],
            x2 = classical_fit$x_transformed[, "x2"],
            z = classical_fit$x_transformed[, "z"]
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1 +
                x2 +
                z,
            data = reference_data
        )

        variables = c("x1", "x2", "z")

        beta = coef(ref)[variables]

        G = length(
            unique(dat$firm)
        )

        for (type in c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR3",
            "stata"
        )) {

            fit = econ_fere(
                y ~ x1 + x2 + z,
                data = dat,
                effects = "firm",
                estimator = "re",
                vcov = type,
                cluster = firm
            )

            if (type == "stata") {

                V_ref = sandwich::vcovCL(
                    ref,
                    cluster = dat$firm,
                    type = "HC1",
                    cadjust = TRUE
                )

            } else {

                V_ref = clubSandwich::vcovCR(
                    ref,
                    cluster = dat$firm,
                    type = type
                )
            }

            V_ref = as.matrix(V_ref)[
                variables,
                variables,
                drop = FALSE
            ]

            expected_f = as.numeric(
                crossprod(
                    beta,
                    solve(V_ref, beta)
                )
            ) / length(variables)

            expected_p = stats::pf(
                expected_f,
                df1 = length(variables),
                df2 = G - 1,
                lower.tail = FALSE
            )

            actual = .econ_fere_model_test(
                object = fit
            )

            testthat::expect_equal(
                actual$fstatistic,
                expected_f,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$f.df1,
                length(variables)
            )

            testthat::expect_equal(
                actual$f.df2,
                G - 1
            )

            testthat::expect_equal(
                actual$f.p.value,
                expected_p,
                tolerance = 1e-8
            )
        }
    }
)

###### 7.28. Single-Way FE CR2 Joint Inference ####

testthat::test_that(
    "Single-way FE CR2 Wald test matches clubSandwich HTZ",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR2",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        expected = clubSandwich::Wald_test(
            ref,
            constraints = clubSandwich::constrain_zero(
                c("x1", "x2")
            ),
            vcov = "CR2",
            cluster = dat$firm,
            test = "HTZ"
        )

        actual = .econ_fere_model_test(
            object = fit
        )

        testthat::expect_equal(
            actual$fstatistic,
            as.numeric(expected$Fstat),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df1,
            as.numeric(expected$df_num),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df2,
            as.numeric(expected$df_denom),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.p.value,
            as.numeric(expected$p_val),
            tolerance = 1e-8
        )

        testthat::expect_identical(
            actual$method,
            "HTZ"
        )
    }
)


###### 7.29. Weighted Multi-Way FE CR2 Joint Inference ####

testthat::test_that(
    "Weighted multi-way FE HTZ inference matches clubSandwich",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w,
            vcov = "CR2",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = dat,
            weights = w
        )

        V_ref = clubSandwich::vcovCR(
            ref,
            cluster = dat$firm,
            type = "CR2",
            target = rep(1, nrow(dat)),
            inverse_var = FALSE
        )

        expected = clubSandwich::Wald_test(
            ref,
            constraints = clubSandwich::constrain_zero(
                c("x1", "x2")
            ),
            vcov = V_ref,
            test = "HTZ"
        )

        actual = .econ_fere_model_test(
            object = fit
        )

        testthat::expect_equal(
            actual$fstatistic,
            as.numeric(expected$Fstat),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df1,
            as.numeric(expected$df_num),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df2,
            as.numeric(expected$df_denom),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.p.value,
            as.numeric(expected$p_val),
            tolerance = 1e-8
        )
    }
)


###### 7.30. Random-Effects CR2 Joint Inference ####

testthat::test_that(
    "RE CR2 joint inference matches transformed regression HTZ",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re",
            vcov = "CR2",
            cluster = firm
        )

        reference_data = data.frame(
            y_star = fit$y_transformed,
            intercept_star = fit$x_transformed[
                , "(Intercept)"
            ],
            x1 = fit$x_transformed[, "x1"],
            x2 = fit$x_transformed[, "x2"],
            z = fit$x_transformed[, "z"]
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1 +
                x2 +
                z,
            data = reference_data
        )

        V_ref = clubSandwich::vcovCR(
            ref,
            cluster = dat$firm,
            type = "CR2",
            target = rep(1, nrow(dat)),
            inverse_var = FALSE
        )

        expected = clubSandwich::Wald_test(
            ref,
            constraints = clubSandwich::constrain_zero(
                c("x1", "x2", "z")
            ),
            vcov = V_ref,
            test = "HTZ"
        )

        actual = .econ_fere_model_test(
            object = fit
        )

        testthat::expect_equal(
            actual$fstatistic,
            as.numeric(expected$Fstat),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df1,
            as.numeric(expected$df_num),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df2,
            as.numeric(expected$df_denom),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.p.value,
            as.numeric(expected$p_val),
            tolerance = 1e-8
        )
    }
)

###### 7.31. Individual FE Wald and Coefficient Inference ####

testthat::test_that(
    "Individual FE Wald tests reproduce coefficient inference",
    {

        dat = make_fere_data()

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        covariance_types = c(
            "classical",
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5",
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        cluster_types = c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        for (type in covariance_types) {

            if (type %in% cluster_types) {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type,
                    cluster = cluster_id
                )

            } else {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type
                )
            }

            inference = .econ_fere_inference(
                object = fit
            )

            expected = inference[
                inference$term == "x1",
                ,
                drop = FALSE
            ]

            actual = .econ_fere_wald(
                object = fit,
                parm = "x1"
            )

            testthat::expect_equal(
                actual$fstatistic,
                expected$statistic^2,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$f.df1,
                1L
            )

            testthat::expect_equal(
                actual$f.df2,
                expected$df,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$f.p.value,
                expected$p.value,
                tolerance = 1e-8
            )
        }
    }
)


###### 7.32. Individual RE Wald and Coefficient Inference ####

testthat::test_that(
    "Individual RE Wald tests reproduce coefficient inference",
    {

        dat = make_fere_re_data()

        covariance_types = c(
            "classical",
            "HC3",
            "CR1",
            "CR2",
            "CR3",
            "stata"
        )

        for (type in covariance_types) {

            if (type %in% c(
                "CR1",
                "CR2",
                "CR3",
                "stata"
            )) {

                fit = econ_fere(
                    y ~ x1 + x2 + z,
                    data = dat,
                    effects = "firm",
                    estimator = "re",
                    vcov = type,
                    cluster = firm
                )

            } else {

                fit = econ_fere(
                    y ~ x1 + x2 + z,
                    data = dat,
                    effects = "firm",
                    estimator = "re",
                    vcov = type
                )
            }

            inference = .econ_fere_inference(
                object = fit
            )

            expected = inference[
                inference$term == "x1",
                ,
                drop = FALSE
            ]

            actual = .econ_fere_wald(
                object = fit,
                parm = "x1"
            )

            testthat::expect_equal(
                actual$fstatistic,
                expected$statistic^2,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$f.df1,
                1L
            )

            testthat::expect_equal(
                actual$f.df2,
                expected$df,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$f.p.value,
                expected$p.value,
                tolerance = 1e-8
            )
        }
    }
)

###### 7.33. Nonzero Individual Coefficient Hypotheses ####

testthat::test_that(
    "Wald tests support nonzero coefficient hypotheses",
    {

        dat = make_fere_data()

        for (type in c(
            "classical",
            "HC3",
            "CR1",
            "CR2"
        )) {

            if (type %in% c("CR1", "CR2")) {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type,
                    cluster = firm
                )

            } else {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type
                )
            }

            inference = .econ_fere_inference(
                object = fit
            )

            row = inference[
                inference$term == "x1",
                ,
                drop = FALSE
            ]

            null_value = 0.7

            expected_t = (
                row$estimate - null_value
            ) / row$std.error

            expected_p = 2 * stats::pt(
                abs(expected_t),
                df = row$df,
                lower.tail = FALSE
            )

            actual = .econ_fere_wald(
                object = fit,
                parm = "x1",
                rhs = null_value
            )

            testthat::expect_equal(
                actual$fstatistic,
                expected_t^2,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$f.p.value,
                expected_p,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$f.df2,
                row$df,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                actual$rhs,
                null_value
            )
        }
    }
)


###### 7.34. Multiple Nonzero Coefficient Hypotheses ####

testthat::test_that(
    "Joint Wald tests support multiple nonzero null values",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "HC3"
        )

        null_values = c(0.7, -0.3)

        difference =
            coef(fit) - null_values

        expected_wald = as.numeric(
            crossprod(
                difference,
                solve(
                    vcov(fit),
                    difference
                )
            )
        )

        actual = .econ_fere_wald(
            object = fit,
            parm = c("x1", "x2"),
            rhs = null_values
        )

        testthat::expect_equal(
            actual$statistic,
            expected_wald,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            actual$fstatistic,
            expected_wald / 2,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            actual$rhs,
            null_values
        )

        testthat::expect_equal(
            actual$difference,
            unname(difference)
        )
    }
)


###### 7.35. General Linear Coefficient Restrictions ####

testthat::test_that(
    "Wald inference supports general linear coefficient restrictions",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "HC3"
        )

        R = matrix(
            c(1, -1),
            nrow = 1L,
            dimnames = list(
                "Equality",
                c("x1", "x2")
            )
        )

        expected_difference = as.numeric(
            R %*% coef(fit)
        )

        expected_variance = as.numeric(
            R %*% vcov(fit) %*% t(R)
        )

        expected_wald =
            expected_difference^2 /
            expected_variance

        actual = .econ_fere_wald(
            object = fit,
            constraints = R
        )

        testthat::expect_equal(
            actual$statistic,
            expected_wald,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            actual$fstatistic,
            expected_wald,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            actual$f.df1,
            1L
        )

        testthat::expect_equal(
            actual$difference,
            expected_difference
        )

        testthat::expect_equal(
            as.numeric(actual$vcov),
            expected_variance
        )
    }
)


###### 7.36. CR2 General Linear Restrictions ####

testthat::test_that(
    "CR2 HTZ supports nonzero general restrictions",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            vcov = "CR2",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        R = matrix(
            c(2, 1),
            nrow = 1L,
            dimnames = list(
                "Linear restriction",
                c("x1", "x2")
            )
        )

        R_ref = matrix(
            0,
            nrow = 1L,
            ncol = length(coef(ref)),
            dimnames = list(
                NULL,
                names(coef(ref))
            )
        )

        R_ref[, c("x1", "x2")] =
            c(2, 1)

        V_ref = clubSandwich::vcovCR(
            ref,
            cluster = dat$firm,
            type = "CR2",
            target = rep(1, nrow(dat)),
            inverse_var = FALSE
        )

        expected = clubSandwich::Wald_test(
            ref,
            constraints = R_ref,
            vcov = V_ref,
            null_constant = 1,
            test = "HTZ"
        )

        actual = .econ_fere_wald(
            object = fit,
            constraints = R,
            rhs = 1
        )

        testthat::expect_equal(
            actual$fstatistic,
            as.numeric(expected$Fstat),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df1,
            as.numeric(expected$df_num),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df2,
            as.numeric(expected$df_denom),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.p.value,
            as.numeric(expected$p_val),
            tolerance = 1e-8
        )
    }
)

###### 7.37. Wald Restriction Ordering ####

testthat::test_that(
    "Wald tests preserve coefficient alignment",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "HC3"
        )

        first = .econ_fere_wald(
            object = fit,
            parm = c("x1", "x2")
        )

        second = .econ_fere_wald(
            object = fit,
            parm = c("x2", "x1")
        )

        third = .econ_fere_wald(
            object = fit,
            parm = c(2L, 1L)
        )

        testthat::expect_equal(
            first$fstatistic,
            second$fstatistic,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            first$f.p.value,
            second$f.p.value,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            second,
            third,
            tolerance = 1e-10
        )

        R = matrix(
            c(-1, 1),
            nrow = 1L,
            dimnames = list(
                NULL,
                c("x2", "x1")
            )
        )

        aligned = .econ_fere_wald(
            object = fit,
            constraints = R
        )

        expected = .econ_fere_wald(
            object = fit,
            constraints = matrix(
                c(1, -1),
                nrow = 1L
            )
        )

        testthat::expect_equal(
            aligned$fstatistic,
            expected$fstatistic,
            tolerance = 1e-10
        )
    }
)


###### 7.38. Wald Restriction Rescaling ####

testthat::test_that(
    "Equivalent rescaled restrictions preserve Wald inference",
    {

        dat = make_fere_data()

        for (type in c("HC3", "CR2")) {

            if (type == "CR2") {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type,
                    cluster = firm
                )

            } else {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    vcov = type
                )
            }

            R = diag(2L)

            r = c(0.7, -0.3)

            scale_matrix = diag(
                c(0.1, 10)
            )

            original = .econ_fere_wald(
                object = fit,
                constraints = R,
                rhs = r
            )

            rescaled = .econ_fere_wald(
                object = fit,
                constraints = scale_matrix %*% R,
                rhs = as.numeric(
                    scale_matrix %*% r
                )
            )

            testthat::expect_equal(
                original$statistic,
                rescaled$statistic,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                original$fstatistic,
                rescaled$fstatistic,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                original$f.df2,
                rescaled$f.df2,
                tolerance = 1e-8
            )

            testthat::expect_equal(
                original$f.p.value,
                rescaled$f.p.value,
                tolerance = 1e-8
            )
        }
    }
)

###### 7.39. Wald Inference With Aliased Coefficients ####

testthat::test_that(
    "Overall Wald tests exclude absorbed and aliased coefficients",
    {

        dat = make_fere_data()

        dat$firm_constant = dat$firm * 2

        dat$x_duplicate = dat$x1 * 2

        fit = econ_fere(
            y ~ x1 + x2 +
                firm_constant +
                x_duplicate,
            data = dat,
            effects = "firm",
            vcov = "HC3"
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "HC3"
        )

        actual = .econ_fere_model_test(
            object = fit
        )

        expected = .econ_fere_model_test(
            object = ref
        )

        testthat::expect_equal(
            actual$fstatistic,
            expected$fstatistic,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df1,
            2L
        )

        testthat::expect_equal(
            actual$f.p.value,
            expected$f.p.value,
            tolerance = 1e-8
        )

        testthat::expect_true(
            all(
                actual$constraints[
                    ,
                    c(
                        "firm_constant",
                        "x_duplicate"
                    ),
                    drop = FALSE
                ] == 0
            )
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                parm = "firm_constant"
            ),
            "absorbed or aliased"
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                parm = "x_duplicate"
            ),
            "absorbed or aliased"
        )

        R = matrix(
            c(1, -1),
            nrow = 1L,
            dimnames = list(
                NULL,
                c("x1", "x_duplicate")
            )
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                constraints = R
            ),
            "absorbed or aliased"
        )
    }
)


###### 7.40. CR2 Wald Inference With Aliases ####

testthat::test_that(
    "CR2 joint inference preserves estimable coefficient alignment",
    {

        dat = make_fere_data()

        dat$x_duplicate = 2 * dat$x1

        dat$firm_constant = dat$firm

        fit = econ_fere(
            y ~ x1 + x2 +
                x_duplicate +
                firm_constant,
            data = dat,
            effects = "firm",
            vcov = "CR2",
            cluster = firm
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            vcov = "CR2",
            cluster = firm
        )

        actual = .econ_fere_model_test(
            object = fit
        )

        expected = .econ_fere_model_test(
            object = ref
        )

        testthat::expect_equal(
            actual$fstatistic,
            expected$fstatistic,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df1,
            expected$f.df1
        )

        testthat::expect_equal(
            actual$f.df2,
            expected$f.df2,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.p.value,
            expected$f.p.value,
            tolerance = 1e-8
        )
    }
)


###### 7.41. FE-Only Overall Significance ####

testthat::test_that(
    "FE-only models have no slope significance test",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ 1,
            data = dat,
            effects = "firm"
        )

        actual = .econ_fere_model_test(
            object = fit
        )

        testthat::expect_true(
            is.na(actual$fstatistic)
        )

        testthat::expect_equal(
            actual$f.df1,
            0L
        )

        testthat::expect_equal(
            actual$f.df2,
            df.residual(fit)
        )

        testthat::expect_true(
            is.na(actual$f.p.value)
        )

        testthat::expect_identical(
            actual$method,
            "Not available"
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit
            ),
            "No estimable coefficient restrictions"
        )
    }
)


###### 7.42. Intercept-Only Random Effects ####

testthat::test_that(
    "RE intercept-only models permit explicit intercept tests",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ 1,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        overall = .econ_fere_model_test(
            object = fit
        )

        individual = .econ_fere_wald(
            object = fit,
            parm = "(Intercept)"
        )

        inference = .econ_fere_inference(
            object = fit
        )

        testthat::expect_true(
            is.na(overall$fstatistic)
        )

        testthat::expect_equal(
            overall$f.df1,
            0L
        )

        testthat::expect_equal(
            individual$fstatistic,
            inference$statistic^2,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            individual$f.p.value,
            inference$p.value,
            tolerance = 1e-8
        )
    }
)

###### 7.43. Invalid Wald Coefficient Selection ####

testthat::test_that(
    "Wald inference validates coefficient selection",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                parm = "unknown"
            ),
            "Unknown coefficient name"
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                parm = c("x1", "x1")
            ),
            "Duplicate coefficient restrictions"
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                parm = 0L
            ),
            "Invalid coefficient positions"
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                parm = character(0)
            ),
            "No estimable coefficient restrictions"
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                parm = "x1",
                constraints = diag(2L)
            ),
            "but not both"
        )
    }
)


###### 7.44. Invalid Wald Restriction Matrices ####

testthat::test_that(
    "Wald inference validates restriction matrix structure",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        for (R in list(
            c(1, 0),
            matrix("x", nrow = 1L),
            matrix(NA_real_, nrow = 1L),
            matrix(Inf, nrow = 1L),
            matrix(
                numeric(0),
                nrow = 0L,
                ncol = 2L
            )
        )) {

            testthat::expect_error(
                .econ_fere_wald(
                    object = fit,
                    constraints = R
                ),
                "finite numeric matrix"
            )
        }

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                constraints = matrix(
                    c(1, 0, 0),
                    nrow = 1L
                )
            ),
            "one column per model coefficient"
        )

        unknown = matrix(
            1,
            nrow = 1L,
            dimnames = list(
                NULL,
                "unknown"
            )
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                constraints = unknown
            ),
            "Unknown coefficient in restriction matrix"
        )

        duplicate = matrix(
            c(1, -1),
            nrow = 1L,
            dimnames = list(
                NULL,
                c("x1", "x1")
            )
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                constraints = duplicate
            ),
            "Invalid restriction matrix column names"
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                constraints = matrix(
                    c(0, 0),
                    nrow = 1L
                )
            ),
            "restrictions must be nonzero"
        )

        dependent = rbind(
            c(1, -1),
            c(2, -2)
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = fit,
                constraints = dependent
            ),
            "linearly independent"
        )
    }
)


###### 7.45. Invalid Wald Null Hypothesis Values ####

testthat::test_that(
    "Wald inference validates null hypothesis values",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        for (rhs in list(
            numeric(0),
            NA_real_,
            Inf,
            "0",
            c(0, 0, 0),
            matrix(0, nrow = 1L)
        )) {

            testthat::expect_error(
                .econ_fere_wald(
                    object = fit,
                    parm = c("x1", "x2"),
                    rhs = rhs
                ),
                "rhs"
            )
        }

        actual = .econ_fere_wald(
            object = fit,
            parm = c("x1", "x2"),
            rhs = 0.5
        )

        expected = .econ_fere_wald(
            object = fit,
            parm = c("x1", "x2"),
            rhs = c(0.5, 0.5)
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-10
        )
    }
)

###### 7.46. Singular Hypothesis Covariance ####

testthat::test_that(
    "Wald inference rejects singular hypothesis covariance matrices",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        modified = fit

        modified$vcov[,] = matrix(
            c(1, 1, 1, 1),
            nrow = 2L
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = modified,
                parm = c("x1", "x2")
            ),
            "singular"
        )

        overall = .econ_fere_model_test(
            object = modified
        )

        testthat::expect_true(
            is.na(overall$fstatistic)
        )

        testthat::expect_true(
            is.na(overall$f.p.value)
        )

        testthat::expect_identical(
            overall$method,
            "Not available"
        )

        testthat::expect_match(
            overall$reason,
            "singular"
        )

        testthat::expect_no_error(
            .econ_fere_wald(
                object = modified,
                parm = "x1"
            )
        )
    }
)


###### 7.47. Invalid Wald Covariance Matrices ####

testthat::test_that(
    "Wald inference rejects invalid covariance matrices",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        modified = fit

        modified$vcov[1L, 1L] = NA_real_

        testthat::expect_error(
            .econ_fere_wald(
                object = modified
            ),
            "finite covariance matrix"
        )

        modified = fit

        modified$vcov[1L, 2L] =
            modified$vcov[1L, 2L] + 1

        testthat::expect_error(
            .econ_fere_wald(
                object = modified
            ),
            "symmetric covariance matrix"
        )

        modified = fit

        modified$vcov[1L, 1L] = -1

        testthat::expect_error(
            .econ_fere_wald(
                object = modified
            ),
            "not positive definite"
        )

        modified = fit

        modified$vcov[,] = matrix(
            c(1, 2, 2, 1),
            nrow = 2L
        )

        testthat::expect_error(
            .econ_fere_wald(
                object = modified
            ),
            "singular or numerically rank deficient"
        )
    }
)


###### 7.48. Wald Inference With Different Parameter Scales ####

testthat::test_that(
    "Wald covariance validation accommodates parameter scaling",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        modified = fit

        S = diag(
            c(1e-6, 1e6)
        )

        modified$coefficients[] = as.numeric(
            S %*% coef(fit)
        )

        modified$vcov[,] =
            S %*% vcov(fit) %*% S

        original = .econ_fere_wald(
            object = fit
        )

        rescaled = .econ_fere_wald(
            object = modified
        )

        testthat::expect_equal(
            original$statistic,
            rescaled$statistic,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            original$fstatistic,
            rescaled$fstatistic,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            original$f.p.value,
            rescaled$f.p.value,
            tolerance = 1e-8
        )
    }
)


###### 7.49. Zero-Weight Cluster Wald Inference ####

testthat::test_that(
    "Wald tests exclude zero-weight-only clusters",
    {

        dat = make_fere_data()

        dat$cluster_id = dat$firm

        dat$w[1L] = 0

        dat$cluster_id[1L] = 999L

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            vcov = "CR1",
            cluster = cluster_id
        )

        positive_data = dat[
            dat$w > 0,
        ]

        ref = econ_fere(
            y ~ x1 + x2,
            data = positive_data,
            effects = "firm",
            weights = w,
            vcov = "CR1",
            cluster = cluster_id
        )

        actual = .econ_fere_model_test(
            object = fit
        )

        expected = .econ_fere_model_test(
            object = ref
        )

        testthat::expect_equal(
            actual$fstatistic,
            expected$fstatistic,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df2,
            expected$f.df2
        )

        testthat::expect_equal(
            actual$f.p.value,
            expected$f.p.value,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$f.df2,
            length(
                unique(positive_data$cluster_id)
            ) - 1
        )
    }
)

###### 7.50. Complete Linear FE/RE Wald Inference Family ####

testthat::test_that(
    "All linear FE/RE covariance types support joint inference",
    {

        covariance_types = c(
            "classical",
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5",
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        cluster_types = c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        for (estimator in c("fe", "re")) {

            dat = if (estimator == "fe") {

                make_fere_data()

            } else {

                make_fere_re_data()
            }

            dat$cluster_id = interaction(
                dat$firm,
                dat$year,
                drop = TRUE
            )

            for (type in covariance_types) {

                if (type %in% cluster_types) {

                    fit = econ_fere(
                        y ~ x1 + x2,
                        data = dat,
                        effects = "firm",
                        estimator = estimator,
                        vcov = type,
                        cluster = cluster_id
                    )

                } else {

                    fit = econ_fere(
                        y ~ x1 + x2,
                        data = dat,
                        effects = "firm",
                        estimator = estimator,
                        vcov = type
                    )
                }

                actual = .econ_fere_model_test(
                    object = fit
                )

                testthat::expect_true(
                    is.finite(actual$statistic) &&
                        actual$statistic >= 0
                )

                testthat::expect_true(
                    is.finite(actual$fstatistic) &&
                        actual$fstatistic >= 0
                )

                testthat::expect_equal(
                    actual$f.df1,
                    2L
                )

                testthat::expect_true(
                    is.finite(actual$f.df2) &&
                        actual$f.df2 > 0
                )

                testthat::expect_true(
                    is.finite(actual$f.p.value) &&
                        actual$f.p.value >= 0 &&
                        actual$f.p.value <= 1
                )

                testthat::expect_equal(
                    actual$n_restrictions,
                    2L
                )

                testthat::expect_identical(
                    actual$vcov_type,
                    type
                )

                testthat::expect_true(
                    actual$method != "Not available"
                )
            }
        }
    }
)


#### 8. Prediction Tests ####

###### 8.1. Single-Way FE In-Sample Predictions ####

testthat::test_that(
    "FE in-sample predictions reproduce fitted values",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        testthat::expect_equal(
            predict(fit),
            fitted(fit),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            unname(predict(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            fitted(fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            length(predict(fit)),
            nrow(dat)
        )
    }
)


###### 8.2. Weighted Multi-Way FE Predictions ####

testthat::test_that(
    "Weighted multi-way FE predictions reproduce WLS",
    {

        dat = make_fere_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            ),
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                factor(employee),
            data = dat,
            weights = w
        )

        testthat::expect_equal(
            predict(fit),
            fitted(fit),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            unname(predict(fit)),
            unname(fitted(ref)),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            fitted(fit),
            tolerance = 1e-8
        )
    }
)

###### 8.3. Single-Way FE Out-of-Sample Predictions ####

testthat::test_that(
    "FE predictions for new observations match dummy-variable OLS",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        new = data.frame(
            firm = c(1, 3, 5, 12),
            x1 = c(-1, 0, 1, 2),
            x2 = c(0.5, -0.5, 1, 0)
        )

        actual = predict(
            fit,
            newdata = new
        )

        expected = stats::predict(
            ref,
            newdata = new
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-8
        )

        testthat::expect_length(
            actual,
            nrow(new)
        )

        testthat::expect_identical(
            names(actual),
            row.names(new)
        )

        testthat::expect_true(
            all(is.finite(actual))
        )
    }
)


###### 8.4. Multi-Way FE Out-of-Sample Predictions ####

testthat::test_that(
    "Multi-way FE predicts new covariates and known groups",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            ),
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                factor(employee),
            data = dat,
            weights = w
        )

        new = data.frame(
            firm = c(1, 4, 7, 12),
            year = c(2020, 2021, 2023, 2024),
            employee = c(1, 2, 3, 1),
            x1 = c(-1, 0, 1, 2),
            x2 = c(0.5, -0.5, 1, 0)
        )

        actual = predict(
            fit,
            newdata = new
        )

        expected = stats::predict(
            ref,
            newdata = new
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-8
        )

        testthat::expect_length(
            actual,
            nrow(new)
        )

        testthat::expect_true(
            all(is.finite(actual))
        )
    }
)


###### 8.5. New Identified Fixed-Effect Combinations ####

testthat::test_that(
    "Previously unobserved but identified FE combinations are predictable",
    {

        dat = make_fere_data()

        training = dat[
            !(dat$firm == 1L & dat$year == 2024L),
        ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = training,
            effects = c("firm", "year")
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year),
            data = training
        )

        new = data.frame(
            firm = 1L,
            year = 2024L,
            x1 = 0.5,
            x2 = -0.5
        )

        testthat::expect_false(
            any(
                training$firm == 1L &
                    training$year == 2024L
            )
        )

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_true(
            is.finite(actual)
        )

        testthat::expect_equal(
            actual,
            stats::predict(
                ref,
                newdata = new
            ),
            tolerance = 1e-8
        )
    }
)

###### 8.6. Previously Unseen Single-Way Fixed Effects ####

testthat::test_that(
    "Unseen FE levels return NA or explicit errors",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        new = data.frame(
            firm = c(1L, 999L, 3L),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1)
        )

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_true(
            is.finite(actual[1L])
        )

        testthat::expect_true(
            is.na(actual[2L])
        )

        testthat::expect_true(
            is.finite(actual[3L])
        )

        testthat::expect_length(
            actual,
            3L
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                new_levels = "error"
            ),
            "previously unseen fixed-effect levels"
        )
    }
)


###### 8.7. Previously Unseen Multi-Way Fixed Effects ####

testthat::test_that(
    "Any unseen grouping dimension invalidates the prediction row",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year")
        )

        new = data.frame(
            firm = c(1L, 999L, 2L, 999L),
            year = c(2020L, 2021L, 9999L, 9999L),
            x1 = c(0, 1, 2, 3),
            x2 = c(1, 0, -1, 2)
        )

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_true(
            is.finite(actual[1L])
        )

        testthat::expect_true(
            all(is.na(actual[2:4]))
        )

        testthat::expect_length(
            actual,
            nrow(new)
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                new_levels = "error"
            ),
            "previously unseen fixed-effect levels"
        )
    }
)


###### 8.8. Grouping Identifier Types ####

testthat::test_that(
    "FE prediction matches grouping labels independently of factor order",
    {

        dat = make_fere_data()

        dat$firm_label = paste0(
            "Firm_",
            dat$firm
        )

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm_label"
        )

        new = data.frame(
            firm_label = c(
                "Firm_1",
                "Firm_2",
                "Firm_3"
            ),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1)
        )

        expected = predict(
            fit,
            newdata = new
        )

        new$firm_label = factor(
            new$firm_label,
            levels = rev(
                unique(dat$firm_label)
            )
        )

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-10
        )

        testthat::expect_true(
            all(is.finite(actual))
        )
    }
)

###### 8.9. Disconnected Fixed-Effect Predictions ####

testthat::test_that(
    "Predictions reject unidentified combinations across components",
    {

        dat = make_fere_data()

        keep =
            (dat$firm <= 6L & dat$year <= 2021L) |
            (dat$firm > 6L & dat$year >= 2022L)

        dat = dat[keep, ]

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year")
        )

        new = data.frame(
            firm = c(1L, 7L, 1L, 7L),
            year = c(2020L, 2024L, 2024L, 2020L),
            x1 = c(0, 1, 0, 1),
            x2 = c(1, 0, 1, 0)
        )

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_true(
            all(is.finite(actual[1:2]))
        )

        testthat::expect_true(
            all(is.na(actual[3:4]))
        )

        testthat::expect_no_error(
            predict(
                fit,
                newdata = new[1:2, ],
                nonestimable = "error"
            )
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                nonestimable = "error"
            ),
            "not estimable"
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            fitted(fit),
            tolerance = 1e-8
        )
    }
)


###### 8.10. Nested Fixed-Effect Predictions ####

testthat::test_that(
    "Nested FE predictions reject inconsistent grouping combinations",
    {

        dat = make_fere_data()

        dat$region =
            (dat$firm - 1L) %/% 3L + 1L

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "region"
            ),
            weights = w
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w
        )

        new = data.frame(
            firm = c(1L, 1L, 12L),
            year = c(2020L, 2020L, 2024L),
            region = c(1L, 2L, 4L),
            x1 = c(0, 0, 1),
            x2 = c(1, 1, 0)
        )

        actual = predict(
            fit,
            newdata = new
        )

        expected = predict(
            ref,
            newdata = new[c(1L, 3L), ]
        )

        testthat::expect_equal(
            actual[c(1L, 3L)],
            expected,
            tolerance = 1e-8
        )

        testthat::expect_true(
            is.na(actual[2L])
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                nonestimable = "error"
            ),
            "not estimable"
        )
    }
)


###### 8.11. Fixed-Effect Dimension Ordering ####

testthat::test_that(
    "Identified predictions are invariant to FE dimension ordering",
    {

        dat = make_fere_data()

        dat$region =
            (dat$firm - 1L) %/% 3L + 1L

        first = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "region"
            ),
            weights = w
        )

        second = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "region",
                "year",
                "firm"
            ),
            weights = w
        )

        new = dat[
            c(1L, 25L, 75L, 120L),
        ]

        new$x1 = new$x1 + 0.5

        actual = predict(
            first,
            newdata = new
        )

        expected = predict(
            second,
            newdata = new
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-8
        )

        testthat::expect_true(
            all(is.finite(actual))
        )
    }
)

###### 8.12. Predictions With Absorbed Regressors ####

testthat::test_that(
    "FE predictions enforce identification of absorbed regressors",
    {

        dat = make_fere_data()

        dat$firm_constant =
            2 * dat$firm

        fit = econ_fere(
            y ~ x1 + x2 + firm_constant,
            data = dat,
            effects = "firm"
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        new = data.frame(
            firm = c(1L, 1L, 2L),
            x1 = c(0, 0, 1),
            x2 = c(1, 1, 0),
            firm_constant = c(2, 3, 4)
        )

        actual = predict(
            fit,
            newdata = new
        )

        expected = predict(
            ref,
            newdata = new[c(1L, 3L), ]
        )

        testthat::expect_true(
            is.na(coef(fit)[["firm_constant"]])
        )

        testthat::expect_equal(
            actual[c(1L, 3L)],
            expected,
            tolerance = 1e-8
        )

        testthat::expect_true(
            is.na(actual[2L])
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                nonestimable = "error"
            ),
            "not estimable"
        )
    }
)


###### 8.13. Predictions With Collinear Regressors ####

testthat::test_that(
    "FE predictions enforce original collinearity relationships",
    {

        dat = make_fere_data()

        dat$x_duplicate =
            2 * dat$x1

        fit = econ_fere(
            y ~ x1 + x2 + x_duplicate,
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        new = data.frame(
            firm = c(1L, 2L, 3L),
            x1 = c(1, 1, 2),
            x2 = c(0, 0, 1),
            x_duplicate = c(2, 3, 4)
        )

        actual = predict(
            fit,
            newdata = new
        )

        expected = predict(
            ref,
            newdata = new[c(1L, 3L), ]
        )

        testthat::expect_equal(
            actual[c(1L, 3L)],
            expected,
            tolerance = 1e-8
        )

        testthat::expect_true(
            is.na(actual[2L])
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                nonestimable = "error"
            ),
            "not estimable"
        )
    }
)


###### 8.14. Jointly Absorbed Multi-Way Regressors ####

testthat::test_that(
    "FE predictions detect jointly absorbed regressors",
    {

        dat = make_fere_data()

        dat$joint_constant =
            2 * dat$firm +
            0.5 * (dat$year - 2020)

        fit = econ_fere(
            y ~ x1 + x2 + joint_constant,
            data = dat,
            effects = c("firm", "year")
        )

        new = dat[
            c(1L, 25L, 75L),
        ]

        new$joint_constant[2L] =
            new$joint_constant[2L] + 1

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_true(
            is.na(coef(fit)[["joint_constant"]])
        )

        testthat::expect_true(
            all(is.finite(actual[c(1L, 3L)]))
        )

        testthat::expect_true(
            is.na(actual[2L])
        )
    }
)

###### 8.15. Factor and Interaction Predictions ####

testthat::test_that(
    "FE predictions preserve factors and interaction coding",
    {

        dat = make_fere_data()

        dat$category = factor(
            rep(
                c("A", "B", "C"),
                length.out = nrow(dat)
            )
        )

        fit = econ_fere(
            y ~ x1 * category + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = stats::lm(
            y ~ x1 * category +
                x2 +
                factor(firm),
            data = dat,
            weights = w
        )

        new = data.frame(
            firm = c(1L, 2L, 3L, 4L),
            x1 = c(-1, 0, 1, 2),
            x2 = c(1, 0, 1, 0),
            category = factor(
                c("A", "C", "B", "A"),
                levels = c("C", "B", "A")
            )
        )

        actual = predict(
            fit,
            newdata = new
        )

        expected = stats::predict(
            ref,
            newdata = new
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            fitted(fit),
            tolerance = 1e-8
        )
    }
)


###### 8.16. Polynomial and Transformed Predictions ####

testthat::test_that(
    "FE predictions preserve training-dependent formula transformations",
    {

        dat = make_fere_data()

        dat$x_positive =
            exp(dat$x2)

        fit = econ_fere(
            y ~ poly(x1, 2) +
                log(x_positive) +
                I(x2^2),
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ poly(x1, 2) +
                log(x_positive) +
                I(x2^2) +
                factor(firm),
            data = dat
        )

        new = data.frame(
            firm = c(1L, 2L, 3L),
            x1 = c(-0.2, 0.4, 1.5),
            x2 = c(0.1, -0.4, 0.7),
            x_positive = c(0.5, 1, 2)
        )

        actual = predict(
            fit,
            newdata = new
        )

        expected = stats::predict(
            ref,
            newdata = new
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new[2L, , drop = FALSE]
            ),
            actual[2L],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            fitted(fit),
            tolerance = 1e-8
        )
    }
)


###### 8.17. Standardized Predictor Predictions ####

testthat::test_that(
    "FE predictions reuse training centering and scaling",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ scale(x1) + x2,
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ scale(x1) +
                x2 +
                factor(firm),
            data = dat
        )

        new = data.frame(
            firm = c(1L, 2L, 3L),
            x1 = c(10, 11, 12),
            x2 = c(1, 0, -1)
        )

        actual = predict(
            fit,
            newdata = new
        )

        expected = stats::predict(
            ref,
            newdata = new
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new[1L, , drop = FALSE]
            ),
            actual[1L],
            tolerance = 1e-8
        )
    }
)


###### 8.18. Unknown Ordinary Regression Factor Levels ####

testthat::test_that(
    "Prediction rejects unseen ordinary regression factor levels",
    {

        dat = make_fere_data()

        dat$category = factor(
            rep(
                c("A", "B"),
                length.out = nrow(dat)
            )
        )

        fit = econ_fere(
            y ~ x1 + x2 + category,
            data = dat,
            effects = "firm"
        )

        new = data.frame(
            firm = 1L,
            x1 = 1,
            x2 = 0,
            category = "C"
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new
            ),
            "new level"
        )
    }
)

###### 8.19. Fixed-Effects Predictions With Offsets ####

testthat::test_that(
    "FE predictions include new observation offsets",
    {

        dat = make_fere_data()

        dat$offset_value =
            0.25 * dat$x2

        fit = econ_fere(
            y ~ x1 + x2 +
                offset(offset_value),
            data = dat,
            effects = c("firm", "year"),
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                offset(offset_value),
            data = dat,
            weights = w
        )

        new = data.frame(
            firm = c(1L, 2L, 3L),
            year = c(2020L, 2021L, 2022L),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1),
            offset_value = c(0.2, 0.5, 1)
        )

        actual = predict(
            fit,
            newdata = new
        )

        expected = stats::predict(
            ref,
            newdata = new
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-8
        )

        new$offset_value =
            new$offset_value + 2

        shifted = predict(
            fit,
            newdata = new
        )

        testthat::expect_equal(
            shifted,
            actual + 2,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            fitted(fit),
            tolerance = 1e-8
        )
    }
)


###### 8.20. Fixed-Effects Predictions Without Intercept ####

testthat::test_that(
    "FE predictions support no-intercept formulas",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ 0 + x1 + x2,
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ 0 + x1 + x2 + factor(firm),
            data = dat
        )

        new = data.frame(
            firm = c(1L, 2L, 3L),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1)
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            stats::predict(
                ref,
                newdata = new
            ),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            fitted(fit),
            tolerance = 1e-8
        )
    }
)


###### 8.21. Fixed-Effects-Only Predictions ####

testthat::test_that(
    "FE-only models predict estimated group contributions",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ 1,
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = stats::lm(
            y ~ factor(firm),
            data = dat,
            weights = w
        )

        new = data.frame(
            firm = c(1L, 3L, 7L)
        )

        testthat::expect_length(
            coef(fit),
            0L
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            stats::predict(
                ref,
                newdata = new
            ),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(fit),
            fitted(fit),
            tolerance = 1e-10
        )
    }
)


###### 8.22. Multi-Way Fixed-Effects-Only Predictions ####

testthat::test_that(
    "Multi-way FE-only models support point predictions",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ 1,
            data = dat,
            effects = c("firm", "year")
        )

        ref = stats::lm(
            y ~ factor(firm) +
                factor(year),
            data = dat
        )

        new = data.frame(
            firm = c(1L, 4L, 7L),
            year = c(2020L, 2022L, 2024L)
        )

        testthat::expect_length(
            coef(fit),
            0L
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            stats::predict(
                ref,
                newdata = new
            ),
            tolerance = 1e-8
        )
    }
)

###### 8.23. Missing Prediction Observations ####

testthat::test_that(
    "FE prediction preserves incomplete observation positions",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        new = data.frame(
            firm = c(1L, 2L, NA_integer_, 4L, 5L),
            x1 = c(0, NA, 1, 2, Inf),
            x2 = c(1, 0, 1, 0, 2)
        )

        row.names(new) = paste0(
            "Observation_",
            seq_len(nrow(new))
        )

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_length(
            actual,
            nrow(new)
        )

        testthat::expect_identical(
            names(actual),
            row.names(new)
        )

        testthat::expect_true(
            all(is.finite(actual[c(1L, 4L)]))
        )

        testthat::expect_true(
            all(is.na(actual[c(2L, 3L, 5L)]))
        )

        testthat::expect_equal(
            actual[c(1L, 4L)],
            predict(
                fit,
                newdata = new[c(1L, 4L), ]
            ),
            tolerance = 1e-10
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                na.action = stats::na.fail
            ),
            "Missing or non-finite"
        )
    }
)


###### 8.24. Estimation Subsets and Missing Data ####

testthat::test_that(
    "FE predictions preserve estimation-sample alignment",
    {

        dat = make_fere_data()

        dat$x1[c(7L, 25L)] = NA

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            subset = year >= 2021,
            weights = w
        )

        expected_used = which(
            dat$year >= 2021 &
                complete.cases(
                    dat[, c("y", "x1", "x2", "w")]
                )
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            subset = year >= 2021,
            weights = w
        )

        actual = predict(
            fit,
            newdata = dat
        )

        expected = stats::predict(
            ref,
            newdata = dat
        )

        testthat::expect_identical(
            fit$used,
            expected_used
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual[expected_used],
            fitted(fit),
            tolerance = 1e-8
        )

        testthat::expect_length(
            predict(fit),
            length(expected_used)
        )

        testthat::expect_length(
            actual,
            nrow(dat)
        )
    }
)


###### 8.25. Missing Prediction Offsets ####

testthat::test_that(
    "Missing offsets invalidate only the corresponding prediction rows",
    {

        dat = make_fere_data()

        dat$offset_value =
            dat$x2 / 4

        fit = econ_fere(
            y ~ x1 + x2 +
                offset(offset_value),
            data = dat,
            effects = "firm"
        )

        new = dat[
            c(1L, 2L, 3L),
        ]

        new$offset_value[2L] =
            NA_real_

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_true(
            all(is.finite(actual[c(1L, 3L)]))
        )

        testthat::expect_true(
            is.na(actual[2L])
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                na.action = stats::na.fail
            ),
            "Missing or non-finite"
        )
    }
)

###### 8.26. Identified Zero-Weight Predictions ####

testthat::test_that(
    "Zero-weight observations remain predictable when identified",
    {

        dat = make_fere_data()

        dat$w[c(1L, 5L, 20L)] = 0

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat[dat$w > 0, ],
            weights = w
        )

        expected = stats::predict(
            ref,
            newdata = dat
        )

        testthat::expect_equal(
            predict(fit),
            expected,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            expected,
            tolerance = 1e-8
        )

        testthat::expect_length(
            predict(fit),
            nrow(dat)
        )

        testthat::expect_equal(
            nobs(fit),
            sum(dat$w > 0)
        )
    }
)


###### 8.27. Unidentified Zero-Weight Predictions ####

testthat::test_that(
    "Zero-weight observations do not identify collinear regressors",
    {

        dat = make_fere_data()

        dat$x_duplicate =
            2 * dat$x1

        dat$w[1L] = 0

        dat$x_duplicate[1L] =
            dat$x_duplicate[1L] + 1

        fit = econ_fere(
            y ~ x1 + x2 + x_duplicate,
            data = dat,
            effects = "firm",
            weights = w
        )

        actual = predict(fit)

        actual_new = predict(
            fit,
            newdata = dat
        )

        testthat::expect_true(
            is.na(coef(fit)[["x_duplicate"]])
        )

        testthat::expect_true(
            is.na(actual[1L])
        )

        testthat::expect_true(
            is.na(actual_new[1L])
        )

        testthat::expect_equal(
            actual[-1L],
            fitted(fit)[-1L],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual,
            actual_new,
            tolerance = 1e-8
        )

        testthat::expect_error(
            predict(
                fit,
                nonestimable = "error"
            ),
            "not estimable"
        )
    }
)


###### 8.28. Zero-Weight Fixed-Effect Connections ####

testthat::test_that(
    "Zero-weight observations do not connect disconnected FE structures",
    {

        dat = make_fere_data()

        connected =
            (dat$firm <= 6L & dat$year <= 2021L) |
            (dat$firm > 6L & dat$year >= 2022L)

        dat$w = ifelse(
            connected,
            1,
            0
        )

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w
        )

        actual = predict(fit)

        actual_new = predict(
            fit,
            newdata = dat
        )

        testthat::expect_true(
            all(is.finite(actual[connected]))
        )

        testthat::expect_true(
            all(is.na(actual[!connected]))
        )

        testthat::expect_equal(
            actual,
            actual_new,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            nobs(fit),
            sum(connected)
        )
    }
)

###### 8.29. Fast Fixed-Effects Prediction Pathway ####

testthat::test_that(
    "Fully identified FE predictions avoid dense reconstruction",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            )
        )

        new = dat[
            c(1L, 15L, 25L),
        ]

        prepared = .econ_fere_prediction_frame(
            object = fit,
            newdata = new
        )

        groups = .econ_fere_prediction_groups(
            object = fit,
            newdata = new
        )

        actual = .econ_fere_fe_estimability(
            object = fit,
            X = prepared$X,
            group_codes = groups$group_codes,
            max_cells = 1L
        )

        testthat::expect_identical(
            actual,
            rep(TRUE, nrow(new))
        )

        testthat::expect_true(
            all(is.finite(
                predict(
                    fit,
                    newdata = new
                )
            ))
        )
    }
)


###### 8.30. Prediction Estimability Allocation Limit ####

testthat::test_that(
    "General FE prediction protects against excessive allocations",
    {

        dat = make_fere_data()

        dat$x_duplicate =
            2 * dat$x1

        fit = econ_fere(
            y ~ x1 + x2 + x_duplicate,
            data = dat,
            effects = "firm"
        )

        new = dat[
            c(1L, 15L, 25L),
        ]

        prepared = .econ_fere_prediction_frame(
            object = fit,
            newdata = new
        )

        groups = .econ_fere_prediction_groups(
            object = fit,
            newdata = new
        )

        testthat::expect_error(
            .econ_fere_fe_estimability(
                object = fit,
                X = prepared$X,
                group_codes = groups$group_codes,
                max_cells = 1L
            ),
            "dense matrix size limit"
        )

        testthat::expect_identical(
            .econ_fere_fe_estimability(
                object = fit,
                X = prepared$X,
                group_codes = groups$group_codes
            ),
            rep(TRUE, nrow(new))
        )
    }
)


###### 8.31. High-Dimensional FE Predictions ####

testthat::test_that(
    "High-dimensional identified FE models support fast predictions",
    {

        set.seed(2026)

        dat = expand.grid(
            firm = seq_len(1500L),
            year = seq_len(5L)
        )

        N = nrow(dat)

        dat$x1 = rnorm(N)

        dat$x2 = rnorm(N)

        firm_effect = rnorm(1500L)

        year_effect = rnorm(5L)

        dat$y =
            1 +
            0.8 * dat$x1 -
            0.4 * dat$x2 +
            firm_effect[dat$firm] +
            year_effect[dat$year] +
            rnorm(N)

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year")
        )

        testthat::expect_true(
            as.double(N) *
                (
                    ncol(fit$x) +
                    sum(fit$n_groups)
                ) > 5e6
        )

        actual = predict(
            fit,
            newdata = dat
        )

        testthat::expect_length(
            actual,
            N
        )

        testthat::expect_true(
            all(is.finite(actual))
        )

        testthat::expect_equal(
            actual,
            fitted(fit),
            tolerance = 1e-8
        )

        new = data.frame(
            firm = c(1L, 750L, 1500L),
            year = c(1L, 3L, 5L),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1)
        )

        testthat::expect_true(
            all(is.finite(
                predict(
                    fit,
                    newdata = new
                )
            ))
        )
    }
)

###### 8.32. Prediction Covariance Independence ####

testthat::test_that(
    "FE point predictions are independent of covariance selection",
    {

        dat = make_fere_data()

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        covariance_types = c(
            "classical",
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5",
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        cluster_types = c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        new = data.frame(
            firm = c(1L, 2L, 3L),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1)
        )

        expected = predict(
            ref,
            newdata = new
        )

        for (type in covariance_types) {

            if (type %in% cluster_types) {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    weights = w,
                    vcov = type,
                    cluster = cluster_id
                )

            } else {

                fit = econ_fere(
                    y ~ x1 + x2,
                    data = dat,
                    effects = "firm",
                    weights = w,
                    vcov = type
                )
            }

            testthat::expect_equal(
                predict(fit),
                predict(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                predict(
                    fit,
                    newdata = new
                ),
                expected,
                tolerance = 1e-10
            )

            testthat::expect_equal(
                coef(fit),
                coef(ref),
                tolerance = 1e-10
            )
        }
    }
)

###### 8.33. Invalid Prediction Data ####

testthat::test_that(
    "FE prediction validates supplied data",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = matrix(
                    1,
                    nrow = 3L,
                    ncol = 3L
                )
            ),
            "must be a data frame"
        )

        new = data.frame(
            x1 = c(0, 1),
            x2 = c(1, 0)
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new
            ),
            "missing grouping variables"
        )

        new$firm = list(
            1L,
            2L
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new
            ),
            "Invalid prediction grouping variable"
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = data.frame(
                    firm = 1L,
                    x1 = 0
                )
            )
        )
    }
)


###### 8.34. Invalid Prediction Options ####

testthat::test_that(
    "FE prediction rejects unsupported prediction options",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        testthat::expect_error(
            predict(
                fit,
                type = "terms"
            ),
            "only type = 'response'"
        )

        testthat::expect_error(
            predict(
                fit,
                new_levels = "zero"
            ),
            "arg"
        )

        testthat::expect_error(
            predict(
                fit,
                nonestimable = "ignore"
            ),
            "arg"
        )

        testthat::expect_error(
            predict(
                fit,
                na.action = stats::na.omit
            ),
            "na.pass and na.fail"
        )

        testthat::expect_error(
            predict(
                fit,
                se.fit = NA
            ),
            "se.fit"
        )

        testthat::expect_error(
            predict(
                fit,
                interval = "unsupported"
            ),
            "arg"
        )
    }
)


###### 8.35. Empty Prediction Data ####

testthat::test_that(
    "FE prediction supports zero-row prediction datasets",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        new = dat[
            integer(0),
            ,
            drop = FALSE
        ]

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_type(
            actual,
            "double"
        )

        testthat::expect_length(
            actual,
            0L
        )
    }
)


###### 8.36. All Invalid Prediction Observations ####

testthat::test_that(
    "Prediction returns aligned NA values when no rows are valid",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        new = data.frame(
            firm = c(999L, NA_integer_, 1L),
            x1 = c(0, 1, NA),
            x2 = c(1, 0, 2)
        )

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_length(
            actual,
            3L
        )

        testthat::expect_true(
            all(is.na(actual))
        )

        testthat::expect_identical(
            names(actual),
            row.names(new)
        )
    }
)


###### 8.37. Marginal Random-Effects In-Sample Predictions ####

testthat::test_that(
    "Marginal RE predictions reproduce stored fitted values",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        actual = predict(fit)

        explicit = predict(
            fit,
            conditional = FALSE
        )

        testthat::expect_equal(
            actual,
            fitted(fit),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            actual,
            fit$fitted.marginal,
            tolerance = 1e-10
        )

        testthat::expect_identical(
            actual,
            explicit
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            actual,
            tolerance = 1e-8
        )

        testthat::expect_length(
            actual,
            nrow(dat)
        )

        testthat::expect_identical(
            names(actual),
            row.names(dat)
        )
    }
)

###### 8.38. Conditional Random-Effects In-Sample Predictions ####

testthat::test_that(
    "Conditional RE predictions reproduce stored conditional fitted values",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        marginal = predict(fit)

        conditional = predict(
            fit,
            conditional = TRUE
        )

        random_contribution =
            fit$random.effects[
                as.character(dat$firm)
            ]

        testthat::expect_equal(
            conditional,
            fit$fitted.conditional,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            unname(conditional - marginal),
            unname(random_contribution),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat,
                conditional = TRUE
            ),
            conditional,
            tolerance = 1e-8
        )

        testthat::expect_length(
            conditional,
            nrow(dat)
        )

        testthat::expect_identical(
            names(conditional),
            row.names(dat)
        )

        testthat::expect_equal(
            unname(dat$y - conditional),
            unname(fit$residuals.conditional),
            tolerance = 1e-10
        )
    }
)


###### 8.39. Independent Random-Effects Prediction Benchmark ####

testthat::test_that(
    "RE predictions reproduce independent FGLS and EBLUP calculations",
    {

        dat = make_fere_re_data()

        dat = dat[
            -c(3L, 15L, 28L, 47L, 81L),
        ]

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        sigma2_e =
            fit$variance.components[["idios"]]

        sigma2_u =
            fit$variance.components[["id"]]

        group_sizes = ave(
            rep(1, nrow(dat)),
            dat$firm,
            FUN = sum
        )

        theta = 1 - sqrt(
            sigma2_e /
                (
                    sigma2_e +
                        group_sizes * sigma2_u
                )
        )

        transformed = data.frame(
            y_star = dat$y -
                theta * ave(dat$y, dat$firm),
            intercept_star = 1 - theta,
            x1_star = dat$x1 -
                theta * ave(dat$x1, dat$firm),
            x2_star = dat$x2 -
                theta * ave(dat$x2, dat$firm),
            z_star = dat$z -
                theta * ave(dat$z, dat$firm)
        )

        ref = stats::lm(
            y_star ~ 0 +
                intercept_star +
                x1_star +
                x2_star +
                z_star,
            data = transformed
        )

        X_original = stats::model.matrix(
            ~ x1 + x2 + z,
            data = dat
        )

        expected_marginal = as.numeric(
            X_original %*% coef(ref)
        )

        marginal_residual =
            dat$y - expected_marginal

        shrinkage =
            group_sizes * sigma2_u /
            (
                sigma2_e +
                    group_sizes * sigma2_u
            )

        expected_random =
            shrinkage *
            ave(
                marginal_residual,
                dat$firm
            )

        expected_conditional =
            expected_marginal +
            expected_random

        testthat::expect_equal(
            unname(predict(fit)),
            expected_marginal,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(predict(
                fit,
                conditional = TRUE
            )),
            expected_conditional,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(predict(
                fit,
                newdata = dat
            )),
            expected_marginal,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(predict(
                fit,
                newdata = dat,
                conditional = TRUE
            )),
            expected_conditional,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(predict(
                fit,
                conditional = TRUE
            ) - predict(fit)),
            expected_random,
            tolerance = 1e-8
        )
    }
)

###### 8.40. Marginal Random-Effects Out-of-Sample Predictions ####

testthat::test_that(
    "RE marginal predictions use the original regression design",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            x1 = c(-1, 0, 1, 2),
            x2 = c(1, 0, -1, 0),
            z = c(0.5, -0.5, 1, 0)
        )

        X = stats::model.matrix(
            ~ x1 + x2 + z,
            data = new
        )

        expected = stats::setNames(
            as.numeric(X %*% coef(fit)),
            row.names(new)
        )

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-10
        )

        testthat::expect_length(
            actual,
            nrow(new)
        )

        testthat::expect_identical(
            names(actual),
            row.names(new)
        )

        testthat::expect_true(
            all(is.finite(actual))
        )

        new$firm = c(
            1L,
            2L,
            999L,
            NA_integer_
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            expected,
            tolerance = 1e-10
        )
    }
)


###### 8.41. Conditional Random-Effects Out-of-Sample Predictions ####

testthat::test_that(
    "RE conditional predictions include stored group random effects",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 2L, 10L, 80L),
            x1 = c(-1, 0, 1, 2),
            x2 = c(1, 0, -1, 0),
            z = c(0.5, -0.5, 1, 0)
        )

        marginal = predict(
            fit,
            newdata = new
        )

        conditional = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        random_contribution =
            fit$random.effects[
                as.character(new$firm)
            ]

        expected =
            marginal +
            unname(random_contribution)

        testthat::expect_equal(
            conditional,
            expected,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            unname(conditional - marginal),
            unname(random_contribution),
            tolerance = 1e-10
        )

        testthat::expect_length(
            conditional,
            nrow(new)
        )

        testthat::expect_true(
            all(is.finite(conditional))
        )
    }
)


###### 8.42. Repeated Random-Effect Groups ####

testthat::test_that(
    "Conditional RE predictions reuse the same effect within groups",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 1L, 2L, 2L),
            x1 = c(0, 1, 0, 2),
            x2 = c(1, 0, 1, -1),
            z = c(0.5, 0.5, 1, 1)
        )

        marginal = predict(
            fit,
            newdata = new
        )

        conditional = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        difference =
            conditional - marginal

        testthat::expect_equal(
            unname(difference[1L]),
            unname(difference[2L]),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            unname(difference[3L]),
            unname(difference[4L]),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new[2L, , drop = FALSE],
                conditional = TRUE
            ),
            conditional[2L],
            tolerance = 1e-10
        )
    }
)

###### 8.43. Previously Unseen Random-Effect Groups ####

testthat::test_that(
    "Unseen RE groups receive zero effects by default",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 999L, 2L, 1000L),
            x1 = c(0, 1, 2, 3),
            x2 = c(1, 0, -1, 0),
            z = c(0.5, 1, 0.5, 1)
        )

        marginal = predict(
            fit,
            newdata = new
        )

        conditional = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        explicit_zero = predict(
            fit,
            newdata = new,
            conditional = TRUE,
            new_levels = "zero"
        )

        testthat::expect_identical(
            conditional,
            explicit_zero
        )

        testthat::expect_equal(
            conditional[c(2L, 4L)],
            marginal[c(2L, 4L)],
            tolerance = 1e-10
        )

        testthat::expect_equal(
            unname(
                conditional[c(1L, 3L)] -
                    marginal[c(1L, 3L)]
            ),
            unname(
                fit$random.effects[c("1", "2")]
            ),
            tolerance = 1e-10
        )

        testthat::expect_true(
            all(is.finite(conditional))
        )
    }
)


###### 8.44. Alternative Unseen Random-Effect Policies ####

testthat::test_that(
    "Conditional RE predictions support alternative unseen-group policies",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 999L, 2L),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1),
            z = c(0.5, 1, 0.5)
        )

        actual = predict(
            fit,
            newdata = new,
            conditional = TRUE,
            new_levels = "na"
        )

        default = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        testthat::expect_true(
            is.na(actual[2L])
        )

        testthat::expect_equal(
            actual[c(1L, 3L)],
            default[c(1L, 3L)],
            tolerance = 1e-10
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                conditional = TRUE,
                new_levels = "error"
            ),
            "previously unseen random-effect levels"
        )

        testthat::expect_no_error(
            predict(
                fit,
                newdata = new,
                conditional = FALSE,
                new_levels = "error"
            )
        )
    }
)


###### 8.45. Missing Group Identifiers Versus Unseen Groups ####

testthat::test_that(
    "RE predictions distinguish missing and unseen group identifiers",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, NA_integer_, 999L),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1),
            z = c(0.5, 1, 0.5)
        )

        marginal = predict(
            fit,
            newdata = new
        )

        conditional = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        testthat::expect_true(
            all(is.finite(marginal))
        )

        testthat::expect_true(
            is.finite(conditional[1L])
        )

        testthat::expect_true(
            is.na(conditional[2L])
        )

        testthat::expect_equal(
            conditional[3L],
            marginal[3L],
            tolerance = 1e-10
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                conditional = TRUE,
                na.action = stats::na.fail
            ),
            "Missing or non-finite"
        )

        testthat::expect_no_error(
            predict(
                fit,
                newdata = new,
                conditional = FALSE,
                na.action = stats::na.fail
            )
        )
    }
)


###### 8.46. Conditional Predictions Without Grouping Columns ####

testthat::test_that(
    "Only conditional RE predictions require grouping columns",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1),
            z = c(0.5, 1, 0.5)
        )

        testthat::expect_true(
            all(is.finite(
                predict(
                    fit,
                    newdata = new
                )
            ))
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                conditional = TRUE
            ),
            "missing grouping variables"
        )

        new$firm = list(
            1L,
            2L,
            3L
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                conditional = TRUE
            ),
            "Invalid prediction grouping variable"
        )

        testthat::expect_no_error(
            predict(
                fit,
                newdata = new
            )
        )
    }
)

###### 8.47. Random-Effects Grouping Identifier Types ####

testthat::test_that(
    "Conditional RE predictions match group labels independently of factor order",
    {

        dat = make_fere_re_data()

        dat$firm_label = paste0(
            "Firm_",
            dat$firm
        )

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm_label",
            estimator = "re"
        )

        new = data.frame(
            firm_label = c(
                "Firm_1",
                "Firm_2",
                "Firm_3",
                "Unknown"
            ),
            x1 = c(0, 1, 2, 3),
            x2 = c(1, 0, -1, 0),
            z = c(0.5, 1, 0.5, 1)
        )

        expected = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        new$firm_label = factor(
            new$firm_label,
            levels = c(
                "Unknown",
                rev(unique(dat$firm_label))
            )
        )

        actual = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-10
        )

        testthat::expect_true(
            all(is.finite(actual))
        )

        marginal = predict(
            fit,
            newdata = new
        )

        testthat::expect_equal(
            actual[4L],
            marginal[4L],
            tolerance = 1e-10
        )
    }
)


###### 8.48. Random-Effects Panel Prediction Metadata ####

testthat::test_that(
    "RE prediction does not require unused panel time variables",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            time = "year",
            panel_id = "firm",
            estimator = "re"
        )

        new = dat[
            c(1L, 10L, 20L),
            c("firm", "x1", "x2", "z")
        ]

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            fit$fitted.marginal[
                c(1L, 10L, 20L)
            ],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new,
                conditional = TRUE
            ),
            fit$fitted.conditional[
                c(1L, 10L, 20L)
            ],
            tolerance = 1e-8
        )
    }
)

###### 8.49. Predictions With Zero Random-Effect Variance ####

testthat::test_that(
    "RE predictions reduce to pooled OLS when random variance is zero",
    {

        dat = expand.grid(
            year = seq_len(6L),
            firm = seq_len(30L)
        )

        dat$x1 = rep(
            c(-2, -1, 0, 0, 1, 2),
            times = 30L
        )

        dat$z =
            dat$firm / 30

        epsilon = rep(
            c(1, -2, 1, 1, -2, 1),
            times = 30L
        )

        dat$y =
            1 +
            0.8 * dat$x1 +
            0.6 * dat$z +
            epsilon

        fit = econ_fere(
            y ~ x1 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        ref = stats::lm(
            y ~ x1 + z,
            data = dat
        )

        new = data.frame(
            firm = c(1L, 10L, 999L),
            x1 = c(-1, 0, 1),
            z = c(0.2, 0.5, 1.5)
        )

        expected = stats::predict(
            ref,
            newdata = new
        )

        testthat::expect_equal(
            fit$variance.components[["id"]],
            0
        )

        testthat::expect_true(
            all(fit$random.effects == 0)
        )

        testthat::expect_equal(
            predict(fit),
            fitted(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                conditional = TRUE
            ),
            fitted(ref),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            expected,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new,
                conditional = TRUE
            ),
            expected,
            tolerance = 1e-8
        )
    }
)

###### 8.50. Random-Effects Predictions With Collinear Regressors ####

testthat::test_that(
    "RE predictions enforce the original collinearity relationships",
    {

        dat = make_fere_re_data()

        dat$x_duplicate =
            2 * dat$x1

        fit = econ_fere(
            y ~ x1 + x2 + z + x_duplicate,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        ref = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 2L, 3L),
            x1 = c(1, 1, 2),
            x2 = c(0, 0, 1),
            z = c(0.5, 1, 0.5),
            x_duplicate = c(2, 3, 4)
        )

        testthat::expect_true(
            is.na(coef(fit)[["x_duplicate"]])
        )

        for (conditional in c(FALSE, TRUE)) {

            actual = predict(
                fit,
                newdata = new,
                conditional = conditional
            )

            expected = predict(
                ref,
                newdata = new[c(1L, 3L), ],
                conditional = conditional
            )

            testthat::expect_equal(
                actual[c(1L, 3L)],
                expected,
                tolerance = 1e-8
            )

            testthat::expect_true(
                is.na(actual[2L])
            )

            testthat::expect_error(
                predict(
                    fit,
                    newdata = new,
                    conditional = conditional,
                    nonestimable = "error"
                ),
                "not estimable"
            )

            testthat::expect_equal(
                predict(
                    fit,
                    newdata = dat,
                    conditional = conditional
                ),
                predict(
                    fit,
                    conditional = conditional
                ),
                tolerance = 1e-8
            )
        }
    }
)


###### 8.51. Random-Effects Prediction With Intercept Collinearity ####

testthat::test_that(
    "RE prediction identifies restrictions involving the intercept",
    {

        dat = make_fere_re_data()

        dat$constant =
            rep(2, nrow(dat))

        fit = econ_fere(
            y ~ x1 + x2 + z + constant,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1),
            z = c(0.5, 1, 0.5),
            constant = c(2, 3, 2)
        )

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_true(
            is.na(coef(fit)[["constant"]])
        )

        testthat::expect_true(
            all(is.finite(actual[c(1L, 3L)]))
        )

        testthat::expect_true(
            is.na(actual[2L])
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                nonestimable = "error"
            ),
            "not estimable"
        )
    }
)


###### 8.52. Random-Effects Prediction With Group-Invariant Regressors ####

testthat::test_that(
    "RE predictions permit new values of identifiable group-invariant regressors",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 1L),
            x1 = c(1, 1),
            x2 = c(0, 0),
            z = c(0.5, 1.5)
        )

        marginal = predict(
            fit,
            newdata = new
        )

        conditional = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        testthat::expect_true(
            is.finite(coef(fit)[["z"]])
        )

        testthat::expect_equal(
            unname(diff(marginal)),
            unname(coef(fit)[["z"]]),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            unname(diff(conditional)),
            unname(coef(fit)[["z"]]),
            tolerance = 1e-10
        )

        testthat::expect_true(
            all(is.finite(conditional))
        )
    }
)

###### 8.53. Random-Effects Factor and Interaction Predictions ####

testthat::test_that(
    "RE predictions preserve factor and interaction coding",
    {

        dat = make_fere_re_data()

        dat$category = factor(
            rep(
                c("A", "B", "C"),
                length.out = nrow(dat)
            )
        )

        fit = econ_fere(
            y ~ x1 * category + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 2L, 3L, 4L),
            x1 = c(-1, 0, 1, 2),
            x2 = c(1, 0, -1, 0),
            z = c(0.5, 1, 0.5, 1),
            category = factor(
                c("A", "C", "B", "A"),
                levels = c("C", "B", "A")
            )
        )

        reference_data = new

        reference_data$category = factor(
            reference_data$category,
            levels = levels(dat$category)
        )

        X = stats::model.matrix(
            ~ x1 * category + x2 + z,
            data = reference_data
        )

        X = X[
            ,
            names(coef(fit)),
            drop = FALSE
        ]

        expected_marginal = stats::setNames(
            as.numeric(X %*% coef(fit)),
            row.names(new)
        )

        expected_conditional =
            expected_marginal +
            unname(
                fit$random.effects[
                    as.character(new$firm)
                ]
            )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            expected_marginal,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new,
                conditional = TRUE
            ),
            expected_conditional,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            fitted(fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat,
                conditional = TRUE
            ),
            fit$fitted.conditional,
            tolerance = 1e-8
        )
    }
)


###### 8.54. Random-Effects Polynomial Predictions ####

testthat::test_that(
    "RE predictions preserve training-dependent polynomial bases",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ poly(x1, 2) +
                I(x2^2) +
                z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 2L, 3L),
            x1 = c(-0.2, 0.4, 1.5),
            x2 = c(0.1, -0.4, 0.7),
            z = c(0.5, 1, 0.5)
        )

        basis = stats::poly(
            dat$x1,
            degree = 2
        )

        basis_new = stats::predict(
            basis,
            newdata = new$x1
        )

        X = cbind(
            1,
            basis_new,
            new$x2^2,
            new$z
        )

        expected_marginal = stats::setNames(
            as.numeric(X %*% coef(fit)),
            row.names(new)
        )

        expected_conditional =
            expected_marginal +
            unname(
                fit$random.effects[
                    as.character(new$firm)
                ]
            )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            expected_marginal,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new,
                conditional = TRUE
            ),
            expected_conditional,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new[2L, , drop = FALSE]
            ),
            expected_marginal[2L],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new[2L, , drop = FALSE],
                conditional = TRUE
            ),
            expected_conditional[2L],
            tolerance = 1e-8
        )
    }
)


###### 8.55. Random-Effects Standardized Predictor Predictions ####

testthat::test_that(
    "RE predictions reuse training centering and scaling",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ scale(x1) + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 2L, 3L),
            x1 = c(10, 11, 12),
            x2 = c(1, 0, -1),
            z = c(0.5, 1, 0.5)
        )

        standardized =
            (new$x1 - mean(dat$x1)) /
            stats::sd(dat$x1)

        X = cbind(
            1,
            standardized,
            new$x2,
            new$z
        )

        expected = stats::setNames(
            as.numeric(X %*% coef(fit)),
            row.names(new)
        )

        actual = predict(
            fit,
            newdata = new
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new[1L, , drop = FALSE]
            ),
            actual[1L],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = dat
            ),
            fitted(fit),
            tolerance = 1e-8
        )
    }
)


###### 8.56. Unknown Ordinary RE Regression Factor Levels ####

testthat::test_that(
    "RE predictions reject unknown ordinary regression factor levels",
    {

        dat = make_fere_re_data()

        dat$category = factor(
            rep(
                c("A", "B"),
                length.out = nrow(dat)
            )
        )

        fit = econ_fere(
            y ~ x1 + x2 + z + category,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = 1L,
            x1 = 1,
            x2 = 0,
            z = 0.5,
            category = "C"
        )

        for (conditional in c(FALSE, TRUE)) {

            testthat::expect_error(
                predict(
                    fit,
                    newdata = new,
                    conditional = conditional
                ),
                "new level"
            )
        }
    }
)

###### 8.57. Random-Effects Predictions With Offsets ####

testthat::test_that(
    "RE marginal and conditional predictions include formula offsets",
    {

        dat = make_fere_re_data()

        dat$offset_value =
            0.25 * dat$x2

        fit = econ_fere(
            y ~ x1 + x2 + z +
                offset(offset_value),
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 2L, 999L),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1),
            z = c(0.5, 1, 0.5),
            offset_value = c(0.2, 0.5, 1)
        )

        X = stats::model.matrix(
            ~ x1 + x2 + z,
            data = new
        )

        expected_marginal = stats::setNames(
            as.numeric(X %*% coef(fit)) +
                new$offset_value,
            row.names(new)
        )

        expected_conditional =
            expected_marginal +
            c(
                unname(
                    fit$random.effects[c("1", "2")]
                ),
                0
            )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            expected_marginal,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new,
                conditional = TRUE
            ),
            expected_conditional,
            tolerance = 1e-8
        )

        shifted = new

        shifted$offset_value =
            shifted$offset_value + 2

        for (conditional in c(FALSE, TRUE)) {

            testthat::expect_equal(
                predict(
                    fit,
                    newdata = shifted,
                    conditional = conditional
                ),
                predict(
                    fit,
                    newdata = new,
                    conditional = conditional
                ) + 2,
                tolerance = 1e-10
            )

            testthat::expect_equal(
                predict(
                    fit,
                    newdata = dat,
                    conditional = conditional
                ),
                predict(
                    fit,
                    conditional = conditional
                ),
                tolerance = 1e-8
            )
        }
    }
)


###### 8.58. Random-Effects Predictions Without Intercept ####

testthat::test_that(
    "RE predictions support no-intercept formulas",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ 0 + x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 2L, 999L),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1),
            z = c(0.5, 1, 0.5)
        )

        X = stats::model.matrix(
            ~ 0 + x1 + x2 + z,
            data = new
        )

        expected_marginal = stats::setNames(
            as.numeric(X %*% coef(fit)),
            row.names(new)
        )

        expected_conditional =
            expected_marginal +
            c(
                unname(
                    fit$random.effects[c("1", "2")]
                ),
                0
            )

        testthat::expect_false(
            "(Intercept)" %in%
                names(coef(fit))
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            expected_marginal,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new,
                conditional = TRUE
            ),
            expected_conditional,
            tolerance = 1e-8
        )
    }
)


###### 8.59. Intercept-Only Random-Effects Predictions ####

testthat::test_that(
    "Intercept-only RE models support marginal and conditional predictions",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ 1,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 2L, 999L)
        )

        expected_marginal = stats::setNames(
            rep(
                unname(coef(fit)[["(Intercept)"]]),
                nrow(new)
            ),
            row.names(new)
        )

        expected_conditional =
            expected_marginal +
            c(
                unname(
                    fit$random.effects[c("1", "2")]
                ),
                0
            )

        testthat::expect_length(
            coef(fit),
            1L
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new
            ),
            expected_marginal,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = new,
                conditional = TRUE
            ),
            expected_conditional,
            tolerance = 1e-10
        )

        without_groups = data.frame(
            unused = seq_len(3L)
        )

        testthat::expect_equal(
            predict(
                fit,
                newdata = without_groups
            ),
            expected_marginal,
            tolerance = 1e-10
        )
    }
)

###### 8.60. Missing Random-Effects Prediction Observations ####

testthat::test_that(
    "RE prediction preserves incomplete observation positions",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(
                1L,
                2L,
                NA_integer_,
                999L,
                5L
            ),
            x1 = c(0, NA, 1, 2, Inf),
            x2 = c(1, 0, 1, 0, 2),
            z = c(0.5, 1, 0.5, 1, 0.5)
        )

        row.names(new) = paste0(
            "Observation_",
            seq_len(nrow(new))
        )

        marginal = predict(
            fit,
            newdata = new
        )

        conditional = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        testthat::expect_length(
            marginal,
            nrow(new)
        )

        testthat::expect_length(
            conditional,
            nrow(new)
        )

        testthat::expect_identical(
            names(marginal),
            row.names(new)
        )

        testthat::expect_identical(
            names(conditional),
            row.names(new)
        )

        testthat::expect_true(
            all(is.finite(
                marginal[c(1L, 3L, 4L)]
            ))
        )

        testthat::expect_true(
            all(is.na(
                marginal[c(2L, 5L)]
            ))
        )

        testthat::expect_true(
            all(is.finite(
                conditional[c(1L, 4L)]
            ))
        )

        testthat::expect_true(
            all(is.na(
                conditional[c(2L, 3L, 5L)]
            ))
        )

        testthat::expect_equal(
            conditional[4L],
            marginal[4L],
            tolerance = 1e-10
        )

        for (conditional in c(FALSE, TRUE)) {

            testthat::expect_error(
                predict(
                    fit,
                    newdata = new,
                    conditional = conditional,
                    na.action = stats::na.fail
                ),
                "Missing or non-finite"
            )
        }
    }
)


###### 8.61. Random-Effects Estimation Subsets and Missing Data ####

testthat::test_that(
    "RE predictions preserve estimation-sample alignment",
    {

        dat = make_fere_re_data()

        dat$x1[c(7L, 25L)] =
            NA_real_

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re",
            subset = year >= 2021
        )

        expected_used = which(
            dat$year >= 2021 &
                complete.cases(
                    dat[, c("y", "x1", "x2", "z")]
                )
        )

        testthat::expect_identical(
            fit$used,
            expected_used
        )

        for (conditional in c(FALSE, TRUE)) {

            actual = predict(
                fit,
                newdata = dat,
                conditional = conditional
            )

            in_sample = predict(
                fit,
                conditional = conditional
            )

            testthat::expect_equal(
                actual[expected_used],
                in_sample,
                tolerance = 1e-8
            )

            testthat::expect_length(
                in_sample,
                length(expected_used)
            )

            testthat::expect_length(
                actual,
                nrow(dat)
            )

            testthat::expect_true(
                all(is.na(
                    actual[c(7L, 25L)]
                ))
            )

            testthat::expect_identical(
                names(actual),
                row.names(dat)
            )
        }
    }
)


###### 8.62. Missing Random-Effects Prediction Offsets ####

testthat::test_that(
    "Missing offsets invalidate only corresponding RE prediction rows",
    {

        dat = make_fere_re_data()

        dat$offset_value =
            0.25 * dat$x2

        fit = econ_fere(
            y ~ x1 + x2 + z +
                offset(offset_value),
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = dat[
            c(1L, 2L, 3L),
        ]

        new$offset_value[2L] =
            NA_real_

        for (conditional in c(FALSE, TRUE)) {

            actual = predict(
                fit,
                newdata = new,
                conditional = conditional
            )

            testthat::expect_true(
                all(is.finite(actual[c(1L, 3L)]))
            )

            testthat::expect_true(
                is.na(actual[2L])
            )

            testthat::expect_error(
                predict(
                    fit,
                    newdata = new,
                    conditional = conditional,
                    na.action = stats::na.fail
                ),
                "Missing or non-finite"
            )
        }
    }
)

###### 8.63. Random-Effect Groups Excluded During Estimation ####

testthat::test_that(
    "Groups excluded during RE estimation are treated as unseen",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re",
            subset = firm <= 60L
        )

        new = dat[
            match(
                c(1L, 60L, 61L, 80L),
                dat$firm
            ),
        ]

        marginal = predict(
            fit,
            newdata = new
        )

        conditional = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        testthat::expect_false(
            "61" %in% names(fit$random.effects)
        )

        testthat::expect_false(
            "80" %in% names(fit$random.effects)
        )

        testthat::expect_equal(
            conditional[3:4],
            marginal[3:4],
            tolerance = 1e-10
        )

        testthat::expect_equal(
            unname(
                conditional[1:2] -
                    marginal[1:2]
            ),
            unname(
                fit$random.effects[c("1", "60")]
            ),
            tolerance = 1e-10
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                conditional = TRUE,
                new_levels = "error"
            ),
            "previously unseen random-effect levels"
        )
    }
)

###### 8.64. Random-Effects Prediction Does Not Update Random Effects ####

testthat::test_that(
    "New outcomes do not update stored RE predictions",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        original_effects =
            fit$random.effects

        original_variances =
            fit$variance.components

        new = dat[
            c(1L, 2L, 10L, 15L),
        ]

        expected = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        new$y =
            new$y + 10000

        actual = predict(
            fit,
            newdata = new,
            conditional = TRUE
        )

        testthat::expect_equal(
            actual,
            expected,
            tolerance = 1e-10
        )

        new$y = NULL

        testthat::expect_equal(
            predict(
                fit,
                newdata = new,
                conditional = TRUE
            ),
            expected,
            tolerance = 1e-10
        )

        testthat::expect_identical(
            fit$random.effects,
            original_effects
        )

        testthat::expect_identical(
            fit$variance.components,
            original_variances
        )
    }
)

###### 8.65. Fast Random-Effects Prediction Pathway ####

testthat::test_that(
    "Full-rank RE predictions avoid dense row-space reconstruction",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = dat[
            c(1L, 15L, 25L),
        ]

        prepared = .econ_fere_prediction_frame(
            object = fit,
            newdata = new
        )

        testthat::expect_equal(
            fit$rank,
            ncol(fit$x)
        )

        actual = .econ_fere_re_estimability(
            object = fit,
            X = prepared$X,
            max_cells = 1L
        )

        testthat::expect_identical(
            actual,
            rep(TRUE, nrow(new))
        )

        testthat::expect_true(
            all(is.finite(
                predict(
                    fit,
                    newdata = new
                )
            ))
        )
    }
)


###### 8.66. Random-Effects Prediction Allocation Limit ####

testthat::test_that(
    "Rank-deficient RE prediction protects against excessive allocations",
    {

        dat = make_fere_re_data()

        dat$x_duplicate =
            2 * dat$x1

        fit = econ_fere(
            y ~ x1 + x2 + z + x_duplicate,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = dat[
            c(1L, 15L, 25L),
        ]

        prepared = .econ_fere_prediction_frame(
            object = fit,
            newdata = new
        )

        testthat::expect_true(
            fit$rank < ncol(fit$x)
        )

        testthat::expect_error(
            .econ_fere_re_estimability(
                object = fit,
                X = prepared$X,
                max_cells = 1L
            ),
            "dense matrix size limit"
        )

        testthat::expect_identical(
            .econ_fere_re_estimability(
                object = fit,
                X = prepared$X
            ),
            rep(TRUE, nrow(new))
        )

        testthat::expect_identical(
            .econ_fere_re_estimability(
                object = fit,
                X = prepared$X[
                    integer(0),
                    ,
                    drop = FALSE
                ]
            ),
            logical(0)
        )
    }
)

###### 8.67. Random-Effects Prediction Covariance Independence ####

testthat::test_that(
    "RE marginal and conditional predictions are independent of covariance selection",
    {

        dat = make_fere_re_data()

        covariance_types = c(
            "classical",
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5",
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        cluster_types = c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        ref = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 2L, 999L),
            x1 = c(0, 1, 2),
            x2 = c(1, 0, -1),
            z = c(0.5, 1, 0.5)
        )

        expected_marginal = predict(
            ref,
            newdata = new
        )

        expected_conditional = predict(
            ref,
            newdata = new,
            conditional = TRUE
        )

        for (type in covariance_types) {

            if (type %in% cluster_types) {

                fit = econ_fere(
                    y ~ x1 + x2 + z,
                    data = dat,
                    effects = "firm",
                    estimator = "re",
                    vcov = type,
                    cluster = firm
                )

            } else {

                fit = econ_fere(
                    y ~ x1 + x2 + z,
                    data = dat,
                    effects = "firm",
                    estimator = "re",
                    vcov = type
                )
            }

            testthat::expect_equal(
                predict(fit),
                predict(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                predict(
                    fit,
                    conditional = TRUE
                ),
                predict(
                    ref,
                    conditional = TRUE
                ),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                predict(
                    fit,
                    newdata = new
                ),
                expected_marginal,
                tolerance = 1e-10
            )

            testthat::expect_equal(
                predict(
                    fit,
                    newdata = new,
                    conditional = TRUE
                ),
                expected_conditional,
                tolerance = 1e-10
            )

            testthat::expect_equal(
                coef(fit),
                coef(ref),
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fit$random.effects,
                ref$random.effects,
                tolerance = 1e-10
            )

            testthat::expect_equal(
                fit$variance.components,
                ref$variance.components,
                tolerance = 1e-10
            )
        }
    }
)

###### 8.68. Invalid Random-Effects Prediction Data ####

testthat::test_that(
    "RE prediction validates supplied data",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = matrix(
                    1,
                    nrow = 3L,
                    ncol = 3L
                )
            ),
            "must be a data frame"
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = data.frame(
                    x1 = 1,
                    x2 = 0
                )
            )
        )

        testthat::expect_error(
            predict(
                fit,
                type = "terms"
            ),
            "only type = 'response'"
        )

        testthat::expect_error(
            predict(
                fit,
                na.action = stats::na.omit
            ),
            "na.pass and na.fail"
        )

        testthat::expect_error(
            predict(
                fit,
                nonestimable = "ignore"
            ),
            "arg"
        )

        testthat::expect_error(
            predict(
                fit,
                new_levels = "ignore"
            ),
            "arg"
        )

        testthat::expect_error(
            predict(
                fit,
                se.fit = TRUE
            ),
            "Random-effects prediction uncertainty"
        )

        testthat::expect_error(
            predict(
                fit,
                interval = "confidence"
            ),
            "Random-effects prediction uncertainty"
        )
    }
)


###### 8.69. Invalid Conditional Prediction Options ####

testthat::test_that(
    "FE and RE predictions validate conditional options",
    {

        dat = make_fere_re_data()

        fit_re = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        fit_fe = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            estimator = "fe"
        )

        for (conditional in list(
            NA,
            NULL,
            1,
            0,
            "TRUE",
            c(TRUE, FALSE)
        )) {

            testthat::expect_error(
                predict(
                    fit_re,
                    conditional = conditional
                ),
                "conditional"
            )
        }

        testthat::expect_error(
            predict(
                fit_fe,
                conditional = TRUE
            ),
            "only for random-effects predictions"
        )

        testthat::expect_error(
            predict(
                fit_fe,
                new_levels = "zero"
            ),
            "arg"
        )

        testthat::expect_equal(
            predict(fit_fe),
            predict(
                fit_fe,
                conditional = FALSE
            ),
            tolerance = 1e-10
        )
    }
)


###### 8.70. Empty Random-Effects Prediction Data ####

testthat::test_that(
    "RE prediction supports zero-row prediction datasets",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = dat[
            integer(0),
            ,
            drop = FALSE
        ]

        for (conditional in c(FALSE, TRUE)) {

            actual = predict(
                fit,
                newdata = new,
                conditional = conditional
            )

            testthat::expect_type(
                actual,
                "double"
            )

            testthat::expect_length(
                actual,
                0L
            )
        }
    }
)


###### 8.71. All Invalid Random-Effects Prediction Observations ####

testthat::test_that(
    "RE prediction returns aligned NA values when no rows are valid",
    {

        dat = make_fere_re_data()

        fit = econ_fere(
            y ~ x1 + x2 + z,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(
                999L,
                NA_integer_,
                1000L
            ),
            x1 = c(0, 1, NA),
            x2 = c(1, 0, 2),
            z = c(0.5, 1, 0.5)
        )

        actual = predict(
            fit,
            newdata = new,
            conditional = TRUE,
            new_levels = "na"
        )

        testthat::expect_length(
            actual,
            nrow(new)
        )

        testthat::expect_true(
            all(is.na(actual))
        )

        testthat::expect_identical(
            names(actual),
            row.names(new)
        )

        new$x1 =
            rep(NA_real_, nrow(new))

        marginal = predict(
            fit,
            newdata = new
        )

        testthat::expect_true(
            all(is.na(marginal))
        )

        testthat::expect_length(
            marginal,
            nrow(new)
        )
    }
)

###### 8.72. Complete Fixed and Random Effects Prediction Interface ####

testthat::test_that(
    "FE and RE prediction defaults remain estimator-specific",
    {

        dat = make_fere_re_data()

        fit_fe = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            estimator = "fe"
        )

        fit_re = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        new = data.frame(
            firm = c(1L, 999L),
            x1 = c(0, 1),
            x2 = c(1, 0)
        )

        fe_default = predict(
            fit_fe,
            newdata = new
        )

        re_default = predict(
            fit_re,
            newdata = new
        )

        re_conditional = predict(
            fit_re,
            newdata = new,
            conditional = TRUE
        )

        testthat::expect_true(
            is.finite(fe_default[1L])
        )

        testthat::expect_true(
            is.na(fe_default[2L])
        )

        testthat::expect_true(
            all(is.finite(re_default))
        )

        testthat::expect_true(
            all(is.finite(re_conditional))
        )

        testthat::expect_equal(
            re_conditional[2L],
            re_default[2L],
            tolerance = 1e-10
        )

        testthat::expect_equal(
            predict(
                fit_fe,
                newdata = new,
                new_levels = "na"
            ),
            fe_default,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            predict(
                fit_re,
                newdata = new,
                conditional = TRUE,
                new_levels = "zero"
            ),
            re_conditional,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            predict(fit_fe),
            fitted(fit_fe),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            predict(fit_re),
            fitted(fit_re),
            tolerance = 1e-10
        )
    }
)


###### 8.73. Fixed-Effects Prediction Standard Errors ####

testthat::test_that(
    "Classical FE prediction standard errors match lm",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        actual = predict(
            fit,
            se.fit = TRUE
        )

        expected = stats::predict(
            ref,
            se.fit = TRUE
        )

        testthat::expect_equal(
            unname(actual$fit),
            unname(expected$fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(actual$se.fit),
            unname(expected$se.fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$df,
            expected$df
        )

        testthat::expect_equal(
            actual$residual.scale,
            expected$residual.scale,
            tolerance = 1e-8
        )
    }
)


###### 8.74. Weighted Multi-Way FE Prediction Uncertainty ####

testthat::test_that(
    "Weighted multi-way FE uncertainty matches lm",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c(
                "firm",
                "year",
                "employee"
            ),
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                factor(year) +
                factor(employee),
            data = dat,
            weights = w
        )

        new = dat[c(1L, 10L, 50L), ]

        actual = predict(
            fit,
            newdata = new,
            se.fit = TRUE,
            interval = "confidence",
            level = 0.90
        )

        expected = stats::predict(
            ref,
            newdata = new,
            se.fit = TRUE,
            interval = "confidence",
            level = 0.90
        )

        testthat::expect_equal(
            unname(actual$fit),
            unname(expected$fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(actual$se.fit),
            unname(expected$se.fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$df,
            expected$df
        )
    }
)


###### 8.75. Classical FE Prediction Intervals ####

testthat::test_that(
    "FE prediction intervals incorporate future disturbances",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat
        )

        new = dat[c(1L, 20L, 90L), ]

        actual = predict(
            fit,
            newdata = new,
            interval = "prediction"
        )

        expected = stats::predict(
            ref,
            newdata = new,
            interval = "prediction"
        )

        confidence = predict(
            fit,
            newdata = new,
            interval = "confidence"
        )

        testthat::expect_equal(
            unname(actual),
            unname(expected),
            tolerance = 1e-8
        )

        testthat::expect_true(
            all(
                actual[, "upr"] -
                    actual[, "lwr"] >
                    confidence[, "upr"] -
                    confidence[, "lwr"]
            )
        )
    }
)


###### 8.76. Weighted FE Prediction Intervals ####

testthat::test_that(
    "FE prediction intervals support explicit future weights",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        new = dat[c(1L, 20L, 50L), ]

        future_weights = c(
            0.5,
            1,
            2
        )

        actual = predict(
            fit,
            newdata = new,
            se.fit = TRUE,
            interval = "prediction",
            pred.weights = future_weights
        )

        expected_margin = stats::qt(
            0.975,
            df = fit$df.residual
        ) * sqrt(
            actual$se.fit^2 +
                fit$sigma^2 / future_weights
        )

        testthat::expect_equal(
            unname(actual$fit[, "lwr"]),
            unname(
                actual$fit[, "fit"] -
                    expected_margin
            ),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            unname(actual$fit[, "upr"]),
            unname(
                actual$fit[, "fit"] +
                    expected_margin
            ),
            tolerance = 1e-10
        )
    }
)


###### 8.77. Heteroskedasticity-Robust FE Prediction Uncertainty ####

testthat::test_that(
    "FE prediction standard errors match full-design HC covariance",
    {

        dat = make_fere_data()

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        new = dat[c(1L, 20L, 50L), ]

        Z_new = stats::model.matrix(
            stats::delete.response(
                stats::terms(ref)
            ),
            data = new,
            contrasts.arg = ref$contrasts,
            xlev = ref$xlevels
        )

        covariance_types = c(
            "HC0",
            "HC1",
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )

        for (type in covariance_types) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                vcov = type
            )

            V = sandwich::vcovHC(
                ref,
                type = type
            )

            expected_se = sqrt(
                rowSums(
                    (Z_new %*% V) * Z_new
                )
            )

            actual = predict(
                fit,
                newdata = new,
                se.fit = TRUE,
                interval = "confidence"
            )

            testthat::expect_equal(
                unname(actual$se.fit),
                unname(expected_se),
                tolerance = 1e-8,
                info = type
            )

            margin = stats::qt(
                0.975,
                df = stats::df.residual(ref)
            ) * expected_se

            testthat::expect_equal(
                unname(actual$fit[, "lwr"]),
                unname(
                    predict(ref, newdata = new) -
                        margin
                ),
                tolerance = 1e-8,
                info = type
            )

            testthat::expect_error(
                predict(
                    fit,
                    interval = "prediction"
                ),
                "classical covariance"
            )
        }
    }
)


###### 8.78. Cluster-Robust FE Prediction Uncertainty ####

testthat::test_that(
    "FE prediction standard errors match full cluster covariance",
    {

        dat = make_fere_data()

        dat$cluster_id = interaction(
            dat$firm,
            dat$year,
            drop = TRUE
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        new = dat[c(1L, 20L, 50L), ]

        Z_new = stats::model.matrix(
            stats::delete.response(
                stats::terms(ref)
            ),
            data = new,
            contrasts.arg = ref$contrasts,
            xlev = ref$xlevels
        )

        covariance_types = c(
            "CR0",
            "CR1",
            "CR1p",
            "CR1S",
            "CR2",
            "CR3",
            "stata"
        )

        for (type in covariance_types) {

            fit = econ_fere(
                y ~ x1 + x2,
                data = dat,
                effects = "firm",
                weights = w,
                vcov = type,
                cluster = cluster_id
            )

            reference_type = if (
                type == "stata"
            ) {
                "CR1S"
            } else {
                type
            }

            V = clubSandwich::vcovCR(
                obj = ref,
                cluster = dat$cluster_id,
                type = reference_type,
                target = rep.int(
                    1,
                    nrow(dat)
                ),
                inverse_var = FALSE
            )

            expected_se = sqrt(
                pmax(
                    rowSums(
                        (Z_new %*% V) * Z_new
                    ),
                    0
                )
            )

            actual = predict(
                fit,
                newdata = new,
                se.fit = TRUE,
                interval = "confidence"
            )

            testthat::expect_equal(
                unname(actual$se.fit),
                unname(expected_se),
                tolerance = 1e-8,
                info = type
            )

            if (type == "CR2") {

                expected_df = vapply(
                    seq_len(nrow(Z_new)),
                    function(i) {

                        result = clubSandwich::Wald_test(
                            obj = ref,
                            constraints = Z_new[
                                i,
                                ,
                                drop = FALSE
                            ],
                            vcov = V,
                            test = "HTZ"
                        )

                        as.numeric(
                            result$df_denom[1L]
                        )
                    },
                    numeric(1)
                )

            } else {

                expected_df = length(
                    unique(dat$cluster_id)
                ) - 1
            }

            testthat::expect_equal(
                unname(as.numeric(actual$df)),
                unname(as.numeric(expected_df)),
                tolerance = 1e-7,
                info = type
            )

            margin = stats::qt(
                0.975,
                df = expected_df
            ) * expected_se

            testthat::expect_equal(
                unname(actual$fit[, "lwr"]),
                unname(
                    predict(ref, newdata = new) -
                        margin
                ),
                tolerance = 1e-7,
                info = type
            )
        }
    }
)


###### 8.79. Missing and Unseen FE Prediction Uncertainty ####

testthat::test_that(
    "FE uncertainty preserves unavailable prediction rows",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        new = data.frame(
            firm = c(1L, 999L, NA_integer_, 2L),
            x1 = c(0, 1, 2, NA_real_),
            x2 = c(1, 0, 1, 2)
        )

        actual = predict(
            fit,
            newdata = new,
            se.fit = TRUE,
            interval = "confidence"
        )

        testthat::expect_true(
            is.finite(actual$se.fit[1L])
        )

        testthat::expect_true(
            all(is.na(actual$se.fit[2:4]))
        )

        testthat::expect_true(
            all(is.na(actual$fit[2:4, ]))
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                se.fit = TRUE,
                new_levels = "error"
            ),
            "previously unseen"
        )
    }
)


###### 8.80. Rank-Deficient FE Prediction Uncertainty ####

testthat::test_that(
    "FE prediction uncertainty is invariant to redundant regressors",
    {

        dat = make_fere_data()

        dat$x3 = 2 * dat$x1

        fit = econ_fere(
            y ~ x1 + x2 + x3,
            data = dat,
            effects = "firm"
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        new = dat[c(1L, 20L, 50L), ]

        actual = predict(
            fit,
            newdata = new,
            se.fit = TRUE,
            interval = "confidence"
        )

        expected = predict(
            ref,
            newdata = new,
            se.fit = TRUE,
            interval = "confidence"
        )

        testthat::expect_equal(
            actual$fit,
            expected$fit,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$se.fit,
            expected$se.fit,
            tolerance = 1e-8
        )

        new$x3[1L] = new$x3[1L] + 1

        invalid = predict(
            fit,
            newdata = new,
            se.fit = TRUE
        )

        testthat::expect_true(
            is.na(invalid$fit[1L])
        )

        testthat::expect_true(
            is.na(invalid$se.fit[1L])
        )
    }
)


###### 8.81. Invalid FE Prediction Uncertainty Options ####

testthat::test_that(
    "FE prediction uncertainty validates additional options",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        for (value in list(
            NA,
            NULL,
            1,
            "TRUE",
            c(TRUE, FALSE)
        )) {

            testthat::expect_error(
                predict(
                    fit,
                    se.fit = value
                ),
                "se.fit"
            )
        }

        for (value in c(
            NA,
            Inf,
            0,
            1,
            -0.5,
            1.5
        )) {

            testthat::expect_error(
                predict(
                    fit,
                    interval = "confidence",
                    level = value
                ),
                "level"
            )
        }

        for (value in c(
            NA,
            Inf,
            0,
            -1
        )) {

            testthat::expect_error(
                predict(
                    fit,
                    interval = "prediction",
                    pred.weights = value
                ),
                "pred.weights"
            )
        }

        testthat::expect_error(
            predict(
                fit,
                interval = "confidence",
                pred.weights = 1
            ),
            "pred.weights"
        )
    }
)


###### 8.82. Point Prediction Compatibility ####

testthat::test_that(
    "Prediction uncertainty does not change FE point predictions",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        point = predict(fit)

        uncertainty = predict(
            fit,
            se.fit = TRUE
        )

        confidence = predict(
            fit,
            interval = "confidence"
        )

        testthat::expect_equal(
            point,
            uncertainty$fit,
            tolerance = 1e-10
        )

        testthat::expect_equal(
            unname(point),
            unname(confidence[, "fit"]),
            tolerance = 1e-10
        )

        testthat::expect_equal(
            point,
            fitted(fit),
            tolerance = 1e-10
        )

        fit_re = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            estimator = "re"
        )

        testthat::expect_error(
            predict(
                fit_re,
                se.fit = TRUE
            ),
            "Random-effects prediction uncertainty"
        )
    }
)


###### 8.83. Zero-Weight FE Prediction Uncertainty ####

testthat::test_that(
    "FE prediction uncertainty excludes zero-weight observations from estimation",
    {

        dat = make_fere_data()

        dat$w[c(1L, 5L, 20L)] = 0

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat[dat$w > 0, ],
            weights = w
        )

        actual = predict(
            fit,
            se.fit = TRUE,
            interval = "confidence"
        )

        expected = stats::predict(
            ref,
            newdata = dat,
            se.fit = TRUE,
            interval = "confidence"
        )

        testthat::expect_equal(
            unname(actual$fit),
            unname(expected$fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(actual$se.fit),
            unname(expected$se.fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$df,
            expected$df
        )

        testthat::expect_true(
            all(is.finite(
                actual$se.fit[dat$w == 0]
            ))
        )

        testthat::expect_equal(
            actual,
            predict(
                fit,
                newdata = dat,
                se.fit = TRUE,
                interval = "confidence"
            ),
            tolerance = 1e-8
        )
    }
)


###### 8.84. Unidentified Zero-Weight Prediction Uncertainty ####

testthat::test_that(
    "Unidentified zero-weight observations have missing uncertainty",
    {

        dat = make_fere_data()

        dat$x_duplicate = 2 * dat$x1

        dat$w[1L] = 0

        dat$x_duplicate[1L] =
            dat$x_duplicate[1L] + 1

        fit = econ_fere(
            y ~ x1 + x2 + x_duplicate,
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w
        )

        actual = predict(
            fit,
            se.fit = TRUE,
            interval = "confidence"
        )

        expected = predict(
            ref,
            se.fit = TRUE,
            interval = "confidence"
        )

        testthat::expect_true(
            all(is.na(actual$fit[1L, ]))
        )

        testthat::expect_true(
            is.na(actual$se.fit[1L])
        )

        testthat::expect_equal(
            actual$fit[-1L, ],
            expected$fit[-1L, ],
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$se.fit[-1L],
            expected$se.fit[-1L],
            tolerance = 1e-8
        )

        testthat::expect_error(
            predict(
                fit,
                se.fit = TRUE,
                nonestimable = "error"
            ),
            "not estimable"
        )
    }
)


###### 8.85. Disconnected FE Prediction Uncertainty ####

testthat::test_that(
    "FE prediction uncertainty respects disconnected grouping structures",
    {

        dat = make_fere_data()

        connected =
            (dat$firm <= 6L & dat$year <= 2021L) |
            (dat$firm > 6L & dat$year >= 2022L)

        dat$w[!connected] = 0

        dat$year_2021 = as.numeric(
            dat$year == 2021L
        )

        dat$year_2023 = as.numeric(
            dat$year == 2023L
        )

        dat$year_2024 = as.numeric(
            dat$year == 2024L
        )

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = c("firm", "year"),
            weights = w
        )

        ref = stats::lm(
            y ~ x1 + x2 +
                factor(firm) +
                year_2021 +
                year_2023 +
                year_2024,
            data = dat[connected, ],
            weights = w
        )

        actual = predict(
            fit,
            se.fit = TRUE,
            interval = "confidence"
        )

        expected = stats::predict(
            ref,
            newdata = dat[connected, ],
            se.fit = TRUE,
            interval = "confidence"
        )

        testthat::expect_equal(
            unname(actual$fit[connected, ]),
            unname(expected$fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(actual$se.fit[connected]),
            unname(expected$se.fit),
            tolerance = 1e-8
        )

        testthat::expect_true(
            all(is.na(actual$fit[!connected, ]))
        )

        testthat::expect_true(
            all(is.na(actual$se.fit[!connected]))
        )

        testthat::expect_equal(
            actual$df,
            expected$df
        )

        testthat::expect_equal(
            actual,
            predict(
                fit,
                newdata = dat,
                se.fit = TRUE,
                interval = "confidence"
            ),
            tolerance = 1e-8
        )
    }
)


###### 8.86. Fixed-Effects-Only Prediction Uncertainty ####

testthat::test_that(
    "FE-only models support classical and robust prediction uncertainty",
    {

        dat = make_fere_data()

        ref = stats::lm(
            y ~ factor(firm) + factor(year),
            data = dat,
            weights = w
        )

        new = dat[c(1L, 20L, 50L), ]

        Z_new = stats::model.matrix(
            stats::delete.response(
                stats::terms(ref)
            ),
            data = new,
            contrasts.arg = ref$contrasts,
            xlev = ref$xlevels
        )

        for (type in c(
            "classical",
            "HC0",
            "HC3"
        )) {

            fit = econ_fere(
                y ~ 1,
                data = dat,
                effects = c("firm", "year"),
                weights = w,
                vcov = type
            )

            V = if (type == "classical") {

                stats::vcov(ref)

            } else {

                sandwich::vcovHC(
                    ref,
                    type = type
                )
            }

            expected_se = sqrt(
                rowSums(
                    (Z_new %*% V) * Z_new
                )
            )

            actual = predict(
                fit,
                newdata = new,
                se.fit = TRUE
            )

            testthat::expect_length(
                coef(fit),
                0L
            )

            testthat::expect_equal(
                unname(actual$fit),
                unname(predict(ref, newdata = new)),
                tolerance = 1e-8,
                info = type
            )

            testthat::expect_equal(
                unname(actual$se.fit),
                unname(expected_se),
                tolerance = 1e-8,
                info = type
            )

            testthat::expect_true(
                all(actual$se.fit > 0)
            )
        }
    }
)


###### 8.87. Nested Cluster FE Prediction Uncertainty ####

testthat::test_that(
    "FE prediction uncertainty preserves nested cluster corrections",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm",
            weights = w,
            vcov = "stata",
            cluster = firm
        )

        ref = stats::lm(
            y ~ x1 + x2 + factor(firm),
            data = dat,
            weights = w
        )

        new = dat[c(1L, 20L, 50L), ]

        Z_new = stats::model.matrix(
            stats::delete.response(
                stats::terms(ref)
            ),
            data = new,
            contrasts.arg = ref$contrasts,
            xlev = ref$xlevels
        )

        V_CR0 = clubSandwich::vcovCR(
            obj = ref,
            cluster = dat$firm,
            type = "CR0",
            target = rep.int(
                1,
                nrow(dat)
            ),
            inverse_var = FALSE
        )

        N = nrow(dat)

        G = length(
            unique(dat$firm)
        )

        K = 2L

        correction =
            (G / (G - 1)) *
            ((N - 1) / (N - K))

        V = correction * V_CR0

        expected_se = sqrt(
            pmax(
                rowSums(
                    (Z_new %*% V) * Z_new
                ),
                0
            )
        )

        actual = predict(
            fit,
            newdata = new,
            se.fit = TRUE,
            interval = "confidence"
        )

        margin = stats::qt(
            0.975,
            df = G - 1
        ) * expected_se

        testthat::expect_equal(
            unname(actual$se.fit),
            unname(expected_se),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            actual$df,
            G - 1
        )

        testthat::expect_equal(
            unname(actual$fit[, "lwr"]),
            unname(
                predict(ref, newdata = new) -
                    margin
            ),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(actual$fit[, "upr"]),
            unname(
                predict(ref, newdata = new) +
                    margin
            ),
            tolerance = 1e-8
        )
    }
)


###### 8.88. Complex FE Prediction Uncertainty ####

testthat::test_that(
    "FE uncertainty supports offsets, interactions and transformations",
    {

        dat = make_fere_data()

        dat$z = factor(
            rep(
                c("A", "B"),
                length.out = nrow(dat)
            )
        )

        dat$o = seq(
            0,
            1,
            length.out = nrow(dat)
        )

        fit = econ_fere(
            y ~ x1 * z + I(x2^2) + offset(o),
            data = dat,
            effects = "firm",
            weights = w
        )

        ref = stats::lm(
            y ~ x1 * z + I(x2^2) +
                offset(o) + factor(firm),
            data = dat,
            weights = w
        )

        new = dat[c(1L, 20L, 50L), ]

        actual = predict(
            fit,
            newdata = new,
            se.fit = TRUE,
            interval = "confidence"
        )

        expected = stats::predict(
            ref,
            newdata = new,
            se.fit = TRUE,
            interval = "confidence"
        )

        testthat::expect_equal(
            unname(actual$fit),
            unname(expected$fit),
            tolerance = 1e-8
        )

        testthat::expect_equal(
            unname(actual$se.fit),
            unname(expected$se.fit),
            tolerance = 1e-8
        )

        new_changed = new

        new_changed$o =
            new_changed$o + 10

        changed = predict(
            fit,
            newdata = new_changed,
            se.fit = TRUE,
            interval = "confidence"
        )

        testthat::expect_equal(
            changed$fit,
            actual$fit + 10,
            tolerance = 1e-8
        )

        testthat::expect_equal(
            changed$se.fit,
            actual$se.fit,
            tolerance = 1e-10
        )
    }
)


###### 8.89. Empty and Invalid FE Prediction Uncertainty ####

testthat::test_that(
    "FE uncertainty preserves empty and invalid prediction dimensions",
    {

        dat = make_fere_data()

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        empty = dat[
            integer(0),
            ,
            drop = FALSE
        ]

        actual_empty = predict(
            fit,
            newdata = empty,
            se.fit = TRUE,
            interval = "confidence"
        )

        testthat::expect_equal(
            dim(actual_empty$fit),
            c(0L, 3L)
        )

        testthat::expect_length(
            actual_empty$se.fit,
            0L
        )

        testthat::expect_identical(
            colnames(actual_empty$fit),
            c("fit", "lwr", "upr")
        )

        invalid = data.frame(
            firm = c(999L, NA_integer_, 1L),
            x1 = c(0, 1, NA_real_),
            x2 = c(1, 0, 2)
        )

        actual_invalid = predict(
            fit,
            newdata = invalid,
            se.fit = TRUE,
            interval = "confidence"
        )

        testthat::expect_equal(
            dim(actual_invalid$fit),
            c(3L, 3L)
        )

        testthat::expect_true(
            all(is.na(actual_invalid$fit))
        )

        testthat::expect_true(
            all(is.na(actual_invalid$se.fit))
        )

        testthat::expect_identical(
            names(actual_invalid$se.fit),
            row.names(invalid)
        )
    }
)


###### 8.90. FE Prediction Uncertainty Allocation Limit ####

testthat::test_that(
    "High-dimensional FE uncertainty enforces allocation safeguards",
    {

        set.seed(2026)

        dat = data.frame(
            firm = rep(
                seq_len(1200L),
                each = 5L
            )
        )

        N = nrow(dat)

        dat$x1 = rnorm(N)

        dat$x2 = rnorm(N)

        firm_effect = rnorm(1200L)

        dat$y =
            1 +
            0.7 * dat$x1 -
            0.3 * dat$x2 +
            firm_effect[dat$firm] +
            rnorm(N)

        fit = econ_fere(
            y ~ x1 + x2,
            data = dat,
            effects = "firm"
        )

        new = dat[
            c(1L, 100L, 1000L),
            ,
            drop = FALSE
        ]

        testthat::expect_true(
            all(is.finite(
                predict(
                    fit,
                    newdata = new
                )
            ))
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                se.fit = TRUE
            ),
            "dense matrix size limit"
        )

        testthat::expect_error(
            predict(
                fit,
                newdata = new,
                interval = "confidence"
            ),
            "dense matrix size limit"
        )
    }
)