#### 1. Grouped Data Preparation ####

.econ_fere_prepare = function(
    formula,
    data,
    effects,
    time = NULL,
    panel_id = NULL,
    weights_expr = NULL,
    subset_expr = NULL,
    na.action = stats::na.omit,
    enclos = parent.frame()
) {

    ###### 1.1. Validate Grouping Variables ####

    if (!inherits(formula, "formula")) {
        stop("'formula' must be a formula.", call. = FALSE)
    }

    if (!is.data.frame(data)) {
        stop("'data' must be a data frame.", call. = FALSE)
    }

    valid_names = function(x) {
        is.character(x) &&
            length(x) > 0L &&
            !anyNA(x) &&
            all(nzchar(x)) &&
            !anyDuplicated(x) &&
            all(x %in% names(data))
    }

    if (!valid_names(effects)) {
        stop(
            "'effects' must contain unique, existing column names.",
            call. = FALSE
        )
    }

    if (!is.null(time) && (
        !is.character(time) ||
        length(time) != 1L ||
        !valid_names(time)
    )) {
        stop(
            "'time' must name an existing column.",
            call. = FALSE
        )
    }

    if (!is.null(panel_id) && (
        !is.character(panel_id) ||
        length(panel_id) != 1L ||
        !valid_names(panel_id)
    )) {
        stop(
            "'panel_id' must name an existing column.",
            call. = FALSE
        )
    }

    if (!is.null(panel_id) && is.null(time)) {
        stop(
            "'panel_id' requires a 'time' variable.",
            call. = FALSE
        )
    }

    if (!is.null(panel_id) && identical(panel_id, time)) {
        stop(
            "'panel_id' and 'time' must identify different columns.",
            call. = FALSE
        )
    }

    index_names = unique(
        c(effects, time, panel_id)
    )

    for (name in index_names) {

        x = data[[name]]

        if (is.matrix(x) || is.list(x) ||
            !is.atomic(x) || is.complex(x)) {
            stop(
                "Grouping and index columns must contain atomic values.",
                call. = FALSE
            )
        }
    }


    ###### 1.2. Validate Missing-Data Action ####

    if (is.character(na.action) &&
        length(na.action) == 1L &&
        !is.na(na.action)) {

        na.action = match.fun(na.action)
    }

    supported_na = identical(na.action, stats::na.omit) ||
        identical(na.action, stats::na.exclude) ||
        identical(na.action, stats::na.fail)

    if (!supported_na) {
        stop(
            "Supported NA actions are na.omit, na.exclude, and na.fail.",
            call. = FALSE
        )
    }


    ###### 1.3. Reuse EconR Model-Frame Preparation ####

    # Create a local copy with standardized row names
    model_data = as.data.frame(data)

    row.names(model_data) = NULL

    # Reuse existing EconR sample-handling infrastructure
    mf0 = .econ_model_frame(
        formula = formula,
        data = model_data,
        weights_expr = weights_expr,
        subset_expr = subset_expr,
        na.action = na.action,
        enclos = enclos
    )

    mf = mf0$frame
    used = mf0$used

    if (length(used) != nrow(mf) ||
        anyNA(used) ||
        anyDuplicated(used) ||
        any(used < 1L | used > nrow(data))) {
        stop(
            "Could not align the estimation sample with data.",
            call. = FALSE
        )
    }


    ###### 1.4. Align Group and Panel Identifiers ####

    index = data[
        used,
        index_names,
        drop = FALSE
    ]

    complete_index = stats::complete.cases(index)

    if (!all(complete_index)) {

        if (identical(na.action, stats::na.fail)) {
            stop(
                "Missing values in grouping or index variables.",
                call. = FALSE
            )
        }

        mf = mf[complete_index, , drop = FALSE]
        used = used[complete_index]
        index = index[complete_index, , drop = FALSE]
    }

    if (nrow(mf) == 0L) {
        stop(
            "No complete observations available for estimation.",
            call. = FALSE
        )
    }


    ###### 1.5. Validate Panel Index When Specified ####

    panel = !is.null(panel_id)

    if (panel) {

        panel_index = index[
            ,
            c(panel_id, time),
            drop = FALSE
        ]

        if (anyDuplicated(panel_index)) {
            stop(
                "Duplicate panel_id-time observations detected.",
                call. = FALSE
            )
        }
    }


    ###### 1.6. Construct Group Dimensions ####

    group_codes = lapply(
        effects,
        function(name) {
            match(
                index[[name]],
                unique(index[[name]])
            )
        }
    )

    names(group_codes) = effects

    group_sizes = lapply(
        group_codes,
        function(code) {
            tabulate(
                code,
                nbins = max(code)
            )
        }
    )

    n_groups = vapply(
        group_sizes,
        length,
        integer(1)
    )

    group_levels = lapply(
        effects,
        function(name) unique(index[[name]])
    )

    names(group_levels) = effects


    ###### 1.7. Optional Panel Statistics ####

    panel_info = NULL

    if (panel) {

        panel_ids = unique(index[[panel_id]])
        periods = unique(index[[time]])

        counts = tabulate(
            match(index[[panel_id]], panel_ids),
            nbins = length(panel_ids)
        )

        panel_info = list(
            id = panel_id,
            time = time,
            n_individuals = length(panel_ids),
            n_periods = length(periods),
            observations_per_individual = counts,
            balanced = nrow(index) ==
                length(panel_ids) * length(periods)
        )
    }


    ###### 1.8. Construct Model Components ####

    terms_object = attr(mf, "terms")

    y = stats::model.response(mf)

    if (!is.numeric(y) ||
        is.matrix(y) ||
        NCOL(y) != 1L ||
        is.complex(y) ||
        any(!is.finite(y))) {
        stop(
            "Linear FE/RE requires one finite numeric response.",
            call. = FALSE
        )
    }

    X = stats::model.matrix(
        terms_object,
        data = mf
    )

    if (any(!is.finite(X))) {
        stop(
            "The model matrix contains non-finite values.",
            call. = FALSE
        )
    }

    w = stats::model.weights(mf)

    if (is.null(w)) {
        w = rep.int(1, nrow(mf))
    }

    if (!any(w > 0)) {
        stop(
            "At least one observation must have positive weight.",
            call. = FALSE
        )
    }

    offset = stats::model.offset(mf)

    if (is.null(offset)) {
        offset = rep.int(0, nrow(mf))
    }

    if (any(!is.finite(offset))) {
        stop(
            "Model offsets must be finite.",
            call. = FALSE
        )
    }


    ###### 1.9. Return Prepared Data ####

    omitted = setdiff(
        seq_len(nrow(data)),
        used
    )

    if (length(omitted) == 0L) {
        omitted = NULL
    }

    list(
        formula = formula,
        terms = terms_object,
        frame = mf,
        y = y,
        X = X,
        offset = offset,
        weights = w,
        effects = effects,
        index = index,
        group_codes = group_codes,
        group_levels = group_levels,
        group_sizes = group_sizes,
        n_groups = n_groups,
        time = time,
        panel_id = panel_id,
        panel = panel,
        panel_info = panel_info,
        used = used,
        omitted = omitted,
        nobs = nrow(mf),
        contrasts = attr(X, "contrasts"),
        xlevels = stats::.getXlevels(
            terms_object,
            mf
        )
    )
}


#### 2. Single-Way Linear Fixed Effects ####

###### 2.1. Public FE/RE Interface ####

#' Fixed and Random Effects Regression
#'
#' Estimates econometric models with fixed or random effects
#' for grouped cross-sectional and longitudinal data.
#'
#' @param formula Model formula.
#' @param data A data frame.
#' @param effects Character vector identifying one or more
#'   grouping variables for fixed effects, or a single
#'   grouping variable for random effects.
#' @param time Optional time variable.
#' @param panel_id Optional individual panel identifier.
#' @param model Model family. Currently supports "lm".
#' @param estimator Estimator. Currently supports "fe"
#'   for fixed effects and "re" for random effects.
#' @param weights Optional nonnegative observation weights.
#'   Non-unit observation weights are currently supported
#'   only for fixed-effects estimation.
#' @param subset Optional subset of observations.
#' @param na.action Missing-data handling function.
#' @param vcov Covariance estimator. Currently supports
#'   "classical", "HC0", "HC1", "HC2", "HC3", "HC4",
#'   "HC4m", "HC5", "CR0", "CR1", "CR1p", "CR1S",
#'   "CR2", "CR3", and "stata".
#' @param cluster Optional clustering variable, evaluated
#'   in the supplied data. Required for clustered covariance
#'   estimation.
#'
#' @details
#' The current implementation supports single-way, two-way,
#' and multi-way linear fixed effects through weighted within
#' transformations, as well as single-way linear random
#' effects through feasible generalized least squares.
#'
#' \strong{Fixed Effects}
#'
#' Multi-way fixed effects are absorbed using alternating
#' projections. Absorbed degrees of freedom account for the
#' rank of the combined fixed-effects indicator matrix,
#' including nested and disconnected grouping structures.
#'
#' Regressors absorbed by the specified fixed effects and
#' collinear slope coefficients are reported as NA.
#'
#' Each observed group must contain at least one positive-weight
#' observation. Classical inference requires positive residual
#' degrees of freedom after accounting for absorbed effects.
#'
#' Single-way fixed effects are returned as a named numeric
#' vector. Multi-way fixed effects are returned as a named
#' list containing one numeric vector per grouping dimension.
#' Individual multi-way fixed-effect coefficients may not be
#' uniquely identified without normalization.
#'
#' Multi-way absorption currently uses a relative convergence
#' tolerance of 1e-12 and a maximum of 10000 iterations.
#' Numerically absorbed regressors are identified using a
#' relative tolerance of 1e-10.
#'
#' \strong{High-Dimensional Fixed Effects}
#'
#' For two-way fixed effects, absorbed degrees of freedom
#' are calculated using connected components of a bipartite
#' graph, without constructing a dummy-variable matrix.
#'
#' For three or more fixed-effect dimensions, the absorbed
#' rank is calculated through sparse QR decomposition using
#' the Matrix package, with a relative rank tolerance of 1e-10.
#'
#' Singleton groups are retained in the estimation sample.
#' Observations with zero weights do not contribute to the
#' absorbed rank calculation.
#'
#' Sparse rank calculations remain subject to numerical
#' precision and available computational resources.
#'
#' \strong{Random Effects}
#'
#' Random-effects variance components are estimated using
#' the Swamy-Arora quadratic-form estimator with
#' degrees-of-freedom correction.
#'
#' Group-specific quasi-demeaning parameters accommodate
#' unequal numbers of observations across groups.
#'
#' Random effects retain the overall intercept and
#' group-invariant regressors when these coefficients
#' are identifiable. Collinear coefficients are reported
#' as NA.
#'
#' Negative estimated random-effect variances are truncated
#' at zero. A zero random-effect variance reduces the
#' transformed regression to pooled ordinary least squares.
#'
#' Random-effects estimation requires at least two groups,
#' sufficient within and between degrees of freedom, and
#' a positive estimated idiosyncratic variance.
#'
#' Non-unit observation weights, multi-way random effects,
#' and correlated random effects are not currently supported.
#'
#' \strong{Covariance Estimation}
#'
#' Classical, heteroskedasticity-robust, and one-way
#' cluster-robust covariance estimation are supported
#' for linear fixed and random effects.
#'
#' The availability of individual covariance estimators
#' depends on model identification, the clustering structure,
#' numerical precision, and computational requirements.
#'
#' \strong{Heteroskedasticity-Robust Covariance}
#'
#' Heteroskedasticity-robust covariance estimation is
#' available through HC0, HC1, HC2, HC3, HC4, HC4m,
#' and HC5.
#'
#' For fixed effects, the HC1 finite-sample correction
#' accounts for the rank of the absorbed fixed effects.
#'
#' Leverage-adjusted HC estimators account for both
#' absorbed fixed effects and within-transformed
#' regressors. For random effects, leverage is calculated
#' from the quasi-demeaned regression design.
#'
#' Single-way weighted fixed-effect leverage is calculated
#' directly from observation weights and group weight totals.
#' Multi-way absorbed leverage is calculated using an
#' orthogonal basis of the weighted fixed-effect indicator
#' space.
#'
#' The multi-way leverage calculation currently uses a
#' dense QR decomposition with a five-million-element
#' allocation limit.
#'
#' Leverage-adjusted HC covariance estimation is rejected
#' when observations have leverage numerically close to one.
#' Other supported covariance estimators remain available
#' for such specifications, subject to their own requirements.
#'
#' \strong{Cluster-Robust Covariance}
#'
#' One-way cluster-robust covariance estimation is
#' available through CR0, CR1, CR1p, CR1S, CR2, CR3,
#' and stata.
#'
#' CR0, CR1, CR1p, CR1S, and stata are calculated by
#' aggregating transformed regression scores within
#' clusters and applying the selected scalar
#' finite-sample correction.
#'
#' Let N denote the number of positive-weight observations,
#' G the number of positive-weight clusters, and p the
#' relevant rank-based parameter count.
#'
#' CR0 applies no finite-sample correction.
#'
#' CR1 multiplies CR0 by G / (G - 1).
#'
#' CR1p multiplies CR0 by G / (G - p).
#'
#' CR1S multiplies CR0 by the product of G / (G - 1)
#' and (N - 1) / (N - p).
#'
#' For fixed effects, CR1p and CR1S use the combined rank
#' of estimable slope coefficients and absorbed fixed
#' effects. For random effects, they use the rank of the
#' quasi-demeaned regression design.
#'
#' CR1p requires the number of clusters to exceed the
#' relevant parameter count. Consequently, CR1p may be
#' unavailable when clustering at the fixed-effect level.
#'
#' \strong{Advanced Cluster-Robust Covariance}
#'
#' CR2 uses bias-reduced linearization with cluster-specific
#' adjustment matrices. CR3 uses an approximate
#' leave-one-cluster-out jackknife adjustment.
#'
#' CR2 and CR3 are calculated using the clubSandwich
#' package and an equivalent full-rank linear regression.
#'
#' For fixed effects, the equivalent regression includes
#' the within-transformed estimable regressors and a
#' linearly independent subset of the absorbed fixed-effect
#' indicator columns.
#'
#' For random effects, the equivalent regression uses
#' the quasi-demeaned response and regression design.
#'
#' The equivalent regression is used exclusively for
#' covariance estimation. Its coefficients, rank, and
#' residuals are checked for consistency with the
#' original EconR estimation results.
#'
#' CR2 uses an identity working-variance target in the
#' equivalent regression, including weighted fixed-effect
#' models. Observation weights are not assumed to be
#' inverse-variance weights for this adjustment.
#'
#' CR3 requires nonsingular cluster adjustment matrices.
#' Specifications in which deleting a cluster causes
#' the full regression to lose rank are rejected.
#'
#' Consequently, CR3 is generally unavailable when
#' fixed-effect groups are fully nested within clusters.
#' CR2 remains available for compatible nested specifications.
#'
#' CR2 and CR3 use dense reference regression and cluster
#' adjustment calculations. Computational guards currently
#' limit the design size, cluster-level parameter matrix
#' sizes, combined cluster adjustment matrix sizes,
#' and reconstructed fixed-effect indicator size to
#' five million elements for each checked quantity.
#'
#' These limits do not represent a bound on total memory
#' consumption. Large high-dimensional fixed-effect models
#' may require other supported covariance estimators.
#'
#' \strong{Stata-Style Clustered Covariance}
#'
#' The stata covariance estimator uses a cluster-count
#' and residual-degrees-of-freedom correction of the
#' same algebraic form as CR1S.
#'
#' For fixed effects, the correction parameter count
#' excludes the rank contributed by fixed-effect
#' dimensions that are fully nested within clusters.
#'
#' A fixed-effect dimension is considered nested when
#' every group in that dimension belongs to exactly one
#' cluster among positive-weight observations.
#'
#' The nonnested absorbed rank is calculated as the
#' difference between the rank of the complete fixed-effect
#' indicator space and the rank of the nested fixed-effect
#' indicator space.
#'
#' Partially nested grouping dimensions are treated as
#' nonnested.
#'
#' For random effects, the correction uses the rank of
#' the quasi-demeaned regression design.
#'
#' The stata covariance estimator follows EconR's
#' rank-based nesting-adjusted convention for fixed effects.
#' Its finite-sample correction may differ from that used
#' by particular Stata commands or other software packages.
#'
#' \strong{Cluster and Sample Requirements}
#'
#' Cluster identifiers need not coincide with the
#' fixed-effect or random-effect grouping variables.
#' For random effects, clustering should reflect the
#' dependence structure of the transformed regression.
#'
#' Cluster identifiers are aligned with the estimation
#' sample. Missing cluster identifiers in that sample
#' are not permitted.
#'
#' Cluster-robust covariance estimation requires at least
#' two clusters containing positive-weight observations.
#'
#' Random-effects robust covariance estimators use the
#' quasi-demeaned regression design and transformed
#' regression residuals, conditional on the estimated
#' variance components.
#'
#' Observations with zero weights are excluded from
#' robust covariance calculations, cluster counts,
#' and cluster-nesting calculations.
#'
#' \strong{Fitted Values and Residuals}
#'
#' Fitted values and residuals correspond to the estimation
#' sample.
#'
#' Fixed-effects fitted values include the estimated
#' contributions of the absorbed grouping variables.
#'
#' Random-effects fitted values and residuals are marginal
#' by default. Conditional fitted values and residuals,
#' transformed regression residuals, estimated variance
#' components, and empirical best linear unbiased predictions
#' of group random effects are also stored in the model object.
#' 
#' \strong{Predictions}
#'
#' Point predictions for linear fixed-effects and
#' random-effects models are available through the
#' standard predict method.
#'
#' Prediction model matrices preserve the stored model
#' terms, factor levels, and contrasts, including
#' training-dependent formula transformations.
#'
#' \strong{Fixed-Effects Predictions}
#'
#' Fixed-effects predictions include the contributions
#' of estimable regression slopes, estimated fixed
#' effects, and formula offsets.
#'
#' In-sample predictions correspond to the retained
#' estimation sample. Out-of-sample predictions can be
#' calculated for new observations with identified
#' predictor and fixed-effect combinations.
#'
#' Prediction data must contain the variables required
#' by the regression formula and the specified
#' fixed-effect grouping dimensions.
#'
#' Previously unseen fixed-effect levels return NA
#' predictions by default and can alternatively be
#' rejected explicitly.
#'
#' Prediction identification is evaluated using the
#' complete estimation design, including the original
#' regressors and fixed-effect indicator space.
#'
#' This prevents unidentified predictions involving
#' disconnected grouping structures, inconsistent
#' nested grouping combinations, absorbed regressors,
#' or collinear regression coefficients.
#'
#' Fully identified fixed-effect specifications use
#' a fast prediction pathway without reconstructing
#' the complete fixed-effect indicator design.
#'
#' Other specifications use a row-space projection
#' with a dense allocation limit of five million
#' elements for each checked design matrix.
#'
#' Zero-weight observations do not contribute to
#' prediction identification.
#'
#' In-sample predictions for unidentified zero-weight
#' observations may be reported as NA even when the
#' corresponding stored fitted values are numeric.
#'
#' \strong{Random-Effects Predictions}
#'
#' Random-effects predictions are marginal by default,
#' consistent with the fitted-value convention for
#' random-effects models.
#'
#' Marginal predictions include the estimated regression
#' coefficients and formula offsets, but exclude the
#' group-specific random-effect contribution.
#'
#' Conditional predictions additionally include the
#' stored empirical best linear unbiased predictions
#' of group random effects and are requested using
#' conditional = TRUE.
#'
#' Marginal predictions do not require the random-effect
#' grouping variable unless it also enters the
#' regression formula.
#'
#' Conditional predictions require the random-effect
#' grouping variable in the prediction data.
#'
#' Previously unseen random-effect groups receive a
#' zero random-effect contribution by default,
#' corresponding to the assumed population expectation
#' of the random effects.
#'
#' Alternatively, previously unseen random-effect groups
#' can return NA predictions or produce an explicit error.
#'
#' Missing group identifiers are distinguished from
#' previously unseen nonmissing identifiers.
#'
#' Random-effects predictions are calculated using the
#' original-scale regression design rather than the
#' quasi-demeaned estimation design.
#'
#' Random effects are not re-estimated or updated using
#' the supplied prediction observations or their
#' dependent-variable values.
#'
#' Random-effects prediction identification is evaluated
#' using the row space of the original regression design.
#'
#' Full-rank random-effects specifications use a fast
#' prediction pathway. Rank-deficient specifications use
#' an orthogonal row-space projection with a dense
#' allocation limit of five million elements for each
#' checked design matrix.
#'
#' \strong{General Prediction Requirements}
#'
#' Missing and non-finite predictor values are retained
#' as NA predictions when the prediction design can
#' be constructed successfully. Prediction currently
#' supports na.pass and na.fail.
#'
#' Formula transformations and ordinary regression
#' factor levels remain subject to model-frame
#' construction requirements.
#'
#' Point predictions do not depend on the covariance
#' estimator selected during model estimation.
#'
#' \strong{Fixed-Effects Prediction Uncertainty}
#'
#' For linear fixed-effects models, prediction standard
#' errors are available through se.fit = TRUE.
#' Confidence intervals for the estimated conditional
#' mean are requested using interval = "confidence".
#'
#' Prediction uncertainty incorporates the uncertainty
#' of estimable regression coefficients, estimated fixed
#' effects, and their covariance. The complete estimation
#' design is reconstructed and reduced to a full-rank
#' representation using a weighted QR decomposition.
#'
#' Confidence intervals use the covariance estimator
#' selected during estimation. Classical and
#' heteroskedasticity-robust intervals use residual
#' degrees of freedom. Cluster-robust intervals use
#' the number of positive-weight clusters minus one,
#' except for CR2, which uses prediction-specific
#' degrees of freedom from the HTZ approximation.
#'
#' Cluster-robust prediction uncertainty remains subject
#' to cluster-level identification and replication
#' requirements. Degenerate cluster variances do not
#' necessarily indicate an absence of sampling uncertainty.
#'
#' Prediction intervals for independent future
#' observations are requested using interval = "prediction"
#' and require classical covariance. They account for
#' both conditional-mean uncertainty and future
#' observation variance under the classical model.
#'
#' The confidence or prediction interval level is
#' controlled by level, which defaults to 0.95.
#' Optional positive future-observation precision weights
#' can be supplied through pred.weights. Future weights
#' default to one and do not automatically inherit
#' the original estimation weights.
#'
#' Unavailable point predictions retain missing prediction
#' standard errors and interval limits. The selected
#' covariance estimator does not alter point predictions.
#'
#' Prediction uncertainty is subject to a dense matrix
#' allocation limit of five million elements per checked
#' design matrix and additional covariance allocation
#' safeguards. High-dimensional fixed-effects point
#' predictions remain available independently of this
#' uncertainty calculation.
#'
#' Standard errors and intervals for marginal and
#' conditional random-effects predictions are not
#' currently implemented.
#' 
#' \strong{Statistical Inference}
#'
#' Coefficient-level statistical inference is based on
#' the covariance estimator selected during estimation.
#'
#' Standard errors are calculated from the diagonal
#' elements of the selected covariance matrix.
#'
#' Classical and heteroskedasticity-robust coefficient
#' inference uses Student's t distribution with residual
#' degrees of freedom.
#'
#' For fixed effects, residual degrees of freedom
#' account for the rank of the absorbed fixed effects
#' and the estimable slope coefficients.
#'
#' For random effects, residual degrees of freedom
#' account for the rank of the quasi-demeaned
#' regression design.
#'
#' Cluster-robust coefficient inference uses Student's
#' t distribution with the number of positive-weight
#' clusters minus one degrees of freedom, except for CR2.
#'
#' CR2 uses coefficient-specific Satterthwaite degrees
#' of freedom calculated using the equivalent full-rank
#' regression and the clubSandwich package.
#'
#' Random-effects inference is conditional on the
#' estimated variance components and quasi-demeaning
#' parameters.
#'
#' Absorbed and collinear coefficients retain their
#' original positions, with unavailable standard errors,
#' test statistics, degrees of freedom, p-values, and
#' confidence limits reported as NA.
#'
#' Coefficient confidence intervals are available through
#' the standard confint method. Confidence levels and
#' coefficient selections can be specified by the user.
#'
#' \strong{Joint Wald Inference}
#'
#' The internal joint inference framework supports
#' individual and multiple coefficient restrictions,
#' nonzero null hypotheses, and general linear
#' coefficient restrictions.
#'
#' Classical joint inference uses an F-test based on
#' residual degrees of freedom.
#'
#' Heteroskedasticity-robust joint inference uses
#' covariance-based Wald F-tests with residual degrees
#' of freedom.
#'
#' Cluster-robust joint inference uses Wald F-tests
#' with the number of positive-weight clusters minus
#' one denominator degrees of freedom, except for CR2.
#'
#' CR2 joint inference uses the HTZ approximation
#' implemented by the clubSandwich package, with
#' hypothesis-specific denominator degrees of freedom.
#'
#' The overall regression significance test excludes
#' the intercept, absorbed fixed effects, and aliased
#' coefficients.
#'
#' For fixed effects, the overall regression test
#' evaluates the joint significance of estimable
#' slope coefficients conditional on the absorbed
#' fixed effects.
#'
#' Explicit hypothesis tests require linearly independent
#' restrictions on estimable coefficients and a
#' nonsingular, positive-definite hypothesis covariance
#' matrix.
#'
#' Hypothesis covariance matrices are standardized
#' before numerical rank validation to reduce
#' sensitivity to differences in coefficient scales.
#'
#' Explicit invalid or unidentified hypotheses produce
#' errors. If the overall regression significance test
#' is unavailable, the internal model-test result
#' reports missing test statistics and an explanatory
#' reason without invalidating the fitted model.
#'
#' Models without estimable slope coefficients do not
#' have an overall slope significance test.
#'
#' @return An object of class "econ_fere" containing coefficient
#'   estimates, the selected covariance matrix, fitted values,
#'   residuals, model rank, residual degrees of freedom,
#'   estimation-sample information, and grouping information.
#'   Depending on the selected estimator, the object also
#'   contains estimated fixed effects or random effects,
#'   variance components, and quasi-demeaning parameters.
#'
#' @export

econ_fere = function(
    formula,
    data,
    effects,
    time = NULL,
    panel_id = NULL,
    model = c(
        "lm",
        "logit",
        "probit",
        "ologit",
        "oprobit",
        "mlogit",
        "mprobit"
    ),
    estimator = c("fe", "re", "cre"),
    weights = NULL,
    subset = NULL,
    na.action = stats::na.omit,
    vcov = "classical",
    cluster = NULL
) {

    ###### 2.1.1. Validate Model and Estimator ####

    user_call = match.call()

    model = match.arg(model)
    estimator = match.arg(estimator)

    if (model != "lm") {
        stop(
            "Only model = 'lm' is currently implemented.",
            call. = FALSE
        )
    }

    if (!estimator %in% c("fe", "re")) {
        stop(
            "Only estimators 'fe' and 're' are currently implemented.",
            call. = FALSE
        )
    }

    if (estimator == "re" && length(effects) != 1L) {
        stop(
            "Only single-way random effects are currently implemented.",
            call. = FALSE
        )
    }

    supported_vcov = c(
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

    if (!is.character(vcov) ||
        length(vcov) != 1L ||
        is.na(vcov) ||
        !vcov %in% supported_vcov) {

        stop(
            paste0(
                "Currently supported covariance estimators: ",
                paste(supported_vcov, collapse = ", "),
                "."
            ),
            call. = FALSE
        )
    }

    ###### 2.1.2. Capture Original Expressions ####

    weights_expr = substitute(weights)
    subset_expr = substitute(subset)
    cluster_expr = substitute(cluster)

    if (identical(weights_expr, quote(NULL))) {
        weights_expr = NULL
    }

    if (identical(subset_expr, quote(NULL))) {
        subset_expr = NULL
    }

    if (identical(cluster_expr, quote(NULL))) {
        cluster_expr = NULL
    }

    if (vcov %in% cluster_types &&
        is.null(cluster_expr)) {

        stop(
            paste0(
                "vcov = '", vcov,
                "' requires a cluster variable."
            ),
            call. = FALSE
        )
    }

    if (!vcov %in% cluster_types &&
        !is.null(cluster_expr)) {

        stop(
            paste0(
                "A cluster variable was supplied, but vcov = '",
                vcov,
                "' is not a clustered covariance estimator."
            ),
            call. = FALSE
        )
    }

    ###### 2.1.3. Prepare Grouped Data ####

    prepared = .econ_fere_prepare(
        formula = formula,
        data = data,
        effects = effects,
        time = time,
        panel_id = panel_id,
        weights_expr = weights_expr,
        subset_expr = subset_expr,
        na.action = na.action,
        enclos = parent.frame()
    )

    ###### 2.1.4. Estimate Fixed or Random Effects ####

    row_names = row.names(data)[prepared$used]

    cluster_used = .econ_fere_prepare_cluster(
        cluster_expr = cluster_expr,
        data = data,
        prepared = prepared,
        enclos = parent.frame()
    )

    if (estimator == "fe") {

        fit = .econ_fere_lm_fe(
            prepared = prepared,
            row_names = row_names
        )

    } else {

        fit = .econ_fere_lm_re(
            prepared = prepared,
            row_names = row_names
        )
    }

    fit$call = user_call
    fit$model_type = model
    fit$estimator = estimator
    fit$vcov_type = vcov
    fit$cluster = cluster_used

    fit$n_clusters = if (is.null(cluster_used)) {
        NULL
    } else {
        length(unique(
            cluster_used[fit$weights > 0]
        ))
    }

    class(fit) = "econ_fere"

    if (vcov != "classical") {

        fit$vcov = .econ_fere_vcov(
            object = fit,
            type = vcov
        )
    }

    fit
}

###### 2.2. Weighted Within Transformation ####

.econ_fere_within = function(
    prepared
) {

    ###### 2.2.1. Extract Model Components ####

    X = prepared$X
    y = prepared$y - prepared$offset
    w = as.numeric(prepared$weights)

    g = prepared$group_codes[[1L]]
    G = length(prepared$group_levels[[1L]])

    positive = w > 0

    ###### 2.2.2. Calculate Group Weights ####

    group_weights = as.numeric(
        rowsum(
            matrix(w, ncol = 1L),
            group = g,
            reorder = TRUE
        )
    )

    if (any(!is.finite(group_weights)) ||
        any(group_weights <= 0)) {
        stop(
            paste0(
                "Each group must have a finite, positive ",
                "total observation weight."
            ),
            call. = FALSE
        )
    }

    ###### 2.2.3. Construct Combined Model Matrix ####

    Z = cbind(
        .response = y,
        X
    )

    ###### 2.2.4. Center Within Groups ####

    # Center around an observed value before computing means
    # to improve numerical stability.

    first_positive = which(positive)[
        match(
            seq_len(G),
            g[positive]
        )
    ]

    origin = Z[
        first_positive,
        ,
        drop = FALSE
    ]

    shifted = Z -
        origin[g, , drop = FALSE]

    ###### 2.2.5. Calculate Weighted Group Means ####

    group_shift = rowsum(
        shifted * w,
        group = g,
        reorder = TRUE
    ) / group_weights

    group_means = origin + group_shift

    ###### 2.2.6. Apply Within Transformation ####

    Z_within = shifted -
        group_shift[g, , drop = FALSE]

    if (any(!is.finite(Z_within)) ||
        any(!is.finite(group_means))) {
        stop(
            "The within transformation produced non-finite values.",
            call. = FALSE
        )
    }

    y_within = as.numeric(
        Z_within[, 1L]
    )

    X_within = Z_within[
        ,
        -1L,
        drop = FALSE
    ]

    colnames(X_within) = colnames(X)

    ###### 2.2.7. Return Transformed Components ####

    list(
        y = y_within,
        X = X_within,
        group_means = group_means,
        group_weights = group_weights,
        group_codes = g,
        n_groups = G,
        positive = positive
    )
}

###### 2.3. Linear Fixed-Effects Estimation ####

.econ_fere_lm_fe = function(
    prepared,
    row_names
) {

    ###### 2.3.1. Apply Within Transformation ####

    if (length(prepared$effects) == 1L) {

        within = .econ_fere_within(
            prepared = prepared
        )

        G = within$n_groups

    } else {

        within = .econ_fere_within_multi(
            prepared = prepared
        )

        G = within$df_absorbed
    }

    X = prepared$X
    w = as.numeric(prepared$weights)

    X_within = within$X
    y_within = within$y

    N = sum(within$positive)

    column_names = colnames(X)

    ###### 2.3.2. Identify Absorbed Regressors ####

    # The intercept is absorbed by the group effects.

    slope_columns = which(
        attr(X, "assign") != 0L
    )

    if (length(prepared$effects) == 1L) {

        absorbed_columns = which(
            colSums(
                X_within[
                    within$positive,
                    ,
                    drop = FALSE
                ] != 0
            ) == 0L
        )

    } else {

        absorbed_columns = within$absorbed_columns
    }

    candidate_columns = setdiff(
        slope_columns,
        absorbed_columns
    )

    slope_names = column_names[slope_columns]

    candidate_positions = match(
        candidate_columns,
        slope_columns
    )

    ###### 2.3.3. Initialize Coefficients and Covariance ####

    coefficients = stats::setNames(
        rep(NA_real_, length(slope_columns)),
        slope_names
    )

    V = matrix(
        NA_real_,
        nrow = length(slope_columns),
        ncol = length(slope_columns),
        dimnames = list(
            slope_names,
            slope_names
        )
    )

    rank = 0L

    estimable_columns = integer(0)
    estimable_positions = integer(0)

    residuals_within = y_within

    if (N <= G) {
        stop(
            "Insufficient residual degrees of freedom for fixed effects.",
            call. = FALSE
        )
    }

    ###### 2.3.4. Reuse econ_lm() for Slope Estimation ####

    if (length(candidate_columns) > 0L) {

        engine_data = as.data.frame(
            X_within[
                ,
                candidate_columns,
                drop = FALSE
            ]
        )

        engine_names = paste0(
            "x",
            seq_along(candidate_columns)
        )

        names(engine_data) = engine_names

        row.names(engine_data) = NULL

        engine_data$.econ_y = y_within

        engine_weights = w

        engine_formula = stats::reformulate(
            termlabels = engine_names,
            response = ".econ_y",
            intercept = FALSE
        )

        engine_fit = econ_lm(
            formula = engine_formula,
            data = engine_data,
            weights = engine_weights,
            na.action = stats::na.fail,
            vcov = "classical"
        )

        coefficients[candidate_positions] =
            unname(engine_fit$coefficients)

        rank = engine_fit$rank

        estimable_columns = candidate_columns[
            engine_fit$estimable
        ]

        estimable_positions = match(
            estimable_columns,
            slope_columns
        )

        residuals_within = as.numeric(
            engine_fit$residuals
        )
    }

    ###### 2.3.5. Correct Residual Degrees of Freedom ####

    rank_total = G + rank

    df_residual = N - rank_total

    if (df_residual <= 0L) {
        stop(
            paste0(
                "Insufficient residual degrees of freedom ",
                "after absorbing fixed effects."
            ),
            call. = FALSE
        )
    }

    ###### 2.3.6. Calculate Classical Covariance ####

    if (length(candidate_columns) > 0L) {

        # Reuse EconR covariance estimation with the
        # appropriate fixed-effects degrees of freedom.

        covariance_fit = engine_fit

        covariance_fit$df.residual = df_residual

        V_reduced = econ_vcov(
            object = covariance_fit,
            type = "classical"
        )

        V[
            candidate_positions,
            candidate_positions
        ] = as.matrix(V_reduced)
    }

    ###### 2.3.7. Recover Group Fixed Effects ####

    if (length(prepared$effects) == 1L) {

        group_means = list(
            within$group_means
        )

    } else {

        group_means = within$group_means
    }

    group_effects = lapply(
        seq_along(prepared$effects),
        function(j) {

            means = group_means[[j]]

            alpha = as.numeric(
                means[, 1L]
            )

            if (length(estimable_columns) > 0L) {

                alpha = alpha -
                    as.numeric(
                        means[
                            ,
                            estimable_columns + 1L,
                            drop = FALSE
                        ] %*%
                            coefficients[estimable_positions]
                    )
            }

            names(alpha) = as.character(
                prepared$group_levels[[j]]
            )

            alpha
        }
    )

    names(group_effects) = prepared$effects

    # Preserve the original single-way output structure.
    if (length(prepared$effects) == 1L) {
        group_effects = group_effects[[1L]]
    }

    ###### 2.3.8. Recover Fitted Values and Residuals ####

    residuals = stats::setNames(
        as.numeric(residuals_within),
        row_names
    )

    fitted_values = stats::setNames(
        as.numeric(
            prepared$y - residuals_within
        ),
        row_names
    )

    rss = sum(
        w * residuals^2
    )

    sigma = sqrt(
        rss / df_residual
    )

    ###### 2.3.9. Identify Collinear Regressors ####

    collinear_columns = setdiff(
        candidate_columns,
        estimable_columns
    )

    ###### 2.3.10. Construct FE Model Object ####

    list(
        formula = prepared$formula,
        terms = prepared$terms,
        model = prepared$frame,
        coefficients = coefficients,
        vcov = V,
        fitted.values = fitted_values,
        residuals = residuals,
        weights = w,
        offset = prepared$offset,
        x = prepared$X,
        y = prepared$y,
        x_within = X_within,
        y_within = y_within,
        within_iterations = if (is.null(within$iterations)) {
            1L
        } else {
            within$iterations
        },
        within_converged = TRUE,
        within_error = if (is.null(within$max_error)) {
            0
        } else {
            within$max_error
        },
        effects = prepared$effects,
        fixed.effects = group_effects,
        group_codes = prepared$group_codes,
        group_levels = prepared$group_levels,
        group_sizes = prepared$group_sizes,
        n_groups = prepared$n_groups,
        panel = prepared$panel,
        panel_info = prepared$panel_info,
        panel_id = prepared$panel_id,
        time = prepared$time,
        index = prepared$index,
        used = prepared$used,
        omitted = prepared$omitted,
        nobs = N,
        nobs_total = prepared$nobs,
        rank = rank,
        rank_total = rank_total,
        df_absorbed = G,
        df.residual = df_residual,
        estimable = estimable_positions,
        aliased = which(is.na(coefficients)),
        absorbed = column_names[absorbed_columns],
        collinear = column_names[collinear_columns],
        rss = rss,
        sigma = sigma,
        contrasts = prepared$contrasts,
        xlevels = prepared$xlevels
    )
}

###### 2.4. Basic S3 Methods ####

###### 2.4.1. Coefficients ####

#' @export

coef.econ_fere = function(
    object,
    ...
) {

    object$coefficients
}

###### 2.4.2. Covariance Matrix ####

#' @export

vcov.econ_fere = function(
    object,
    ...
) {

    object$vcov
}

###### 2.4.3. Number of Observations ####

#' @export

nobs.econ_fere = function(
    object,
    ...
) {

    object$nobs
}

###### 2.4.4. Residual Degrees of Freedom ####

#' @export

df.residual.econ_fere = function(
    object,
    ...
) {

    object$df.residual
}

###### 2.4.5. Fitted Values ####

#' @export

fitted.econ_fere = function(
    object,
    ...
) {

    object$fitted.values
}

###### 2.4.6. Residuals ####

#' @export

residuals.econ_fere = function(
    object,
    ...
) {

    object$residuals
}


#### 3. Two-Way and Multi-Way Fixed Effects ####

###### 3.1. Rank of Absorbed Fixed Effects ####

.econ_fere_absorbed_rank = function(
    group_codes,
    positive
) {

    ###### 3.1.1. Determine Positive-Weight Groups ####

    active_codes = lapply(
        group_codes,
        function(g) {

            active = g[positive]

            match(
                active,
                unique(active)
            )
        }
    )

    N = sum(positive)

    n_dimensions = length(active_codes)

    if (N == 0L || n_dimensions == 0L) {
        stop(
            "Cannot calculate absorbed rank without observations and groups.",
            call. = FALSE
        )
    }

    group_counts = vapply(
        active_codes,
        function(g) length(unique(g)),
        integer(1)
    )

    ###### 3.1.2. Single-Way Absorbed Rank ####

    if (n_dimensions == 1L) {

        return(
            as.integer(group_counts[[1L]])
        )
    }

    ###### 3.1.3. Two-Way Absorbed Rank ####

    if (n_dimensions == 2L) {

        return(
            .econ_fere_rank_twoway(
                group_codes = active_codes,
                group_counts = group_counts
            )
        )
    }

    ###### 3.1.4. Multi-Way Absorbed Rank ####

    .econ_fere_rank_multiway(
        group_codes = active_codes,
        group_counts = group_counts
    )
}


###### 3.2. Multi-Way Within Transformation ####

.econ_fere_within_multi = function(
    prepared,
    tolerance = 1e-12,
    max_iter = 10000L,
    absorption_tolerance = 1e-10
) {

    ###### 3.2.1. Extract Model Components ####

    X = prepared$X

    y = prepared$y - prepared$offset

    w = as.numeric(prepared$weights)

    group_codes = prepared$group_codes

    n_dimensions = length(group_codes)

    positive = w > 0

    if (n_dimensions < 2L) {
        stop(
            "Multi-way transformation requires at least two grouping dimensions.",
            call. = FALSE
        )
    }

    ###### 3.2.2. Calculate Group Weights ####

    group_weights = lapply(
        group_codes,
        function(g) {

            as.numeric(
                rowsum(
                    matrix(w, ncol = 1L),
                    group = g,
                    reorder = TRUE
                )
            )
        }
    )

    invalid_weights = vapply(
        group_weights,
        function(gw) {
            any(!is.finite(gw)) ||
                any(gw <= 0)
        },
        logical(1)
    )

    if (any(invalid_weights)) {
        stop(
            paste0(
                "Each group must have a finite, positive ",
                "total observation weight."
            ),
            call. = FALSE
        )
    }

    ###### 3.2.3. Calculate Absorbed Rank ####

    df_absorbed = .econ_fere_absorbed_rank(
        group_codes = group_codes,
        positive = positive
    )

    ###### 3.2.4. Construct Combined Model Matrix ####

    Z = cbind(
        .response = y,
        X
    )

    # Remove a common origin to improve numerical stability.
    anchor = Z[
        which(positive)[1L],
        ,
        drop = TRUE
    ]

    Z_within = sweep(
        Z,
        MARGIN = 2L,
        STATS = anchor,
        FUN = "-"
    )

    if (any(!is.finite(Z_within))) {
        stop(
            "The initial within transformation produced non-finite values.",
            call. = FALSE
        )
    }

    ###### 3.2.5. Initialize Fixed-Effects Components ####

    group_means = lapply(
        prepared$group_levels,
        function(levels) {

            matrix(
                0,
                nrow = length(levels),
                ncol = ncol(Z),
                dimnames = list(
                    NULL,
                    colnames(Z)
                )
            )
        }
    )

    # Assign the common origin to the first FE dimension.

    group_means[[1L]] = sweep(
        group_means[[1L]],
        MARGIN = 2L,
        STATS = anchor,
        FUN = "+"
    )

    ###### 3.2.6. Initialize Convergence Information ####

    column_scale = apply(
        abs(
            Z_within[
                positive,
                ,
                drop = FALSE
            ]
        ),
        MARGIN = 2L,
        FUN = max
    )

    column_scale[column_scale == 0] = 1

    normalized_weights = lapply(
        seq_along(group_codes),
        function(j) {
            w / group_weights[[j]][group_codes[[j]]]
        }
    )

    converged = FALSE

    max_error = Inf

    iteration = 0L

    ###### 3.2.7. Alternating Within Transformations ####

    for (iteration in seq_len(max_iter)) {

        max_error = 0

        for (j in seq_along(group_codes)) {

            g = group_codes[[j]]

            current_means = rowsum(
                Z_within * normalized_weights[[j]],
                group = g,
                reorder = TRUE
            )

            if (any(!is.finite(current_means))) {
                stop(
                    paste0(
                        "The multi-way within transformation ",
                        "produced non-finite group means."
                    ),
                    call. = FALSE
                )
            }

            # Remove the current grouping contribution.

            Z_within = Z_within -
                current_means[
                    g,
                    ,
                    drop = FALSE
                ]

            # Accumulate the removed grouping contribution.

            group_means[[j]] =
                group_means[[j]] + current_means

            relative_update = sweep(
                abs(current_means),
                MARGIN = 2L,
                STATS = column_scale,
                FUN = "/"
            )

            max_error = max(
                max_error,
                relative_update
            )
        }

        if (any(!is.finite(Z_within))) {
            stop(
                paste0(
                    "The multi-way within transformation ",
                    "produced non-finite values."
                ),
                call. = FALSE
            )
        }

        if (max_error <= tolerance) {

            converged = TRUE

            break
        }
    }

    ###### 3.2.8. Validate Convergence ####

    if (!converged) {
        stop(
            paste0(
                "Multi-way within transformation did not converge ",
                "after ", max_iter, " iterations."
            ),
            call. = FALSE
        )
    }

    ###### 3.2.9. Identify Numerically Absorbed Columns ####

    remaining_scale = apply(
        abs(
            Z_within[
                positive,
                ,
                drop = FALSE
            ]
        ),
        MARGIN = 2L,
        FUN = max
    )

    relative_scale =
        remaining_scale / column_scale

    absorbed_columns = which(
        relative_scale[-1L] <= absorption_tolerance
    )

    ###### 3.2.10. Extract Transformed Components ####

    y_within = as.numeric(
        Z_within[, 1L]
    )

    X_within = Z_within[
        ,
        -1L,
        drop = FALSE
    ]

    colnames(X_within) = colnames(X)

    ###### 3.2.11. Return Transformed Components ####

    list(
        y = y_within,
        X = X_within,
        group_means = group_means,
        group_weights = group_weights,
        group_codes = group_codes,
        n_groups = prepared$n_groups,
        df_absorbed = df_absorbed,
        absorbed_columns = absorbed_columns,
        positive = positive,
        iterations = as.integer(iteration),
        converged = converged,
        max_error = max_error
    )
}


#### 4. High-Dimensional Fixed Effects ####

###### 4.1. Graph-Based Two-Way Absorbed Rank ####

.econ_fere_rank_twoway = function(
    group_codes,
    group_counts
) {

    ###### 4.1.1. Construct Graph Nodes ####

    G1 = group_counts[[1L]]
    G2 = group_counts[[2L]]

    total_nodes = G1 + G2

    left = group_codes[[1L]]

    right = G1 + group_codes[[2L]]

    ###### 4.1.2. Initialize Disjoint Sets ####

    parent = seq_len(total_nodes)

    tree_size = rep.int(
        1L,
        total_nodes
    )

    components = total_nodes

    ###### 4.1.3. Identify Connected Components ####

    for (i in seq_along(left)) {

        root_left = left[[i]]

        # Find root with path compression.
        while (parent[[root_left]] != root_left) {

            parent[[root_left]] =
                parent[[parent[[root_left]]]]

            root_left = parent[[root_left]]
        }

        root_right = right[[i]]

        while (parent[[root_right]] != root_right) {

            parent[[root_right]] =
                parent[[parent[[root_right]]]]

            root_right = parent[[root_right]]
        }


        # Merge distinct connected components.
        if (root_left != root_right) {

            if (tree_size[[root_left]] <
                tree_size[[root_right]]) {

                temporary = root_left

                root_left = root_right

                root_right = temporary
            }

            parent[[root_right]] = root_left

            tree_size[[root_left]] =
                tree_size[[root_left]] +
                tree_size[[root_right]]

            components = components - 1L
        }
    }

    ###### 4.1.4. Calculate Exact Two-Way Rank ####

    absorbed_rank =
        total_nodes - components

    as.integer(absorbed_rank)
}

###### 4.2. Sparse Multi-Way Indicator Matrix ####

.econ_fere_sparse_indicators = function(
    group_codes,
    group_counts
) {

    ###### 4.2.1. Determine Matrix Dimensions ####

    N = length(group_codes[[1L]])

    n_dimensions = length(group_codes)

    total_columns = sum(group_counts)

    column_offsets = c(
        0L,
        head(cumsum(group_counts), -1L)
    )

    ###### 4.2.2. Construct Sparse Matrix Indices ####

    row_index = rep(
        seq_len(N),
        times = n_dimensions
    )

    column_index = unlist(
        lapply(
            seq_along(group_codes),
            function(j) {

                group_codes[[j]] +
                    column_offsets[[j]]
            }
        ),
        use.names = FALSE
    )

    ###### 4.2.3. Construct Sparse Indicator Matrix ####

    Matrix::sparseMatrix(
        i = row_index,
        j = column_index,
        x = 1,
        dims = c(
            N,
            total_columns
        )
    )
}

###### 4.3. Sparse Multi-Way Absorbed Rank ####

.econ_fere_rank_multiway = function(
    group_codes,
    group_counts,
    tolerance = 1e-10
) {

    ###### 4.3.1. Construct Sparse Indicators ####

    D = .econ_fere_sparse_indicators(
        group_codes = group_codes,
        group_counts = group_counts
    )

    max_rank = min(
        dim(D)
    )

    ###### 4.3.2. Orient Matrix for Sparse QR ####

    # Sparse QR requires at least as many rows
    # as columns. Transposition preserves rank.

    if (nrow(D) < ncol(D)) {

        D = Matrix::t(D)
    }

    ###### 4.3.3. Calculate Numerical Rank ####

    absorbed_rank = Matrix::rankMatrix(
        D,
        method = "qr.R",
        tol = tolerance,
        warn.t = FALSE
    )

    ###### 4.3.4. Validate Numerical Rank ####

    absorbed_rank = as.numeric(
        absorbed_rank
    )

    if (length(absorbed_rank) != 1L ||
        !is.finite(absorbed_rank) ||
        absorbed_rank < max(group_counts) ||
        absorbed_rank > max_rank ||
        absorbed_rank != floor(absorbed_rank)) {

        stop(
            "Sparse absorbed-rank calculation returned an invalid rank.",
            call. = FALSE
        )
    }

    as.integer(absorbed_rank)
}
    
    
#### 5. Linear Random Effects ####

###### 5.1. Swamy-Arora Variance Components ####

.econ_fere_re_components = function(
    prepared
) {

    ###### 5.1.1. Extract Model Components ####

    X = prepared$X

    y = prepared$y - prepared$offset

    w = as.numeric(prepared$weights)

    g = prepared$group_codes[[1L]]

    group_sizes = as.numeric(
        prepared$group_sizes[[1L]]
    )

    N = length(y)

    G = length(group_sizes)

    if (any(w != 1)) {
        stop(
            paste0(
                "Observation-weighted random effects ",
                "are not yet implemented."
            ),
            call. = FALSE
        )
    }

    if (G < 2L) {
        stop(
            "Random effects require at least two groups.",
            call. = FALSE
        )
    }

    if (N <= G) {
        stop(
            paste0(
                "Random-effects variance components ",
                "require within-group observations."
            ),
            call. = FALSE
        )
    }

    ###### 5.1.2. Reuse Existing Within Transformation ####

    within = .econ_fere_within(
        prepared = prepared
    )

    X_within = within$X

    y_within = within$y

    ###### 5.1.3. Identify Within-Varying Regressors ####

    varying = which(
        colSums(X_within != 0) > 0L
    )

    within_rank = 0L

    within_residuals = y_within

    if (length(varying) > 0L) {

        within_fit = stats::lm.fit(
            x = X_within[
                ,
                varying,
                drop = FALSE
            ],
            y = y_within
        )

        within_rank = within_fit$rank

        within_residuals =
            within_fit$residuals
    }

    ###### 5.1.4. Estimate Idiosyncratic Variance ####

    df_within = N - G - within_rank

    if (df_within <= 0L) {
        stop(
            paste0(
                "Insufficient within degrees of freedom ",
                "for random-effects variance estimation."
            ),
            call. = FALSE
        )
    }

    rss_within = sum(
        within_residuals^2
    )

    sigma2_idios = rss_within / df_within

    if (!is.finite(sigma2_idios) ||
        sigma2_idios <= 0) {

        stop(
            paste0(
                "Random-effects estimation requires ",
                "positive idiosyncratic variance."
            ),
            call. = FALSE
        )
    }

    ###### 5.1.5. Construct Between Regression ####

    y_between = as.numeric(
        within$group_means[, 1L]
    )

    X_between = within$group_means[
        ,
        -1L,
        drop = FALSE
    ]

    colnames(X_between) = colnames(X)

    # Weighting group means by their observation counts
    # reproduces the observation-level Between regression.

    sqrt_sizes = sqrt(group_sizes)

    y_between_scaled =
        y_between * sqrt_sizes

    X_between_scaled =
        X_between * sqrt_sizes

    ###### 5.1.6. Estimate Between Regression ####

    between_rank = 0L

    between_residuals = y_between_scaled

    leverage = rep.int(
        0,
        G
    )

    if (ncol(X_between_scaled) > 0L) {

        between_fit = stats::lm.fit(
            x = X_between_scaled,
            y = y_between_scaled
        )

        between_rank = between_fit$rank

        between_residuals =
            between_fit$residuals

        if (between_rank > 0L) {

            Q = qr.Q(
                between_fit$qr,
                complete = FALSE
            )

            Q = Q[
                ,
                seq_len(between_rank),
                drop = FALSE
            ]

            leverage = rowSums(Q^2)
        }
    }

    ###### 5.1.7. Between Degrees of Freedom ####

    df_between = G - between_rank

    if (df_between <= 0L) {
        stop(
            paste0(
                "Insufficient between degrees of freedom ",
                "for random-effects variance estimation."
            ),
            call. = FALSE
        )
    }

    ###### 5.1.8. Calculate Between Quadratic Form ####

    rss_between = sum(
        between_residuals^2
    )

    # Trace of the between residual-maker matrix
    # multiplied by group sizes.

    trace_between = sum(
        group_sizes * (1 - leverage)
    )

    if (!is.finite(trace_between) ||
        trace_between <= 0) {

        stop(
            "Invalid between variance-component denominator.",
            call. = FALSE
        )
    }

    ###### 5.1.9. Estimate Random-Effect Variance ####

    sigma2_id_raw = (
        rss_between -
            df_between * sigma2_idios
    ) / trace_between

    if (!is.finite(sigma2_id_raw)) {
        stop(
            "Non-finite random-effect variance estimate.",
            call. = FALSE
        )
    }

    # Variance estimates cannot be negative.

    sigma2_id = max(
        0,
        sigma2_id_raw
    )

    ###### 5.1.10. Calculate Variance Shares ####

    sigma2 = c(
        idios = sigma2_idios,
        id = sigma2_id
    )

    rho = sigma2_id /
        (sigma2_id + sigma2_idios)

    ###### 5.1.11. Return Variance Components ####

    list(
        method = "swar",
        dfcor = 3L,
        sigma2 = sigma2,
        sigma2_id_raw = sigma2_id_raw,
        rho = rho,
        within_rank = within_rank,
        between_rank = between_rank,
        df_within = df_within,
        df_between = df_between,
        rss_within = rss_within,
        rss_between = rss_between,
        trace_between = trace_between,
        group_sizes = group_sizes,
        group_codes = g,
        group_means = within$group_means
    )
}

###### 5.2. Random-Effects Quasi-Demeaning ####

.econ_fere_quasidemean = function(
    prepared,
    components
) {

    ###### 5.2.1. Extract Model Components ####

    X = prepared$X

    y = prepared$y - prepared$offset

    g = components$group_codes

    group_sizes = components$group_sizes

    sigma2_idios =
        components$sigma2[["idios"]]

    sigma2_id =
        components$sigma2[["id"]]

    ###### 5.2.2. Calculate Quasi-Demeaning Parameters ####

    theta_group = 1 - sqrt(
        sigma2_idios /
            (
                sigma2_idios +
                    group_sizes * sigma2_id
            )
    )

    names(theta_group) = as.character(
        prepared$group_levels[[1L]]
    )

    theta = unname(
        theta_group[g]
    )

    ###### 5.2.3. Extract Group Means ####

    y_means = as.numeric(
        components$group_means[, 1L]
    )

    X_means = components$group_means[
        ,
        -1L,
        drop = FALSE
    ]

    ###### 5.2.4. Transform Response and Regressors ####

    y_transformed = y -
        theta * y_means[g]

    X_transformed = X -
        X_means[
            g,
            ,
            drop = FALSE
        ] * theta

    colnames(X_transformed) = colnames(X)

    ###### 5.2.5. Validate Transformation ####

    if (any(!is.finite(theta)) ||
        any(theta < 0 | theta >= 1) ||
        any(!is.finite(y_transformed)) ||
        any(!is.finite(X_transformed))) {

        stop(
            "The RE transformation produced invalid values.",
            call. = FALSE
        )
    }

    ###### 5.2.6. Return Transformed Components ####

    list(
        y = y_transformed,
        X = X_transformed,
        theta = theta,
        theta_group = theta_group
    )
}

###### 5.3. Linear Random-Effects Estimation ####

.econ_fere_lm_re = function(
    prepared,
    row_names
) {

    ###### 5.3.1. Estimate Variance Components ####

    components = .econ_fere_re_components(
        prepared = prepared
    )

    ###### 5.3.2. Apply Quasi-Demeaning ####

    transformed = .econ_fere_quasidemean(
        prepared = prepared,
        components = components
    )

    X = prepared$X

    X_transformed = transformed$X

    y_transformed = transformed$y

    N = prepared$nobs

    column_names = colnames(X)

    if (ncol(X_transformed) == 0L) {
        stop(
            "Random-effects estimation requires model coefficients.",
            call. = FALSE
        )
    }

    ###### 5.3.3. Prepare Existing Regression Engine ####

    engine_data = as.data.frame(
        X_transformed
    )

    engine_names = paste0(
        "x",
        seq_len(ncol(X_transformed))
    )

    names(engine_data) = engine_names

    row.names(engine_data) = NULL

    engine_data$.econ_y =
        y_transformed

    # The original intercept is already present
    # in the transformed model matrix.

    engine_formula = stats::reformulate(
        termlabels = engine_names,
        response = ".econ_y",
        intercept = FALSE
    )

    ###### 5.3.4. Reuse econ_lm() for FGLS ####

    engine_fit = econ_lm(
        formula = engine_formula,
        data = engine_data,
        na.action = stats::na.fail,
        vcov = "classical"
    )

    coefficients = stats::setNames(
        unname(engine_fit$coefficients),
        column_names
    )

    rank = engine_fit$rank

    estimable = engine_fit$estimable

    df_residual = N - rank

    if (df_residual <= 0L) {
        stop(
            "Insufficient random-effects residual degrees of freedom.",
            call. = FALSE
        )
    }

    ###### 5.3.5. Reuse Classical Covariance Estimation ####

    V = as.matrix(
        econ_vcov(
            object = engine_fit,
            type = "classical"
        )
    )

    dimnames(V) = list(
        column_names,
        column_names
    )

    ###### 5.3.6. Recover Marginal Fitted Values ####

    fitted_marginal = as.numeric(
        prepared$offset
    )

    if (length(estimable) > 0L) {

        fitted_marginal =
            fitted_marginal +
            as.numeric(
                X[
                    ,
                    estimable,
                    drop = FALSE
                ] %*%
                    coefficients[estimable]
            )
    }

    residuals_marginal =
        as.numeric(prepared$y) -
        fitted_marginal

    ###### 5.3.7. Recover Group Random Effects ####

    g = components$group_codes

    group_sizes = components$group_sizes

    sigma2_idios =
        components$sigma2[["idios"]]

    sigma2_id =
        components$sigma2[["id"]]

    group_residual_means = as.numeric(
        rowsum(
            matrix(
                residuals_marginal,
                ncol = 1L
            ),
            group = g,
            reorder = TRUE
        )
    ) / group_sizes

    shrinkage = (
        group_sizes * sigma2_id
    ) / (
        sigma2_idios +
            group_sizes * sigma2_id
    )

    random_effects =
        shrinkage * group_residual_means

    names(random_effects) = as.character(
        prepared$group_levels[[1L]]
    )

    ###### 5.3.8. Recover Conditional Fitted Values ####

    fitted_conditional =
        fitted_marginal +
        unname(random_effects[g])

    residuals_conditional =
        as.numeric(prepared$y) -
        fitted_conditional


    ###### 5.3.9. Calculate Transformed Residual Statistics ####

    residuals_transformed = as.numeric(
        engine_fit$residuals
    )

    rss = sum(
        residuals_transformed^2
    )

    sigma = sqrt(
        rss / df_residual
    )

    ###### 5.3.10. Align Observation-Level Output ####

    fitted_marginal = stats::setNames(
        fitted_marginal,
        row_names
    )

    fitted_conditional = stats::setNames(
        fitted_conditional,
        row_names
    )

    residuals_marginal = stats::setNames(
        residuals_marginal,
        row_names
    )

    residuals_conditional = stats::setNames(
        residuals_conditional,
        row_names
    )

    residuals_transformed = stats::setNames(
        residuals_transformed,
        row_names
    )

    ###### 5.3.11. Construct RE Model Object ####

    list(
        formula = prepared$formula,
        terms = prepared$terms,
        model = prepared$frame,
        coefficients = coefficients,
        vcov = V,
        fitted.values = fitted_marginal,
        residuals = residuals_marginal,
        fitted.marginal = fitted_marginal,
        fitted.conditional = fitted_conditional,
        residuals.marginal = residuals_marginal,
        residuals.conditional = residuals_conditional,
        residuals.transformed = residuals_transformed,
        weights = prepared$weights,
        offset = prepared$offset,
        x = prepared$X,
        y = prepared$y,
        x_transformed = X_transformed,
        y_transformed = y_transformed,
        effects = prepared$effects,
        fixed.effects = NULL,
        random.effects = random_effects,
        random.method = components$method,
        variance.components = components$sigma2,
        variance.components.info = components,
        rho = components$rho,
        theta = transformed$theta,
        theta.group = transformed$theta_group,
        group_codes = prepared$group_codes,
        group_levels = prepared$group_levels,
        group_sizes = prepared$group_sizes,
        n_groups = prepared$n_groups,
        panel = prepared$panel,
        panel_info = prepared$panel_info,
        panel_id = prepared$panel_id,
        time = prepared$time,
        index = prepared$index,
        used = prepared$used,
        omitted = prepared$omitted,
        nobs = N,
        nobs_total = N,
        rank = rank,
        rank_total = rank,
        df_absorbed = 0L,
        df.residual = df_residual,
        estimable = estimable,
        aliased = which(is.na(coefficients)),
        absorbed = character(0),
        collinear = column_names[
            is.na(coefficients)
        ],
        rss = rss,
        sigma = sigma,
        contrasts = prepared$contrasts,
        xlevels = prepared$xlevels
    )
}


#### 6. Robust and Clustered Covariance Estimation ####

###### 6.1. Cluster Preparation ####

.econ_fere_prepare_cluster = function(
    cluster_expr,
    data,
    prepared,
    enclos
) {

    ###### 6.1.1. Handle Nonclustered Specifications ####

    if (is.null(cluster_expr)) {

        return(NULL)
    }

    ###### 6.1.2. Evaluate Cluster Expression ####

    cluster_full = eval(
        cluster_expr,
        envir = data,
        enclos = enclos
    )

    ###### 6.1.3. Validate Cluster Variable ####

    if (!is.atomic(cluster_full) ||
        is.matrix(cluster_full) ||
        is.array(cluster_full) ||
        is.complex(cluster_full) ||
        length(cluster_full) != nrow(data)) {

        stop(
            paste0(
                "'cluster' must contain one atomic ",
                "value per row of data."
            ),
            call. = FALSE
        )
    }

    ###### 6.1.4. Align With Estimation Sample ####

    cluster_used = cluster_full[
        prepared$used
    ]

    if (anyNA(cluster_used)) {

        stop(
            paste0(
                "Missing cluster IDs in the ",
                "estimation sample are not allowed."
            ),
            call. = FALSE
        )
    }

    ###### 6.1.5. Validate Positive-Weight Clusters ####

    positive = prepared$weights > 0

    n_clusters = length(
        unique(cluster_used[positive])
    )

    if (n_clusters < 2L) {

        stop(
            paste0(
                "Cluster-robust covariance requires ",
                "at least two clusters."
            ),
            call. = FALSE
        )
    }

    cluster_used
}


###### 6.2. Construct Covariance Adapter ####

.econ_fere_vcov_adapter = function(
    object
) {

    ###### 6.2.1. Identify Estimable Coefficients ####

    estimable = object$estimable

    coefficient_names = names(
        object$coefficients
    )

    if (length(estimable) == 0L) {

        return(NULL)
    }

    ###### 6.2.2. Extract Transformed Regression ####

    if (object$estimator == "fe") {

        X = object$x_within

        y = object$y_within

        residuals = object$residuals

    } else if (object$estimator == "re") {

        X = object$x_transformed

        y = object$y_transformed

        residuals = object$residuals.transformed

    } else {

        stop(
            "Unsupported FE/RE covariance adapter.",
            call. = FALSE
        )
    }

    ###### 6.2.3. Align Estimable Model Columns ####

    design_names = coefficient_names[
        estimable
    ]

    design_columns = match(
        design_names,
        colnames(X)
    )

    if (anyNA(design_columns)) {

        stop(
            "Could not align transformed covariance regressors.",
            call. = FALSE
        )
    }

    X = X[
        ,
        design_columns,
        drop = FALSE
    ]

    beta = object$coefficients[
        estimable
    ]

    ###### 6.2.4. Restrict to Positive-Weight Observations ####

    positive = object$weights > 0

    X = X[
        positive,
        ,
        drop = FALSE
    ]

    y = as.numeric(
        y[positive]
    )

    residuals = as.numeric(
        residuals[positive]
    )

    w = as.numeric(
        object$weights[positive]
    )

    cluster = if (is.null(object$cluster)) {

        NULL

    } else {

        object$cluster[positive]
    }

    N = nrow(X)

    K = ncol(X)

    ###### 6.2.5. Construct Compatible Linear Model Object ####

    adapter = list(
        x = X,
        y = y,
        weights = w,
        coefficients = beta,
        residuals = residuals,
        fitted.values = y - residuals,
        offset = rep.int(0, N),
        rank = K,
        estimable = seq_len(K),
        aliased = integer(0),
        df.residual = N - K,
        nobs = N,
        cluster = cluster,
        vcov_type = "classical",
        na.action = NULL
    )

    class(adapter) = "econ_lm"

    ###### 6.2.6. Return Covariance Components ####

    list(
        adapter = adapter,
        estimable = estimable,
        coefficient_names = coefficient_names,
        nobs = N,
        rank = K,
        rank_total = object$rank_total,
        df.residual = object$df.residual,
        n_clusters = if (is.null(cluster)) {
            NULL
        } else {
            length(unique(cluster))
        }
    )
}


###### 6.3. FE/RE Covariance Dispatcher ####

.econ_fere_vcov = function(
    object,
    type = object$vcov_type
) {

    ###### 6.3.1. Validate Covariance Type ####

    cluster_types = c(
        "CR0",
        "CR1",
        "CR1p",
        "CR1S",
        "CR2",
        "CR3",
        "stata"
    )

    supported_types = c(
        "classical",
        "HC0",
        "HC1",
        "HC2",
        "HC3",
        "HC4",
        "HC4m",
        "HC5",
        cluster_types
    )

    if (!is.character(type) ||
        length(type) != 1L ||
        is.na(type) ||
        !type %in% supported_types) {

        stop(
            "Unsupported FE/RE covariance estimator.",
            call. = FALSE
        )
    }

    if (type == "classical") {

        if (identical(
            object$vcov_type,
            "classical"
        )) {

            return(object$vcov)
        }
    }

    if (type %in% cluster_types &&
        is.null(object$cluster)) {

        stop(
            paste0(
                type,
                " requires a cluster variable."
            ),
            call. = FALSE
        )
    }

    ###### 6.3.2. Initialize Full Covariance Matrix ####

    coefficient_names = names(
        object$coefficients
    )

    V = matrix(
        NA_real_,
        nrow = length(coefficient_names),
        ncol = length(coefficient_names),
        dimnames = list(
            coefficient_names,
            coefficient_names
        )
    )

    ###### 6.3.3. Construct Covariance Adapter ####

    components = .econ_fere_vcov_adapter(
        object = object
    )

    if (is.null(components)) {

        return(V)
    }

    adapter = components$adapter

    ###### 6.3.4. Classical Covariance ####

    if (type == "classical") {

        adapter$df.residual =
            components$df.residual

        V_reduced = econ_vcov(
            object = adapter,
            type = "classical"
        )
    }

    ###### 6.3.5. Heteroskedasticity-Robust Covariance ####

    if (type %in% c("HC0", "HC1")) {

        V_reduced = econ_vcov(
            object = adapter,
            type = "HC0"
        )

        if (type == "HC1") {

            correction =
                components$nobs /
                components$df.residual

            V_reduced =
                correction * V_reduced
        }
    }

    if (type %in% c(
        "HC2",
        "HC3",
        "HC4",
        "HC4m",
        "HC5"
    )) {

        V_reduced = .econ_fere_vcov_hc(
            object = object,
            components = components,
            type = type
        )
    }

    ###### 6.3.6. Cluster-Robust Covariance ####

    if (type %in% c(
        "CR0",
        "CR1",
        "CR1p",
        "CR1S",
        "stata"
    )) {

        V_reduced = .econ_fere_vcov_cr(
            object = object,
            components = components,
            type = type
        )
    }

    if (type %in% c("CR2", "CR3")) {

        V_reduced = .econ_fere_vcov_cr_adjusted(
            object = object,
            components = components,
            type = type
        )
    }

    ###### 6.3.7. Expand Covariance Matrix ####

    V[
        components$estimable,
        components$estimable
    ] = as.matrix(V_reduced)

    V
}

###### 6.4. FE/RE Model Leverage ####

.econ_fere_leverage = function(
    object,
    components
) {

    ###### 6.4.1. Extract Transformed Design ####

    adapter = components$adapter

    X = adapter$x

    w = adapter$weights

    N = components$nobs

    K = components$rank


    ###### 6.4.2. Construct Weighted Design ####

    Xw = X * sqrt(w)

    ###### 6.4.3. Calculate Regression Leverage ####
    qr_Xw = qr(
        Xw,
        LAPACK = FALSE
    )

    if (qr_Xw$rank != K) {

        stop(
            "The transformed leverage design is rank deficient.",
            call. = FALSE
        )
    }

    Q = qr.Q(
        qr_Xw,
        complete = FALSE
    )

    Q = Q[
        ,
        seq_len(K),
        drop = FALSE
    ]

    h_regression = rowSums(
        Q^2
    )

    ###### 6.4.4. Calculate Absorbed Leverage ####

    h_absorbed = rep.int(
        0,
        N
    )

    if (object$estimator == "fe") {

        positive = object$weights > 0

        group_codes = lapply(
            object$group_codes,
            function(g) {

                active = g[positive]

                match(
                    active,
                    unique(active)
                )
            }
        )

        if (length(group_codes) == 1L) {

            g = group_codes[[1L]]

            group_weights = as.numeric(
                rowsum(
                    matrix(w, ncol = 1L),
                    group = g,
                    reorder = TRUE
                )
            )

            h_absorbed =
                w / group_weights[g]

        } else {

            h_absorbed = .econ_fere_leverage_multi(
                group_codes = group_codes,
                weights = w,
                absorbed_rank = object$df_absorbed
            )
        }
    }

    ###### 6.4.5. Combine Leverage Contributions ####

    leverage =
        h_regression + h_absorbed

    ###### 6.4.6. Validate Leverage ####
    tolerance = 1e-8

    if (any(!is.finite(leverage)) ||
        any(leverage < -tolerance) ||
        any(leverage > 1 + tolerance)) {

        stop(
            "The FE/RE leverage calculation produced invalid values.",
            call. = FALSE
        )
    }

    # Correct negligible floating-point deviations.
    leverage = pmin(
        1,
        pmax(0, leverage)
    )

    expected_rank = components$rank_total

    if (
        abs(sum(leverage) - expected_rank) >
        tolerance * max(1, expected_rank)
    ) {

        stop(
            paste0(
                "The sum of FE/RE leverage values ",
                "does not match the model rank."
            ),
            call. = FALSE
        )
    }

    ###### 6.4.7. Return Leverage Components ####

    list(
        leverage = leverage,
        regression = h_regression,
        absorbed = h_absorbed,
        rank = expected_rank,
        nobs = N
    )
}

###### 6.5. Multi-Way Absorbed Leverage ####

.econ_fere_leverage_multi = function(
    group_codes,
    weights,
    absorbed_rank,
    max_cells = 5e6,
    tolerance = 1e-10
) {

    ###### 6.5.1. Determine Group Dimensions ####

    N = length(weights)

    group_counts = vapply(
        group_codes,
        function(g) {
            length(unique(g))
        },
        integer(1)
    )

    total_columns = sum(
        group_counts
    )

    ###### 6.5.2. Validate Projection Size ####

    if (as.double(N) * total_columns > max_cells) {

        stop(
            paste0(
                "The multi-way leverage calculation exceeds ",
                "its current dense projection size limit."
            ),
            call. = FALSE
        )
    }

    ###### 6.5.3. Construct Weighted FE Indicators ####

    D = .econ_fere_sparse_indicators(
        group_codes = group_codes,
        group_counts = group_counts
    )

    D_weighted = as.matrix(D) *
        sqrt(weights)

    ###### 6.5.4. Calculate Orthogonal FE Basis ####

    qr_D = qr(
        D_weighted,
        tol = tolerance,
        LAPACK = FALSE
    )

    if (qr_D$rank != absorbed_rank) {

        stop(
            paste0(
                "The weighted FE projection rank does not ",
                "match the absorbed rank."
            ),
            call. = FALSE
        )
    }

    Q = qr.Q(
        qr_D,
        complete = FALSE
    )

    Q = Q[
        ,
        seq_len(absorbed_rank),
        drop = FALSE
    ]

    ###### 6.5.5. Calculate Absorbed Leverage ####

    leverage = rowSums(
        Q^2
    )

    if (any(!is.finite(leverage))) {

        stop(
            "The absorbed leverage contains non-finite values.",
            call. = FALSE
        )
    }

    leverage
}

###### 6.6. Leverage-Adjusted HC Covariance ####

.econ_fere_vcov_hc = function(
    object,
    components,
    type
) {

    ###### 6.6.1. Validate HC Specification ####

    if (!type %in% c(
        "HC2",
        "HC3",
        "HC4",
        "HC4m",
        "HC5"
    )) {

        stop(
            "Unsupported leverage-adjusted HC estimator.",
            call. = FALSE
        )
    }

    ###### 6.6.2. Calculate Full-Model Leverage ####

    leverage_info = .econ_fere_leverage(
        object = object,
        components = components
    )

    h = leverage_info$leverage

    N = leverage_info$nobs

    K = leverage_info$rank

    ###### 6.6.3. Validate Perfect-Leverage Observations ####

    tolerance = sqrt(
        .Machine$double.eps
    )

    if (any(1 - h <= tolerance)) {

        stop(
            paste0(
                type,
                " is undefined or numerically unstable ",
                "for observations with leverage near one."
            ),
            call. = FALSE
        )
    }

    if (K <= 0L) {

        stop(
            "Leverage-adjusted covariance requires positive model rank.",
            call. = FALSE
        )
    }

    ###### 6.6.4. Calculate Relative Leverage ####

    relative_leverage =
        N * h / K

    ###### 6.6.5. Calculate HC Correction Exponents ####

    exponent = switch(
        type,

        HC2 = rep.int(
            1,
            N
        ),

        HC3 = rep.int(
            2,
            N
        ),

        HC4 = pmin(
            4,
            relative_leverage
        ),

        HC4m =
            pmin(1, relative_leverage) +
            pmin(1.5, relative_leverage),

        HC5 = pmin(
            relative_leverage,
            max(
                4,
                0.7 * max(relative_leverage)
            )
        ) / 2
    )

    ###### 6.6.6. Calculate Residual Adjustments ####

    adjustment =
        (1 - h)^(-exponent / 2)

    if (any(!is.finite(adjustment))) {

        stop(
            "The HC adjustment produced non-finite values.",
            call. = FALSE
        )
    }

    ###### 6.6.7. Adapt Existing Covariance Object ####

    adapter = components$adapter

    adapter$residuals =
        adapter$residuals * adjustment

    adapter$fitted.values =
        adapter$y - adapter$residuals

    ###### 6.6.8. Reuse Existing HC0 Covariance Engine ####

    V = econ_vcov(
        object = adapter,
        type = "HC0"
    )

    V

}
    
###### 6.7. Fixed-Effect Cluster Nesting ####

.econ_fere_cluster_nesting = function(
    object
) {

    ###### 6.7.1. Handle Random Effects ####

    if (object$estimator != "fe") {

        return(
            list(
                nested = logical(0),
                nested_effects = character(0),
                nonnested_effects = character(0),
                nested_rank = 0L,
                nonnested_rank = 0L
            )
        )
    }

    ###### 6.7.2. Validate Clustering Information ####

    if (is.null(object$cluster)) {

        stop(
            "Cluster nesting requires a cluster variable.",
            call. = FALSE
        )
    }

    ###### 6.7.3. Extract Positive-Weight Observations ####

    positive = object$weights > 0

    cluster = object$cluster[positive]

    cluster_codes = match(
        cluster,
        unique(cluster)
    )

    active_codes = lapply(
        object$group_codes,
        function(g) {

            active = g[positive]

            match(
                active,
                unique(active)
            )
        }
    )

    ###### 6.7.4. Identify Nested Grouping Dimensions ####

    nested = vapply(
        active_codes,
        function(g) {

            first_cluster = cluster_codes[
                match(
                    seq_len(max(g)),
                    g
                )
            ]

            all(
                cluster_codes ==
                    first_cluster[g]
            )
        },
        logical(1)
    )

    names(nested) = object$effects

    ###### 6.7.5. Calculate Rank of Nested Effects ####

    nested_rank = 0L

    if (any(nested)) {

        nested_rank = .econ_fere_absorbed_rank(
            group_codes = active_codes[nested],
            positive = rep.int(
                TRUE,
                length(cluster_codes)
            )
        )
    }

    ###### 6.7.6. Calculate Incremental Nonnested Rank ####

    nonnested_rank =
        object$df_absorbed - nested_rank

    if (nested_rank < 0L ||
        nonnested_rank < 0L ||
        nested_rank > object$df_absorbed) {

        stop(
            "Invalid nested fixed-effect rank calculation.",
            call. = FALSE
        )
    }

    ###### 6.7.7. Return Nesting Information ####

    list(
        nested = nested,
        nested_effects = object$effects[nested],
        nonnested_effects = object$effects[!nested],
        nested_rank = nested_rank,
        nonnested_rank = nonnested_rank
    )
}

###### 6.8. Cluster Finite-Sample Corrections ####

.econ_fere_cluster_correction = function(
    object,
    components,
    type
) {

    ###### 6.8.1. Validate Covariance Type ####

    if (!type %in% c(
        "CR0",
        "CR1",
        "CR1p",
        "CR1S",
        "stata"
    )) {

        stop(
            "Unsupported cluster correction.",
            call. = FALSE
        )
    }

    ###### 6.8.2. Extract Model Dimensions ####

    N = components$nobs

    G = components$n_clusters

    K = components$rank

    p_full = components$rank_total

    if (is.null(G) || G < 2L) {

        stop(
            paste0(
                "Cluster-robust covariance requires ",
                "at least two clusters."
            ),
            call. = FALSE
        )
    }

    if (N <= p_full) {

        stop(
            paste0(
                "Cluster-robust covariance requires ",
                "positive residual degrees of freedom."
            ),
            call. = FALSE
        )
    }

    ###### 6.8.3. Initialize Correction Components ####

    p = p_full

    nesting = NULL

    correction = 1

    ###### 6.8.4. CR0 and CR1 Corrections ####

    if (type == "CR0") {

        correction = 1
    }

    if (type == "CR1") {

        correction =
            G / (G - 1)
    }

    ###### 6.8.5. CR1p Correction ####

    if (type == "CR1p") {

        if (G <= p) {

            stop(
                paste0(
                    "CR1p requires more clusters than ",
                    "estimated parameters (G > p)."
                ),
                call. = FALSE
            )
        }

        correction =
            G / (G - p)
    }

    ###### 6.8.6. CR1S Correction ####

    if (type == "CR1S") {

        correction =
            (G / (G - 1)) *
            ((N - 1) / (N - p))
    }

    ###### 6.8.7. Stata-Style Correction ####

    if (type == "stata") {

        if (object$estimator == "fe") {

            nesting = .econ_fere_cluster_nesting(
                object = object
            )

            p = K + nesting$nonnested_rank

        } else {

            p = K
        }

        if (N <= p) {

            stop(
                paste0(
                    "Stata-style covariance requires ",
                    "more observations than correction parameters."
                ),
                call. = FALSE
            )
        }

        correction =
            (G / (G - 1)) *
            ((N - 1) / (N - p))
    }

    ###### 6.8.8. Validate Correction Factor ####

    if (!is.finite(correction) ||
        correction <= 0) {

        stop(
            "Invalid cluster covariance correction factor.",
            call. = FALSE
        )
    }

    ###### 6.8.9. Return Correction Information ####

    list(
        type = type,
        correction = correction,
        nobs = N,
        n_clusters = G,
        rank = K,
        rank_total = p_full,
        rank_correction = p,
        nesting = nesting
    )
}

###### 6.9. Cluster-Robust FE/RE Covariance ####

.econ_fere_vcov_cr = function(
    object,
    components,
    type
) {

    ###### 6.9.1. Calculate Finite-Sample Correction ####

    correction_info = .econ_fere_cluster_correction(
        object = object,
        components = components,
        type = type
    )

    ###### 6.9.2. Extract Transformed Regression ####

    adapter = components$adapter

    X = adapter$x

    w = adapter$weights

    e = adapter$residuals

    ###### 6.9.3. Calculate Bread Matrix ####

    Xw = X * sqrt(w)

    bread = chol2inv(
        qr.R(
            qr(Xw)
        )
    )

    ###### 6.9.4. Aggregate Cluster Scores ####

    scores = X * (w * e)

    cluster_scores = rowsum(
        scores,
        group = adapter$cluster,
        reorder = FALSE
    )

    ###### 6.9.5. Calculate Cluster Meat ####

    meat = crossprod(
        cluster_scores
    )

    ###### 6.9.6. Calculate Unadjusted Covariance ####

    V_cr0 =
        bread %*% meat %*% bread

    ###### 6.9.7. Apply Finite-Sample Correction ####

    V =
        correction_info$correction * V_cr0

    ###### 6.9.8. Return Covariance Matrix ####

    V
}

###### 6.10. Full-Rank Cluster Covariance Regression ####

.econ_fere_cr_reference = function(
    object,
    components,
    max_cells = 5e6,
    tolerance = 1e-10
) {

    ###### 6.10.1. Extract Transformed Regression ####

    adapter = components$adapter

    X = adapter$x

    w = adapter$weights

    cluster = adapter$cluster

    N = components$nobs

    K = components$rank

    p = components$rank_total

    positive = object$weights > 0

    cluster_codes = match(
        cluster,
        unique(cluster)
    )

    cluster_sizes = tabulate(
        cluster_codes
    )

    G = length(cluster_sizes)

    ###### 6.10.2. Validate Computational Requirements ####

    if (
        as.double(N) * p > max_cells ||
        as.double(G) * p^2 > max_cells ||
        sum(as.double(cluster_sizes)^2) > max_cells
    ) {

        stop(
            paste0(
                "The advanced cluster covariance calculation ",
                "exceeds its current dense matrix size limit."
            ),
            call. = FALSE
        )
    }

    ###### 6.10.3. Reconstruct Fixed-Effect Design ####

    if (object$estimator == "fe") {

        group_codes = lapply(
            object$group_codes,
            function(g) {

                active = g[positive]

                match(
                    active,
                    unique(active)
                )
            }
        )

        group_counts = vapply(
            group_codes,
            function(g) {
                length(unique(g))
            },
            integer(1)
        )

        total_columns = sum(
            group_counts
        )

        if (as.double(N) * total_columns > max_cells) {

            stop(
                paste0(
                    "The advanced cluster covariance calculation ",
                    "exceeds its current dense matrix size limit."
                ),
                call. = FALSE
            )
        }

        D = .econ_fere_sparse_indicators(
            group_codes = group_codes,
            group_counts = group_counts
        )

        D = as.matrix(D)

        ###### 6.10.4. Select Independent FE Columns ####

        qr_D = qr(
            D * sqrt(w),
            tol = tolerance,
            LAPACK = FALSE
        )

        if (qr_D$rank != object$df_absorbed) {

            stop(
                paste0(
                    "The reconstructed fixed-effect design ",
                    "does not match the absorbed rank."
                ),
                call. = FALSE
            )
        }

        independent = qr_D$pivot[
            seq_len(qr_D$rank)
        ]

        D = D[
            ,
            independent,
            drop = FALSE
        ]

        ###### 6.10.5. Construct Full FE Regression ####

        Z = cbind(
            X,
            D
        )

        y = as.numeric(
            object$y[positive] -
                object$offset[positive]
        )

    } else if (object$estimator == "re") {

        ###### 6.10.6. Construct Transformed RE Regression ####

        Z = X

        y = adapter$y

    } else {

        stop(
            "Unsupported advanced cluster covariance model.",
            call. = FALSE
        )
    }

    ###### 6.10.7. Construct Reference Model Data ####

    if (ncol(Z) != p) {

        stop(
            "The reference design does not match the model rank.",
            call. = FALSE
        )
    }

    reference_data = as.data.frame(Z)

    reference_names = paste0(
        "x",
        seq_len(ncol(Z))
    )

    names(reference_data) = reference_names

    row.names(reference_data) = NULL

    reference_data$.econ_y = y

    reference_data$.econ_w = w

    reference_formula = stats::reformulate(
        termlabels = reference_names,
        response = ".econ_y",
        intercept = FALSE
    )

    ###### 6.10.8. Fit Equivalent Full-Rank Regression ####

    reference_fit = stats::lm(
        formula = reference_formula,
        data = reference_data,
        weights = .econ_w,
        na.action = stats::na.fail,
        singular.ok = FALSE
    )

    if (reference_fit$rank != p) {

        stop(
            "The advanced cluster reference model is rank deficient.",
            call. = FALSE
        )
    }

    ###### 6.10.9. Validate Equivalent Estimates ####

    reference_beta = unname(
        stats::coef(reference_fit)[seq_len(K)]
    )

    original_beta = unname(
        adapter$coefficients
    )

    if (!isTRUE(all.equal(
        reference_beta,
        original_beta,
        tolerance = 1e-7
    ))) {

        stop(
            paste0(
                "The advanced cluster reference regression ",
                "does not reproduce the estimated coefficients."
            ),
            call. = FALSE
        )
    }

    if (!isTRUE(all.equal(
        as.numeric(stats::residuals(reference_fit)),
        as.numeric(adapter$residuals),
        tolerance = 1e-7
    ))) {

        stop(
            paste0(
                "The advanced cluster reference regression ",
                "does not reproduce the estimation residuals."
            ),
            call. = FALSE
        )
    }

    ###### 6.10.10. Return Reference Model ####

    list(
        model = reference_fit,
        cluster = cluster,
        cluster_codes = cluster_codes,
        slope_positions = seq_len(K),
        slope_names = names(
            adapter$coefficients
        ),
        weights = w,
        nobs = N,
        rank = p,
        n_clusters = G
    )
}

###### 6.11. CR3 Cluster Identification ####

.econ_fere_cr3_validate = function(
    reference,
    tolerance = 1e-10
) {

    ###### 6.11.1. Extract Weighted Reference Design ####

    Z = stats::model.matrix(
        reference$model
    )

    Z_weighted =
        Z * sqrt(reference$weights)

    ###### 6.11.2. Calculate Orthogonal Design Basis ####

    qr_Z = qr(
        Z_weighted,
        LAPACK = FALSE
    )

    if (qr_Z$rank != reference$rank) {

        stop(
            "The CR3 reference design is rank deficient.",
            call. = FALSE
        )
    }

    Q = qr.Q(
        qr_Z,
        complete = FALSE
    )

    Q = Q[
        ,
        seq_len(reference$rank),
        drop = FALSE
    ]

    ###### 6.11.3. Construct Cluster Observation Indices ####

    cluster_rows = split(
        seq_len(reference$nobs),
        reference$cluster_codes
    )

    ###### 6.11.4. Validate Cluster Adjustment Matrices ####

    for (rows in cluster_rows) {

        if (
            reference$nobs - length(rows) <
            reference$rank
        ) {

            stop(
                paste0(
                    "CR3 requires nonsingular cluster adjustments. ",
                    "Deleting a cluster leaves insufficient observations."
                ),
                call. = FALSE
            )
        }

        Q_group = Q[
            rows,
            ,
            drop = FALSE
        ]

        singular_values = svd(
            Q_group,
            nu = 0L,
            nv = 0L
        )$d

        largest_leverage =
            max(singular_values)^2

        if (
            !is.finite(largest_leverage) ||
            1 - largest_leverage <= tolerance
        ) {

            stop(
                paste0(
                    "CR3 requires nonsingular cluster adjustments. ",
                    "Deleting a cluster makes the full model ",
                    "unidentified or numerically unstable."
                ),
                call. = FALSE
            )
        }
    }

    ###### 6.11.5. Return Successful Validation ####

    invisible(TRUE)
}

###### 6.12. Advanced Cluster-Robust Covariance ####

.econ_fere_vcov_cr_adjusted = function(
    object,
    components,
    type
) {

    ###### 6.12.1. Validate Covariance Specification ####

    if (!type %in% c("CR2", "CR3")) {

        stop(
            "Unsupported advanced cluster covariance estimator.",
            call. = FALSE
        )
    }

    if (is.null(components$n_clusters) ||
        components$n_clusters < 2L) {

        stop(
            paste0(
                "Cluster-robust covariance requires ",
                "at least two clusters."
            ),
            call. = FALSE
        )
    }

    ###### 6.12.2. Construct Equivalent Regression ####

    reference = .econ_fere_cr_reference(
        object = object,
        components = components
    )

    ###### 6.12.3. Validate CR3 Identification ####

    if (type == "CR3") {

        .econ_fere_cr3_validate(
            reference = reference
        )
    }

    ###### 6.12.4. Calculate Adjusted Cluster Covariance ####

    V_full = clubSandwich::vcovCR(
        obj = reference$model,
        cluster = reference$cluster,
        type = type,
        target = rep.int(
            1,
            reference$nobs
        ),
        inverse_var = FALSE
    )

    ###### 6.12.5. Extract Regression Covariance ####

    V = as.matrix(V_full)[
        reference$slope_positions,
        reference$slope_positions,
        drop = FALSE
    ]

    dimnames(V) = list(
        reference$slope_names,
        reference$slope_names
    )

    ###### 6.12.6. Validate Covariance Matrix ####

    if (any(!is.finite(V))) {

        stop(
            paste0(
                type,
                " produced a non-finite covariance matrix."
            ),
            call. = FALSE
        )
    }

    if (!isTRUE(all.equal(
        V,
        t(V),
        tolerance = 1e-8
    ))) {

        stop(
            paste0(
                type,
                " produced a nonsymmetric covariance matrix."
            ),
            call. = FALSE
        )
    }

    ###### 6.12.7. Return Covariance Matrix ####

    V
}


#### 7. Statistical Inference ####

###### 7.1. CR2 Satterthwaite Degrees of Freedom ####

.econ_fere_cr2_df = function(
    object
) {

    ###### 7.1.1. Validate Covariance Specification ####

    if (!identical(object$vcov_type, "CR2")) {

        stop(
            "Satterthwaite degrees of freedom require CR2 covariance.",
            call. = FALSE
        )
    }

    ###### 7.1.2. Initialize Degrees of Freedom ####

    coefficient_names = names(
        object$coefficients
    )

    df = stats::setNames(
        rep(
            NA_real_,
            length(object$coefficients)
        ),
        coefficient_names
    )

    estimable = object$estimable

    if (length(estimable) == 0L) {

        return(df)
    }

    ###### 7.1.3. Construct Covariance Adapter ####

    components = .econ_fere_vcov_adapter(
        object = object
    )

    ###### 7.1.4. Reconstruct Equivalent Regression ####

    reference = .econ_fere_cr_reference(
        object = object,
        components = components
    )

    ###### 7.1.5. Recover Full CR2 Covariance ####

    V_full = clubSandwich::vcovCR(
        obj = reference$model,
        cluster = reference$cluster,
        type = "CR2",
        target = rep.int(
            1,
            reference$nobs
        ),
        inverse_var = FALSE
    )

    ###### 7.1.6. Validate Covariance Consistency ####

    V_reference = as.matrix(V_full)[
        reference$slope_positions,
        reference$slope_positions,
        drop = FALSE
    ]

    V_original = object$vcov[
        estimable,
        estimable,
        drop = FALSE
    ]

    if (!isTRUE(all.equal(
        unname(V_reference),
        unname(V_original),
        tolerance = 1e-8,
        check.attributes = FALSE
    ))) {

        stop(
            paste0(
                "The reconstructed CR2 covariance does not ",
                "match the fitted model covariance."
            ),
            call. = FALSE
        )
    }

    ###### 7.1.7. Calculate Satterthwaite Inference ####

    reference_test = clubSandwich::coef_test(
        obj = reference$model,
        vcov = V_full,
        test = "Satterthwaite",
        coefs = reference$slope_positions
    )

    df_reduced = as.numeric(
        reference_test$df_Satt
    )

    ###### 7.1.8. Validate Degrees of Freedom ####

    if (length(df_reduced) != length(estimable)) {

        stop(
            paste0(
                "Satterthwaite degrees of freedom could ",
                "not be aligned with estimable coefficients."
            ),
            call. = FALSE
        )
    }

    invalid =
        is.na(df_reduced) |
        df_reduced <= 0

    df_reduced[invalid] = NA_real_

    ###### 7.1.9. Expand Degrees of Freedom ####

    df[estimable] = df_reduced

    df
}


###### 7.2. Inference Degrees of Freedom ####

.econ_fere_inference_df = function(
    object
) {

    ###### 7.2.1. Initialize Degrees of Freedom ####

    coefficient_names = names(
        object$coefficients
    )

    df = stats::setNames(
        rep(
            NA_real_,
            length(object$coefficients)
        ),
        coefficient_names
    )

    estimable = object$estimable

    if (length(estimable) == 0L) {

        return(df)
    }

    ###### 7.2.2. Identify Covariance Specification ####

    type = object$vcov_type

    cluster_types = c(
        "CR0",
        "CR1",
        "CR1p",
        "CR1S",
        "CR2",
        "CR3",
        "stata"
    )

    ###### 7.2.3. CR2 Satterthwaite Degrees of Freedom ####

    if (identical(type, "CR2")) {

        return(
            .econ_fere_cr2_df(
                object = object
            )
        )
    }

    ###### 7.2.4. Cluster-Adjusted Degrees of Freedom ####

    if (type %in% cluster_types) {

        G = object$n_clusters

        if (is.null(G) ||
            length(G) != 1L ||
            !is.finite(G) ||
            G < 2L) {

            stop(
                "Invalid cluster count for statistical inference.",
                call. = FALSE
            )
        }

        df[estimable] = G - 1

    } else {

        ###### 7.2.5. Residual Degrees of Freedom ####

        df_residual = object$df.residual

        if (length(df_residual) != 1L ||
            !is.finite(df_residual) ||
            df_residual <= 0) {

            stop(
                "Statistical inference requires positive residual degrees of freedom.",
                call. = FALSE
            )
        }

        df[estimable] = df_residual
    }

    ###### 7.2.6. Return Coefficient Degrees of Freedom ####

    df
}

###### 7.3. Coefficient-Level Statistical Inference ####

.econ_fere_inference = function(
    object
) {

    ###### 7.3.1. Extract Coefficient Estimates ####

    estimate = stats::coef(
        object
    )

    coefficient_names = names(
        estimate
    )

    K = length(estimate)


    ###### 7.3.2. Initialize Inference Components ####

    std_error = rep(
        NA_real_,
        K
    )

    statistic = rep(
        NA_real_,
        K
    )

    p_value = rep(
        NA_real_,
        K
    )

    estimable = object$estimable


    ###### 7.3.3. Handle Models Without Estimable Coefficients ####

    if (length(estimable) == 0L) {

        return(
            data.frame(
                term = coefficient_names,
                estimate = unname(estimate),
                std.error = std_error,
                statistic = statistic,
                df = rep(NA_real_, K),
                p.value = p_value,
                row.names = NULL,
                stringsAsFactors = FALSE
            )
        )
    }


    ###### 7.3.4. Extract Coefficient Variances ####

    V = stats::vcov(
        object
    )

    if (!identical(
        dim(V),
        c(K, K)
    )) {

        stop(
            "The covariance matrix does not match the coefficient vector.",
            call. = FALSE
        )
    }

    variances = diag(V)[estimable]


    ###### 7.3.5. Validate Coefficient Variances ####

    variance_scale = max(
        c(
            0,
            abs(variances[is.finite(variances)])
        )
    )

    tolerance =
        100 *
        .Machine$double.eps *
        variance_scale

    invalid_variance =
        !is.finite(variances) |
        variances < -tolerance

    if (any(invalid_variance)) {

        warning(
            paste0(
                "Some estimable coefficients have invalid ",
                "covariance diagonal elements."
            ),
            call. = FALSE
        )
    }

    variances[invalid_variance] = NA_real_

    variances = pmax(
        variances,
        0
    )


    ###### 7.3.6. Calculate Standard Errors ####

    std_error[estimable] = sqrt(
        variances
    )


    ###### 7.3.7. Determine Degrees of Freedom ####

    df = .econ_fere_inference_df(
        object = object
    )


    ###### 7.3.8. Calculate Test Statistics ####

    valid_se = estimable[
        is.finite(std_error[estimable]) &
            std_error[estimable] > 0
    ]

    statistic[valid_se] =
        estimate[valid_se] /
        std_error[valid_se]

    zero_se = estimable[
        !is.na(std_error[estimable]) &
            std_error[estimable] == 0
    ]

    if (length(zero_se) > 0L) {

        nonzero_estimate = zero_se[
            estimate[zero_se] != 0
        ]

        statistic[nonzero_estimate] =
            sign(estimate[nonzero_estimate]) * Inf
    }


    ###### 7.3.9. Calculate Two-Sided P-Values ####

    valid = estimable[
        !is.na(statistic[estimable]) &
            !is.na(df[estimable]) &
            df[estimable] > 0
    ]

    p_value[valid] = 2 * stats::pt(
        abs(statistic[valid]),
        df = df[valid],
        lower.tail = FALSE
    )


    ###### 7.3.10. Construct Inference Table ####

    data.frame(
        term = coefficient_names,
        estimate = unname(estimate),
        std.error = std_error,
        statistic = statistic,
        df = unname(df),
        p.value = p_value,
        row.names = NULL,
        stringsAsFactors = FALSE
    )
}


###### 7.4. Coefficient Selection ####

.econ_fere_select_coefficients = function(
    object,
    parm = NULL
) {

    ###### 7.4.1. Extract Coefficient Names ####

    coefficient_names = names(
        object$coefficients
    )

    K = length(
        object$coefficients
    )


    ###### 7.4.2. Select All Coefficients ####

    if (is.null(parm)) {

        return(
            seq_len(K)
        )
    }


    ###### 7.4.3. Select Coefficients by Name ####

    if (is.character(parm)) {

        positions = match(
            parm,
            coefficient_names
        )

        if (anyNA(positions)) {

            stop(
                paste0(
                    "Unknown coefficient name: ",
                    paste(
                        unique(parm[is.na(positions)]),
                        collapse = ", "
                    ),
                    "."
                ),
                call. = FALSE
            )
        }

        return(positions)
    }


    ###### 7.4.4. Select Coefficients by Position ####

    if (is.numeric(parm) &&
        is.null(dim(parm))) {

        if (anyNA(parm) ||
            any(!is.finite(parm)) ||
            any(parm != trunc(parm)) ||
            any(parm < 1L | parm > K)) {

            stop(
                "Invalid coefficient positions.",
                call. = FALSE
            )
        }

        return(
            as.integer(parm)
        )
    }


    ###### 7.4.5. Reject Unsupported Selection ####

    stop(
        paste0(
            "'parm' must contain coefficient names ",
            "or positive integer positions."
        ),
        call. = FALSE
    )
}


###### 7.5. Confidence Intervals ####

#' Confidence Intervals for Fixed and Random Effects Regression
#'
#' Calculates coefficient confidence intervals using the
#' covariance estimator selected during model estimation.
#'
#' @param object An object of class "econ_fere".
#' @param parm Optional character vector of coefficient names
#'   or numeric vector of coefficient positions.
#' @param level Confidence level between zero and one.
#' @param ... Additional arguments, currently unused.
#'
#' @details
#' Classical and heteroskedasticity-robust confidence
#' intervals use residual degrees of freedom.
#'
#' Cluster-robust confidence intervals use the number
#' of positive-weight clusters minus one, except for
#' CR2, which uses coefficient-specific Satterthwaite
#' degrees of freedom.
#'
#' Confidence intervals for absorbed and collinear
#' coefficients are reported as NA.
#'
#' @return A numeric matrix containing lower and upper
#'   confidence limits for the selected coefficients.
#'
#' @export
confint.econ_fere = function(
    object,
    parm,
    level = 0.95,
    ...
) {

    ###### 7.5.1. Validate Confidence Level ####

    if (!is.numeric(level) ||
        length(level) != 1L ||
        !is.finite(level) ||
        level <= 0 ||
        level >= 1) {

        stop(
            "'level' must be a number strictly between zero and one.",
            call. = FALSE
        )
    }


    ###### 7.5.2. Select Requested Coefficients ####

    if (missing(parm)) {

        parm = NULL
    }

    positions = .econ_fere_select_coefficients(
        object = object,
        parm = parm
    )


    ###### 7.5.3. Define Confidence Limits ####

    alpha = 1 - level

    probabilities = c(
        alpha / 2,
        1 - alpha / 2
    )

    column_names = paste0(
        format(
            100 * probabilities,
            trim = TRUE,
            scientific = FALSE
        ),
        "%"
    )


    ###### 7.5.4. Initialize Confidence Interval Matrix ####

    coefficient_names = names(
        object$coefficients
    )[positions]

    intervals = matrix(
        NA_real_,
        nrow = length(positions),
        ncol = 2L,
        dimnames = list(
            coefficient_names,
            column_names
        )
    )

    if (length(positions) == 0L) {

        return(intervals)
    }


    ###### 7.5.5. Calculate Coefficient Inference ####

    inference = .econ_fere_inference(
        object = object
    )

    inference = inference[
        positions,
        ,
        drop = FALSE
    ]


    ###### 7.5.6. Identify Valid Confidence Intervals ####

    valid = which(
        is.finite(inference$estimate) &
            is.finite(inference$std.error) &
            !is.na(inference$df) &
            inference$df > 0
    )


    ###### 7.5.7. Calculate Critical Values ####

    if (length(valid) > 0L) {

        critical = stats::qt(
            1 - alpha / 2,
            df = inference$df[valid]
        )

        margin =
            critical *
            inference$std.error[valid]

        intervals[valid, 1L] =
            inference$estimate[valid] -
            margin

        intervals[valid, 2L] =
            inference$estimate[valid] +
            margin
    }


    ###### 7.5.8. Return Confidence Intervals ####

    intervals
}

###### 7.6. Wald Test Restrictions ####

.econ_fere_wald_constraints = function(
    object,
    parm = NULL,
    constraints = NULL,
    rhs = 0,
    tolerance = 1e-10
) {

    ###### 7.6.1. Extract Model Coefficients ####

    coefficient_names = names(
        object$coefficients
    )

    K = length(
        object$coefficients
    )

    estimable = object$estimable


    ###### 7.6.2. Validate Restriction Specification ####

    if (!is.null(parm) &&
        !is.null(constraints)) {

        stop(
            paste0(
                "Specify either 'parm' or 'constraints', ",
                "but not both."
            ),
            call. = FALSE
        )
    }


    ###### 7.6.3. Construct Coefficient Selection Restrictions ####

    if (is.null(constraints)) {

        if (is.null(parm)) {

            positions = estimable[
                coefficient_names[estimable] !=
                    "(Intercept)"
            ]

        } else {

            positions = .econ_fere_select_coefficients(
                object = object,
                parm = parm
            )
        }

        if (length(positions) == 0L) {

            stop(
                "No estimable coefficient restrictions were specified.",
                call. = FALSE
            )
        }

        if (anyDuplicated(positions)) {

            stop(
                "Duplicate coefficient restrictions are not permitted.",
                call. = FALSE
            )
        }

        if (!all(positions %in% estimable)) {

            stop(
                paste0(
                    "Wald restrictions cannot include ",
                    "absorbed or aliased coefficients."
                ),
                call. = FALSE
            )
        }

        R = matrix(
            0,
            nrow = length(positions),
            ncol = K,
            dimnames = list(
                coefficient_names[positions],
                coefficient_names
            )
        )

        R[cbind(
            seq_along(positions),
            positions
        )] = 1

    } else {


        ###### 7.6.4. Validate General Restriction Matrix ####

        if (!is.matrix(constraints) ||
            !is.numeric(constraints) ||
            is.complex(constraints) ||
            nrow(constraints) == 0L ||
            ncol(constraints) == 0L ||
            any(!is.finite(constraints))) {

            stop(
                paste0(
                    "'constraints' must be a nonempty ",
                    "finite numeric matrix."
                ),
                call. = FALSE
            )
        }

        restriction_names = colnames(
            constraints
        )

        if (is.null(restriction_names)) {

            if (ncol(constraints) != K) {

                stop(
                    paste0(
                        "Unnamed restriction matrices must ",
                        "contain one column per model coefficient."
                    ),
                    call. = FALSE
                )
            }

            R = constraints

            colnames(R) = coefficient_names

        } else {


            ###### 7.6.5. Align Named Restriction Columns ####

            if (anyNA(restriction_names) ||
                any(!nzchar(restriction_names)) ||
                anyDuplicated(restriction_names)) {

                stop(
                    "Invalid restriction matrix column names.",
                    call. = FALSE
                )
            }

            positions = match(
                restriction_names,
                coefficient_names
            )

            if (anyNA(positions)) {

                stop(
                    paste0(
                        "Unknown coefficient in restriction matrix: ",
                        paste(
                            restriction_names[is.na(positions)],
                            collapse = ", "
                        ),
                        "."
                    ),
                    call. = FALSE
                )
            }

            R = matrix(
                0,
                nrow = nrow(constraints),
                ncol = K,
                dimnames = list(
                    rownames(constraints),
                    coefficient_names
                )
            )

            R[, positions] = constraints
        }
    }


    ###### 7.6.6. Reject Nonestimable Coefficient Restrictions ####

    nonestimable = setdiff(
        seq_len(K),
        estimable
    )

    if (length(nonestimable) > 0L) {

        if (any(
            R[, nonestimable, drop = FALSE] != 0
        )) {

            stop(
                paste0(
                    "Wald restrictions cannot include ",
                    "absorbed or aliased coefficients."
                ),
                call. = FALSE
            )
        }
    }


    ###### 7.6.7. Validate Null Hypothesis Values ####

    q = nrow(R)

    if (!is.numeric(rhs) ||
        is.complex(rhs) ||
        !is.null(dim(rhs)) ||
        any(!is.finite(rhs)) ||
        !length(rhs) %in% c(1L, q)) {

        stop(
            paste0(
                "'rhs' must contain one finite numeric value ",
                "or one value per restriction."
            ),
            call. = FALSE
        )
    }

    if (length(rhs) == 1L) {

        rhs = rep(
            rhs,
            q
        )
    }

    rhs = as.numeric(rhs)


    ###### 7.6.8. Reduce to Estimable Coefficients ####

    R_reduced = R[
        ,
        estimable,
        drop = FALSE
    ]

    if (ncol(R_reduced) == 0L) {

        stop(
            "No estimable coefficients are available.",
            call. = FALSE
        )
    }


    ###### 7.6.9. Validate Independent Restrictions ####

    row_scale = apply(
        abs(R_reduced),
        1L,
        max
    )

    if (any(row_scale == 0)) {

        stop(
            "Wald restrictions must be nonzero.",
            call. = FALSE
        )
    }

    R_scaled = R_reduced / row_scale

    restriction_rank = qr(
        t(R_scaled),
        tol = tolerance,
        LAPACK = FALSE
    )$rank

    if (restriction_rank != q) {

        stop(
            "Wald restrictions must be linearly independent.",
            call. = FALSE
        )
    }


    ###### 7.6.10. Return Validated Restrictions ####

    list(
        constraints = R,
        constraints_reduced = R_reduced,
        rhs = rhs,
        estimable = estimable,
        n_restrictions = q,
        rank = restriction_rank
    )
}

###### 7.7. CR2 Joint Wald Inference ####

.econ_fere_wald_cr2 = function(
    object,
    restriction_info
) {

    ###### 7.7.1. Validate Covariance Specification ####

    if (!identical(object$vcov_type, "CR2")) {

        stop(
            "HTZ inference requires CR2 covariance.",
            call. = FALSE
        )
    }


    ###### 7.7.2. Construct Covariance Adapter ####

    components = .econ_fere_vcov_adapter(
        object = object
    )


    ###### 7.7.3. Reconstruct Equivalent Regression ####

    reference = .econ_fere_cr_reference(
        object = object,
        components = components
    )


    ###### 7.7.4. Recover Full CR2 Covariance ####

    V_full = clubSandwich::vcovCR(
        obj = reference$model,
        cluster = reference$cluster,
        type = "CR2",
        target = rep.int(
            1,
            reference$nobs
        ),
        inverse_var = FALSE
    )


    ###### 7.7.5. Validate Covariance Consistency ####

    V_reference = as.matrix(V_full)[
        reference$slope_positions,
        reference$slope_positions,
        drop = FALSE
    ]

    estimable = restriction_info$estimable

    V_original = object$vcov[
        estimable,
        estimable,
        drop = FALSE
    ]

    if (!isTRUE(all.equal(
        unname(V_reference),
        unname(V_original),
        tolerance = 1e-8,
        check.attributes = FALSE
    ))) {

        stop(
            paste0(
                "The reconstructed CR2 covariance does not ",
                "match the fitted model covariance."
            ),
            call. = FALSE
        )
    }


    ###### 7.7.6. Construct Full Reference Restrictions ####

    R_full = matrix(
        0,
        nrow = restriction_info$n_restrictions,
        ncol = reference$rank,
        dimnames = list(
            rownames(
                restriction_info$constraints_reduced
            ),
            names(
                stats::coef(reference$model)
            )
        )
    )

    R_full[
        ,
        reference$slope_positions
    ] = restriction_info$constraints_reduced


    ###### 7.7.7. Calculate HTZ Joint Wald Test ####

    result = clubSandwich::Wald_test(
        obj = reference$model,
        constraints = R_full,
        vcov = V_full,
        null_constant = restriction_info$rhs,
        test = "HTZ"
    )


    ###### 7.7.8. Extract Adjusted Test Statistics ####

    f_statistic = as.numeric(
        result$Fstat[1L]
    )

    f_df1 = as.numeric(
        result$df_num[1L]
    )

    f_df2 = as.numeric(
        result$df_denom[1L]
    )

    f_p_value = as.numeric(
        result$p_val[1L]
    )


    ###### 7.7.9. Validate HTZ Inference ####

    if (!is.finite(f_statistic) ||
        f_statistic < 0 ||
        !is.finite(f_df1) ||
        f_df1 <= 0 ||
        is.na(f_df2) ||
        f_df2 <= 0 ||
        !is.finite(f_p_value) ||
        f_p_value < 0 ||
        f_p_value > 1) {

        stop(
            "CR2 HTZ joint inference is undefined for this hypothesis.",
            call. = FALSE
        )
    }


    ###### 7.7.10. Return Adjusted Wald Inference ####

    list(
        fstatistic = f_statistic,
        f.df1 = f_df1,
        f.df2 = f_df2,
        f.p.value = f_p_value,
        method = "HTZ"
    )
}

###### 7.8. Joint Wald Tests ####

.econ_fere_wald = function(
    object,
    parm = NULL,
    constraints = NULL,
    rhs = 0,
    tolerance = 1e-10
) {

    ###### 7.8.1. Validate Model Object ####

    if (!inherits(object, "econ_fere")) {

        stop(
            "'object' must inherit from class 'econ_fere'.",
            call. = FALSE
        )
    }

    if (!is.numeric(tolerance) ||
        length(tolerance) != 1L ||
        !is.finite(tolerance) ||
        tolerance <= 0 ||
        tolerance >= 1) {

        stop(
            "'tolerance' must be strictly between zero and one.",
            call. = FALSE
        )
    }


    ###### 7.8.2. Construct Hypothesis Restrictions ####

    restriction_info = .econ_fere_wald_constraints(
        object = object,
        parm = parm,
        constraints = constraints,
        rhs = rhs,
        tolerance = tolerance
    )

    estimable = restriction_info$estimable

    R = restriction_info$constraints_reduced

    r = restriction_info$rhs

    q = restriction_info$n_restrictions


    ###### 7.8.3. Extract Estimable Model Components ####

    beta = stats::coef(
        object
    )[estimable]

    V = stats::vcov(
        object
    )[
        estimable,
        estimable,
        drop = FALSE
    ]

    if (any(!is.finite(beta))) {

        stop(
            "Wald inference requires finite coefficient estimates.",
            call. = FALSE
        )
    }

    if (any(!is.finite(V))) {

        stop(
            "Wald inference requires a finite covariance matrix.",
            call. = FALSE
        )
    }

    if (!isTRUE(all.equal(
        V,
        t(V),
        tolerance = tolerance
    ))) {

        stop(
            "Wald inference requires a symmetric covariance matrix.",
            call. = FALSE
        )
    }


    ###### 7.8.4. Calculate Hypothesis Differences ####

    difference = as.numeric(
        R %*% beta
    ) - r


    ###### 7.8.5. Calculate Hypothesis Covariance ####

    V_hypothesis =
        R %*% V %*% t(R)

    V_hypothesis = (
        V_hypothesis +
            t(V_hypothesis)
    ) / 2

    if (any(!is.finite(V_hypothesis)) ||
        any(diag(V_hypothesis) <= 0)) {

        stop(
            paste0(
                "The hypothesis covariance matrix is ",
                "singular or not positive definite."
            ),
            call. = FALSE
        )
    }


    ###### 7.8.6. Standardize Hypothesis Covariance ####

    hypothesis_se = sqrt(
        diag(V_hypothesis)
    )

    V_scaled =
        V_hypothesis /
        outer(
            hypothesis_se,
            hypothesis_se
        )

    difference_scaled =
        difference / hypothesis_se

    if (any(!is.finite(V_scaled)) ||
        any(!is.finite(difference_scaled))) {

        stop(
            "The standardized Wald hypothesis is non-finite.",
            call. = FALSE
        )
    }


    ###### 7.8.7. Validate Hypothesis Covariance Rank ####

    eigenvalues = eigen(
        V_scaled,
        symmetric = TRUE,
        only.values = TRUE
    )$values

    if (
        min(eigenvalues) <=
        tolerance * max(eigenvalues)
    ) {

        stop(
            paste0(
                "The hypothesis covariance matrix is ",
                "singular or numerically rank deficient."
            ),
            call. = FALSE
        )
    }


    ###### 7.8.8. Calculate Unadjusted Wald Statistic ####

    chol_V = chol(
        V_scaled
    )

    standardized = forwardsolve(
        t(chol_V),
        difference_scaled
    )

    wald = sum(
        standardized^2
    )

    if (!is.finite(wald) ||
        wald < 0) {

        stop(
            "The Wald statistic is invalid.",
            call. = FALSE
        )
    }


    ###### 7.8.9. Identify Covariance Specification ####

    type = object$vcov_type

    cluster_types = c(
        "CR0",
        "CR1",
        "CR1p",
        "CR1S",
        "CR2",
        "CR3",
        "stata"
    )


    ###### 7.8.10. CR2 HTZ Joint Inference ####

    if (identical(type, "CR2")) {

        result = .econ_fere_wald_cr2(
            object = object,
            restriction_info = restriction_info
        )

        f_statistic = result$fstatistic

        f_df1 = result$f.df1

        f_df2 = result$f.df2

        f_p_value = result$f.p.value

        method = result$method

    } else {


        ###### 7.8.11. Classical and Robust Wald F-Tests ####

        f_statistic = wald / q

        f_df1 = q

        if (type %in% cluster_types) {

            G = object$n_clusters

            if (is.null(G) ||
                length(G) != 1L ||
                !is.finite(G) ||
                G < 2L) {

                stop(
                    "Invalid cluster count for Wald inference.",
                    call. = FALSE
                )
            }

            f_df2 = G - 1

            method = "Cluster Wald F"

        } else {

            f_df2 = object$df.residual

            method = if (
                identical(type, "classical")
            ) {

                "Classical F"

            } else {

                "Robust Wald F"
            }
        }

        if (length(f_df2) != 1L ||
            !is.finite(f_df2) ||
            f_df2 <= 0) {

            stop(
                "Wald inference requires positive denominator degrees of freedom.",
                call. = FALSE
            )
        }

        f_p_value = stats::pf(
            f_statistic,
            df1 = f_df1,
            df2 = f_df2,
            lower.tail = FALSE
        )
    }


    ###### 7.8.12. Construct Wald Test Result ####

    list(
        statistic = wald,
        fstatistic = f_statistic,
        f.df1 = f_df1,
        f.df2 = f_df2,
        f.p.value = f_p_value,
        method = method,
        vcov_type = type,
        n_restrictions = q,
        constraints = restriction_info$constraints,
        rhs = restriction_info$rhs,
        difference = difference,
        vcov = V_hypothesis
    )
}

###### 7.9. Overall Model Significance ####

.econ_fere_model_test = function(
    object
) {

    ###### 7.9.1. Identify Estimable Regression Slopes ####

    coefficient_names = names(
        object$coefficients
    )

    positions = object$estimable[
        coefficient_names[object$estimable] !=
            "(Intercept)"
    ]

    q = length(positions)


    ###### 7.9.2. Identify Reference Degrees of Freedom ####

    type = object$vcov_type

    cluster_types = c(
        "CR0",
        "CR1",
        "CR1p",
        "CR1S",
        "CR2",
        "CR3",
        "stata"
    )

    df2 = if (identical(type, "CR2")) {

        NA_real_

    } else if (type %in% cluster_types) {

        if (is.null(object$n_clusters)) {

            NA_real_

        } else {

            object$n_clusters - 1
        }

    } else {

        object$df.residual
    }


    ###### 7.9.3. Handle Models Without Estimable Slopes ####

    if (q == 0L) {

        return(
            list(
                statistic = NA_real_,
                fstatistic = NA_real_,
                f.df1 = 0L,
                f.df2 = df2,
                f.p.value = NA_real_,
                method = "Not available",
                vcov_type = type,
                n_restrictions = 0L,
                reason = "No estimable slope coefficients."
            )
        )
    }


    ###### 7.9.4. Calculate Overall Wald Test ####

    result = tryCatch(

        .econ_fere_wald(
            object = object,
            parm = positions,
            rhs = 0
        ),

        error = function(e) {

            list(
                statistic = NA_real_,
                fstatistic = NA_real_,
                f.df1 = q,
                f.df2 = df2,
                f.p.value = NA_real_,
                method = "Not available",
                vcov_type = type,
                n_restrictions = q,
                reason = conditionMessage(e)
            )
        }
    )


    ###### 7.9.5. Return Overall Significance Test ####

    result
}


#### 8. Predictions ####

###### 8.1. Prediction Model Frame ####

.econ_fere_prediction_frame = function(
    object,
    newdata
) {

    ###### 8.1.1. Validate Prediction Data ####

    if (!is.data.frame(newdata)) {

        stop(
            "'newdata' must be a data frame.",
            call. = FALSE
        )
    }

    N = nrow(newdata)


    ###### 8.1.2. Construct Response-Free Terms ####

    prediction_terms = stats::delete.response(
        object$terms
    )


    ###### 8.1.3. Handle Empty Prediction Data ####

    if (N == 0L) {

        X = object$x[
            integer(0),
            ,
            drop = FALSE
        ]

        return(
            list(
                X = X,
                offset = numeric(0),
                complete = logical(0),
                row_names = character(0),
                nobs = 0L
            )
        )
    }


    ###### 8.1.4. Construct Prediction Model Frame ####

    prediction_frame = stats::model.frame(
        formula = prediction_terms,
        data = newdata,
        na.action = stats::na.pass,
        xlev = object$xlevels,
        drop.unused.levels = FALSE
    )

    if (nrow(prediction_frame) != N) {

        stop(
            paste0(
                "The prediction model frame does not ",
                "preserve the supplied observations."
            ),
            call. = FALSE
        )
    }


    ###### 8.1.5. Validate Predictor Classes ####

    data_classes = attr(
        prediction_terms,
        "dataClasses"
    )

    if (!is.null(data_classes)) {

        stats::.checkMFClasses(
            data_classes,
            prediction_frame
        )
    }


    ###### 8.1.6. Construct Prediction Design Matrix ####

    X = stats::model.matrix(
        object = prediction_terms,
        data = prediction_frame,
        contrasts.arg = object$contrasts
    )


    ###### 8.1.7. Align Prediction Design Columns ####

    original_names = colnames(
        object$x
    )

    prediction_names = colnames(
        X
    )

    if (
        anyDuplicated(prediction_names) ||
        !setequal(
            original_names,
            prediction_names
        )
    ) {

        stop(
            paste0(
                "The prediction design matrix does not ",
                "match the fitted model design."
            ),
            call. = FALSE
        )
    }

    X = X[
        ,
        match(
            original_names,
            prediction_names
        ),
        drop = FALSE
    ]

    if (nrow(X) != N) {

        stop(
            "The prediction design matrix has an invalid number of rows.",
            call. = FALSE
        )
    }


    ###### 8.1.8. Extract Prediction Offsets ####

    offset = stats::model.offset(
        prediction_frame
    )

    if (is.null(offset)) {

        offset = rep.int(
            0,
            N
        )
    }

    offset = as.numeric(
        offset
    )

    if (length(offset) != N) {

        stop(
            "The prediction offset has an invalid length.",
            call. = FALSE
        )
    }


    ###### 8.1.9. Identify Complete Prediction Observations ####

    complete =
        rowSums(!is.finite(X)) == 0L &
        is.finite(offset)


    ###### 8.1.10. Return Prediction Components ####

    list(
        X = X,
        offset = offset,
        complete = complete,
        row_names = row.names(newdata),
        nobs = N
    )
}


###### 8.2. Prediction Grouping Variables ####

.econ_fere_prediction_groups = function(
    object,
    newdata
) {

    ###### 8.2.1. Extract Grouping Specification ####

    effects = object$effects

    N = nrow(newdata)

    missing_columns = setdiff(
        effects,
        names(newdata)
    )


    ###### 8.2.2. Validate Grouping Columns ####

    if (length(missing_columns) > 0L) {

        stop(
            paste0(
                "Prediction data are missing grouping variables: ",
                paste(
                    missing_columns,
                    collapse = ", "
                ),
                "."
            ),
            call. = FALSE
        )
    }


    ###### 8.2.3. Initialize Grouping Components ####

    group_codes = vector(
        "list",
        length(effects)
    )

    names(group_codes) = effects

    missing_group = rep.int(
        FALSE,
        N
    )

    unseen_group = rep.int(
        FALSE,
        N
    )


    ###### 8.2.4. Match Original Grouping Levels ####

    for (j in seq_along(effects)) {

        variable = effects[j]

        values = newdata[[variable]]

        if (
            !is.atomic(values) ||
            is.complex(values) ||
            !is.null(dim(values)) ||
            length(values) != N
        ) {

            stop(
                paste0(
                    "Invalid prediction grouping variable: ",
                    variable,
                    "."
                ),
                call. = FALSE
            )
        }

        original_levels =
            object$group_levels[[j]]

        codes = match(
            values,
            original_levels
        )

        missing = is.na(values)

        unseen =
            !missing &
            is.na(codes)

        missing_group =
            missing_group | missing

        unseen_group =
            unseen_group | unseen

        group_codes[[j]] =
            codes
    }


    ###### 8.2.5. Return Grouping Information ####

    list(
        group_codes = group_codes,
        missing = missing_group,
        unseen = unseen_group,
        complete = !missing_group & !unseen_group
    )
}

###### 8.3. Fixed-Effects Prediction Estimability ####

.econ_fere_fe_estimability = function(
    object,
    X,
    group_codes,
    max_cells = 5e6,
    tolerance = 1e-8,
    rank_tolerance = 1e-10
) {

    ###### 8.3.1. Extract Prediction Dimensions ####

    N_new = nrow(X)

    if (N_new == 0L) {

        return(logical(0))
    }

    positive = object$weights > 0

    N = sum(positive)

    group_counts = vapply(
        object$group_levels,
        length,
        integer(1)
    )

    J = length(group_counts)

    K_original = ncol(
        object$x
    )


    ###### 8.3.2. Calculate Maximum Identifiable Rank ####

    intercept_columns = sum(
        colnames(object$x) == "(Intercept)"
    )

    maximum_absorbed_rank =
        sum(group_counts) - (J - 1L)

    maximum_slope_rank =
        K_original - intercept_columns


    ###### 8.3.3. Fast Path for Fully Identified Predictions ####

    if (
        object$df_absorbed == maximum_absorbed_rank &&
        object$rank == maximum_slope_rank
    ) {

        return(
            rep.int(
                TRUE,
                N_new
            )
        )
    }


    ###### 8.3.4. Validate Computational Requirements ####

    total_columns =
        K_original + sum(group_counts)

    if (
        as.double(N) * total_columns > max_cells ||
        as.double(N_new) * total_columns > max_cells
    ) {

        stop(
            paste0(
                "The fixed-effects prediction estimability ",
                "check exceeds its current dense matrix size limit."
            ),
            call. = FALSE
        )
    }


    ###### 8.3.5. Reconstruct Estimation Grouping Indicators ####

    original_codes = lapply(
        object$group_codes,
        function(g) {
            g[positive]
        }
    )

    D_original = .econ_fere_sparse_indicators(
        group_codes = original_codes,
        group_counts = group_counts
    )


    ###### 8.3.6. Construct Complete Estimation Design ####

    Z_original = cbind(
        object$x[
            positive,
            ,
            drop = FALSE
        ],
        as.matrix(D_original)
    )


    ###### 8.3.7. Construct Complete Prediction Design ####

    D_new = .econ_fere_sparse_indicators(
        group_codes = group_codes,
        group_counts = group_counts
    )

    Z_new = cbind(
        X,
        as.matrix(D_new)
    )

    if (
        ncol(Z_original) != total_columns ||
        ncol(Z_new) != total_columns
    ) {

        stop(
            "Invalid full fixed-effects prediction design.",
            call. = FALSE
        )
    }


    ###### 8.3.8. Standardize Design Columns ####

    column_scale = apply(
        abs(Z_original),
        2L,
        max
    )

    column_scale[
        column_scale == 0
    ] = 1

    Z_original = sweep(
        Z_original,
        2L,
        column_scale,
        "/"
    )

    Z_new = sweep(
        Z_new,
        2L,
        column_scale,
        "/"
    )

    if (
        any(!is.finite(Z_original)) ||
        any(!is.finite(Z_new))
    ) {

        stop(
            "The standardized prediction design contains non-finite values.",
            call. = FALSE
        )
    }


    ###### 8.3.9. Calculate Estimation Row-Space Rank ####

    qr_Z = qr(
        t(Z_original),
        tol = rank_tolerance,
        LAPACK = FALSE
    )

    row_rank = qr_Z$rank

    if (row_rank != object$rank_total) {

        stop(
            paste0(
                "The reconstructed prediction design rank ",
                "does not match the fitted model rank."
            ),
            call. = FALSE
        )
    }


    ###### 8.3.10. Construct Orthogonal Row-Space Basis ####

    Q = qr.Q(
        qr_Z,
        complete = FALSE
    )

    Q = Q[
        ,
        seq_len(row_rank),
        drop = FALSE
    ]


    ###### 8.3.11. Normalize Prediction Design Rows ####

    row_scale = apply(
        abs(Z_new),
        1L,
        max
    )

    row_scale[
        row_scale == 0
    ] = 1

    Z_normalized =
        Z_new / row_scale


    ###### 8.3.12. Project Prediction Rows onto Estimation Space ####

    Z_projected =
        (Z_normalized %*% Q) %*% t(Q)

    projection_error =
        Z_normalized - Z_projected


    ###### 8.3.13. Evaluate Prediction Estimability ####

    maximum_error = apply(
        abs(projection_error),
        1L,
        max
    )

    estimable =
        is.finite(maximum_error) &
        maximum_error <= tolerance


    ###### 8.3.14. Return Estimability Indicators ####

    unname(estimable)
}

###### 8.4. Linear Fixed-Effects Predictions ####

.econ_fere_predict_fe = function(
    object,
    newdata = NULL,
    new_levels = c("na", "error"),
    nonestimable = c("na", "error"),
    na.action = stats::na.pass
) {

    ###### 8.4.1. Validate Prediction Options ####

    new_levels = match.arg(
        new_levels
    )

    nonestimable = match.arg(
        nonestimable
    )

    na.action = match.fun(
        na.action
    )

    if (
        !identical(na.action, stats::na.pass) &&
        !identical(na.action, stats::na.fail)
    ) {

        stop(
            paste0(
                "Prediction currently supports ",
                "na.pass and na.fail."
            ),
            call. = FALSE
        )
    }


    ###### 8.4.2. Handle In-Sample Predictions ####

    if (is.null(newdata)) {

        prediction = object$fitted.values

        zero_weight = which(
            object$weights == 0
        )

        if (length(zero_weight) == 0L) {

            return(prediction)
        }


        ###### 8.4.3. Validate Zero-Weight Predictions ####

        zero_codes = lapply(
            object$group_codes,
            function(g) {
                g[zero_weight]
            }
        )

        identified = .econ_fere_fe_estimability(
            object = object,
            X = object$x[
                zero_weight,
                ,
                drop = FALSE
            ],
            group_codes = zero_codes
        )

        invalid = zero_weight[
            !identified
        ]

        if (length(invalid) > 0L) {

            if (nonestimable == "error") {

                stop(
                    paste0(
                        "Some in-sample predictions ",
                        "are not estimable."
                    ),
                    call. = FALSE
                )
            }

            prediction[invalid] = NA_real_
        }

        return(prediction)
    }


    ###### 8.4.4. Construct Prediction Design ####

    prepared = .econ_fere_prediction_frame(
        object = object,
        newdata = newdata
    )

    groups = .econ_fere_prediction_groups(
        object = object,
        newdata = newdata
    )

    N = prepared$nobs


    ###### 8.4.5. Initialize Prediction Vector ####

    prediction = stats::setNames(
        rep(
            NA_real_,
            N
        ),
        prepared$row_names
    )

    if (N == 0L) {

        return(prediction)
    }


    ###### 8.4.6. Validate Missing Prediction Observations ####

    incomplete =
        !prepared$complete |
        groups$missing

    if (
        identical(na.action, stats::na.fail) &&
        any(incomplete)
    ) {

        stop(
            "Missing or non-finite values in prediction data.",
            call. = FALSE
        )
    }


    ###### 8.4.7. Validate Previously Unseen Groups ####

    if (
        new_levels == "error" &&
        any(groups$unseen)
    ) {

        stop(
            paste0(
                "Prediction data contain previously unseen ",
                "fixed-effect levels."
            ),
            call. = FALSE
        )
    }


    ###### 8.4.8. Identify Candidate Prediction Rows ####

    valid = which(
        prepared$complete &
            groups$complete
    )

    if (length(valid) == 0L) {

        return(prediction)
    }


    ###### 8.4.9. Validate Prediction Identification ####

    candidate_codes = lapply(
        groups$group_codes,
        function(g) {
            g[valid]
        }
    )

    identified = .econ_fere_fe_estimability(
        object = object,
        X = prepared$X[
            valid,
            ,
            drop = FALSE
        ],
        group_codes = candidate_codes
    )

    if (
        nonestimable == "error" &&
        any(!identified)
    ) {

        stop(
            paste0(
                "Some prediction rows are not estimable ",
                "from the fitted model."
            ),
            call. = FALSE
        )
    }

    valid = valid[
        identified
    ]

    if (length(valid) == 0L) {

        return(prediction)
    }


    ###### 8.4.10. Initialize Regression Contributions ####

    linear_prediction = numeric(
        length(valid)
    )

    estimable = object$estimable


    ###### 8.4.11. Calculate Estimable Slope Contributions ####

    if (length(estimable) > 0L) {

        coefficient_names = names(
            object$coefficients
        )[estimable]

        design_columns = match(
            coefficient_names,
            colnames(prepared$X)
        )

        if (anyNA(design_columns)) {

            stop(
                paste0(
                    "Prediction coefficients could not be ",
                    "aligned with the design matrix."
                ),
                call. = FALSE
            )
        }

        beta =
            object$coefficients[estimable]

        linear_prediction = as.numeric(
            prepared$X[
                valid,
                design_columns,
                drop = FALSE
            ] %*% beta
        )
    }


    ###### 8.4.12. Extract Fixed-Effect Coefficients ####

    fixed_effects = if (
        length(object$effects) == 1L
    ) {

        list(
            object$fixed.effects
        )

    } else {

        object$fixed.effects
    }


    ###### 8.4.13. Calculate Fixed-Effect Contributions ####

    for (j in seq_along(object$effects)) {

        group_names = as.character(
            object$group_levels[[j]]
        )

        effect_positions = match(
            group_names,
            names(fixed_effects[[j]])
        )

        if (anyNA(effect_positions)) {

            stop(
                paste0(
                    "Stored fixed effects could not be ",
                    "aligned with grouping levels."
                ),
                call. = FALSE
            )
        }

        alpha = fixed_effects[[j]][
            effect_positions
        ]

        codes = groups$group_codes[[j]][
            valid
        ]

        linear_prediction =
            linear_prediction +
            as.numeric(alpha[codes])
    }


    ###### 8.4.14. Add Prediction Offsets ####

    linear_prediction =
        linear_prediction +
        prepared$offset[valid]


    ###### 8.4.15. Validate Prediction Values ####

    if (any(!is.finite(linear_prediction))) {

        stop(
            "The fixed-effects prediction produced non-finite values.",
            call. = FALSE
        )
    }


    ###### 8.4.16. Expand Prediction Vector ####

    prediction[valid] =
        linear_prediction


    ###### 8.4.17. Return Predictions ####

    prediction
}


###### 8.5. Public Prediction Method ####

#' Predictions for Fixed and Random Effects Regression
#'
#' Calculates predictions from a fitted econ_fere model.
#' Currently supports point predictions for linear
#' fixed-effects and random-effects models.
#'
#' @param object An object of class "econ_fere".
#' @param newdata Optional data frame containing predictor
#'   variables and any required grouping variables.
#'   If NULL, predictions are returned for the estimation
#'   sample.
#' @param type Prediction type. Currently supports "response".
#' @param new_levels Action for previously unseen grouping
#'   levels. For fixed effects, use "na" or "error".
#'   For conditional random-effects predictions, use
#'   "zero", "na", or "error". Defaults to "na" for fixed
#'   effects and "zero" for random effects.
#' @param nonestimable Action for prediction rows that are
#'   not identified by the fitted model. Use "na" to return
#'   NA or "error" to reject the prediction specification.
#' @param na.action Missing-data handling function.
#'   Currently supports na.pass and na.fail.
#' @param conditional Logical. For random-effects models,
#'   FALSE returns marginal predictions and TRUE includes
#'   estimated group-specific random effects.
#'   Fixed-effects predictions always include the estimated
#'   fixed effects and require conditional = FALSE.
#' @param ... Additional arguments. Currently unsupported.
#'
#' @details
#' \strong{Fixed-Effects Predictions}
#'
#' Fixed-effects predictions include the contribution of
#' estimable slope coefficients, estimated fixed effects,
#' and model offsets.
#'
#' Previously unseen fixed-effect levels are not assigned
#' an arbitrary zero effect.
#'
#' Prediction identification is evaluated using the
#' complete estimation design, including the original
#' regressors and fixed-effect indicators.
#'
#' Known grouping levels do not necessarily imply that
#' their combined contribution is identified, particularly
#' in disconnected multi-way fixed-effect structures.
#'
#' Fully identified fixed-effect specifications use a
#' fast prediction pathway without reconstructing the
#' complete indicator design.
#'
#' Other specifications use an orthogonal row-space
#' projection with a dense matrix allocation limit.
#'
#' Zero-weight observations do not contribute to prediction
#' identification. In-sample predictions for zero-weight
#' observations may therefore differ from stored fitted
#' values when their linear predictions are unidentified.
#'
#' \strong{Random-Effects Predictions}
#'
#' Marginal random-effects predictions include the
#' estimated regression coefficients and model offsets,
#' but exclude group-specific random effects.
#'
#' Conditional random-effects predictions additionally
#' include the stored empirical best linear unbiased
#' predictions of group random effects.
#'
#' Marginal predictions do not require grouping variables
#' unless those variables also enter the regression formula.
#'
#' Conditional predictions require the random-effect
#' grouping variable in the supplied prediction data.
#'
#' Previously unseen random-effect groups receive a zero
#' random-effect contribution by default. This corresponds
#' to the assumed population expectation of the random
#' effects. Alternatively, unseen groups can return NA
#' predictions or produce an explicit error.
#'
#' Missing grouping identifiers are distinguished from
#' previously unseen nonmissing identifiers.
#'
#' Random effects are not re-estimated or updated using
#' the supplied prediction data.
#'
#' Random-effects prediction identification is evaluated
#' using the row space of the original regression design.
#' Rank-deficient specifications require a numerical
#' estimability check.
#'
#' \strong{General Prediction Requirements}
#'
#' Prediction design matrices are constructed using the
#' stored model terms, factor levels, and contrasts.
#'
#' Missing and non-finite predictor values are retained
#' as NA predictions under na.pass when the prediction
#' design can be constructed successfully.
#'
#' Unknown levels of ordinary regression factors are
#' subject to standard model-frame validation.
#'
#' Point predictions do not depend on the covariance
#' estimator selected during model estimation.
#'
#' Prediction standard errors and prediction intervals
#' are not currently implemented.
#'
#' @return A named numeric vector of point predictions.
#'
#' @export
predict.econ_fere = function(
    object,
    newdata = NULL,
    type = "response",
    new_levels = NULL,
    nonestimable = c("na", "error"),
    na.action = stats::na.pass,
    conditional = FALSE,
    se.fit = FALSE,
    interval = c("none", "confidence", "prediction"),
    level = 0.95,
    pred.weights = NULL,
    ...
) {

    ###### 8.5.1. Validate Model Object ####

    if (!inherits(object, "econ_fere")) {

        stop(
            "'object' must inherit from class 'econ_fere'.",
            call. = FALSE
        )
    }


    ###### 8.5.2. Validate Prediction Type ####

    if (!identical(type, "response")) {

        stop(
            "Currently only type = 'response' is supported.",
            call. = FALSE
        )
    }


    ###### 8.5.3.1. Validate Prediction Uncertainty Options ####

    if (!is.logical(se.fit) ||
        length(se.fit) != 1L ||
        is.na(se.fit)) {

        stop(
            "'se.fit' must be TRUE or FALSE.",
            call. = FALSE
        )
    }

    interval = match.arg(interval)

    if (!is.numeric(level) ||
        is.complex(level) ||
        length(level) != 1L ||
        !is.finite(level) ||
        level <= 0 ||
        level >= 1) {

        stop(
            "'level' must be a number strictly between zero and one.",
            call. = FALSE
        )
    }

    if (!is.null(pred.weights) &&
        interval != "prediction") {

        stop(
            "'pred.weights' requires interval = 'prediction'.",
            call. = FALSE
        )
    }

    uncertainty = se.fit || interval != "none"


    ###### 8.5.4. Validate Model Family ####

    if (!identical(object$model_type, "lm")) {

        stop(
            "Prediction is currently implemented only for model = 'lm'.",
            call. = FALSE
        )
    }


    ###### 8.5.5. Validate Conditional Prediction Option ####

    if (!is.logical(conditional) ||
        length(conditional) != 1L ||
        is.na(conditional)) {

        stop(
            "'conditional' must be TRUE or FALSE.",
            call. = FALSE
        )
    }

    nonestimable = match.arg(
        nonestimable
    )


    ###### 8.5.6. Dispatch Linear Fixed-Effects Predictions ####

    if (identical(object$estimator, "fe")) {

        if (conditional) {

            stop(
                paste0(
                    "'conditional = TRUE' is supported ",
                    "only for random-effects predictions."
                ),
                call. = FALSE
            )
        }

        new_levels = match.arg(
            new_levels,
            choices = c("na", "error")
        )

        prediction = .econ_fere_predict_fe(
            object = object,
            newdata = newdata,
            new_levels = new_levels,
            nonestimable = nonestimable,
            na.action = na.action
        )

        if (!uncertainty) {
            return(prediction)
        }

        return(
            .econ_fere_predict_fe_uncertainty(
                object = object,
                newdata = newdata,
                prediction = prediction,
                se.fit = se.fit,
                interval = interval,
                level = level,
                pred.weights = pred.weights
            )
        )
    }


    ###### 8.5.7. Dispatch Linear Random-Effects Predictions ####

    if (identical(object$estimator, "re")) {

        if (uncertainty) {

            stop(
                paste0(
                    "Random-effects prediction uncertainty ",
                    "is not yet implemented."
                ),
                call. = FALSE
            )
        }

        new_levels = match.arg(
            new_levels,
            choices = c("zero", "na", "error")
        )

        return(
            .econ_fere_predict_re(
                object = object,
                newdata = newdata,
                conditional = conditional,
                new_levels = new_levels,
                nonestimable = nonestimable,
                na.action = na.action
            )
        )
    }


    ###### 8.5.8. Reject Unimplemented Prediction Methods ####

    stop(
        paste0(
            "Prediction is not yet implemented for estimator = '",
            object$estimator,
            "'."
        ),
        call. = FALSE
    )
}

###### 8.6. Random-Effects Prediction Estimability ####

.econ_fere_re_estimability = function(
    object,
    X,
    max_cells = 5e6,
    tolerance = 1e-8,
    rank_tolerance = 1e-10
) {

    ###### 8.6.1. Extract Prediction Dimensions ####

    N_new = nrow(X)

    if (N_new == 0L) {

        return(logical(0))
    }

    K = ncol(
        object$x
    )

    if (ncol(X) != K) {

        stop(
            "The RE prediction design does not match the fitted model.",
            call. = FALSE
        )
    }


    ###### 8.6.2. Identify Positive-Weight Estimation Observations ####

    positive =
        object$weights > 0

    N = sum(
        positive
    )


    ###### 8.6.3. Fast Path for Full-Rank Regression Designs ####

    if (object$rank == K) {

        return(
            rep.int(
                TRUE,
                N_new
            )
        )
    }


    ###### 8.6.4. Validate Computational Requirements ####

    if (
        as.double(N) * K > max_cells ||
        as.double(N_new) * K > max_cells
    ) {

        stop(
            paste0(
                "The random-effects prediction estimability ",
                "check exceeds its current dense matrix size limit."
            ),
            call. = FALSE
        )
    }


    ###### 8.6.5. Extract Original Regression Design ####

    X_original = object$x[
        positive,
        ,
        drop = FALSE
    ]


    ###### 8.6.6. Standardize Regression Design Columns ####

    column_scale = apply(
        abs(X_original),
        2L,
        max
    )

    column_scale[
        column_scale == 0
    ] = 1

    X_original = sweep(
        X_original,
        2L,
        column_scale,
        "/"
    )

    X_new = sweep(
        X,
        2L,
        column_scale,
        "/"
    )

    if (
        any(!is.finite(X_original)) ||
        any(!is.finite(X_new))
    ) {

        stop(
            paste0(
                "The standardized RE prediction design ",
                "contains non-finite values."
            ),
            call. = FALSE
        )
    }


    ###### 8.6.7. Calculate Original Design Row-Space Rank ####

    qr_X = qr(
        t(X_original),
        tol = rank_tolerance,
        LAPACK = FALSE
    )

    row_rank = qr_X$rank

    if (row_rank != object$rank) {

        stop(
            paste0(
                "The reconstructed RE prediction design rank ",
                "does not match the fitted model rank."
            ),
            call. = FALSE
        )
    }


    ###### 8.6.8. Construct Orthogonal Row-Space Basis ####

    Q = qr.Q(
        qr_X,
        complete = FALSE
    )

    Q = Q[
        ,
        seq_len(row_rank),
        drop = FALSE
    ]


    ###### 8.6.9. Normalize Prediction Design Rows ####

    row_scale = apply(
        abs(X_new),
        1L,
        max
    )

    row_scale[
        row_scale == 0
    ] = 1

    X_normalized =
        X_new / row_scale


    ###### 8.6.10. Project Prediction Rows onto Estimation Space ####

    X_projected =
        (X_normalized %*% Q) %*% t(Q)

    projection_error =
        X_normalized - X_projected


    ###### 8.6.11. Evaluate Prediction Estimability ####

    maximum_error = apply(
        abs(projection_error),
        1L,
        max
    )

    estimable =
        is.finite(maximum_error) &
        maximum_error <= tolerance


    ###### 8.6.12. Return Estimability Indicators ####

    unname(estimable)
}

###### 8.7. Linear Random-Effects Predictions ####

.econ_fere_predict_re = function(
    object,
    newdata = NULL,
    conditional = FALSE,
    new_levels = c("zero", "na", "error"),
    nonestimable = c("na", "error"),
    na.action = stats::na.pass
) {

    ###### 8.7.1. Validate Prediction Options ####

    if (!is.logical(conditional) ||
        length(conditional) != 1L ||
        is.na(conditional)) {

        stop(
            "'conditional' must be TRUE or FALSE.",
            call. = FALSE
        )
    }

    new_levels = match.arg(
        new_levels
    )

    nonestimable = match.arg(
        nonestimable
    )

    na.action = match.fun(
        na.action
    )

    if (
        !identical(na.action, stats::na.pass) &&
        !identical(na.action, stats::na.fail)
    ) {

        stop(
            paste0(
                "Prediction currently supports ",
                "na.pass and na.fail."
            ),
            call. = FALSE
        )
    }


    ###### 8.7.2. Validate Random-Effects Specification ####

    if (length(object$effects) != 1L) {

        stop(
            paste0(
                "Prediction currently supports only ",
                "single-way random effects."
            ),
            call. = FALSE
        )
    }


    ###### 8.7.3. Handle In-Sample Predictions ####

    if (is.null(newdata)) {

        if (conditional) {

            return(
                object$fitted.conditional
            )
        }

        return(
            object$fitted.marginal
        )
    }


    ###### 8.7.4. Construct Prediction Design ####

    prepared = .econ_fere_prediction_frame(
        object = object,
        newdata = newdata
    )

    N = prepared$nobs


    ###### 8.7.5. Initialize Prediction Vector ####

    prediction = stats::setNames(
        rep(
            NA_real_,
            N
        ),
        prepared$row_names
    )


    ###### 8.7.6. Prepare Conditional Grouping Information ####

    groups = NULL

    if (conditional) {

        groups = .econ_fere_prediction_groups(
            object = object,
            newdata = newdata
        )
    }

    if (N == 0L) {

        return(prediction)
    }


    ###### 8.7.7. Validate Missing Prediction Observations ####

    incomplete =
        !prepared$complete

    if (conditional) {

        incomplete =
            incomplete |
            groups$missing
    }

    if (
        identical(na.action, stats::na.fail) &&
        any(incomplete)
    ) {

        stop(
            "Missing or non-finite values in prediction data.",
            call. = FALSE
        )
    }


    ###### 8.7.8. Validate Previously Unseen Random-Effect Groups ####

    if (conditional &&
        new_levels == "error" &&
        any(groups$unseen)) {

        stop(
            paste0(
                "Prediction data contain previously unseen ",
                "random-effect levels."
            ),
            call. = FALSE
        )
    }


    ###### 8.7.9. Identify Candidate Prediction Rows ####

    candidate =
        !incomplete

    if (conditional &&
        new_levels == "na") {

        candidate =
            candidate &
            !groups$unseen
    }

    valid = which(
        candidate
    )

    if (length(valid) == 0L) {

        return(prediction)
    }


    ###### 8.7.10. Validate Prediction Identification ####

    identified = .econ_fere_re_estimability(
        object = object,
        X = prepared$X[
            valid,
            ,
            drop = FALSE
        ]
    )

    if (
        nonestimable == "error" &&
        any(!identified)
    ) {

        stop(
            paste0(
                "Some prediction rows are not estimable ",
                "from the fitted model."
            ),
            call. = FALSE
        )
    }

    valid = valid[
        identified
    ]

    if (length(valid) == 0L) {

        return(prediction)
    }


    ###### 8.7.11. Initialize Marginal Regression Contributions ####

    linear_prediction = numeric(
        length(valid)
    )

    estimable =
        object$estimable


    ###### 8.7.12. Calculate Estimable Coefficient Contributions ####

    if (length(estimable) > 0L) {

        coefficient_names = names(
            object$coefficients
        )[estimable]

        design_columns = match(
            coefficient_names,
            colnames(prepared$X)
        )

        if (anyNA(design_columns)) {

            stop(
                paste0(
                    "Prediction coefficients could not be ",
                    "aligned with the design matrix."
                ),
                call. = FALSE
            )
        }

        beta =
            object$coefficients[estimable]

        linear_prediction = as.numeric(
            prepared$X[
                valid,
                design_columns,
                drop = FALSE
            ] %*% beta
        )
    }


    ###### 8.7.13. Extract Stored Random Effects ####

    if (conditional) {

        group_names = as.character(
            object$group_levels[[1L]]
        )

        effect_positions = match(
            group_names,
            names(object$random.effects)
        )

        if (anyNA(effect_positions)) {

            stop(
                paste0(
                    "Stored random effects could not be ",
                    "aligned with grouping levels."
                ),
                call. = FALSE
            )
        }

        random_effects =
            object$random.effects[effect_positions]

        codes =
            groups$group_codes[[1L]][valid]


        ###### 8.7.14. Calculate Conditional Random-Effect Contributions ####

        random_contribution = numeric(
            length(valid)
        )

        known = which(
            !is.na(codes)
        )

        if (length(known) > 0L) {

            random_contribution[known] =
                as.numeric(
                    random_effects[codes[known]]
                )
        }

        linear_prediction =
            linear_prediction +
            random_contribution
    }


    ###### 8.7.15. Add Prediction Offsets ####

    linear_prediction =
        linear_prediction +
        prepared$offset[valid]


    ###### 8.7.16. Validate Prediction Values ####

    if (any(!is.finite(linear_prediction))) {

        stop(
            "The random-effects prediction produced non-finite values.",
            call. = FALSE
        )
    }


    ###### 8.7.17. Expand Prediction Vector ####

    prediction[valid] =
        linear_prediction


    ###### 8.7.18. Return Predictions ####

    prediction
}


###### 8.8. Linear Fixed-Effects Prediction Uncertainty ####

.econ_fere_predict_fe_uncertainty = function(
    object,
    newdata,
    prediction,
    se.fit,
    interval,
    level,
    pred.weights = NULL,
    max_cells = 5e6,
    tolerance = 1e-10
) {

    ###### 8.8.1. Identify Covariance Specification ####

    type = object$vcov_type

    cluster_types = c(
        "CR0",
        "CR1",
        "CR1p",
        "CR1S",
        "CR2",
        "CR3",
        "stata"
    )

    hc_types = c(
        "HC0",
        "HC1",
        "HC2",
        "HC3",
        "HC4",
        "HC4m",
        "HC5"
    )

    if (!type %in% c(
        "classical",
        hc_types,
        cluster_types
    )) {

        stop(
            "Unsupported prediction covariance estimator.",
            call. = FALSE
        )
    }


    ###### 8.8.2. Validate Prediction Interval Specification ####

    if (interval == "prediction" &&
        type != "classical") {

        stop(
            paste0(
                "Prediction intervals require ",
                "classical covariance."
            ),
            call. = FALSE
        )
    }

    N_new = length(prediction)

    if (is.null(pred.weights)) {

        pred.weights = rep.int(1, N_new)

    } else {

        if (!is.numeric(pred.weights) ||
            is.complex(pred.weights) ||
            !is.null(dim(pred.weights)) ||
            !length(pred.weights) %in% c(1L, N_new) ||
            any(!is.finite(pred.weights)) ||
            any(pred.weights <= 0)) {

            stop(
                paste0(
                    "'pred.weights' must contain positive, ",
                    "finite prediction weights."
                ),
                call. = FALSE
            )
        }

        if (length(pred.weights) == 1L) {

            pred.weights = rep.int(
                pred.weights,
                N_new
            )
        }
    }


    ###### 8.8.3. Initialize Prediction Uncertainty ####

    prediction_se = stats::setNames(
        rep(NA_real_, N_new),
        names(prediction)
    )

    prediction_df = if (type == "CR2") {

        stats::setNames(
            rep(NA_real_, N_new),
            names(prediction)
        )

    } else if (type %in% cluster_types) {

        object$n_clusters - 1

    } else {

        object$df.residual
    }

    valid = which(
        is.finite(prediction)
    )


    ###### 8.8.4. Construct Full Prediction Covariance Design ####

    if (length(valid) > 0L) {

        design = .econ_fere_fe_uncertainty_design(
            object = object,
            newdata = newdata,
            valid = valid,
            max_cells = max_cells,
            tolerance = tolerance
        )


        ###### 8.8.5. Calculate Full-Design Covariance ####

        covariance = .econ_fere_fe_uncertainty_vcov(
            object = object,
            design = design,
            type = type,
            max_cells = max_cells
        )

        V = covariance$vcov
        L = design$L


        ###### 8.8.6. Calculate Prediction Variances ####

        variance = rowSums(
            (L %*% V) * L
        )

        variance_scale = rowSums(
            (abs(L) %*% abs(V)) * abs(L)
        )

        if (any(!is.finite(variance)) ||
            any(variance < -1e-10 * variance_scale)) {

            stop(
                "Invalid fixed-effects prediction variance.",
                call. = FALSE
            )
        }

        variance = pmax(
            variance,
            0
        )

        prediction_se[valid] = sqrt(
            variance
        )


        ###### 8.8.7. CR2 Prediction-Specific Degrees of Freedom ####

        if (type == "CR2") {

            for (i in seq_along(valid)) {

                if (variance[i] <= 0) {
                    next
                }

                contrast = L[
                    i,
                    ,
                    drop = FALSE
                ]

                colnames(contrast) = names(
                    stats::coef(covariance$model)
                )

                result = clubSandwich::Wald_test(
                    obj = covariance$model,
                    constraints = contrast,
                    vcov = covariance$vcov,
                    test = "HTZ"
                )

                df_i = as.numeric(
                    result$df_denom[1L]
                )

                if (!is.na(df_i) && df_i > 0) {

                    prediction_df[valid[i]] = df_i
                }
            }
        }
    }


    ###### 8.8.8. Construct Prediction Intervals ####

    fit = prediction

    if (interval != "none") {

        critical = stats::qt(
            (1 + level) / 2,
            df = prediction_df
        )

        interval_se = prediction_se

        if (interval == "prediction") {

            interval_se = sqrt(
                prediction_se^2 +
                    object$sigma^2 / pred.weights
            )
        }

        margin = critical * interval_se

        fit = cbind(
            fit = prediction,
            lwr = prediction - margin,
            upr = prediction + margin
        )

        rownames(fit) = names(prediction)
    }


    ###### 8.8.9. Return Prediction Results ####

    if (se.fit) {

        return(
            list(
                fit = fit,
                se.fit = prediction_se,
                df = prediction_df,
                residual.scale = object$sigma
            )
        )
    }

    fit
}


###### 8.9. Full-Rank Fixed-Effects Prediction Design ####

.econ_fere_fe_uncertainty_design = function(
    object,
    newdata,
    valid,
    max_cells = 5e6,
    tolerance = 1e-10
) {

    ###### 8.9.1. Extract Estimation Sample ####

    positive = object$weights > 0

    w = object$weights[positive]

    N = sum(positive)

    p = object$rank_total

    group_counts = vapply(
        object$group_levels,
        length,
        integer(1)
    )

    total_columns =
        ncol(object$x) +
        sum(group_counts)


    ###### 8.9.2. Validate Computational Requirements ####

    if (
        as.double(N) * total_columns > max_cells ||
        as.double(length(valid)) * total_columns > max_cells ||
        as.double(p)^2 > max_cells
    ) {

        stop(
            paste0(
                "Fixed-effects prediction uncertainty exceeds ",
                "its current dense matrix size limit."
            ),
            call. = FALSE
        )
    }


    ###### 8.9.3. Construct Estimation Indicators ####

    estimation_codes = lapply(
        object$group_codes,
        function(g) {
            g[positive]
        }
    )

    D = .econ_fere_sparse_indicators(
        group_codes = estimation_codes,
        group_counts = group_counts
    )

    Z = cbind(
        object$x[
            positive,
            ,
            drop = FALSE
        ],
        as.matrix(D)
    )


    ###### 8.9.4. Construct Prediction Indicators ####

    if (is.null(newdata)) {

        X_new = object$x

        prediction_codes =
            object$group_codes

    } else {

        prepared = .econ_fere_prediction_frame(
            object = object,
            newdata = newdata
        )

        groups = .econ_fere_prediction_groups(
            object = object,
            newdata = newdata
        )

        X_new = prepared$X

        prediction_codes =
            groups$group_codes
    }

    prediction_codes = lapply(
        prediction_codes,
        function(g) {
            g[valid]
        }
    )

    D_new = .econ_fere_sparse_indicators(
        group_codes = prediction_codes,
        group_counts = group_counts
    )

    Z_new = cbind(
        X_new[
            valid,
            ,
            drop = FALSE
        ],
        as.matrix(D_new)
    )


    ###### 8.9.5. Standardize Design Columns ####

    column_scale = apply(
        abs(Z),
        2L,
        max
    )

    column_scale[column_scale == 0] = 1

    Z = sweep(
        Z,
        2L,
        column_scale,
        "/"
    )

    Z_new = sweep(
        Z_new,
        2L,
        column_scale,
        "/"
    )

    if (any(!is.finite(Z)) ||
        any(!is.finite(Z_new))) {

        stop(
            "Non-finite fixed-effects covariance design.",
            call. = FALSE
        )
    }


    ###### 8.9.6. Calculate Weighted QR Decomposition ####

    Z_weighted = Z * sqrt(w)

    qr_Z = qr(
        Z_weighted,
        tol = tolerance,
        LAPACK = FALSE
    )

    if (qr_Z$rank != p) {

        stop(
            paste0(
                "The prediction covariance design rank ",
                "does not match the fitted model rank."
            ),
            call. = FALSE
        )
    }


    ###### 8.9.7. Extract Full-Rank Orthogonal Basis ####

    independent = qr_Z$pivot[
        seq_len(p)
    ]

    Q = qr.Q(
        qr_Z,
        complete = FALSE
    )[
        ,
        seq_len(p),
        drop = FALSE
    ]

    R = qr.R(qr_Z)[
        seq_len(p),
        seq_len(p),
        drop = FALSE
    ]


    ###### 8.9.8. Transform Prediction Contrasts ####

    Z_reduced = Z_new[
        ,
        independent,
        drop = FALSE
    ]

    L = t(
        forwardsolve(
            t(R),
            t(Z_reduced)
        )
    )

    if (any(!is.finite(L))) {

        stop(
            "Non-finite fixed-effects prediction contrasts.",
            call. = FALSE
        )
    }


    ###### 8.9.9. Return Prediction Covariance Design ####

    list(
        Q = Q,
        L = L,
        weights = w,
        positive = positive,
        residuals = as.numeric(
            object$residuals[positive]
        ),
        nobs = N,
        rank = p
    )
}


###### 8.10. Full-Design Prediction Covariance Estimation ####

.econ_fere_fe_uncertainty_vcov = function(
    object,
    design,
    type,
    max_cells = 5e6
) {

    ###### 8.10.1. Extract Orthogonal Regression Components ####

    Q = design$Q

    w = design$weights

    e = design$residuals

    N = design$nobs

    p = design$rank


    ###### 8.10.2. Classical Prediction Covariance ####

    if (type == "classical") {

        V = diag(
            object$sigma^2,
            nrow = p,
            ncol = p
        )

        return(
            list(vcov = V)
        )
    }


    ###### 8.10.3. Heteroskedasticity-Robust Prediction Covariance ####

    hc_types = c(
        "HC0",
        "HC1",
        "HC2",
        "HC3",
        "HC4",
        "HC4m",
        "HC5"
    )

    if (type %in% hc_types) {

        adjustment = rep.int(
            1,
            N
        )

        if (type == "HC1") {

            adjustment = rep.int(
                sqrt(N / object$df.residual),
                N
            )
        }

        if (type %in% c(
            "HC2",
            "HC3",
            "HC4",
            "HC4m",
            "HC5"
        )) {

            h = rowSums(Q^2)

            tolerance = sqrt(
                .Machine$double.eps
            )

            if (any(1 - h <= tolerance)) {

                stop(
                    paste0(
                        type,
                        " is undefined or numerically unstable ",
                        "for observations with leverage near one."
                    ),
                    call. = FALSE
                )
            }

            relative_leverage = N * h / p

            exponent = switch(
                type,
                HC2 = rep.int(1, N),
                HC3 = rep.int(2, N),
                HC4 = pmin(
                    4,
                    relative_leverage
                ),
                HC4m =
                    pmin(1, relative_leverage) +
                    pmin(1.5, relative_leverage),
                HC5 = pmin(
                    relative_leverage,
                    max(
                        4,
                        0.7 * max(relative_leverage)
                    )
                ) / 2
            )

            adjustment =
                (1 - h)^(-exponent / 2)
        }

        scores = Q * (
            sqrt(w) *
            e *
            adjustment
        )

        V = crossprod(
            scores
        )

        return(
            list(vcov = V)
        )
    }


    ###### 8.10.4. Extract Cluster Information ####

    cluster = object$cluster[
        design$positive
    ]

    cluster_codes = match(
        cluster,
        unique(cluster)
    )

    G = length(
        unique(cluster_codes)
    )

    if (length(cluster_codes) != N ||
        anyNA(cluster_codes) ||
        G < 2L) {

        stop(
            "Invalid prediction cluster information.",
            call. = FALSE
        )
    }


    ###### 8.10.5. Cluster-Robust Prediction Covariance ####

    if (type %in% c(
        "CR0",
        "CR1",
        "CR1p",
        "CR1S",
        "stata"
    )) {

        components = list(
            nobs = N,
            n_clusters = G,
            rank = object$rank,
            rank_total = p
        )

        correction = .econ_fere_cluster_correction(
            object = object,
            components = components,
            type = type
        )

        scores = Q * (
            sqrt(w) * e
        )

        cluster_scores = rowsum(
            scores,
            group = cluster_codes,
            reorder = FALSE
        )

        V = correction$correction *
            crossprod(cluster_scores)

        return(
            list(vcov = V)
        )
    }


    ###### 8.10.6. Validate Advanced Cluster Requirements ####

    if (!type %in% c("CR2", "CR3")) {

        stop(
            "Unsupported prediction covariance estimator.",
            call. = FALSE
        )
    }

    cluster_sizes = tabulate(
        cluster_codes
    )

    if (
        as.double(G) * p^2 > max_cells ||
        sum(as.double(cluster_sizes)^2) > max_cells
    ) {

        stop(
            paste0(
                "Advanced cluster prediction covariance exceeds ",
                "its current dense matrix size limit."
            ),
            call. = FALSE
        )
    }


    ###### 8.10.7. Construct Equivalent Orthogonal Regression ####

    B = Q / sqrt(w)

    reference_data = as.data.frame(B)

    reference_names = paste0(
        "z",
        seq_len(p)
    )

    names(reference_data) = reference_names

    reference_data$.econ_y =
        object$y[design$positive] -
        object$offset[design$positive]

    reference_data$.econ_w = w

    reference_formula = stats::reformulate(
        termlabels = reference_names,
        response = ".econ_y",
        intercept = FALSE
    )

    reference_model = stats::lm(
        formula = reference_formula,
        data = reference_data,
        weights = .econ_w,
        na.action = stats::na.fail,
        singular.ok = FALSE
    )

    if (reference_model$rank != p ||
        !isTRUE(all.equal(
            unname(stats::residuals(reference_model)),
            e,
            tolerance = 1e-7
        ))) {

        stop(
            paste0(
                "The prediction covariance reference regression ",
                "does not reproduce the fitted model."
            ),
            call. = FALSE
        )
    }


    ###### 8.10.8. Validate CR3 Identification ####

    if (type == "CR3") {

        reference = list(
            model = reference_model,
            weights = w,
            cluster_codes = cluster_codes,
            nobs = N,
            rank = p
        )

        .econ_fere_cr3_validate(
            reference = reference
        )
    }


    ###### 8.10.9. Calculate Advanced Cluster Covariance ####

    V = clubSandwich::vcovCR(
        obj = reference_model,
        cluster = cluster,
        type = type,
        target = rep.int(1, N),
        inverse_var = FALSE
    )

    if (any(!is.finite(V))) {

        stop(
            "Non-finite advanced prediction covariance.",
            call. = FALSE
        )
    }


    ###### 8.10.10. Return Advanced Cluster Covariance ####

    list(
        vcov = V,
        model = reference_model
    )
}