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