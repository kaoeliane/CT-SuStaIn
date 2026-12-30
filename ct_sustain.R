# Three-step CT-SuStaIn for longitudinal z scores. Only standard R is needed.
# Events run from H1 to H3, E1 to E3 and P1 to P3. Stages run from 0 to 9.
events <- paste0(rep(c("H", "E", "P"), each = 3L), 1:3)

# Group visits by participant and by visit number. Time is in years.
read_ct_visits <- function(path) {
    d <- read.csv(path, colClasses = "character", na.strings = character())
    markers <- c("H", "E", "P")
    stopifnot(nrow(d) > 0L, all(c("id", "day", markers) %in% names(d)), all(nzchar(trimws(d$id))))
    for (name in c("day", markers)) d[[name]] <- as.numeric(d[[name]])
    stopifnot(all(is.finite(d$day)), all(d$day >= 0))
    d <- d[order(d$id, d$day, method = "radix"), ]
    x <- as.matrix(d[, markers])
    stopifnot(all(is.finite(x)))
    subjects <- unique(d$id)
    id <- match(d$id, subjects)
    lengths <- tabulate(id)
    visit <- sequence(lengths)
    times <- d$day / 365.25
    gaps <- c(0, diff(times))
    gaps[visit == 1L] <- 0
    stopifnot(all(times[visit == 1L] == 0), all(gaps[visit > 1L] > 0), any(lengths > 1L))
    # Repeated visit gaps share the same Poisson weights.
    distinct <- unique(gaps)
    list(x = x, id = id, subjects = subjects, n = length(subjects), lengths = lengths,
         day = d$day, unique_gaps = distinct, gap_index = match(gaps, distinct),
         blocks = unname(split(seq_along(visit), visit)))
}

# Observation model and continuous-time transitions.
stage_means <- function(order, z_max = 4) {
    stopifnot(identical(sort(as.integer(order)), 1:9))
    pos <- match(1:9, order)
    vapply(0:2, function(b) {
        knots <- pos[3*b + 1:3]
        stopifnot(all(diff(knots) > 0))
        approx(c(0, knots, 10), c(0:3, z_max), xout = 0:9 + .5)$y
    }, numeric(10))
}

emission <- function(data, order) {
    means <- stage_means(order)
    log_e <- tcrossprod(data$x, means) -
        outer(.5 * rowSums(data$x^2) + 1.5 * log(2*pi), .5 * rowSums(means^2), "+")
    offset <- Reduce(pmax, lapply(1:10, function(j) log_e[, j]))
    list(prob = exp(log_e - offset), offset = offset)
}

# Uniformization gives all exp(Q * gap) values from the same small matrix powers.
# q is held fixed when differentiating this identity. Equal rates are allowed.
transitions <- function(data, rates) {
    q <- max(rates)
    B <- diag(10)
    B[cbind(1:9, 1:9)] <- 1 - rates/q
    B[cbind(1:9, 2:10)] <- rates/q
    mu <- q * data$unique_gaps
    last <- max(1L, qpois(1e-17, max(mu), lower.tail = FALSE) + 1L)
    weights <- matrix(vapply(0:last, dpois, numeric(length(mu)), lambda = mu), nrow = length(mu))
    weights <- weights[data$gap_index, , drop = FALSE]
    powers <- vector("list", last + 1L)
    powers[[1L]] <- diag(10)
    for (k in seq_len(last)) powers[[k+1L]] <- powers[[k]] %*% B
    flat <- weights %*% t(vapply(powers, as.numeric, numeric(100)))
    blocks <- lapply(data$blocks, function(ix) flat[ix, , drop = FALSE])
    list(blocks = blocks, weights = weights, powers = powers, B = B, q = q)
}

# Each row holds one visit's 10-by-10 transition matrix in column-major order.
# Group all ten destination columns before summing over origins.
transpose_index <- c(t(matrix(1:100, 10)))
batch_transition <- function(x, P, backward = FALSE) {
    n <- nrow(x)
    if (backward) {
        terms <- P * x[, rep(1:10, each=10L), drop=FALSE]
    } else {
        terms <- (P * as.vector(x))[, transpose_index, drop=FALSE]
    }
    matrix(.rowSums(terms, n*10L, 10L), n, 10L)
}

forward <- function(data, e, tr, pi, save = FALSE) {
    ll <- numeric(data$n)
    a <- matrix(0, data$n, 10L)
    if (save) {
        alpha <- matrix(0, nrow(data$x), 10L)
        scale <- numeric(nrow(data$x))
    }
    for (k in seq_along(data$blocks)) {
        ix <- data$blocks[[k]]
        id <- data$id[ix]
        pred <- if (k == 1L) matrix(pi, length(id), 10L, byrow = TRUE) else
                    batch_transition(a[id, , drop = FALSE], tr$blocks[[k]])
        w <- pred * e$prob[ix, , drop = FALSE]
        z <- rowSums(w)
        a[id, ] <- w/z
        ll[id] <- ll[id] + log(z) + e$offset[ix]
        if (save) {
            alpha[ix, ] <- a[id, , drop = FALSE]
            scale[ix] <- z
        }
    }
    if (save) list(ll = ll, alpha = alpha, scale = scale) else ll
}

# Reverse the forward recursion and the recurrence B^k = B^(k-1) B.
# diag(d log L / d Q) is exposure; the superdiagonal times the rate is count.
path_statistics <- function(data, e, tr, fw, responsibility, rates) {
    b <- matrix(1, data$n, 10L)
    G <- matrix(0, nrow(data$x), 100L)
    for (k in rev(seq_along(data$blocks)[-1L])) {
        ix <- data$blocks[[k]]
        id <- data$id[ix]
        right <- b[id, , drop = FALSE] * e$prob[ix, , drop = FALSE] / fw$scale[ix]
        left <- fw$alpha[ix-1L, , drop = FALSE] * responsibility[id]
        G[ix, ] <- do.call(cbind, lapply(1:10, function(j) left * right[, j]))
        b[id, ] <- batch_transition(right, tr$blocks[[k]], backward = TRUE)
    }
    by_power <- crossprod(tr$weights, G)
    m <- length(tr$powers)
    adj <- matrix(by_power[m, ], 10L, 10L)
    grad <- matrix(0, 10L, 10L)
    for (k in m:2L) {
        grad <- grad + crossprod(tr$powers[[k-1L]], adj)
        adj <- matrix(by_power[k-1L, ], 10L, 10L) + tcrossprod(adj, tr$B)
    }
    grad <- grad / tr$q
    list(exposure = diag(grad)[1:9], events = rates * grad[cbind(1:9, 2:10)],
         intervals = sum((data$lengths-1L) * responsibility))
}

mixture <- function(columns, fractions) {
    if (length(columns) == 1L)
        return(list(ll = columns[[1L]], weights = matrix(1, length(columns[[1L]]), 1L)))
    if (length(columns) == 2L) {
        a <- columns[[1L]] + log(fractions[1L])
        b <- columns[[2L]] + log1p(-fractions[1L])
        m <- pmax(a, b)
        ll <- m + log(exp(a-m) + exp(b-m))
        w <- exp(a-ll)
        return(list(ll = ll, weights = cbind(w, 1-w)))
    }
    joint <- Map(function(x, f) x + log(f), columns, fractions)
    top <- do.call(pmax, joint)
    masses <- exp(do.call(cbind, joint) - top)
    total <- rowSums(masses)
    list(ll = top + log(total), weights = masses / total)
}

evaluate_rates <- function(data, em, rates, fractions, pi) {
    subtypes <- seq_along(em)
    tr <- lapply(subtypes, function(s) transitions(data, rates[s, ]))
    fw <- lapply(subtypes, function(s) forward(data, em[[s]], tr[[s]], pi, TRUE))
    columns <- lapply(fw, "[[", "ll")
    mix <- mixture(columns, fractions)
    st <- lapply(subtypes, function(s)
        path_statistics(data, em[[s]], tr[[s]], fw[[s]], mix$weights[, s], rates[s, ]))
    updated <- colMeans(mix$weights)
    if (length(em) == 2L) updated <- c(mean(mix$weights[, 1L]), 1-mean(mix$weights[, 1L]))
    list(ll = sum(mix$ll), fractions = updated, stats = st, transitions = tr, columns = columns)
}

gamma_log_prior <- function(rates) sum(.1625 * log(rates) - .25 * rates)

fixed_objective <- function(data, orders, pi, penalized = TRUE) {
    em <- lapply(orders, function(o) emission(data, o))
    D <- diff(diag(8), differences = 2L)
    function(x) {
        p <- decode(x)
        rates <- p$rates
        theta <- matrix(head(x, length(rates)), nrow(rates), byrow = TRUE)
        fit <- evaluate_rates(data, em, rates, p$fractions, pi)
        g <- t(vapply(seq_along(orders), function(s) rates[s, ] * fit$stats[[s]]$exposure -
                                           fit$stats[[s]]$events, numeric(9)))
        value <- -fit$ll
        if (penalized) {
            curvature <- theta[, -1L, drop = FALSE] %*% t(D)
            centered <- theta - log(.65)
            value <- value - gamma_log_prior(rates) + 2*sum(curvature^2) + .5*sum(centered^2)
            g <- g - .1625 + .25*rates + centered
            g[, -1L] <- g[, -1L] + 4 * curvature %*% D
        }
        list(value = value, gradient = c(t(g), data$n * head(p$fractions-fit$fractions, -1L)),
             log_likelihood = fit$ll)
    }
}

encode <- function(rates, f) {
    k <- nrow(rates)
    ratios <- if (k == 2L) qlogis(f[1L]) else log(head(f, -1L) / f[k])
    c(log(t(rates)), ratios)
}

decode <- function(x) {
    k <- (length(x)+1L) %/% 10L
    stopifnot(k %in% 1:5, length(x) == 10L*k-1L)
    index <- seq_len(9L*k)
    if (k == 2L) {
        f <- plogis(x[19L])
        fractions <- c(f, 1-f)
    } else {
        logits <- c(x[-index], 0)
        weights <- exp(logits - max(logits))
        fractions <- weights / sum(weights)
    }
    list(rates = matrix(exp(x[index]), k, byrow = TRUE), fractions = fractions, fraction = fractions[1L])
}

polish <- function(objective, start, penalized) {
    last_x <- NULL
    last <- NULL
    eval <- function(x) {
        if (!identical(x, last_x)) {
            last <<- objective(x)
            last_x <<- x
        }
        last
    }
    k <- (length(start)+1L) %/% 10L
    low <- c(rep(log(1e-6), 9L*k), rep(-Inf, k-1L))
    high <- c(rep(log(50), 9L*k), rep(Inf, k-1L))
    trial <- function(x, ftol, gtol, it, memory) {
        optim(x, function(y) eval(y)$value, function(y) eval(y)$gradient, method = "L-BFGS-B",
              lower = low, upper = high, control = list(factr = ftol/.Machine$double.eps,
              pgtol = gtol, maxit = it, lmm = memory))
    }
    initial <- eval(start)$value
    if (penalized) {
        x <- start
        for (i in 1:3) {
            x <- trial(x, 2.3e-16, 1e-7, 1000L, 16L)$par
            if (max(abs(eval(x)$gradient)) < 1e-4) break
        }
    } else {
        opt <- trial(start, 1e-12, 1e-8, 500L, 10L)
        if (opt$convergence != 0L || max(abs(eval(opt$par)$gradient)) >= .001 ||
            opt$value > initial + 1e-8) {
            second <- trial(opt$par, 1e-15, 1e-9, 2000L, 10L)
            if (second$value <= opt$value) opt <- second
        }
        # R may end a line search at a stationary point. Let L-BFGS-B test
        # its projected gradient there at the study's acceptance tolerance.
        if (opt$convergence == 52L) {
            restart <- trial(opt$par, 1e-15, .001, 2000L, 10L)
            if (restart$convergence == 0L && restart$value <= opt$value + 1e-10) opt <- restart
        }
        x <- opt$par
    }
    result <- eval(x)
    g <- result$gradient
    eps <- if (penalized) 1e-8 else log1p(1e-6)
    g[(x <= low + eps & g > 0) | (x >= high - eps & g < 0)] <- 0
    list(point = x, value = result$value, gradient = result$gradient, projected_score = max(abs(g)),
         log_likelihood = result$log_likelihood)
}

# Legal insertions retain the threshold order within each region.
insertions <- function(order, event) {
    reduced <- order[order != event]
    lower <- if ((event-1L) %% 3L == 0L) 0L else match(event-1L, reduced)
    upper <- if (event %% 3L == 0L) 8L else match(event+1L, reduced)-1L
    lapply(lower:upper, function(i) append(reduced, event, after = i))
}

sequence_key <- function(order) paste(order, collapse = "")
emission_cache <- function(data) {
    cache <- new.env(hash = TRUE, parent = emptyenv())
    function(order) {
        key <- sequence_key(order)
        if (is.null(cache[[key]])) cache[[key]] <- emission(data, order)
        cache[[key]]
    }
}

greedy_sweep <- function(data, orders, get_emission, fit, fractions, pi, sweep) {
    cols <- fit$columns
    value <- fit$ll
    k <- length(orders)
    for (position in seq_along(orders)) {
        s <- sweep[position]
        events <- sweep[k + (position-1L)*9L + 1:9]
        # Rates stay fixed throughout this sweep, so each candidate needs one forward pass.
        cache <- new.env(parent = emptyenv())
        cache[[sequence_key(orders[[s]])]] <- cols[[s]]
        for (event in events) {
            from <- orders[[s]]
            for (candidate in insertions(from, event)) {
                if (all(from == candidate)) next
                key <- sequence_key(candidate)
                if (is.null(cache[[key]]))
                    cache[[key]] <- forward(data, get_emission(candidate), fit$transitions[[s]], pi)
                ll <- cache[[key]]
                columns <- cols
                columns[[s]] <- ll
                proposed <- sum(mixture(columns, fractions)$ll)
                if (proposed > value + 1e-6) {
                    cols[[s]] <- ll
                    orders[[s]] <- candidate
                    value <- proposed
                }
            }
        }
    }
    orders
}

random_legal_order <- function() {
    counts <- integer(3)
    vapply(1:9, function(i) {
        available <- which(counts < 3L)
        b <- available[sample.int(length(available), 1L)]
        counts[b] <<- counts[b]+1L
        (b-1L)*3L + counts[b]
    }, integer(1L))
}

random_starts <- function(seed, subtypes) {
    stopifnot(length(subtypes) == 1L, subtypes %in% 1:5)
    # Keep the example reproducible without changing later draws in the session.
    kind <- RNGkind()
    old_seed <- get0(".Random.seed", envir = .GlobalEnv)
    on.exit({
        do.call(RNGkind, as.list(kind))
        if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv)
        else assign(".Random.seed", old_seed, envir = .GlobalEnv)
    })
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    starts <- vector("list", 4L)
    seen <- character()
    for (i in seq_along(starts)) {
        # The first start uses equal weights and unit rates.
        base <- seed + (i-1L)*10007L
        set.seed(base)
        f <- if (i == 1L) rep(1, subtypes) else rexp(subtypes)
        rates <- if (i == 1L) matrix(1, subtypes, 9L) else
            matrix(pmin(50, pmax(1e-6, rlnorm(9L*subtypes))), subtypes, byrow = TRUE)
        set.seed(base + 701003L)
        repeat {
            orders <- replicate(subtypes, random_legal_order(), simplify = FALSE)
            key <- paste(vapply(orders, sequence_key, ""), collapse = "/")
            if (!key %in% seen) break
        }
        seen <- c(seen, key)
        set.seed(base + 1L)
        sweeps <- t(replicate(40L, c(sample.int(subtypes), replicate(subtypes, sample.int(9L)))))
        starts[[i]] <- list(orders = orders, rates = rates, fractions = f/sum(f), sweeps = sweeps)
    }
    starts
}

# Step 1. Start with a uniform stage distribution and alternate EM updates
# with single-event moves. Refine the continuous parameters for each start.
em_start <- function(data, start, get_emission) {
    pi <- rep(.1, 10L)
    orders <- start$orders
    rates <- start$rates
    fractions <- start$fractions
    stopifnot(length(fractions) == length(orders), all(fractions > 0), abs(sum(fractions)-1) < 1e-10)
    stationary <- 0L
    state <- function() evaluate_rates(data, lapply(orders, get_emission), rates, fractions, pi)
    fit <- state()
    # The simulation search uses the unpenalized likelihood in step 1.
    for (i in seq_len(nrow(start$sweeps))) {
        old <- fit$ll
        fractions <- fit$fractions
        for (s in seq_along(orders)) {
            st <- fit$stats[[s]]
            identified <- st$exposure > 0
            rates[s, identified] <- pmin(50, pmax(1e-6, st$events[identified]/st$exposure[identified]))
        }
        fit <- state()
        moved <- greedy_sweep(data, orders, get_emission, fit, fractions, pi, start$sweeps[i, ])
        if (!identical(moved, orders)) {
            orders <- moved
            fit <- state()
        }
        relative <- (fit$ll - old)/max(1, abs(old))
        stationary <- if (relative < 1e-4) stationary+1L else 0L
        if (stationary >= 3L) break
    }
    opt <- polish(fixed_objective(data, orders, pi, penalized = FALSE), encode(rates, fractions), FALSE)
    c(list(orders = orders, nll = opt$value, iterations = i), decode(opt$point))
}

# Step 2. Estimate the common initial-stage distribution from first visits.
# Add a total weight of 2, distributed equally over the ten stages.
calibrate_pi <- function(data, orders, fraction, tolerance = 1e-10) {
    ix <- data$blocks[[1L]]
    e <- lapply(orders, function(o) emission(data, o))
    if (length(orders) == 2L) fraction <- c(fraction[1L], 1-fraction[1L])
    offset <- Reduce(pmax, lapply(e, function(z) z$offset[ix]))
    base <- Reduce(`+`, lapply(seq_along(orders), function(s)
        fraction[s] * exp(e[[s]]$offset[ix]-offset) * e[[s]]$prob[ix, , drop = FALSE]))
    pi <- rep(.1, 10L)
    for (i in seq_len(20000L)) {
        w <- sweep(base, 2L, pi, "*")
        updated <- (colSums(w/rowSums(w)) + .2)/(nrow(w)+2)
        if (max(abs(updated-pi)) <= tolerance) return(updated)
        pi <- updated
    }
    stop("Initial-stage calibration did not converge.")
}

# Step 3. Check combinations of neighboring orders with pi held fixed.
neighbors <- function(order) {
    moves <- do.call(c, lapply(order, function(event) insertions(order, event)))
    keys <- vapply(moves, sequence_key, "")
    wanted <- sort(setdiff(unique(keys), sequence_key(order)))
    c(list(order), moves[match(wanted, keys)])
}

# Each matrix contains participant log likelihoods, with one column per legal order.
# The best remaining order for each individual bounds every joint completion.
best_joint <- function(columns, fractions) {
    k <- length(columns)
    add_logs <- function(a, b) {
        top <- pmax(a, b)
        value <- top + log1p(exp(-abs(a-b)))
        value[top == -Inf] <- -Inf
        value
    }
    weighted <- Map(function(m, f) m + log(f), columns, fractions)
    tail_bound <- vector("list", k+1L)
    empty <- rep(-Inf, nrow(columns[[1L]]))
    tail_bound[[k+1L]] <- empty
    for (s in rev(seq_len(k))) {
        maxima <- apply(weighted[[s]], 1L, max)
        tail_bound[[s]] <- add_logs(maxima, tail_bound[[s+1L]])
    }
    baseline <- sum(Reduce(add_logs, lapply(weighted, function(m) m[, 1L])))
    best <- baseline
    indices <- rep(1L, k)
    visit <- function(s, partial, path) {
        next_ll <- add_logs(weighted[[s]], partial)
        if (s == k) {
            scores <- colSums(next_ll)
            j <- which.max(scores)
            if (scores[j] > best) {
                best <<- scores[j]
                indices <<- c(path, j)
            }
            return(invisible(NULL))
        }
        bounds <- colSums(add_logs(next_ll, tail_bound[[s+1L]]))
        for (j in order(bounds, decreasing = TRUE, method = "radix")) {
            if (bounds[j] < best - 1e-8) break
            visit(s+1L, next_ll[, j], c(path, j))
        }
    }
    visit(1L, empty, integer())
    list(indices = indices, gain = best-baseline)
}

scan_joint <- function(data, orders, x, pi, get_emission) {
    p <- decode(x)
    choices <- lapply(orders, neighbors)
    columns <- lapply(seq_along(orders), function(s) {
        tr <- transitions(data, p$rates[s, ])
        do.call(cbind, lapply(choices[[s]], function(o) forward(data, get_emission(o), tr, pi)))
    })
    scan <- best_joint(columns, p$fractions)
    list(orders = Map(function(options, j) options[[j]], choices, scan$indices), gain = scan$gain)
}

# Fit each of the four starts, calibrate once, then refit with the rate penalty.
ct_search <- function(data, subtypes = 2L, seed = 913092703L) {
    starts <- random_starts(seed, subtypes)
    pi_tolerance <- 1e-10
    get_emission <- emission_cache(data)
    fits <- lapply(seq_along(starts), function(i) {
        fit <- em_start(data, starts[[i]], get_emission)
        message(sprintf("Start %d of 4 completed in %d EM iterations.", i, fit$iterations))
        fit
    })
    winner <- which.min(vapply(fits, "[[", 0., "nll"))
    pre <- fits[[winner]]
    k <- length(pre$orders)
    orders <- pre$orders
    rates <- pre$rates
    f <- pre$fractions

    # The calibrated entry probabilities remain fixed during step 3.
    pi <- calibrate_pi(data, orders, f, pi_tolerance)

    objective <- fixed_objective(data, orders, pi)
    equal <- rep(1/k, k)
    initial <- list(encode(rates, f), encode(matrix(.4, k, 9L), equal), encode(matrix(.1, k, 9L), equal))
    candidates <- lapply(initial, function(x) polish(objective, x, TRUE))
    fit <- candidates[[which.min(vapply(candidates, "[[", 0., "value"))]]
    for (moves in 0:8) {
        scan <- scan_joint(data, orders, fit$point, pi, get_emission)
        if (scan$gain <= 1e-6) break
        if (moves == 8L) stop("Final sequence search exceeded the move budget.")
        orders <- scan$orders
        fit <- polish(fixed_objective(data, orders, pi), fit$point, TRUE)
    }
    if (max(abs(fit$gradient)) > .001)
        stop("Final rate and fraction score exceeded the study tolerance.")
    pars <- decode(fit$point)
    # Give the fitted sequences stable labels using the event IDs alone.
    idx <- order(vapply(orders, sequence_key, ""), method = "radix")
    list(orders = orders[idx], rates = pars$rates[idx, , drop = FALSE],
         fractions = pars$fractions[idx], pi = pi, objective = fit$value,
         score = fit$projected_score/data$n, log_likelihood = fit$log_likelihood,
         winner = winner, starts = fits, preliminary_orders = pre$orders[idx],
         preliminary_fractions = f[idx], preliminary_rates = rates[idx, , drop = FALSE],
         neighborhood_gain = scan$gain, joint_moves = moves)
}

# Stage assignments condition on the participant's MAP subtype and all their visits.
ct_posteriors <- function(data, fit) {
    k <- length(fit$orders)
    by_subtype <- vector("list", k)
    columns <- lapply(seq_len(k), function(s) {
        e <- emission(data, fit$orders[[s]])
        tr <- transitions(data, fit$rates[s, ])
        fw <- forward(data, e, tr, fit$pi, save = TRUE)
        beta <- matrix(1, nrow(data$x), 10L)
        for (j in rev(seq_along(data$blocks)[-1L])) {
            rows <- data$blocks[[j]]
            future <- beta[rows, , drop = FALSE] * e$prob[rows, , drop = FALSE] / fw$scale[rows]
            beta[rows-1L, ] <- batch_transition(future, tr$blocks[[j]], backward = TRUE)
        }
        mass <- fw$alpha*beta
        by_subtype[[s]] <<- mass/rowSums(mass)
        fw$ll
    })
    mix <- mixture(columns, fit$fractions)
    stopifnot(abs(sum(mix$ll) - fit$log_likelihood) < 1e-7)
    subtype <- max.col(mix$weights, ties.method = "first")
    chosen <- subtype[data$id]
    prob <- matrix(0, nrow(data$x), 10L)
    for (s in seq_len(k)) {
        rows <- chosen == s
        prob[rows, ] <- by_subtype[[s]][rows, , drop = FALSE]
    }
    stage <- max.col(prob, ties.method = "first")
    data.frame(id = data$subjects[data$id], day = data$day, subtype = chosen,
               subtype_probability = mix$weights[cbind(data$id, chosen)],
               stage = stage - 1L, stage_probability = prob[cbind(seq_along(stage), stage)],
               expected_stage = drop(prob %*% (0:9)))
}
