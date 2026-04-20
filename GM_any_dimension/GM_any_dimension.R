###############################################################################
## Minimal Dirichlet-kernel Gasser--Muller (D-GM) estimator on the simplex   ##
## - arbitrary dimension d                                                   ##
## - arbitrary fixed design points in the interior of S_d                    ##
## - dynamic Voronoi-cell integration from the input design                  ##
## - LOOCV bandwidth selection                                               ##
## - bandwidth optimization parallelized over detectCores() - 1              ##
## - example at the end evaluating the estimator at one point                ##
###############################################################################

## The simplex is
##   S_d = { x in [0,1]^d : sum(x) <= 1 }.
##
## The D-GM estimator is
##   m_hat_GM(s) = sum_{i=1}^n y_i * int_{B_i} K_{s/b + 1, (1 - sum(s))/b + 1}(x) dx,
## where B_i is the Voronoi cell of design point x_i inside the simplex.
##
## In this implementation, the cell integrals are computed dynamically by:
##   1) building a deterministic quadrature rule on the simplex,
##   2) assigning each quadrature node to its nearest design point,
##   3) summing the kernel over the quadrature nodes owned by each cell.
##
## Only base R + parallel are used.

## ---------------------------------------------------------------------------
## Example hyper-parameters (used only in the runnable example at the bottom)
## ---------------------------------------------------------------------------

EXAMPLE_D <- 2L
EXAMPLE_N_DESIGN <- 100L
EXAMPLE_SEED <- 123L
EXAMPLE_QUAD_ORDER <- 10L
EXAMPLE_BW_INTERVAL <- c(0.02, 0.35)
EXAMPLE_BW_TOL <- 1e-3
EXAMPLE_S_TEST <- NULL  # if NULL, use rep(1 / d, d) as requested

## ---------------------------------------------------------------------------
## Utilities
## ---------------------------------------------------------------------------

as_point_matrix <- function(x, d = NULL) {
  if (is.list(x) && !is.data.frame(x)) {
    x <- do.call(rbind, x)
  }

  if (is.null(dim(x))) {
    x <- matrix(as.numeric(x), nrow = 1L)
  } else {
    x <- as.matrix(x)
    storage.mode(x) <- "double"
  }

  if (!is.null(d) && ncol(x) != d) {
    stop("Points must have dimension ", d, ".")
  }

  x
}

assert_simplex_points <- function(X,
                                  tol = 1e-12,
                                  name = "X",
                                  interior = FALSE) {
  X <- as_point_matrix(X)

  if (any(!is.finite(X))) {
    stop(name, " contains non-finite values.")
  }
  if (any(X < -tol)) {
    stop(name, " contains negative coordinates.")
  }
  if (any(rowSums(X) > 1 + tol)) {
    stop(name, " contains points outside S_d = {x : sum(x) <= 1}.")
  }

  if (isTRUE(interior)) {
    if (any(X <= tol)) {
      stop(name, " must lie in the interior of the simplex: all coordinates must be > 0.")
    }
    if (any(rowSums(X) >= 1 - tol)) {
      stop(name, " must lie in the interior of the simplex: row sums must be < 1.")
    }
  }

  invisible(TRUE)
}

has_duplicate_rows <- function(X, digits = 12L) {
  nrow(unique(data.frame(round(X, digits = digits)))) < nrow(X)
}

detect_available_cores <- function(reserve = 1L) {
  n_cores <- parallel::detectCores(logical = TRUE)
  if (is.na(n_cores) || n_cores < 1L) {
    return(1L)
  }
  max(1L, as.integer(n_cores) - as.integer(reserve))
}

uniform_simplex_sample <- function(n, d) {
  n <- as.integer(n)
  d <- as.integer(d)
  if (n <= 0L || d <= 0L) {
    stop("n and d must be positive integers.")
  }

  z <- matrix(stats::rexp(n * (d + 1L), rate = 1), nrow = n, ncol = d + 1L)
  z <- z / rowSums(z)
  z[, seq_len(d), drop = FALSE]
}

## ---------------------------------------------------------------------------
## Deterministic quadrature on S_d via stick-breaking coordinates
## ---------------------------------------------------------------------------

gauss_legendre_01 <- function(order) {
  order <- as.integer(order)
  if (length(order) != 1L || is.na(order) || order <= 0L) {
    stop("order must be a positive integer.")
  }

  if (order == 1L) {
    return(list(nodes = 0.5, weights = 1.0))
  }

  k <- seq_len(order - 1L)
  beta <- k / sqrt(4 * k^2 - 1)

  J <- matrix(0, nrow = order, ncol = order)
  J[cbind(seq_len(order - 1L), 2:order)] <- beta
  J[cbind(2:order, seq_len(order - 1L))] <- beta

  ev <- eigen(J, symmetric = TRUE)
  nodes <- (ev$values + 1) / 2
  weights <- ev$vectors[1L, ]^2

  ord <- base::order(nodes)
  list(nodes = nodes[ord], weights = weights[ord])
}

simplex_quadrature_rule <- function(d, order = 10L) {
  d <- as.integer(d)
  order <- as.integer(order)

  if (d <= 0L) {
    stop("d must be a positive integer.")
  }
  if (order <= 0L) {
    stop("order must be a positive integer.")
  }
  if (order^d > 2e6) {
    stop("order^d is too large for a simple quadrature rule. Reduce 'order' or 'd'.")
  }

  rule_1d <- gauss_legendre_01(order)

  cube_nodes <- as.matrix(
    do.call(
      expand.grid,
      c(rep(list(rule_1d$nodes), d), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    )
  )

  cube_weights <- as.matrix(
    do.call(
      expand.grid,
      c(rep(list(rule_1d$weights), d), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    )
  )
  cube_weights <- exp(rowSums(log(cube_weights)))

  simplex_nodes <- matrix(0, nrow = nrow(cube_nodes), ncol = d)
  jacobian <- rep(1, nrow(cube_nodes))
  remainder <- rep(1, nrow(cube_nodes))

  for (j in seq_len(d)) {
    simplex_nodes[, j] <- remainder * cube_nodes[, j]
    jacobian <- jacobian * remainder
    remainder <- remainder * (1 - cube_nodes[, j])
  }

  simplex_weights <- cube_weights * jacobian

  list(
    d = d,
    order = order,
    nodes = simplex_nodes,
    weights = simplex_weights,
    log_nodes = log(simplex_nodes),
    log_rest = log(1 - rowSums(simplex_nodes))
  )
}

## ---------------------------------------------------------------------------
## Voronoi ownership on the simplex quadrature nodes
## ---------------------------------------------------------------------------

squared_distance_matrix <- function(A, B) {
  A <- as.matrix(A)
  B <- as.matrix(B)
  if (ncol(A) != ncol(B)) {
    stop("A and B must have the same number of columns.")
  }

  A_norm <- rowSums(A^2)
  B_norm <- rowSums(B^2)
  D2 <- outer(A_norm, B_norm, "+") - 2 * A %*% t(B)
  pmax(D2, 0)
}

assign_to_voronoi <- function(points, design) {
  points <- as.matrix(points)
  design <- as.matrix(design)

  if (ncol(points) != ncol(design)) {
    stop("'points' and 'design' must have the same dimension.")
  }
  if (nrow(design) == 1L) {
    return(rep(1L, nrow(points)))
  }

  D2 <- squared_distance_matrix(points, design)
  max.col(-D2, ties.method = "first")
}

## ---------------------------------------------------------------------------
## Dirichlet kernel and D-GM prediction
## ---------------------------------------------------------------------------

dirichlet_logdens_on_rule <- function(rule, s, b) {
  s <- as.numeric(s)
  d <- rule$d

  if (length(s) != d) {
    stop("The evaluation point has the wrong dimension.")
  }
  if (!is.finite(b) || length(b) != 1L || b <= 0) {
    stop("b must be a positive scalar.")
  }

  alpha <- s / b + 1
  beta <- (1 - sum(s)) / b + 1

  log_const <- lgamma(sum(alpha) + beta) - sum(lgamma(alpha)) - lgamma(beta)
  log_const + as.numeric(rule$log_nodes %*% (alpha - 1)) + (beta - 1) * rule$log_rest
}

dgm_predict_from_cell_response <- function(rule, cell_response, s, b) {
  log_kernel <- dirichlet_logdens_on_rule(rule, s, b)
  max_log_kernel <- max(log_kernel)

  if (!is.finite(max_log_kernel)) {
    return(NA_real_)
  }

  scaled_kernel <- exp(log_kernel - max_log_kernel)
  sum(rule$weights * cell_response * scaled_kernel) * exp(max_log_kernel)
}

## ---------------------------------------------------------------------------
## Preparation step: build full-design and leave-one-out Voronoi ownership maps
## ---------------------------------------------------------------------------

dgm_prepare <- function(design,
                        y,
                        d = NULL,
                        quad_order = 10L,
                        build_loocv_cache = TRUE) {
  design <- as_point_matrix(design)

  if (is.null(d)) {
    d <- ncol(design)
  }
  d <- as.integer(d)

  if (ncol(design) != d) {
    stop("The supplied 'd' does not match ncol(design).")
  }
  if (nrow(design) < 2L) {
    stop("At least two design points are needed for LOOCV.")
  }

  assert_simplex_points(design, name = "design", interior = TRUE)

  if (has_duplicate_rows(design)) {
    stop("The design contains duplicate points. Please remove or perturb duplicates.")
  }

  y <- as.numeric(y)
  if (length(y) != nrow(design)) {
    stop("length(y) must equal nrow(design).")
  }
  if (any(!is.finite(y))) {
    stop("y contains non-finite values.")
  }

  rule <- simplex_quadrature_rule(d = d, order = quad_order)

  owner_full <- assign_to_voronoi(rule$nodes, design)
  cell_response_full <- y[owner_full]

  loocv_cell_response <- NULL
  if (isTRUE(build_loocv_cache)) {
    loocv_cell_response <- vector("list", nrow(design))
    for (i in seq_len(nrow(design))) {
      idx <- seq_len(nrow(design)) != i
      owner_minus_i <- assign_to_voronoi(rule$nodes, design[idx, , drop = FALSE])
      loocv_cell_response[[i]] <- y[idx][owner_minus_i]
    }
  }

  structure(
    list(
      d = d,
      n = nrow(design),
      design = design,
      y = y,
      quad_order = as.integer(quad_order),
      rule = rule,
      cell_response_full = cell_response_full,
      loocv_cell_response = loocv_cell_response,
      bw_opt = NULL,
      loocv_opt = NULL,
      n_cores_used = NULL
    ),
    class = "dgm_fit"
  )
}

## ---------------------------------------------------------------------------
## Prediction at one or more evaluation points
## ---------------------------------------------------------------------------

dgm_predict <- function(object, s, b = NULL) {
  if (!inherits(object, "dgm_fit")) {
    stop("'object' must be the output of dgm_prepare() or dgm_fit().")
  }

  if (is.null(b)) {
    b <- object$bw_opt
  }
  if (is.null(b)) {
    stop("No bandwidth supplied and object$bw_opt is NULL.")
  }
  if (!is.finite(b) || length(b) != 1L || b <= 0) {
    stop("b must be a positive scalar.")
  }

  S <- as_point_matrix(s, d = object$d)
  assert_simplex_points(S, name = "s", interior = FALSE)

  out <- vapply(
    seq_len(nrow(S)),
    function(i) {
      dgm_predict_from_cell_response(
        rule = object$rule,
        cell_response = object$cell_response_full,
        s = S[i, ],
        b = b
      )
    },
    numeric(1L)
  )

  if (nrow(S) == 1L) out[1L] else out
}

## ---------------------------------------------------------------------------
## Leave-one-out cross-validation
## ---------------------------------------------------------------------------

dgm_loocv <- function(object, b) {
  if (!inherits(object, "dgm_fit")) {
    stop("'object' must be the output of dgm_prepare() or dgm_fit().")
  }
  if (is.null(object$loocv_cell_response)) {
    stop("LOOCV cache not found. Rebuild with build_loocv_cache = TRUE.")
  }
  if (!is.finite(b) || length(b) != 1L || b <= 0) {
    stop("b must be a positive scalar.")
  }

  sq_errors <- vapply(
    seq_len(object$n),
    function(i) {
      pred_i <- dgm_predict_from_cell_response(
        rule = object$rule,
        cell_response = object$loocv_cell_response[[i]],
        s = object$design[i, ],
        b = b
      )

      if (!is.finite(pred_i)) {
        return(Inf)
      }
      (object$y[i] - pred_i)^2
    },
    numeric(1L)
  )

  mean(sq_errors)
}

make_parallel_loocv_objective <- function(object, n_cores) {
  if (!inherits(object, "dgm_fit")) {
    stop("'object' must be the output of dgm_prepare() or dgm_fit().")
  }
  if (is.null(object$loocv_cell_response)) {
    stop("LOOCV cache not found. Rebuild with build_loocv_cache = TRUE.")
  }

  n_cores <- as.integer(n_cores)
  if (n_cores < 1L) {
    stop("'n_cores' must be at least 1.")
  }

  object_local <- list(
    n = object$n,
    design = object$design,
    y = object$y,
    rule = object$rule,
    loocv_cell_response = object$loocv_cell_response
  )

  worker_fun <- local({
    object_local <- object_local

    dirichlet_logdens_on_rule_local <- function(rule, s, b) {
      alpha <- s / b + 1
      beta <- (1 - sum(s)) / b + 1
      log_const <- lgamma(sum(alpha) + beta) - sum(lgamma(alpha)) - lgamma(beta)
      log_const + as.numeric(rule$log_nodes %*% (alpha - 1)) + (beta - 1) * rule$log_rest
    }

    dgm_predict_from_cell_response_local <- function(rule, cell_response, s, b) {
      log_kernel <- dirichlet_logdens_on_rule_local(rule, s, b)
      max_log_kernel <- max(log_kernel)
      if (!is.finite(max_log_kernel)) {
        return(NA_real_)
      }
      scaled_kernel <- exp(log_kernel - max_log_kernel)
      sum(rule$weights * cell_response * scaled_kernel) * exp(max_log_kernel)
    }

    function(i, b) {
      pred_i <- dgm_predict_from_cell_response_local(
        rule = object_local$rule,
        cell_response = object_local$loocv_cell_response[[i]],
        s = object_local$design[i, ],
        b = b
      )

      if (!is.finite(pred_i)) {
        return(Inf)
      }
      (object_local$y[i] - pred_i)^2
    }
  })

  cl <- parallel::makeCluster(n_cores)
  parallel::clusterExport(cl, varlist = "worker_fun", envir = environment())

  objective <- function(b) {
    sq_errors <- parallel::parSapply(
      cl,
      X = seq_len(object_local$n),
      FUN = worker_fun,
      b = b
    )
    mean(as.numeric(sq_errors))
  }

  list(objective = objective, cluster = cl)
}

dgm_optimize_bandwidth <- function(object,
                                   interval = c(0.02, 0.35),
                                   tol = 1e-3,
                                   n_cores = detect_available_cores()) {
  if (!inherits(object, "dgm_fit")) {
    stop("'object' must be the output of dgm_prepare() or dgm_fit().")
  }
  if (is.null(object$loocv_cell_response)) {
    stop("LOOCV cache not found. Rebuild with build_loocv_cache = TRUE.")
  }

  interval <- as.numeric(interval)
  if (length(interval) != 2L || any(!is.finite(interval)) || any(interval <= 0) || interval[1] >= interval[2]) {
    stop("'interval' must be c(lower, upper) with 0 < lower < upper.")
  }

  n_cores <- as.integer(n_cores)
  if (!is.finite(n_cores) || n_cores < 1L) {
    stop("'n_cores' must be a positive integer.")
  }

  if (n_cores > 1L) {
    parallel_state <- make_parallel_loocv_objective(object, n_cores = n_cores)
    on.exit(parallel::stopCluster(parallel_state$cluster), add = TRUE)
    objective_function <- parallel_state$objective
  } else {
    objective_function <- function(b) dgm_loocv(object, b)
  }

  opt <- optimize(f = objective_function, interval = interval, tol = tol)

  list(
    bandwidth = opt$minimum,
    loocv = opt$objective,
    n_cores_used = n_cores,
    optimize_result = opt
  )
}

## ---------------------------------------------------------------------------
## Fit + predict wrappers
## ---------------------------------------------------------------------------

dgm_fit <- function(design,
                    y,
                    d = NULL,
                    quad_order = 10L,
                    bw_interval = c(0.02, 0.35),
                    bw_tol = 1e-3,
                    n_cores = detect_available_cores()) {
  object <- dgm_prepare(
    design = design,
    y = y,
    d = d,
    quad_order = quad_order,
    build_loocv_cache = TRUE
  )

  bw_info <- dgm_optimize_bandwidth(
    object = object,
    interval = bw_interval,
    tol = bw_tol,
    n_cores = n_cores
  )

  object$bw_opt <- bw_info$bandwidth
  object$loocv_opt <- bw_info$loocv
  object$n_cores_used <- bw_info$n_cores_used
  object
}

evaluate_dgm_at_point <- function(design,
                                  y,
                                  s,
                                  d = NULL,
                                  quad_order = 10L,
                                  bw_interval = c(0.02, 0.35),
                                  bw_tol = 1e-3,
                                  n_cores = detect_available_cores()) {
  total_start <- Sys.time()

  fit_start <- Sys.time()
  fitted_object <- dgm_fit(
    design = design,
    y = y,
    d = d,
    quad_order = quad_order,
    bw_interval = bw_interval,
    bw_tol = bw_tol,
    n_cores = n_cores
  )
  fit_end <- Sys.time()

  pred_start <- Sys.time()
  estimate <- dgm_predict(fitted_object, s = s, b = fitted_object$bw_opt)
  pred_end <- Sys.time()

  total_end <- Sys.time()

  list(
    estimate = estimate,
    bandwidth = fitted_object$bw_opt,
    loocv = fitted_object$loocv_opt,
    n_cores_used = fitted_object$n_cores_used,
    timing = list(
      fit_and_bandwidth_seconds = as.numeric(difftime(fit_end, fit_start, units = "secs")),
      prediction_seconds = as.numeric(difftime(pred_end, pred_start, units = "secs")),
      total_seconds = as.numeric(difftime(total_end, total_start, units = "secs"))
    ),
    fitted_object = fitted_object
  )
}

## ---------------------------------------------------------------------------
## Simple deterministic example response function
## ---------------------------------------------------------------------------

example_response_function <- function(x) {
  d <- length(x)
  idx <- seq_len(d)
  sum(sin(pi * idx * x / (d + 1))) + log1p(sum(x))
}

## ---------------------------------------------------------------------------
## Runnable example
## ---------------------------------------------------------------------------
## Replace 'design', 'y', and 's_test' below with your own data if desired.
## The line s_test <- rep(1 / d, d) follows your request exactly.
## Under the paper's convention S_d = {x : sum(x) <= 1}, this point lies on
## the face sum(x) = 1 when d >= 2, but it is still a valid evaluation point.

set.seed(EXAMPLE_SEED)

d <- EXAMPLE_D
design <- uniform_simplex_sample(EXAMPLE_N_DESIGN, d)
y <- apply(design, 1L, example_response_function)

s_test <- if (is.null(EXAMPLE_S_TEST)) rep(1 / d, d) else as.numeric(EXAMPLE_S_TEST)

result <- evaluate_dgm_at_point(
  design = design,
  y = y,
  s = s_test,
  d = d,
  quad_order = EXAMPLE_QUAD_ORDER,
  bw_interval = EXAMPLE_BW_INTERVAL,
  bw_tol = EXAMPLE_BW_TOL,
  n_cores = detect_available_cores()
)

cat("D-GM estimate at s_test:\n")
print(result$estimate)
cat("\nLOOCV-optimal bandwidth:\n")
print(result$bandwidth)
cat("\nLOOCV value at the optimum:\n")
print(result$loocv)
cat("\nNumber of cores used for bandwidth optimization:\n")
print(result$n_cores_used)
cat("\nTiming (seconds):\n")
print(unlist(result$timing))
