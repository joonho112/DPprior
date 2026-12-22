# Independent of the generalized Laguerre rules. Integrate over log(b*alpha/a)
# in units of the local width of the Gamma density, keeping alpha in log space.
# Fixed-size rules are cached. No user input is used as a key in this cache.
.dp_panel_rule <- local({
  cache <- new.env(parent = emptyenv())
  function(engine, n) {
    key <- paste0(engine, n)
    if (exists(key, cache, inherits = FALSE)) return(cache[[key]])
    if (engine == "legendre") {
      i <- seq_len(n - 1L)
      A <- matrix(0, n, n)
      A[cbind(i, i + 1L)] <- i / sqrt(4 * i^2 - 1)
      ev <- eigen(A + t(A), symmetric = TRUE)
      rule <- list(x = ev$values, w = 2 * ev$vectors[1L, ]^2)
    } else {
      # Clenshaw-Curtis with an odd cubic change of variable on each panel.
      # We integrate the Chebyshev interpolant, including both endpoints.
      theta <- pi * (0:n) / n
      u <- cos(theta)
      j <- 2 * seq_len(n / 2)
      coeff <- 2 / (j^2 - 1)
      coeff[n / 2] <- 1 / (n^2 - 1)
      w <- (2 / n) * (1 - drop(cos(outer(theta, j)) %*% coeff))
      w[c(1L, n + 1L)] <- 1 / (n^2 - 1)
      rule <- list(x = u * (1.125 - .125 * u^2), w = w * (1.125 - .375 * u^2))
    }
    stopifnot(all(rule$w > 0), abs(sum(rule$w) - 2) < 1e-13)
    cache[[key]] <- rule
    rule
  }
})

# Write s = log(b*alpha/a), t = log(alpha). The mixed log integrand
# for K=k has decreasing derivative
#   a*(1-exp(s)) + k-1 - sum_i alpha/(alpha+i),  i=1,...,J-1.
# At the left edge it suffices to bound the derivative for k=1, and at
# the right edge for k=J. This brackets every tilted peak, even when
# the corresponding probability cannot be represented on a linear scale.
.dp_gamma_panels <- function(J, a, b, what, engine) {
  if (a > 1e12 || a < 1e-12) stop("shape outside supported precision")
  la <- log(a)
  lb <- log(b)
  cc <- engine == "chebyshev"
  L <- if (cc) 66 else 60
  # For weights include p, p^2, and both conditional variance kernels,
  # p = 1/(1+alpha). Their log slopes lie between -3 and 1. The same
  # envelope covers the squared complement used for stable centering.
  # Both count paths also report the variance of the conditional mean.
  # Before centering, its second moment involves pairs of success or
  # failure factors. Even for J=2 the squared failure has log derivative
  # -2*alpha/(1+alpha), bounded in magnitude by min(2, 2*alpha).
  # The squared success has log derivative at most 2 on the right.
  cap <- if (what == "weights") 3 else max(2, J - 1)
  H <- if (what == "weights") 3 else max(2, sum(1 / seq_len(J - 1L)))

  # If the inward slope is at least d on the first L/d of a panel
  # range, the exterior tangent bounds its tail by exp(h(edge))/d.
  # The interior strip alone integrates to at least
  # exp(h(edge))*expm1(L)/d. This also bounds the untilted Gamma tail.
  # On the left use sum_i alpha/(alpha+i) <= min(cap,H*alpha).
  d <- min(a/2, sqrt(a*L))
  z <- log(H) - lb
  inner <- log1p(-d/a) - (max(z, 0) + log1p(exp(-abs(z))))
  if (d + cap < a) inner <- max(inner, log1p(-(d + cap)/a))
  lo <- inner - L/d
  d <- max(L, sqrt(a*L))
  hi <- log1p((cap + d)/a) + L/d
  upper <- lower <- 1/expm1(L)
  log_lead <- -Inf
  correction <- 0
  # For very small a, the left tail can contain most of the prior.
  # Integrate each leading power explicitly below b*alpha = exp(cut).
  # Replacing exp(-b*alpha)/prod(1+alpha/i) by 1 has bounded relative
  # error there. No positive mass is discarded merely due to underflow.
  cut <- min(0, lb) - L
  if (lo < cut - la) {
    lo <- cut - la
    log_lead <- a*cut - lgamma(1 + a)
    correction <- expm1((1 + max(5,H))*exp(-L))
    lower <- 0
  }
  cert <- list(lower = lower, upper = upper, correction = correction,
               method = "tilted_log_alpha")
  # Density on log x, x=b*alpha, at its mode. Stirling's expansion
  # avoids subtracting two quantities of order a*log(a) in the peak.
  peak <- if (a < 32) {
    a * la - lgamma(a) - a
  } else {
    (la - log(2 * pi)) / 2 - 1 / (12 * a) + 1 / (360 * a^3) -
      1 / (1260 * a^5) + 1 / (1680 * a^7)
  }
  # Beyond either transition (Gamma mode or conditional odds), the
  # tilted log densities have almost constant slopes. Avoid paying for
  # a very narrow peak over hundreds of units of nearly linear log tail.
  step <- if (cc) 1.85 else 2.2
  step0 <- step/max(1, sqrt(a))
  wide <- min(step, (if (cc) 13 else 16)/sqrt(J))
  points <- sort(unique(c(lo, max(lo, -6), min(0, max(lo, log(J) + 5 - la + lb)), 0, hi)))
  sizes <- vapply(seq_len(length(points)-1L), function(i) {
    x <- points[i]
    y <- points[i+1L]
    h <- if (x >= 0 && what == "pmf") {
      min(step0, (if (cc) 5.5 else 7.5)/sqrt(J+a))
    } else if (y <= -6) {
      if (x >= log(J) + 5 - la + lb) step else wide
    } else min(step0, wide)
    ceiling((y-x)/h)
  }, numeric(1))
  if (sum(sizes) > 4096L) stop("integration budget exceeded")
  cuts <- c(lo, unlist(lapply(seq_along(sizes), function(i) {
    seq(points[i], points[i+1L], length.out = sizes[i]+1L)[-1L]
  })))
  if (any(diff(cuts) <= 0)) stop("unresolved Gamma grid")
  list(mid = (cuts[-length(cuts)] + cuts[-1L]) / 2, half = diff(cuts) / 2,
       log_scale = la - lb, peak = peak, log_lead = log_lead,
       omitted_mass = lower + upper, correction = correction,
       tail_certificate = cert, range = c(lo, hi) + la - lb)
}

.dp_mix_logpmf <- function(J, t, log_w, engine, grid, a) {
  # Work with log odds relative to the more stable endpoint. Normalization is
  # performed at each alpha before mixing, preserving zeros at k=0 only.
  if (J == 1L) return(c(-Inf, 0))
  if (engine == "legendre") {
    log_s <- compute_log_stirling(J)[J + 1L, -1L]
  } else {
    # Recompute normalized unsigned Stirling coefficients using a positive
    # probability recurrence at alpha=1. Rescale rows in log space for J>170.
    u <- 0
    for (j in seq_len(J - 1L)) {
      left <- c(u + log(j), -Inf)
      right <- c(-Inf, u)
      u <- pmax(left, right) + log1p(exp(-abs(left - right))) - log(j + 1)
    }
    log_s <- u
  }
  mix <- rep(-Inf, J)
  if (is.finite(grid$log_lead)) {
    # The final weight is the left integral of the leading Gamma
    # power. For K=k, integrate the additional alpha^(k-1) exactly.
    r <- seq_len(J)-1L
    mix <- log_w[length(log_w)] + (log_s-log_s[1L]) +
      r*grid$range[1L] - log1p(r/a)
    t <- t[-length(t)]
  }
  for (first in seq.int(1L, length(t), by = 512L)) {
    idx <- first:min(first + 511L, length(t))
    z <- t[idx]
    mat <- outer(pmin(z, 0), seq_len(J) - 1L) + outer(pmax(z, 0), seq_len(J) - J)
    mat <- sweep(mat, 2L, log_s, "+")
    hi <- mat[cbind(seq_along(z), max.col(mat, ties.method = "first"))]
    raw <- mat - hi
    log_cond <- raw - log(rowSums(exp(raw)))
    log_mix <- log_cond + log_w[idx]
    mx <- apply(log_mix, 2L, max)
    subtotal <- mx + log(colSums(exp(sweep(log_mix, 2L, mx, "-"))))
    mix <- pmax(mix, subtotal) + log1p(exp(-abs(mix - subtotal)))
  }
  # Keep the small complement when the modal probability rounds to 1.
  mode <- which.max(mix)
  centered <- mix - mix[mode]
  c(-Inf, centered - log1p(sum(exp(centered[-mode]))))
}

.dp_gamma_pass <- function(J, a, what, engine, grid, n) {
  rule <- .dp_panel_rule(engine, n)
  lead <- is.finite(grid$log_lead)
  count <- length(grid$mid) * length(rule$x) + as.integer(lead)
  if (count > 65536L || length(grid$mid) > 4096L) stop("integration budget exceeded")
  s <- as.vector(grid$mid + outer(grid$half, rule$x))
  loss <- expm1(s) - s
  # At high shape, a magnifies cancellation in expm1(s)-s.
  small <- abs(s) < .001
  y <- s[small]
  loss[small] <- y^2*(1/2 + y*(1/6 + y*(1/24 + y*(1/120 + y/720))))
  log_w <- log(as.vector(outer(grid$half, rule$w))) + grid$peak - a*loss
  t <- s + grid$log_scale
  if (lead) {
    log_w <- c(log_w, grid$log_lead)
    # Mean alpha under the leading power. The conditional moments
    # are constant or linear to first order in this interval.
    t <- c(t, grid$range[1L] + log(a) - log1p(a))
  }
  raw <- sum(exp(log_w))
  if (!is.finite(raw) || abs(raw - 1) > 1e-5) stop("unresolved Gamma normalization")
  log_w <- log_w - log(raw)
  w <- exp(log_w)
  if (what == "weights") {
    log_p <- stats::plogis(-t, log.p = TRUE)
    p <- exp(log_p)
    mu <- sum(w * p)
    if (mu < 1e-250) mu <- exp(logsumexp_vec(log_w + log_p))
    intrinsic <- p^2 * stats::plogis(t - log(2))
    h <- if (mu > 0.5) exp(stats::plogis(t, log.p = TRUE)) else p
    center <- sum(w * h)
    if (mu > 0.5) mu <- 1 - center
    between <- sum(w * (h - center)^2)
    value <- c(mean = mu, var_w = sum(w * intrinsic) + between,
               var_rho = sum(w * intrinsic * (2/3) * stats::plogis(log(3) - t)) + between)
    res <- list(value = value)
  } else if (J == 1L) {
    res <- list(value = c(mean = 1, variance = 0, P1 = 1), log_p1 = 0,
                deficit = 0, within_alpha = 0, between_alpha = 0)
  } else {
    # Direct finite sums of successes AND failures avoid losing almost all
    # digits when K is concentrated at J, e.g. a=.5, b=1e-14.
    l <- log(seq_len(J - 1L))
    excess <- deficit <- variance <- lp <- numeric(length(t))
    for (first in seq.int(1L, length(t), by = 1024L)) {
      idx <- first:min(first + 1023L, length(t))
      z <- outer(t[idx], l, "-")
      if (engine == "legendre") {
        yes <- stats::plogis(z)
        no <- stats::plogis(-z)
        # Direct plogis(-x) can be rounded to zero once exp(x) overflows.
        if (max(z) > 700) no[z > 700] <- exp(-z[z > 700])
        if (min(z) < -700) yes[z < -700] <- exp(z[z < -700])
        v <- yes * no
      } else {
        ratio <- exp(-abs(z))
        small <- ratio / (1 + ratio)
        big <- 1 / (1 + ratio)
        yes <- ifelse(z < 0, small, big)
        no <- ifelse(z < 0, big, small)
        v <- ratio / (1 + ratio)^2
      }
      excess[idx] <- rowSums(yes)
      deficit[idx] <- rowSums(no)
      variance[idx] <- rowSums(v)
      lp[idx] <- -rowSums(pmax(z, 0) + log1p(exp(-abs(z))))
    }
    # A subnormal weighted sum can lose several units in its last
    # place if each node is rounded separately. Scale before weighting.
    average <- function(x) {
      total <- sum(w * x)
      if (total >= .Machine$double.xmin) return(total)
      # The kernels are bounded by J. A binary scaling factor preserves
      # their significands and cannot overflow here.
      sum(w * (x * 2^512)) * 2^-512
    }
    e <- average(excess)
    d <- average(deficit)
    mu <- if (e < d) 1 + e else J - d
    within <- average(variance)
    between <- sum(w * if (e < d) (excess - e)^2 else (deficit - d)^2)
    loss1 <- average(-expm1(lp))
    log_p1 <- if (loss1 < .5) log1p(-loss1) else logsumexp_vec(log_w + lp)
    res <- list(value = c(mean = mu, variance = within + between, P1 = exp(log_p1)),
                log_p1 = log_p1, deficit = d, within_alpha = within, between_alpha = between)
  }
  if (what == "pmf") {
    res$log_pmf <- .dp_mix_logpmf(J, t, log_w, engine, grid, a)
    res$pmf <- exp(res$log_pmf)
  }
  res$nodes <- count
  res$normalization <- raw
  res
}

# Return estimated quadrature and rounding uncertainty separately from the
# analytic tail bound. A converged grid is not by itself a verified result.
.dp_integrate_gamma <- function(J, a, b, what = "moments", engine = "legendre") {
  tryCatch({
    stopifnot(what %in% c("moments", "pmf", "weights"),
              engine %in% c("legendre", "chebyshev"),
              is.finite(a), a > 0, is.finite(b), b > 0,
              J == as.integer(J), J >= 1, J <= 500)
    J <- as.integer(J)
    a <- unname(a)
    b <- unname(b)
    grid <- .dp_gamma_panels(J, a, b, what, engine)
    orders <- if (engine == "legendre") c(16L, 28L, 44L) else c(24L, 40L, 64L)
    bound <- grid$omitted_mass + grid$correction
    scale <- if (what == "weights") 1 else J
    tail <- if (what == "weights") rep(4 * bound, 3L) else
      c(scale, 3 * scale^2 + scale^2 * bound, 1) * bound
    previous <- .dp_gamma_pass(J, a, what, engine, grid, orders[1L])
    used <- previous$nodes
    for (i in 2:3) {
      now <- .dp_gamma_pass(J, a, what, engine, grid, orders[i])
      used <- c(used, now$nodes)
      diff <- abs(now$value - previous$value)
      norm_error <- abs(now$normalization - 1)
      now$grid_error <- 4 * diff
      now$rounding_error <- (48 * .Machine$double.eps + norm_error) * pmax(1, abs(now$value))
      err <- now$grid_error + tail + now$rounding_error
      tv <- if (what == "pmf") {
        now$tv_grid_error <- 2 * sum(abs(now$pmf - previous$pmf))
        now$tv_normalization_error <- norm_error
        now$tv_rounding_error <- 64 * .Machine$double.eps * J
        now$tv_grid_error + bound + norm_error + now$tv_rounding_error
      } else 0
      if (what != "weights") {
        fields <- c("within_alpha", "between_alpha")
        component <- unlist(now[fields], use.names = TRUE)
        now$component_grid_error <- 4 * abs(component - unlist(previous[fields]))
        # Use the small endpoint as in .dp_gamma_pass. When E[K] rounds
        # to one, c=E[K-1] <= 2 Var(K) for c<=1/2 (K-1 is nonnegative
        # and integer). This avoids adding an order-one error floor.
        center <- if (now$value[["mean"]] <= 1.5) {
          2 * sum(component)
        } else min(now$deficit, now$value[["mean"]] - 1)
        eps <- .Machine$double.eps
        tiny <- if (J == 1L) 0 else .Machine$double.xmin * eps
        rel <- norm_error + eps * (128 + 4*(abs(log(a)) + abs(log(b)) + log(J)))
        shift <- 8 * eps * center
        rounding <- rel * component + 4 * now$nodes * tiny
        rounding[2L] <- rounding[2L] + shift * (2 * sqrt(component[2L]) + shift)
        now$component_rounding_error <- rounding
        # Apply the relative tail envelope to the positive raw moments
        # before centering, including the normalizer and squared mean.
        # Replacing the analytic leading power by its mean alpha also
        # drops a conditional variance. The slope in alpha is at most H,
        # and its leading-power E[alpha^2] is edge^2 * a/(a+2).
        lead_var <- if (is.finite(grid$log_lead) && J > 1L) {
          H <- sum(1 / seq_len(J - 1L))
          exp(grid$log_lead + 2 * (grid$range[1L] + log(H)) - log1p(2/a))
        } else 0
        comp_tail <- 4 * bound * component
        comp_tail[2L] <- 8 * bound * (component[2L] + center^2) + 2 * lead_var
        now$component_tail_error <- comp_tail + tiny
        now$component_error <- now$component_grid_error + now$component_rounding_error +
          now$component_tail_error
      }
      log_ok <- TRUE
      if (what != "weights") {
        # K=0 is a structural zero. Keep errors in log units on 1,...,J.
        lp <- if (what == "pmf") now$log_pmf[-1L] else now$log_p1
        prev <- if (what == "pmf") previous$log_pmf[-1L] else previous$log_p1
        grid_change <- 4 * abs(lp - prev)
        grid_change[1L] <- max(grid_change[1L], 4*abs(now$log_p1 - previous$log_p1),
                               abs(now$log_p1 - lp[1L]))
        now$log_grid_error <- grid_change
        # Allow for truncation of both numerator and normalizing constant.
        now$log_tail_error <- rep(-2*log1p(-bound), length(lp))
        now$log_rounding_error <- norm_error + 32*.Machine$double.eps*(1 + J + abs(lp))
        now$log_error <- grid_change + now$log_tail_error + now$log_rounding_error
        now$log_p1_error <- now$log_error[1L]
        now$tail_certificate <- grid$tail_certificate
        log_ok <- all(is.finite(now$log_error)) &&
          all(now$log_error <= pmin(1e-8, .045*(1e-10 + 1e-8*abs(lp))))
      }
      if (log_ok && all(err < 1e-12 + 1e-11 * abs(now$value)) && tv < 1e-10 &&
          norm_error < 1e-12) break
      previous <- now
    }
    if (!log_ok) stop("unresolved log probability accuracy")
    if (any(!is.finite(c(now$value, err, tv))) || norm_error > 1e-11 ||
        any(err > 1e-9 + 1e-8 * abs(now$value)) || tv > 1e-6)
      stop("unresolved integration accuracy")
    if (what != "weights") {
      near <- .dp_near_first_mass(J, a, b, now$log_p1,
                                   if (what == "pmf") now$log_pmf[[2L]])
      if (!is.null(near)) {
        now$first_mass_enclosure <- near
        now$log_p1 <- near$estimate
        now$value[["P1"]] <- exp(near$estimate)
        add <- near$width + near$rounding + near$discrepancy
        now$log_error[1L] <- now$log_p1_error <- now$log_p1_error + add
        err[3L] <- err[3L] + add
        if (what == "pmf") {
          now$log_pmf[2L] <- near$estimate
          now$pmf <- exp(now$log_pmf)
          tv <- tv + add
        }
      }
      limit <- .dp_check_count_limits(J, .dp_log_first_bound(J, a, b), now$log_p1,
                                      now$value[[1L]], now$value[[2L]], now$deficit)
      if (limit != "ok") stop(limit)
    }
    now$engine <- engine
    now$nodes <- used
    now$panels <- length(grid$mid)
    now$range <- grid$range
    now$omitted_mass <- grid$omitted_mass
    now$tail_correction_error <- grid$correction
    if (what != "weights") {
      now$inputs <- c(J = as.numeric(J), a = as.numeric(a), b = as.numeric(b))
      now$raw_moment_tail_bounds <- c(first = J, second = J^2) * grid$omitted_mass
    }
    now$tail_error <- tail
    now$error <- err
    now$tv_error <- tv
    now$ok <- TRUE
    now$reason <- "resolved"
    now
  }, error = function(e) list(ok = FALSE, engine = engine, reason = conditionMessage(e)))
}
