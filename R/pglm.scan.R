pglm.scan.sim <- function(nsim = 1, nn, ty, ex, glm.fit.parms, cl = NULL, simdist = "multinomial", min.cases = 2) {

  tsim <- pbapply::pblapply(seq_len(nsim), function(i) {
    if (simdist == "multinomial") {
      y <- as.vector(stats::rmultinom(1, size = ty, prob = ex/sum(ex)))
    } else if (simdist == "poisson") {
      y <- as.vector(stats::rpois(length(ex), lambda = ex))
    }
    # recompute sum(y) if total number of observations has changed
    ty <- sum(y)

    # refit null model for simulated data
    glm.fit.parms$y <- y
    g0 <- do.call(stats::glm.fit, glm.fit.parms)

    # compute offset under the alternative
    offset1 <- exp(c(glm.fit.parms$x[, -1, drop = FALSE] %*% g0$coefficients[-1]) + glm.fit.parms$offset)

    # compute the total offset inside and outside of each zone
    yin <- nn.cumsum(nn, y)
    yout <- ty - yin

    # compute the total offset inside and outside of each zone
    off1_in <- nn.cumsum(nn, offset1) #[!dup_zones]
    off1_out <- sum(offset1) - off1_in

    # # compute log-likelihood under H0
    # f0sum <- sum(stats::dpois(y, lambda = g0$fitted.values, log = TRUE))
    # # compute log-likelihood under H1
    # const <- -sum(lfactorial(y)) + sum(y * log(offset1)) - ty
    # f1sums <- rep(f0sum, length(yin))
    # good <- which(yin > min.cases)
    # f1sums[good] <- const +
    #   yin[good]  * log(yin[good]  / off1_in[good]) +
    #   yout[good] * log(yout[good] / off1_out[good])
    # tobs <- f1sums - f0sum
    # # double check validity constraint
    # tobs[tobs < 0] <- 0

    # determine which zones have yin > min.cases
    # (otherwise the test statistic is 0)
    good <- which(yin > min.cases)
    # initialize all test stats at 0
    tobs <- numeric(length(yin))
    # compute test statistic for zones where yin > min.cases
    tobs[good] <- yin[good] * log(yin[good]/off1_in[good]) +
      yout[good] * log(yout[good]/off1_out[good]) +
      sum(y * log(offset1)) -
      sum(y * log(unname(g0$fitted.values)))
    # double check validity of all statistics
    tobs[tobs < 0] <- 0

    return(max(tobs))
  }, cl = cl)
  return(unlist(tsim, use.names = FALSE))
}

