#' Simulate the NFDS model
#'
#' @param samodel Model object (needs x0, G, el, st).
#' @param modelpars Parameter list, e.g. from parameter_generator().
#' @param nyears Number of years to simulate.
#' @param stepspy ODE output steps per year.
#' @return Data frame of yearly average strain sizes: one row per strain,
#'   columns year.1 ... year.<nyears>.
#' @importFrom deSolve ode
#' @export
simulate_nfds <- function(samodel, modelpars, nyears, stepspy = 24) {
  # preliminary to running a simulation, but depends on model parameters:

  K <- sum(samodel$x0)

  # create logged versions to translate to continuous time
  # rho <- log(1 + modelpars$sigma)
  rho <- modelpars$sigma

  # create weight vector w (one value for each locus)
  if (is.null(modelpars[["gene_order"]])) {
    modelpars$gene_order <- seq_len(length(samodel$el))
  }

  w <- rep(modelpars$wlow, length(samodel$el))
  tmpind <- round(modelpars$portion * length(samodel$el))
  # w[modelpars$gene_order[1:tmpind]] <- modelpars$whigh
  w[modelpars$gene_order[seq_len(tmpind)]] <- modelpars$whigh

  # create matrix multiples to simplify pi calculation
  modelpars$Gwe <- samodel$G %*% (w * samodel$el) # this is sum_l Gil wl el , the first part of pi
  # called "weighteddev" in earlier models
  modifiedGT <- t(samodel$G) * w # this is Gw
  modelpars$GtimesModG <- as.matrix(samodel$G) %*% modifiedGT

  # Function will take cross immunity aspects into account if existant in the input samodel
  covered <- function(vaccine) {
    hit <- samodel$st %in% vaccine
    cross_immunity <- samodel$cross_immunity
    for (st in intersect(names(cross_immunity), vaccine)) {
      hit <- hit | samodel$st %in% cross_immunity[[st]]
    }
    hit
  }

  rr1 <- modelpars$v1 * covered(modelpars$vaccine1)
  rr2 <- modelpars$v2 * covered(modelpars$vaccine2)

  # define the differential equation
  diffxt <- function(t, x, modelpars) {
    # create vt: 0 or parameter v, one value for each strain (row of G)

    # time dependent vaccines, where we switch from vaccine1 to vaccine2 at point tswitch
    rr <- if (t < modelpars$tswitch) rr1 else rr2

    cur_sum <- sum(x)
    if (cur_sum <= 0) {
      stop(sprintf(
        "Sum is less than 0 (%.3g) at t = %.1f; v1 = %.4g, sigma = %.4g, portion = %.3f",
        cur_sum,
        t,
        modelpars$v1,
        modelpars$sigma,
        modelpars$portion
      ))
    }

    with(modelpars, {
      totalx <- sum(x)
      dx <- x *
        (log(K / totalx) -
          rr +
          rho * (Gwe - GtimesModG %*% (x / totalx))) +
        migr
      list(as.numeric(dx))
    })
  }
  tfine <- seq(0, nyears * 12, length.out = nyears * stepspy + 1)
  # now run the simulation
  out <- ode(
    y = as.numeric(samodel$x0),
    times = tfine,
    func = diffxt,
    parms = modelpars,
    method = "lsoda",
    atol = 1e-8,
    rtol = 1e-5
  )
  # out's first column is time. Each row gives the strain numbers at that time. Weird.
  X <- out[, -1, drop = FALSE]

  # average over each year
  avg <- sapply(seq_len(nyears), function(k) {
    idx <- ((k - 1) * stepspy + 1):(k * stepspy + 1) # rows for year k
    XX <- X[idx, , drop = FALSE] # all strains, but only year k
    n <- nrow(XX)
    colSums(XX[-1, , drop = FALSE] + XX[-n, , drop = FALSE]) / (2 * (n - 1)) # trapezoid rule
    # which is (x_1/2 + x_2 + … + x_{n−1} + x_n/2) / (n−1) where the endpoints are shared with the other year
  })

  # collect the results in a convenient shape (sort of. though we reshape it again for plotting so..??)

  outdf <- as.data.frame(matrix(avg, ncol = nyears))
  rownames(outdf) <- rownames(samodel$G) # rows = strains
  colnames(outdf) <- paste("year", seq_len(nyears), sep = ".") # year k = months 12(k-1) to 12k
  return(outdf)
}
