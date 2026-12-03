###########################################################################
# Estimate_parameters.R                                                   #
#                                                                         #
# R translation of Estimate_parameters.m (tutorial version of SPM's       #
# spm_dcm_mdp.m) and of the SPM12 routines it needs for model inversion   #
# and model comparison:                                                   #
#   spm_nlsi_Newton  - variational Laplace (Newton) optimisation          #
#   spm_BMS          - random effects Bayesian model selection            #
#   and helpers (spm_diff, spm_dx, spm_expm, spm_logdet, spm_svd, ...)    #
#                                                                         #
# These are STRIPPED-DOWN versions: only the options and code paths of    #
# the Matlab/SPM routines that the tutorial needs are translated (e.g. no #
# PEB / group-level analysis).                                            #
#   start_parallel / stop_parallel - optional parallel model runs on      #
#   several CPU cores (base R package 'parallel')                         #
#                                                                         #
# Supplementary code for: A Step-by-Step Tutorial on Active Inference     #
# Modelling and its Application to Empirical Data                         #
# By: Ryan Smith, Karl J. Friston, Christopher J. Whyte                   #
# (SPM routines: Karl Friston, Klaas Enno Stephan, Lionel Rigoux, Will    #
# Penny; Wellcome Centre for Human Neuroimaging)                          #
#                                                                         #
# R CONVERSION: Steffen Schwerdtfeger                                     #
#                                                                         #
# Needs spm_MDP_VB_X_tutorial.R                                           #
###########################################################################


###########################################################################
# Numerical helpers (SPM12)                                               #
###########################################################################

# log determinant (Matlab: spm_logdet)
spm_logdet = function(C){
  C = as.matrix(C)
  i = which(diag(C) != 0)
  C = C[i, i, drop = FALSE]
  if (any(is.nan(C))) return(NaN)
  TOL = 1e-16
  if (any(C[row(C) != col(C)] != 0)) {
    if (max(abs(C - t(C))) > TOL) {
      s = svd(C)$d
    } else {
      R = tryCatch(chol(C), error = function(e) NULL)
      if (!is.null(R)) return(2*sum(log(diag(R))))
      s = svd(C)$d
    }
  } else {
    s = diag(C)                          # diagonal matrix: nonzero entries
  }
  sum(log(s[s > TOL & s < 1/TOL]))
}

# matrix exponential, Pade approximation (Matlab: spm_expm)
spm_expm = function(J){
  n  = nrow(J)
  I  = diag(n)
  nr = max(rowSums(abs(J)))              # infinity norm
  e  = if (nr > 0) floor(log2(nr)) + 1 else 0   # [f,e] = log2(norm)
  s  = max(0, e + 1)
  J  = J/2^s
  X  = J
  c  = 1/2
  E  = I + c*J
  D  = I - c*J
  q  = 6
  p  = TRUE
  for (k in 2:q) {
    c  = c*(q - k + 1)/(k*(2*q - k + 1))
    X  = J %*% X
    cX = c*X
    E  = E + cX
    if (p) D = D + cX else D = D - cX
    p  = !p
  }
  E = solve(D, E)
  for (k in seq_len(s)) E = E %*% E
  E
}

# update dx = (expm(dfdx*t) - I)*inv(dfdx)*f (Matlab: spm_dx with t = {v})
spm_dx = function(dfdx, f, t = Inf){
  f = as.vector(f)
  n = length(f)
  if (is.list(t)) t = exp(t[[1]] - spm_logdet(dfdx)/n)
  if (min(t) > exp(16)) {
    dx = -MASS_pinv(dfdx) %*% f
  } else {
    J  = rbind(c(0, rep(0, n)), cbind(t*f, t*dfdx))
    dx = spm_expm(J)[, 1]
    dx = dx[-1]
  }
  Re(as.vector(dx))
}

# Moore-Penrose pseudoinverse
MASS_pinv = function(X, tol = max(dim(X))*max(svd(X)$d)*.Machine$double.eps){
  s = svd(X); d = s$d; d[d > tol] = 1/d[d > tol]; d[d <= tol] = 0
  s$v %*% (d*t(s$u))
}

# singular vectors of a (covariance) matrix (Matlab: spm_svd(X, 0), as used
# by spm_nlsi_Newton): returns the matrix V of retained singular vectors
spm_svd_V = function(X, U = 0){
  X = as.matrix(X)
  if (U >= 1) U = U - 1e-6
  if (U <= 0) U = 64*.Machine$double.eps
  N = ncol(X)
  p = which(apply(X != 0, 1, any))
  q = which(apply(X != 0, 2, any))
  Xs = X[p, q, drop = FALSE]
  if (any(Xs[row(Xs) != col(Xs)] != 0) || nrow(Xs) != ncol(Xs)) {
    sv = svd(Xs)
    s  = sv$d^2
    j  = which(s*length(s)/sum(s) > U)
    v  = sv$v[, j, drop = FALSE]
  } else {
    s  = diag(Xs)
    o  = order(-s, method = "radix")     # stable sort (as Matlab's sort)
    v  = diag(length(s))[, o, drop = FALSE]
    s  = s[o]^2
    j  = which(s*length(s)/sum(s) > U)
    v  = v[, j, drop = FALSE]
  }
  V = matrix(0, N, length(j))
  if (length(j)) V[q, ] = v
  V
}

###########################################################################
# Parallel computing (CPU cores)                                          #
###########################################################################

# The model inversion below needs many runs of the model with slightly
# different parameter values (finite differences). Within one iteration of
# the fitting routine these runs are independent of each other, so they can
# run on several CPU cores at the same time. This uses the 'parallel'
# package that comes with R (works on Windows, macOS and Linux; no extra
# packages). Start the workers with start_parallel() and stop them with
# stop_parallel(); without workers everything runs sequentially as before.
# The results are identical either way: the log-likelihood involves no
# random numbers.

.par = new.env()   # holds the cluster of worker processes (NULL = none)
.par$cl = NULL

# n_workers: number of worker processes (NULL = number of physical cores)
# files:     R files to load on each worker (the model and this file)
start_parallel = function(n_workers = NULL,
                          files = c("spm_MDP_VB_X_tutorial.R",
                                    "Estimate_parameters.R")){
  stop_parallel()
  if (is.null(n_workers)) {
    n_workers = parallel::detectCores(logical = FALSE)
    if (is.na(n_workers)) n_workers = parallel::detectCores()
    if (is.na(n_workers)) n_workers = 1
  }
  if (n_workers < 2) return(invisible(NULL))
  files = normalizePath(files)
  cl = parallel::makeCluster(n_workers)            # PSOCK workers (all OS)
  parallel::clusterCall(cl, function(f) { for (x in f) source(x); NULL }, files)
  .par$cl = cl
  cat(sprintf("Parallel: %i worker processes started\n", n_workers))
  invisible(cl)
}

stop_parallel = function(){
  if (!is.null(.par$cl)) {
    try(parallel::stopCluster(.par$cl), silent = TRUE)
    .par$cl = NULL
  }
  invisible(NULL)
}

# Evaluate f at each element of the list X, in parallel if workers exist
par_map = function(X, f){
  if (is.null(.par$cl) || length(X) < 2) return(lapply(X, f))
  parallel::parLapplyLB(.par$cl, X, f)             # load balancing
}

# value, gradient and Hessian of f(P) along the columns of V, by finite
# differences (Matlab: spm_diff(f,P,...,[1 1],{V}) with dx = exp(-8))
#
# All points are collected first and then evaluated in one go (in parallel
# if workers were started with start_parallel()). With np parameters this
# needs 1 + np + np^2 model runs per iteration: 7 for 2 parameters, 13 for 3.
# (The previous version evaluated the points x + V[, i]*dx twice, i.e.
# (np + 1)^2 runs; the results are the same.)
spm_diff_newton = function(f, P, V, dx = exp(-8)){
  pv = unlist(P); nm = names(P)
  unv = function(x) setNames(as.list(x), nm)
  np = ncol(V)

  # points: x0, x_i = x0 + V[, i]*dx, x_ij = x_i + V[, j]*dx
  xi  = lapply(seq_len(np), function(i) pv + V[, i]*dx)
  xij = unlist(lapply(xi, function(x) lapply(seq_len(np), function(j) x + V[, j]*dx)),
               recursive = FALSE)
  fx  = unlist(par_map(lapply(c(list(pv), xi, xij), unv), f))

  f0  = fx[1]                            # f(x0)
  fi  = fx[1 + seq_len(np)]              # f(x_i)
  fij = matrix(fx[-(1:(1 + np))], np, np, byrow = TRUE)  # fij[i, j] = f(x_ij)

  g = (fi - f0)/dx                       # first derivatives at x0
  H = matrix(0, np, np)
  for (i in seq_len(np)) {
    gi = (fij[i, ] - fi[i])/dx           # first derivatives at x_i
    H[i, ] = (gi - g)/dx                 # H[i, j] = d/dp_i (df/dp_j)
  }
  list(f = f0, dfdp = g, dfdpp = H)
}

plot_ci = function(E, C, names = NULL, ...){
  E  = as.vector(E)
  ci = 1.6449*sqrt(pmax(diag(as.matrix(C)), 0))
  yl = range(c(0, E - ci, E + ci))
  b  = barplot(E, names.arg = names, col = "grey80", border = NA, ylim = yl, ...)
  segments(b, E - ci, b, E + ci, col = "red", lwd = 3)
  invisible(b)
}


###########################################################################
# Variational Laplace: spm_nlsi_Newton                                    #
###########################################################################

# Bayesian inversion of a log-likelihood function using a Newton scheme
# (variational Laplace with numerical evaluation of the curvature).
#
# M$L    - log-likelihood function L(P, M, U, Y)
# M$pE   - prior expectation (named list of parameters)
# M$pC   - prior covariance (matrix)
# M$P    - starting estimates (default: M$pE)
# M$Nmax - maximum number of iterations [128]
# M$nograph, M$noprint - suppress graphics / printed progress
#
# Returns list(Ep = posterior means (named list), Cp = posterior
# covariance, F = (negative) free energy (log evidence bound)).
spm_nlsi_Newton = function(M, U, Y){
  if (is.null(M$nograph)) M$nograph = 0
  if (is.null(M$noprint)) M$noprint = 0
  if (is.null(M$Nmax))    M$Nmax    = 128
  L  = M$L
  pE = M$pE
  if (!is.null(M$P)) { if (!M$noprint) cat("\nParameter initialisation successful\n") } else M$P = M$pE
  pC = if (!is.null(M$pC)) as.matrix(M$pC) else diag(length(unlist(pE)))*exp(16)

  # unpack prior covariance
  V   = spm_svd_V(pC, 0)
  pC  = t(V) %*% pC %*% V
  ipC = solve(pC)

  # initialise conditional density
  p   = as.vector(t(V) %*% (unlist(M$P) - unlist(M$pE)))
  unv = function(x) setNames(as.list(x), names(pE))
  Ep  = unv(unlist(pE) + V %*% p)

  criterion = c(0, 0, 0, 0)
  Cbest = list(F = -Inf)                 # free energy
  v  = -4                                # log ascent rate
  Gk = numeric(0); traj = list()
  for (k in 1:M$Nmax) {
    tStart = proc.time()[["elapsed"]]

    # log-likelihood, gradients and curvature
    dd    = spm_diff_newton(function(P) L(P, M, U, Y), Ep, V)
    dfdp  = dd$dfdp
    dfdpp = dd$dfdpp                     # dfdpp[i, j] = d/dp_i (df/dp_j), as in Matlab
    f     = dd$f

    # enforce concavity
    ev    = eigen(dfdpp, symmetric = isSymmetric(dfdpp))
    E     = Re(ev$vectors); D = Re(ev$values)
    dfdpp = E %*% diag(D*(D < 0), length(D)) %*% t(E)

    # condition covariance and free energy
    Cp = solve(ipC - dfdpp)
    F  = f - sum(p*(ipC %*% p))/2 + spm_logdet(ipC %*% Cp)/2
    Gk[k] = F

    # Laplace-Newton-step
    if (k > 1) {
      if (!M$noprint) cat(sprintf(" actual: %.3e (%.2f sec)\n", F - Cbest$F,
                                  proc.time()[["elapsed"]] - tStart))
    } else {
      F0 = F
    }

    # accept or reject current parameters
    if (F > Cbest$F || k < 8) {
      Cbest = list(p = p, F = F, Cp = Cp)
      dFdp  = dfdp - as.vector(ipC %*% p)
      dFdpp = dfdpp - ipC
      v     = min(v + 1/2, 4)
      str   = "EM:(+)"
    } else {
      p     = Cbest$p
      v     = min(v - 2, -4)
      str   = "EM:(-)"
    }

    # Fisher scoring
    dp = spm_dx(dFdpp, dFdp, list(v))
    p  = p + dp
    Ep = unv(unlist(pE) + V %*% p)
    traj[[k]] = as.vector(V %*% p)
    p_last = p; Cp_last = Cp

    # convergence
    dF = sum(dFdp*dp)
    if (!M$noprint) cat(sprintf("%-6s: %i %6s %-6.3e %6s %.3e ", str, k, "F:",
                                Cbest$F - F0, "dF predicted:", dF))
    criterion = c(dF < 1e-1, criterion[1:3])
    if (all(criterion == 1)) {
      if (!M$noprint) cat(" convergence\n")
      break
    }
  }
  Ep = unv(unlist(pE) + V %*% Cbest$p)
  Cp = V %*% Cbest$Cp %*% t(V)
  F  = Cbest$F

  # graphics (drawn once after convergence; Matlab updates them at every
  # iteration in the window 'SI')
  if (!M$nograph) {
    op = par(no.readonly = TRUE); on.exit(par(op))
    par(mfrow = c(2, 2), pty = "s", mar = c(4, 4, 2.5, 1), mgp = c(2, .6, 0), cex.main = 1.2)
    tr = do.call(rbind, traj)
    cols = sapply(seq_len(nrow(tr)), function(i) rgb(exp(-i/4), exp(-i), 1))
    if (ncol(tr) > 1) {
      plot(0, 0, pch = 19, col = "red", cex = 2.5, xlim = range(c(0, tr[, 1])), ylim = range(c(0, tr[, 2])),
           xlab = "1st parameter", ylab = "2nd parameter", main = "Trajectory")
      points(tr[, 1], tr[, 2], pch = 19, col = cols, cex = 2.5)
    } else {
      plot(seq_len(nrow(tr)), tr[, 1], pch = 19, col = cols, cex = 2.5,
           xlab = "Iteration", ylab = "1st parameter", main = "Trajectory")
    }
    grid()
    barplot(Gk - F0, col = "cyan", border = NA, names.arg = seq_along(Gk),
            xlab = "Iteration", ylab = "Log-evidence", main = "Free energy")
    barplot(as.vector(unlist(pE) + V %*% p_last), names.arg = names(pE), col = matlab_bar_col, border = NA,
            xlab = "Parameter", main = "Conditional expectation")
    plot_ci(p_last, Cp_last, names = names(pE), xlab = "Parameter", main = "Posterior deviations")
  }
  list(Ep = Ep, Cp = Cp, F = F)
}
matlab_bar_col = "#0072BD"


###########################################################################
# Random effects Bayesian model selection: spm_BMS                        #
###########################################################################

# lme: subjects x models matrix of log model evidences (free energies)
# Returns list(alpha, exp_r, xp, pxp, bor): Dirichlet parameters, expected
# model frequencies, exceedance probabilities, protected exceedance
# probabilities, Bayesian omnibus risk.
spm_BMS = function(lme, Nsamp = 1e6, alpha0 = NULL){
  lme = as.matrix(lme)
  Ni  = nrow(lme)                        # number of subjects
  Nk  = ncol(lme)                        # number of models
  c   = 1
  cc  = 10e-4
  if (is.null(alpha0)) alpha0 = rep(1, Nk)
  alpha = alpha0
  g = matrix(0, Ni, Nk)

  # iterative VB estimation
  while (c > cc) {
    for (i in 1:Ni) {
      log_u  = lme[i, ] + digamma(alpha) - digamma(sum(alpha))
      u      = exp(log_u - max(log_u))
      g[i, ] = u/sum(u)
    }
    beta  = colSums(g)
    prev  = alpha
    alpha = alpha0 + beta
    c     = sqrt(sum((alpha - prev)^2))
  }

  # expected values
  exp_r = alpha/sum(alpha)

  # exceedance probabilities
  if (Nk == 2) {
    xp = c(pbeta(0.5, alpha[2], alpha[1]), pbeta(0.5, alpha[1], alpha[2]))
  } else {
    r  = sapply(alpha, function(a) rgamma(Nsamp, a, 1))
    r  = r/rowSums(r)
    xp = tabulate(max.col(r, ties.method = "first"), Nk)/Nsamp
  }

  # Bayesian omnibus risk and protected exceedance probabilities
  bor = spm_BMS_bor(t(lme), list(a = alpha, r = t(g)), list(a = alpha0))
  pxp = (1 - bor)*xp + bor/Nk
  list(alpha = alpha, exp_r = exp_r, xp = xp, pxp = pxp, bor = bor)
}

# Bayesian omnibus risk (Matlab: spm_BMS_bor, without families)
spm_BMS_bor = function(L, posterior, priors){
  eps = .Machine$double.eps
  K = nrow(L); n = ncol(L)

  # free energy of the null model (all models equally likely)
  F0 = 0
  for (i in 1:n) {
    tmp = L[, i] - max(L[, i])
    g   = exp(tmp)/sum(exp(tmp))
    F0  = F0 + sum(g*(L[, i] - log(K) - log(g + eps)))
  }

  # free energy of the alternative model
  a0    = sum(posterior$a)
  Elogr = digamma(posterior$a) - digamma(a0)
  Sqf   = sum(lgamma(posterior$a)) - lgamma(a0) - sum((posterior$a - 1)*Elogr)
  Sqm   = 0
  for (i in 1:n) Sqm = Sqm - sum(posterior$r[, i]*log(posterior$r[, i] + eps))
  ELJ   = lgamma(sum(priors$a)) - sum(lgamma(priors$a)) + sum((priors$a - 1)*Elogr)
  for (i in 1:n) for (k in 1:K) ELJ = ELJ + posterior$r[k, i]*(Elogr[k] + L[k, i])
  F1    = ELJ + Sqf + Sqm

  1/(1 + exp(F1 - F0))
}


###########################################################################
# Estimate_parameters (tutorial version of spm_dcm_mdp)                   #
###########################################################################

# MDP inversion using Variational Bayes
#
# Expects:
#   DCM$MDP   - MDP structure specifying a generative model
#   DCM$field - parameter (field) names to optimise
#   DCM$U     - list of outcomes (stimuli), one matrix per trial
#   DCM$Y     - list of responses (actions), one matrix per trial
#
# Returns (in addition):
#   DCM$M     - generative model (DCM)
#   DCM$Ep    - Conditional means (named list)
#   DCM$Cp    - Conditional covariances
#   DCM$F     - (negative) Free-energy bound on log evidence
#
# This routine inverts (lists of) trials specified in terms of the
# stimuli or outcomes and subsequent choices or responses. It first
# computes the prior expectations (and covariances) of the free parameters
# specified by DCM$field. These parameters are log (or logit) scaling
# parameters that are applied to the fields of DCM$MDP.
#
# All trials are used in the order specified. The ensuing posterior
# probabilities over choices are used with the specified choices or actions
# to evaluate their log probability. This is used to optimise the MDP
# (hyper) parameters in DCM$field using variational Laplace (with numerical
# evaluation of the curvature).
Estimate_parameters = function(DCM){

  # Here we specify prior expectations (for parameter means and variances)
  #------------------------------------------------------------------------
  prior_variance = 1/4  # smaller values will lead to a greater complexity
                        # penalty (posteriors will remain closer to priors)

  pE = list()
  for (field in DCM$field) {
    if (field == "alpha") {
      pE[[field]] = log(16)            # in log-space (to keep positive)
    } else if (field == "beta") {
      pE[[field]] = log(1)             # in log-space (to keep positive)
    } else if (field == "la") {
      pE[[field]] = log(1)             # in log-space (to keep positive)
    } else if (field == "rs") {
      pE[[field]] = log(5)             # in log-space (to keep positive)
    } else if (field == "eta") {
      pE[[field]] = log(0.5/(1 - 0.5)) # in logit-space - bounded between 0 and 1
    } else if (field == "omega") {
      pE[[field]] = log(0.5/(1 - 0.5)) # in logit-space - bounded between 0 and 1
    } else {
      pE[[field]] = 0                  # if it can take any negative or positive value
    }
  }
  pC = diag(prior_variance, length(pE))

  # model specification
  #------------------------------------------------------------------------
  M = list()
  M$L   = spm_mdp_L                    # log-likelihood function
  M$pE  = pE                           # prior means (parameters)
  M$pC  = pC                           # prior variance (parameters)
  M$mdp = DCM$MDP                      # MDP structure
  if (!is.null(DCM$nograph)) M$nograph = DCM$nograph

  # Variational Laplace
  #------------------------------------------------------------------------
  fit = spm_nlsi_Newton(M, DCM$U, DCM$Y)  # This is the actual fitting routine

  # Store posterior distributions and log evidence (free energy)
  #------------------------------------------------------------------------
  DCM$M  = M        # Generative model
  DCM$Ep = fit$Ep   # Posterior parameter estimates
  DCM$Cp = fit$Cp   # Posterior variances and covariances
  DCM$F  = fit$F    # Free energy of model fit
  DCM
}

# log-likelihood function
# P - parameter list; M - generative model; U - inputs; Y - observed responses
#
# This function runs the generative model with a given set of parameter
# values, after adding in the observations on each trial from (real or
# simulated) participant data. It then sums the (log-)probabilities
# (log-likelihood) of the participant's actions under the model when it
# includes that set of parameter values. The variational Bayes fitting
# routine above uses this function to find the set of parameter values that
# maximize the probability of the participant's actions under the model
# (while also penalizing models with parameter values that move farther
# away from prior values).
spm_mdp_L = function(P, M, U, Y){
  if (!is.list(P)) P = setNames(as.list(P), names(M$pE))

  # Here we re-transform parameter values out of log- or logit-space when
  # inserting them into the model to compute the log-likelihood
  #------------------------------------------------------------------------
  mdp = M$mdp
  for (field in names(M$pE)) {
    if (field %in% c("alpha", "beta", "la", "rs")) {
      mdp[[field]] = exp(P[[field]])
    } else if (field %in% c("eta", "omega")) {
      mdp[[field]] = 1/(1 + exp(-P[[field]]))
    } else {
      mdp[[field]] = exp(P[[field]])
    }
  }

  # place MDP in trial structure
  #------------------------------------------------------------------------
  la = mdp[["la_true"]]  # true level of loss aversion
  rs = mdp[["rs_true"]]  # true preference magnitude for winning (higher = more risk-seeking)

  if ("la" %in% names(M$pE) && "rs" %in% names(M$pE)) {
    mdp$C[[2]] = rbind(c(0,  0,         0),             # Null
                       c(0, -mdp[["la"]], -mdp[["la"]]),  # Loss
                       c(0,  mdp[["rs"]],  mdp[["rs"]]/2))  # win
  } else if ("la" %in% names(M$pE)) {
    mdp$C[[2]] = rbind(c(0,  0,         0),             # Null
                       c(0, -mdp[["la"]], -mdp[["la"]]),  # Loss
                       c(0,  rs,  rs/2))                # win
  } else if ("rs" %in% names(M$pE)) {
    mdp$C[[2]] = rbind(c(0,  0,   0),                   # Null
                       c(0, -la, -la),                  # Loss
                       c(0,  mdp[["rs"]],  mdp[["rs"]]/2))  # win
  } else {
    mdp$C[[2]] = rbind(c(0,  0,   0),                   # Null
                       c(0, -la, -la),                  # Loss
                       c(0,  rs,  rs/2))                # win
  }

  n   = length(U)                          # number of trials
  MDP = rep(list(mdp), n)                  # Create MDP with number of specified trials
  for (j in 1:n) MDP[[j]]$o = U[[j]]       # Add observations in each trial

  # solve MDP and accumulate log-likelihood
  #------------------------------------------------------------------------
  MDP = spm_MDP_VB_X_tutorial(MDP)         # run model with possible parameter values

  L = 0  # start (log) probability of actions given the model at 0
  for (i in seq_along(Y)) {                # Get probability of true actions for each trial
    for (j in 1:nrow(Y[[1]])) {            # (as in Matlab: numel(Y{1}(:,2)), which equals the
                                           # number of transitions T - 1 = 2 here)
      Pi = MDP[[i]]$P
      L  = L + log(Pi[, Y[[i]][2, j], j] + .Machine$double.eps)
      # sum the (log) probabilities of each action of the second
      # (controllable) state factor given a set of possible parameter values
    }
  }
  cat(sprintf("LL: %f \n", L))
  L
}
