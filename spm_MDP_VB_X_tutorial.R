###########################################################################
# spm_MDP_VB_X_tutorial.R                                                 #
#                                                                         #
# R translation of spm_MDP_VB_X_tutorial.m (UPDATED: 8/28/2024, modified  #
# forgetting rate implementation) and of the SPM12 helper functions it    #
# needs.                                                                  #
#                                                                         #
# Supplementary code for: A Step-by-Step Tutorial on Active Inference     #
# Modelling and its Application to Empirical Data                         #
# By: Ryan Smith, Karl J. Friston, Christopher J. Whyte                   #
# spm_MDP_VB_X.m: Karl Friston, Copyright (C) 2005 Wellcome Trust Centre  #
# for Neuroimaging (now Wellcome Centre for Human Neuroimaging), SPM12    #
# version 7943 (2020-09-11); tutorial version adapted from it for the     #
# paper. SPM helper functions: Karl Friston, Will Penny (see below).      #
#                                                                         #
# R CONVERSION: Steffen Schwerdtfeger                                     #
###########################################################################

# Active inference and learning using variational message passing.
#
# Input: MDP - an MDP (named list) or a list of MDPs (one per trial)
#
# MDP$V[T - 1, P, F]     - P allowable policies (T - 1 moves) over F factors
# or
# MDP$U[P, F]            - P allowable actions at each move
# MDP$T                  - number of outcomes
#
# MDP$A[[g]][O, N1,...,NF] - likelihood of O outcomes given hidden states
# MDP$B[[f]][NF, NF, MF]   - transitions among states under MF control states
# MDP$C[[g]][O, T]         - (log) prior preferences for outcomes (modality g)
# MDP$D[[f]]               - prior probabilities over initial states
# MDP$E                    - prior probabilities over policies
#
# MDP$a, $b, $c, $d, $e    - concentration parameters for A, B, C, D, E
# MDP$a_0, ..., $e_0       - floor values for forgetting (default: the
#                            initial concentration parameters)
#
# optional:
# MDP$s[F, T]   - matrix of true states  - for each hidden factor
# MDP$o[G, T]   - matrix of outcomes     - for each outcome modality
# MDP$u[F, T-1] - matrix of actions      - for each hidden factor
#
# MDP$alpha - precision - action selection [512]
# MDP$beta  - precision over precision (Gamma hyperprior) [1]
# MDP$chi   - Occam's window for deep updates [1/64]
# MDP$tau   - time constant for gradient descent [4]
# MDP$eta   - learning rate for model parameters [1]
# MDP$omega - forgetting rate for model parameters [0, see NOTE]
# MDP$zeta  - Occam's window for policies [3]
# MDP$erp   - resetting of initial states, to simulate ERPs [4]
#
# MDP$link  - link array to generate outcomes from a subordinate MDP
#             (MDP$MDP); for deep (hierarchical) models
#
# OPTIONS$gamma - switch to suppress precision updates (default: 0)
# OPTIONS$D     - switch to update initial states over epochs (default: 0)
#
# Outputs (in addition to the inputs; descriptions follow Table 3 of the
# tutorial paper). Ni = number of message passing iterations (16), T = number
# of time points, P = number of policies:
#
# MDP$P[M1,...,MF, T-1] - probability of emitting each action over time: the
#                         probability of each action summed over the policies
#                         that lead to it, passed through a softmax with the
#                         action precision alpha (higher alpha = more
#                         deterministic choice of the most probable action)
# MDP$Q[[f]][NF, T, P]  - posteriors over states under each policy at the end
#                         of the trial
# MDP$X[[f]][NF, T]     - overall posteriors over states: Bayesian model
#                         averages of Q over policies, weighted by the
#                         posterior probability of each policy
# MDP$R[P, T]           - posteriors over policies at each time point
# MDP$O[[g, t]]         - outcome vectors (observed outcome = 1, otherwise 0)
#
# Simulated neuronal responses:
# MDP$un[P, Ni*T]           - encoding of policies: posterior probability of
#                             each policy at each iteration of message passing
# MDP$vn[[f]][Ni, NF, T, T] - state prediction errors: Bayesian model average
#                             (over policies) at each iteration; dimension 3 is
#                             the time point the belief is about (tau),
#                             dimension 4 the time point it is held at (t)
# MDP$xn[[f]][Ni, NF, T, T] - encoding of hidden states: Bayesian model average
#                             of normalised firing rates (posteriors over
#                             states) at each iteration; dimensions as for vn
# MDP$wn[Ni*T]              - tonic dopamine: expected precision (gamma) of the
#                             expected free energy over policies at each
#                             iteration of updating
# MDP$dn[Ni*T]              - phasic dopamine: rate of change in gamma
# MDP$rt[T]                 - simulated reaction times: computation time of each
#                             round of message passing and action selection
# (The Matlab header swaps the descriptions of un and xn; the descriptions
# here follow the code and Table 3.)
#
# Free energies, stored with a NEGATIVE sign (higher = better), as in Matlab
# (see footnote 9 of the paper):
# MDP$F[P, T] - negative variational free energy of each policy over time
# MDP$G[P, T] - negative expected free energy of each policy over time
# MDP$H[1, T] - total negative variational free energy over time (averaged
#               over states and policies)
# MDP$Fa, $Fb, $Fc, $Fd, $Fe - negative free energy of the parameters (if
#               they are learned): KL divergence between the concentration
#               parameters at the beginning and at the end of the trial; one
#               entry per outcome modality (a, c) or hidden state factor
#               (b, d), a single value for e
#
# About the scheme (from the header of spm_MDP_VB_X.m, Karl Friston):
#
# This routine provides solutions of active inference (minimisation of
# variational free energy) using a generative model based upon a Markov
# decision process (or hidden Markov model, in the absence of action). The
# model and inference scheme is formulated in discrete space and time. This
# means that the generative model (and process) are finite state machines
# or hidden Markov models whose dynamics are given by transition
# probabilities among states and the likelihood corresponds to a particular
# outcome conditioned upon hidden states.
#
# When supplied with outcomes, in terms of their likelihood (O) in the
# absence of any policy specification, this scheme will use variational
# message passing to optimise expectations about latent or hidden states
# (and likelihood (A) and prior (B) probabilities). In other words, it will
# invert a hidden Markov model. When called with policies, it will
# generate outcomes that are used to infer optimal policies for active
# inference.
#
# This implementation equips agents with the prior beliefs that they will
# maximise expected free energy: expected free energy is the free energy of
# future outcomes under the posterior predictive distribution. This can be
# interpreted in several ways - most intuitively as minimising the KL
# divergence between predicted and preferred outcomes (specified as prior
# beliefs) - while simultaneously minimising ambiguity.
#
# This particular scheme is designed for any allowable policies or control
# sequences specified in MDP$V. Constraints on allowable policies can limit
# the numerics or combinatorics considerably. Further, the outcome space
# and hidden states can be defined in terms of factors; corresponding to
# sensory modalities and (functionally) segregated representations,
# respectively. This means, for each factor or subset of hidden states
# there are corresponding control states that determine the transition
# probabilities.
#
# This specification simplifies the generative model, allowing a fairly
# exhaustive model of potential outcomes. In brief, the agent encodes
# beliefs about hidden states in the past (and in the future) conditioned
# on each policy. The conditional expectations determine the (path
# integral) of free energy that then determines the prior over policies.
# This prior is used to create a predictive distribution over outcomes,
# which specifies the next action.
#
# In addition to state estimation and policy selection, the scheme also
# updates model parameters; including the state transition matrices,
# mapping to outcomes and the initial state. This is useful for learning
# the context. Likelihood and prior probabilities can be specified in terms
# of concentration parameters (of a Dirichlet distribution (a,b,c,..). If
# the corresponding (A,B,C,..) are supplied, they will be used to generate
# outcomes; unless called without policies (in hidden Markov model mode).
# In this case, the (A,B,C,..) are treated as posterior estimates.
#
# If supplied with a list of MDPs, this routine will automatically step
# through the implicit sequence of epochs (trials), carrying the learned
# parameters over from one trial to the next. (In Matlab, several rows of
# the structure array are treated as separate agents that can share hidden
# factors or outcomes; this is not translated, see below.)
#
# This is a STRIPPED-DOWN version of spm_MDP_VB_X_tutorial.m: it contains
# only the parts that the tutorial scripts (and the paper) use. Differences
# to the Matlab function (everything else is a line-by-line port):
#  - Not translated (used neither by the tutorial scripts nor in the paper):
#    several agents at once (Matlab: MDP(m,:) with several rows m, and
#    outcomes generated by another agent via MDP.n), the hidden Markov model
#    mode (outcomes given as probabilities in MDP.O with a single policy),
#    voice (VOX) and mixed (DEM) models, Bayesian model reduction after each
#    trial (OPTIONS.BMR), plotting via OPTIONS.plot and the reporting
#    function MDP.FCN.
#  - NOTE on forgetting: the tutorial paper (Smith et al., 2022, eq. 34)
#    uses a = omega*a + eta*da, where omega = 1 (the Matlab default) means
#    "no forgetting". The update of 8/28/2024 replaced this by a decay
#    towards floor values a_0, d_0, ...: a = (a - a_0)*(1 - omega) + a_0 +
#    eta*da, where omega = 0 means "no forgetting". Scripts written for the
#    paper's rule (e.g. the hierarchical tutorial) specify no floor values,
#    so the updated Matlab function stops with an error, and its unchanged
#    default omega = 1 would now erase all learning after every trial. Here,
#    missing floor values are set to the initial concentration parameters
#    and the default omega is 0, which reproduces the intended behaviour.
#  - The Matlab code computes MDP.Fc with wrong indices (Fc(f), pC{g});
#    here Fc[g] is computed from pC[[g]].
#  - The learning rule for c uses the floor MDP$c_0 (Matlab: an undefined
#    variable c_0 in the branch for time-invariant preferences).


###########################################################################
# SPM helper functions                                                    #
###########################################################################

# R versions of SPM12 functions (Wellcome Trust Centre for Neuroimaging, now
# Wellcome Centre for Human Neuroimaging). spm_log, spm_norm, spm_wnorm and
# spm_ind2sub are local functions of spm_MDP_VB_X.m (Karl Friston); the
# authors of the others are given with each function.

# log of numeric array plus a small constant (local spm_log of spm_MDP_VB_X),
# so that log(0) stays finite
spm_log = function(A) log(A + 1e-16)

# dims of an array; a plain vector counts as a column
dims_of = function(X) if (is.null(dim(X))) length(X) else dim(X)

# normalisation of a probability transition matrix (columns): each column
# becomes a probability distribution; columns that sum to zero become uniform
# (local spm_norm of spm_MDP_VB_X)
spm_norm = function(A){
  d = dims_of(A)
  M = matrix(A, nrow = d[1])
  s = colSums(M)
  M = sweep(M, 2, s, "/")
  M[is.nan(M)] = 1/d[1]
  if (is.null(dim(A))) as.vector(M) else array(M, d)
}

# complexity / novelty of concentration parameters (local spm_wnorm of
# spm_MDP_VB_X): subtracts the inverse of each entry from the inverse of its
# column sum and divides by 2, i.e. (1/colsum - 1/a)/2. This is -W in the
# paper (eq. 40: W = (a^(-1) - a_sums^(-1))/2): the novelty term A s . W s
# (eq. 39) is large when concentration parameters are small, which drives
# exploration of the parameters (see also EFElearningnoveltytermR.R).
spm_wnorm = function(A){
  d = dims_of(A)
  M = matrix(A, nrow = d[1]) + 1e-16
  M = sweep(-1/M, 2, 1/colSums(M), "+")/2
  if (is.null(dim(A))) as.vector(M) else array(M, d)
}

# softmax (e.g., neural transfer) function over columns (Matlab: spm_softmax;
# Karl Friston, (C) 2008): y = exp(k*x)/sum(exp(k*x)), with precision,
# sensitivity or inverse temperature k (default 1). Used for the posteriors
# over states and policies (paper eqs. 22 and 26) and for action selection
# (with k = alpha). A single row gives ones.
spm_softmax = function(x, k = NULL){
  if (!is.null(k)) x = k*x
  if (is.null(dim(x))) {                 # fast path for plain vectors
    if (length(x) < 2) return(rep(1, length(x)))
    e = exp(x - max(x))
    return(e/sum(e))
  }
  d = dims_of(x)
  if (d[1] < 2) return(array(1, d))
  M = matrix(x, nrow = d[1])
  M = exp(sweep(M, 2, apply(M, 2, max), "-"))
  M = sweep(M, 2, colSums(M), "/")
  if (is.null(dim(x))) as.vector(M) else array(M, d)
}

# digamma(A) - digamma(column sum) (Matlab: spm_psi; Karl Friston, (C) 2015;
# its header calls it "normalisation of a probability transition rate matrix
# (columns)"): the expected log probabilities E[ln A] under a Dirichlet
# distribution with concentration parameters A. Needed for spm_KL_dir.
spm_psi = function(A){
  d = dims_of(A)
  M = matrix(A, nrow = d[1])
  M = sweep(digamma(M), 2, digamma(colSums(M)), "-")
  if (is.null(dim(A))) as.vector(M) else array(M, d)
}

# log of the multivariate beta function, per column, zeros removed (Matlab:
# spm_betaln; Karl Friston, (C) 2005, based on MathWorks' betaln; reference:
# Abramowitz & Stegun, Handbook of Mathematical Functions, sec. 6.2):
# ln B(a) = sum(ln Gamma(a_i)) - ln Gamma(sum(a_i)), the log normalising
# constant of a Dirichlet distribution (paper, Section 4.1).
spm_betaln = function(z){
  M = matrix(z, nrow = dims_of(z)[1])
  apply(M, 2, function(col){ col = col[col != 0]; sum(lgamma(col)) - lgamma(sum(col)) })
}

# KL divergence between two Dirichlet distributions (Matlab: spm_KL_dir;
# Will Penny, (C) 2008): KL(Q||P) = <log Q/P>, averaged with respect to Q;
# q, p = concentration parameter matrices of Q and P. Returns the sum of the
# divergences over columns. Used for the negative free energy of the
# parameters (MDP$Fa, $Fb, ...: KL divergence between the concentration
# parameters at the end and at the beginning of a trial; paper Table 3).
# As in SPM, 1/32 is added to q inside the digamma term.
spm_KL_dir = function(q, p){
  Q = matrix(q, nrow = dims_of(q)[1])
  P = matrix(p, nrow = dims_of(p)[1])
  sum(spm_betaln(P) - spm_betaln(Q) - colSums((P - Q)*spm_psi(Q + 1/32)))
}

# multidimensional cross (outer) product (Matlab: spm_cross; Karl Friston,
# (C) 2015); singleton dimensions are dropped. E.g. the joint distribution of
# independent factors: spm_cross(list(s1, s2))[i, j] = s1[i]*s2[j].
spm_cross = function(...){
  args = list(...)
  if (length(args) == 1 && is.list(args[[1]])) args = args[[1]]
  args = lapply(args, function(a) if (is.list(a)) spm_cross(a) else a)
  Y = Reduce(function(X, x) outer(drop(X), drop(x)), args[-1], drop(args[[1]]))
  drop(Y)
}

# multidimensional dot (inner) product (Matlab: spm_dot; Karl Friston,
# (C) 2015): sums the products of X and the vectors in x along the given
# dimensions. E.g. the predicted outcomes A s for a likelihood array A and
# the state posteriors s of all factors (paper eq. 39), or the likelihood of
# one factor's states after averaging over the other factors.
# X: array; x: vector (contract dimension 1) or list of vectors (contract
# the last length(x) dimensions); i: index of a vector in x to leave out
spm_dot = function(X, x, i = NULL){
  if (is.list(x)) {
    nd  = length(dims_of(X))
    DIM = seq_along(x) + nd - length(x)
  } else {
    DIM = 1
    x   = list(x)
  }
  if (!is.null(i)) { DIM = DIM[-i]; x = x[-i] }
  dX = dims_of(X)
  # contract from the last dimension backwards so indices stay valid
  # (DIM is increasing)
  for (d in rev(seq_along(DIM))) {
    k  = DIM[d]
    nd = length(dX)
    if (k == nd) {                       # last dimension: X %*% x
      res = matrix(X, ncol = dX[k]) %*% as.vector(x[[d]])
    } else if (k == 1) {                 # first dimension: x' %*% X
      res = crossprod(as.vector(x[[d]]), matrix(X, nrow = dX[1]))
    } else {                             # middle dimension: permute first
      perm = c(setdiff(seq_len(nd), k), k)
      res = matrix(aperm(array(X, dX), perm), ncol = dX[k]) %*% as.vector(x[[d]])
    }
    dX = dX[-k]
    X  = as.vector(res)
  }
  if (length(dX) > 1) X = array(X, dX)
  drop(X)
}

# auxiliary function for Bayesian surprise or mutual information (Matlab:
# spm_MDP_G; Karl Friston, (C) 2005). A = likelihood array (probability of
# outcomes given causes), x = probability density of causes (hidden states).
# Returns the epistemic value ('salience', expected information gain about
# hidden states): the entropy of the predicted outcomes minus the expected
# entropy of outcomes given states. Together with the expected log
# preferences it gives the negative expected free energy, -G = epistemic
# value + E[ln p(o|C)], a rearrangement of risk + ambiguity (paper eq. 13 and
# Appendix A).
spm_MDP_G = function(A, x){
  slog = function(x) log(x + exp(-16))
  Am = lapply(A, function(Ag) matrix(Ag, nrow = dims_of(Ag)[1]))
  qx = as.vector(spm_cross(x))
  G  = 0
  qo = 0
  for (i in which(qx > exp(-16))) {
    po = 1
    for (g in seq_along(Am)) po = as.vector(outer(po, Am[[g]][, i]))
    qo = qo + qx[i]*po
    G  = G + qx[i]*sum(po*slog(po))
  }
  G - sum(qo*slog(qo))
}

# subscripts from linear index (local spm_ind2sub of spm_MDP_VB_X)
spm_ind2sub = function(siz, ndx) as.vector(arrayInd(ndx, siz))

# Matlab-style 1D numerical gradient
gradient = function(x){
  x = as.numeric(x); n = length(x); g = numeric(n)
  if (n < 2) return(g)
  g[1] = x[2] - x[1]; g[n] = x[n] - x[n - 1]
  if (n > 2) g[2:(n - 1)] = (x[3:n] - x[1:(n - 2)])/2
  g
}

# Is this a list of MDPs (several trials) rather than a single MDP?
is_mdp_list = function(MDP) is.list(MDP) && is.null(names(MDP)) && length(MDP) > 0

# Check / complete an MDP structure (Matlab: spm_MDP_check; Karl Friston,
# (C) 2005). If C or D are not specified, they will be set to default values
# (of no preferences and uniform priors over initial states). If there are no
# policies, it will be assumed that all policies (for each marginal hidden
# state) are allowed.
spm_MDP_check = function(MDP){
  if (is_mdp_list(MDP)) return(lapply(MDP, spm_MDP_check))

  if (is.null(MDP[["A"]])) MDP[["A"]] = MDP[["a"]]
  if (is.null(MDP[["B"]])) MDP[["B"]] = MDP[["b"]]
  if (!is.list(MDP[["A"]])) MDP[["A"]] = list(MDP[["A"]])
  if (!is.list(MDP[["B"]])) MDP[["B"]] = list(MDP[["B"]])
  if (!is.null(MDP[["a"]]) && !is.list(MDP[["a"]])) MDP[["a"]] = list(MDP[["a"]])
  if (!is.null(MDP[["b"]]) && !is.list(MDP[["b"]])) MDP[["b"]] = list(MDP[["b"]])

  # B as 3D arrays (states x states x controls)
  as3 = function(b) { d = dims_of(b); array(b, c(d[1], d[2], if (length(d) > 2) d[3] else 1)) }
  MDP[["B"]] = lapply(MDP[["B"]], as3)
  if (!is.null(MDP[["b"]])) MDP[["b"]] = lapply(MDP[["b"]], as3)

  Nf = length(MDP[["B"]])
  Ng = length(MDP[["A"]])
  Nu = sapply(MDP[["B"]], function(b) dim(b)[3])
  Ns = sapply(MDP[["B"]], function(b) dim(b)[1])
  No = sapply(MDP[["A"]], function(a) dims_of(a)[1])

  # policies: U (Np x Nf) or V (T-1 x Np x Nf); otherwise all combinations
  if (!is.null(MDP[["U"]])) {
    U = MDP[["U"]]
    if (length(dim(U)) == 3) U = matrix(U, dim(U)[2], dim(U)[3])
    MDP[["U"]] = matrix(U, ncol = Nf)
    V = array(MDP[["U"]], c(1, dim(MDP[["U"]])))
  } else if (!is.null(MDP[["V"]])) {
    V = MDP[["V"]]
    if (length(dim(V)) < 3) V = array(V, c(dims_of(V)[1], if (length(dims_of(V)) > 1) dims_of(V)[2] else 1, 1))
  } else {
    U = matrix(0, prod(Nu), Nf)
    for (f in 1:Nf) {
      u = 1
      for (i in 1:Nf) {
        if (i == f) u = kronecker(1:Nu[i], u) else u = kronecker(rep(1, Nu[i]), u)
      }
      U[, f] = u
    }
    MDP[["U"]] = U
    V = array(U, c(1, dim(U)))
  }
  MDP[["V"]] = V
  if (Nf != dim(V)[3] && dim(V)[3] > 1)
    stop("please ensure V[, , 1:Nf] is consistent with MDP$B[[1:Nf]]")

  # preferences, priors
  if (is.null(MDP[["C"]])) MDP[["C"]] = lapply(No, function(n) matrix(0, n, 1))
  MDP[["C"]] = lapply(MDP[["C"]], function(cg) if (is.null(dim(cg))) matrix(cg, ncol = 1) else cg)
  for (g in 1:Ng) if (No[g] != nrow(MDP[["C"]][[g]]))
    stop(sprintf("please ensure A[[%i]] and C[[%i]] are consistent", g, g))
  if (is.null(MDP[["D"]])) MDP[["D"]] = lapply(Ns, function(n) rep(1, n))
  MDP[["D"]] = lapply(MDP[["D"]], as.vector)
  if (Nf != length(MDP[["D"]])) stop("please ensure V is consistent with MDP$D")
  for (f in 1:Nf) {
    if (Ns[f] != length(MDP[["D"]][[f]]))
      stop(sprintf("please ensure B[[%i]] and D[[%i]] are consistent", f, f))
    if (dim(V)[3] > 1 && Nu[f] < max(V[, , f]))
      stop(sprintf("please check V[, , %i] or U[, %i]", f, f))
  }
  for (g in 1:Ng) {
    Na = dims_of(MDP[["A"]][[g]])
    if (!all(Na[-1] == Ns)) stop(sprintf("please ensure A[[%i]] and D are consistent", g))
  }
  for (f in 1:Nf) if (!all(apply(matrix(MDP[["B"]][[f]], nrow = Ns[f]) != 0, 2, any)))
    stop(sprintf("please check B[[%i]] for missing entries", f))
  for (g in 1:Ng) if (!all(apply(matrix(MDP[["A"]][[g]], nrow = No[g]) != 0, 2, any)))
    stop(sprintf("please check A[[%i]] for missing entries", g))

  # links to a subordinate MDP: numeric (nf x Ng) -> list of identity maps
  if (!is.null(MDP[["link"]])) {
    lower = MDP[["MDP"]]
    nf = length(lower[["B"]])
    ns = sapply(lower[["B"]], function(b) dims_of(b)[1])
    if (is.numeric(MDP[["link"]])) {
      lk = matrix(MDP[["link"]], nf, Ng)
      link = vector("list", nf*Ng); dim(link) = c(nf, Ng)
      for (f in 1:nf) for (g in 1:Ng) if (lk[f, g])
        link[[f, g]] = diag(1, ns[f], No[g])
      MDP[["link"]] = link
    }
  }
  if (!is.null(MDP[["linkC"]]) && is.numeric(MDP[["linkC"]])) {
    lk = matrix(MDP[["linkC"]], ncol = Ng)
    linkC = vector("list", length(lk)); dim(linkC) = dim(lk)
    for (f in 1:nrow(lk)) for (g in 1:Ng) if (lk[f, g])
      linkC[[f, g]] = diag(1, nrow(as.matrix(MDP[["MDP"]][["C"]][[f]])), No[g])
    MDP[["linkC"]] = linkC
  }
  if (!is.null(MDP[["linkE"]]) && is.numeric(MDP[["linkE"]])) {
    linkE = vector("list", Ng)
    for (g in 1:Ng) if (MDP[["linkE"]][g]) linkE[[g]] = diag(1, length(MDP[["MDP"]][["E"]]), No[g])
    MDP[["linkE"]] = linkE
  }

  # labels (defaults where missing)
  lb = MDP[["label"]]
  if (is.null(lb)) lb = list()
  for (fld in c("factor", "name", "action", "modality", "outcome"))
    if (is.null(lb[[fld]])) lb[[fld]] = list()
  for (i in 1:Nf) {
    if (length(lb$factor) < i || is.null(lb$factor[[i]]))
      lb$factor[[i]] = if (!is.null(MDP[["Bname"]])) MDP[["Bname"]][[i]] else sprintf("factor %i", i)
    if (length(lb$name) < i || is.null(lb$name[[i]]))
      lb$name[[i]] = sprintf("state %i(%i)", 1:Ns[i], i)
    if (length(lb$action) < i || is.null(lb$action[[i]]))
      lb$action[[i]] = sprintf("act %i(%i)", 1:Nu[i], i)
  }
  for (i in 1:Ng) {
    if (length(lb$modality) < i || is.null(lb$modality[[i]]))
      lb$modality[[i]] = if (!is.null(MDP[["Aname"]])) MDP[["Aname"]][[i]] else sprintf("modality %i", i)
    if (length(lb$outcome) < i || is.null(lb$outcome[[i]]))
      lb$outcome[[i]] = sprintf("outcome %i(%i)", 1:No[i], i)
  }
  MDP[["label"]] = lb
  if (is.null(MDP[["Aname"]])) MDP[["Aname"]] = lb$modality
  if (is.null(MDP[["Bname"]])) MDP[["Bname"]] = lb$factor

  # floor values for forgetting (see NOTE in the header)
  for (fld in c("a", "b", "c", "d", "e")) {
    f0 = paste0(fld, "_0")
    if (!is.null(MDP[[fld]]) && is.null(MDP[[f0]])) MDP[[f0]] = MDP[[fld]]
  }
  MDP
}

# move Dirichlet parameters from OUT (previous trial) to MDP (next trial)
spm_MDP_update = function(MDP, OUT){
  for (fld in c("a", "b", "c", "d", "e"))
    if (!is.null(OUT[[fld]])) MDP[[fld]] = OUT[[fld]]
  if (!is.null(MDP[["MDP"]]) && !is.null(OUT[["mdp"]])) {
    last = OUT[["mdp"]][[length(OUT[["mdp"]])]]
    for (fld in c("a", "b", "c", "d", "e"))
      if (!is.null(last[[fld]])) MDP[["MDP"]][[fld]] = last[[fld]]
  }
  MDP
}


###########################################################################
# Main function                                                           #
###########################################################################

spm_MDP_VB_X_tutorial = function(MDP, OPTIONS = list()){

  # options
  if (is.null(OPTIONS[["plot"]]))  OPTIONS[["plot"]]  = 0
  if (is.null(OPTIONS[["gamma"]])) OPTIONS[["gamma"]] = 0
  if (is.null(OPTIONS[["D"]]))     OPTIONS[["D"]]     = 0

  # check MDP specification
  MDP = spm_MDP_check(MDP)

  # handle multiple trials, ensuring parameters (and posteriors) are updated
  #==========================================================================
  if (is_mdp_list(MDP)) {
    if (length(MDP) == 1) return(list(spm_MDP_VB_X_tutorial(MDP[[1]], OPTIONS)))
    OUT = vector("list", length(MDP))
    for (i in seq_along(MDP)) {
      if (i > 1) {
        # update concentration parameters
        MDP[[i]] = spm_MDP_update(MDP[[i]], OUT[[i - 1]])

        # update initial states (post-diction)
        if (any(OPTIONS[["D"]] != 0)) {
          nD = length(MDP[[i]][["D"]])
          if (length(OPTIONS[["D"]]) != nD) OPTIONS[["D"]] = rep(1, nD)
          for (f in 1:nD) if (OPTIONS[["D"]][f]) MDP[[i]][["D"]][[f]] = OUT[[i - 1]][["X"]][[f]][, 1]
        }
      }
      # solve this trial
      OUT[[i]] = spm_MDP_VB_X_tutorial(MDP[[i]], OPTIONS)
    }
    return(OUT)
  }

  # set up and preliminaries
  #==========================================================================

  # defaults
  alpha = if (!is.null(MDP[["alpha"]])) MDP[["alpha"]] else 512   # action precision
  beta  = if (!is.null(MDP[["beta"]]))  MDP[["beta"]]  else 1     # policy precision
  zeta  = if (!is.null(MDP[["zeta"]]))  MDP[["zeta"]]  else 3     # Occam window policies
  eta   = if (!is.null(MDP[["eta"]]))   MDP[["eta"]]   else 1     # learning rate
  omega = if (!is.null(MDP[["omega"]])) MDP[["omega"]] else 0     # forgetting rate (see NOTE)
  tau   = if (!is.null(MDP[["tau"]]))   MDP[["tau"]]   else 4     # update time constant
  chi   = if (!is.null(MDP[["chi"]]))   MDP[["chi"]]   else 1/64  # Occam window updates
  erp   = if (!is.null(MDP[["erp"]]))   MDP[["erp"]]   else 4     # update reset

  # preclude precision updates for moving policies
  if (!is.null(MDP[["U"]])) OPTIONS[["gamma"]] = 1

  # number of updates T & policies V
  if (!is.null(MDP[["U"]])) {
    T = MDP[["T"]]
    V = array(MDP[["U"]], c(1, dim(MDP[["U"]])))
  } else {
    V = MDP[["V"]]
    T = dim(V)[1] + 1
  }
  HMM = FALSE

  # initialise model-specific variables
  #==========================================================================
  Ni = 16                                    # number of VB iterations

  # ensure policy length is less than the number of updates
  if (dim(V)[1] > (T - 1)) V = V[seq_len(T - 1), , , drop = FALSE]

  # numbers of transitions, policies and states
  Ng = length(MDP[["A"]])                         # number of outcome modalities
  Nf = length(MDP[["B"]])                         # number of hidden state factors
  Np = dim(V)[2]                             # number of allowable policies
  Ns = sapply(MDP[["B"]], function(b) dim(b)[1])  # number of hidden states
  Nu = sapply(MDP[["B"]], function(b) dim(b)[3])  # number of hidden controls
  No = sapply(MDP[["A"]], function(a) dims_of(a)[1])  # number of outcomes

  # likelihood model (for a partially observed MDP)
  A = pA = wA = vector("list", Ng)
  for (g in 1:Ng) {
    MDP[["A"]][[g]] = spm_norm(MDP[["A"]][[g]])           # ensure normalised: A
    A[[g]] = if (!is.null(MDP[["a"]])) spm_norm(MDP[["a"]][[g]]) else MDP[["A"]][[g]]
    if (!is.null(MDP[["a"]])) {                       # prior concentration parameters
      pA[[g]] = MDP[["a"]][[g]]                       # for complexity (and novelty)
      wA[[g]] = spm_wnorm(MDP[["a"]][[g]])*(pA[[g]] > 0)
    }
  }

  # transition probabilities (priors)
  sB = rB = pB = wB = vector("list", Nf)
  tr = function(M) t(M)
  for (f in 1:Nf) {
    sB[[f]] = rB[[f]] = array(0, dim(MDP[["B"]][[f]]))
    for (j in 1:Nu[f]) {
      MDP[["B"]][[f]][, , j] = spm_norm(MDP[["B"]][[f]][, , j])   # controllable transitions
      src = if (!is.null(MDP[["b"]])) MDP[["b"]][[f]][, , j] else MDP[["B"]][[f]][, , j]
      sB[[f]][, , j] = spm_norm(src)
      rB[[f]][, , j] = spm_norm(tr(src))
    }
    if (!is.null(MDP[["b"]])) {
      pB[[f]] = MDP[["b"]][[f]]
      wB[[f]] = spm_wnorm(MDP[["b"]][[f]])*(pB[[f]] > 0)
    }
  }

  # priors over initial hidden states - concentration parameters
  D = pD = wD = vector("list", Nf)
  for (f in 1:Nf) {
    if (!is.null(MDP[["d"]])) {
      D[[f]] = spm_norm(as.vector(MDP[["d"]][[f]]))
    } else if (!is.null(MDP[["D"]])) {
      D[[f]] = spm_norm(as.vector(MDP[["D"]][[f]]))
    } else {
      D[[f]] = spm_norm(rep(1, Ns[f])); MDP[["D"]][[f]] = D[[f]]
    }
    if (!is.null(MDP[["d"]])) {
      pD[[f]] = MDP[["d"]][[f]]
      wD[[f]] = spm_wnorm(as.vector(MDP[["d"]][[f]]))
    }
  }

  # priors over policies - concentration parameters
  if (!is.null(MDP[["e"]])) {
    E = spm_norm(as.vector(MDP[["e"]]))
  } else if (!is.null(MDP[["E"]])) {
    E = spm_norm(as.vector(MDP[["E"]]))
  } else {
    E = spm_norm(rep(1, Np))
  }
  qE = spm_log(E)
  pE = if (!is.null(MDP[["e"]])) MDP[["e"]] else NULL

  # prior preferences (log probabilities): C
  C = pC = vector("list", Ng)
  for (g in 1:Ng) {
    if (!is.null(MDP[["c"]])) {
      C[[g]] = spm_psi(as.matrix(MDP[["c"]][[g]]) + 1/32)
      pC[[g]] = as.matrix(MDP[["c"]][[g]])
    } else if (!is.null(MDP[["C"]])) {
      C[[g]] = as.matrix(MDP[["C"]][[g]])
    } else {
      C[[g]] = matrix(0, No[g], 1)
    }
    # assume time-invariant preferences, if unspecified
    if (ncol(C[[g]]) == 1) {
      C[[g]] = matrix(C[[g]], No[g], T)
      if (!is.null(MDP[["c"]])) {
        MDP[["c"]][[g]] = matrix(MDP[["c"]][[g]], No[g], T)
        pC[[g]] = matrix(pC[[g]], No[g], T)
      }
    }
    C[[g]] = spm_log(spm_softmax(C[[g]]))
  }

  # horizon (number of time points covered by the policies)
  S  = dim(V)[1] + 1
  Tm = max(T, S)

  # initialise posterior expectations of hidden states
  xn = vn = x = X = vector("list", Nf)
  for (f in 1:Nf) {
    xn[[f]] = array(0, c(Ni, Ns[f], Tm, Tm, Np))
    xn[[f]][, , 1, 1, ] = 1/Ns[f]
    vn[[f]] = array(0, c(Ni, Ns[f], Tm, Tm, Np))
    x[[f]]  = array(1/Ns[f], c(Ns[f], Tm, Np))
    X[[f]]  = matrix(0, Ns[f], Tm); X[[f]][, 1] = D[[f]]
    for (k in 1:Np) x[[f]][, 1, k] = D[[f]]
  }

  # initialise posteriors over policies and action
  P  = array(0, c(Nu, max(T - 1, 0)))
  un = matrix(0, Np, if (Np > 1) Ni*T else 1)
  u  = matrix(0, Np, T)
  wn = numeric(0)

  # if there is only one policy
  if (Np == 1) u = matrix(1, Np, T)

  # if states have not been specified set to 0
  s = matrix(0, Nf, T)
  if (!is.null(MDP[["s"]]) && length(MDP[["s"]])) {
    i = which(MDP[["s"]] != 0); i = i[i <= length(s)]
    s[i] = MDP[["s"]][i]
  }
  MDP[["s"]] = s

  # if outcomes have not been specified set to 0
  o = matrix(0, Ng, T)
  if (!is.null(MDP[["o"]]) && length(MDP[["o"]])) {
    i = which(MDP[["o"]] != 0); i = i[i <= length(o)]
    o[i] = MDP[["o"]][i]
  }
  MDP[["o"]] = o

  # actions specified for some time points (used e.g. for model inversion)
  u_given = MDP[["u"]]
  MDP[["u"]] = matrix(0, Nf, max(T - 1, 0))
  if (!is.null(u_given) && length(u_given)) {
    u_given = matrix(u_given, nrow = Nf)
    nu = min(ncol(u_given), ncol(MDP[["u"]]))
    if (nu > 0) MDP[["u"]][, 1:nu] = u_given[, 1:nu]
  }
  n_u_given = if (!is.null(u_given) && length(u_given)) ncol(u_given) else 0

  # (indices of) plausible (allowable) policies
  p = 1:Np

  # expected rate parameter (precision of posterior over policies)
  qb = beta                                  # initialise rate parameters
  w  = 1/qb                                  # posterior precision (policy)

  # outcome generating model (single agent: only "this model" or none)
  if (is.null(MDP[["n"]])) MDP[["n"]] = matrix(0, Ng, T)
  MDP[["n"]] = matrix(MDP[["n"]], nrow = Ng, ncol = T)

  O  = vector("list", Ng*T); dim(O) = c(Ng, T)
  L  = vector("list", T)
  F_ = matrix(0, Np, T); G_ = matrix(0, Np, T); H_ = matrix(0, 1, T)
  rt = numeric(T)
  xq = xqq = vector("list", Nf)
  H  = numeric(Nf)
  XVOX = FALSE

  # belief updating over successive time points
  #==========================================================================
  for (t in 1:T) {

    # generate hidden states and outcomes
    #======================================================================
    if (!HMM) {

      # sample state, if not specified
      for (f in 1:Nf) {
        if (MDP[["s"]][f, t] == 0) {
          if (t > 1) {
            ps = MDP[["B"]][[f]][, MDP[["s"]][f, t - 1], MDP[["u"]][f, t - 1]]
          } else {
            ps = spm_norm(MDP[["D"]][[f]])
          }
          MDP[["s"]][f, t] = which(runif(1) < cumsum(ps))[1]
        }
      }

      # posterior predictive density over hidden (external) states
      for (f in 1:Nf) {
        # under selected action (xqq)
        if (t > 1) {
          xqq[[f]] = as.vector(sB[[f]][, , MDP[["u"]][f, t - 1]] %*% X[[f]][, t - 1])
        } else {
          xqq[[f]] = X[[f]][, t]
        }
        # Bayesian model average (xq)
        xq[[f]] = X[[f]][, t]
      }

      # sample outcome, if not specified
      for (g in 1:Ng) {
        if (!MDP[["o"]][g, t]) {
          if (MDP[["n"]][g, t]) {
            # outcome that minimises free energy (i.e., maximises accuracy)
            Fo = spm_dot(spm_log(A[[g]]), xqq)
            po = spm_softmax(Fo*512)
            MDP[["o"]][g, t] = which(runif(1) < cumsum(po))[1]
          } else {
            # or sample from likelihood given hidden state
            po = matrix(MDP[["A"]][[g]], nrow = No[g])[, sum((MDP[["s"]][, t] - 1)*c(1, cumprod(Ns)[-Nf])) + 1]
            MDP[["o"]][g, t] = which(runif(1) < cumsum(po))[1]
          }
        }
      }
    }

    # get probabilistic outcomes from samples
    for (g in 1:Ng) {
      og = numeric(No[g]); og[MDP[["o"]][g, t]] = 1
      O[[g, t]] = og
    }

    # or generate outcomes from a subordinate MDP
    #======================================================================
    if (!is.null(MDP[["link"]])) {

      # use previous inversions (if available) to reproduce outcomes
      if (!is.null(MDP[["mdp"]]) && length(MDP[["mdp"]]) >= t) {
        mdp = MDP[["mdp"]][[t]]
      } else if (t > 1) {
        mdp = spm_MDP_update(MDP[["MDP"]], MDP[["mdp"]][[t - 1]])
      } else {
        mdp = MDP[["MDP"]]
      }

      # priors over states (of subordinate level)
      mdp[["factor"]] = c()
      link = MDP[["link"]]
      for (f in 1:nrow(link)) for (g in 1:ncol(link)) {
        if (!is.null(link[[f, g]])) {
          # subordinate state has hierarchical constraints
          mdp[["factor"]] = c(mdp[["factor"]], f)

          # empirical priors over initial states
          O[[g, t]]   = as.vector(spm_dot(A[[g]], xq))
          mdp[["D"]][[f]]  = as.vector(link[[f, g]] %*% O[[g, t]])

          # hidden state for lower level is the outcome
          if (is.null(mdp[["s"]]) || nrow(as.matrix(mdp[["s"]])) < f || length(mdp[["s"]]) == 0) {
            ps = link[[f, g]][, MDP[["o"]][g, t]]
            if (is.null(mdp[["s"]])) mdp[["s"]] = matrix(0, length(mdp[["B"]]), 1)
            mdp[["s"]] = matrix(mdp[["s"]], nrow = length(mdp[["B"]]))
            mdp[["s"]][f, 1] = which(ps != 0)[1]
          }
        }
      }

      # empirical prior preferences
      if (!is.null(MDP[["linkC"]])) {
        for (f in 1:nrow(MDP[["linkC"]])) for (g in 1:ncol(MDP[["linkC"]])) {
          if (!is.null(MDP[["linkC"]][[f, g]])) {
            O[[g, t]]  = as.vector(spm_dot(A[[g]], xq))
            mdp[["C"]][[f]] = spm_log(MDP[["linkC"]][[f, g]] %*% O[[g, t]])
          }
        }
      }

      # empirical priors over policies
      if (!is.null(MDP[["linkE"]])) {
        for (g in seq_along(MDP[["linkE"]])) {
          if (!is.null(MDP[["linkE"]][[g]])) {
            O[[g, t]] = as.vector(spm_dot(A[[g]], xq))
            mdp[["E"]]     = as.vector(MDP[["linkE"]][[g]] %*% O[[g, t]])
          }
        }
      }

      # infer hidden states at lower level (outcomes at this level)
      if (is.null(MDP[["mdp"]])) MDP[["mdp"]] = list()
      MDP[["mdp"]][[t]] = spm_MDP_VB_X_tutorial(mdp)

      # get inferred outcomes from subordinate MDP
      for (f in 1:nrow(link)) for (g in 1:ncol(link)) {
        if (!is.null(link[[f, g]]))
          O[[g, t]] = as.vector(t(link[[f, g]]) %*% MDP[["mdp"]][[t]][["X"]][[f]][, 1])
      }

      # if hierarchical preferences, these contribute to outcomes ...
      if (!is.null(MDP[["linkC"]])) {
        for (f in 1:nrow(MDP[["linkC"]])) for (g in 1:ncol(MDP[["linkC"]])) {
          if (!is.null(MDP[["linkC"]][[f, g]])) {
            lo  = MDP[["mdp"]][[t]]
            Cf  = as.matrix(lo[["C"]][[f]])
            ind = matrix(0, nrow(Cf), ncol(Cf))
            ind[cbind(lo[["o"]][f, ], seq_along(lo[["o"]][f, ]))] = 1
            O[[g, t]] = spm_softmax(spm_log(O[[g, t]]) +
                                      as.vector(t(MDP[["linkC"]][[f, g]]) %*% rowSums(ind*Cf)))
          }
        }
      }

      # ... and the same for policies
      if (!is.null(MDP[["linkE"]])) {
        for (g in seq_along(MDP[["linkE"]])) {
          if (!is.null(MDP[["linkE"]][[g]])) {
            Rl = MDP[["mdp"]][[t]][["R"]]
            O[[g, t]] = spm_softmax(spm_log(O[[g, t]]) +
                                      spm_log(as.vector(t(MDP[["linkE"]][[g]]) %*% Rl[, ncol(Rl)])))
          }
        }
      }
    } # end of hierarchical mode (link)

    # Likelihood of hidden states
    #======================================================================
    L[[t]] = 1
    for (g in 1:Ng) L[[t]] = L[[t]]*spm_dot(A[[g]], O[[g, t]])

    # Variational updates (skip to t = T in HMM mode)
    #======================================================================
    if (!HMM || T == t) {

      # eliminate unlikely policies
      if (is.null(MDP[["U"]]) && t > 1) {
        Fp = log(u[p, t - 1])
        p  = p[(Fp - max(Fp)) > -zeta]
      }

      # processing time and reset
      tstart = proc.time()[["elapsed"]]
      for (f in 1:Nf) x[[f]] = spm_softmax(spm_log(x[[f]])/erp)

      # Variational updates (hidden states) under sequential policies
      #==================================================================
      R = if (!is.null(MDP[["U"]])) t else S
      Fk = numeric(Np)
      Gk = numeric(Np)
      for (k in p) {                       # loop over plausible policies
        dF = 1                             # reset criterion for this policy
        for (i in 1:Ni) {                  # iterate belief updates
          Fk[k] = 0                        # reset free energy for this policy
          for (j in 1:S) {                 # loop over future time points

            # current posterior over outcome factors
            if (j <= t) for (f in 1:Nf) xq[[f]] = x[[f]][, j, k]

            for (f in 1:Nf) {

              # hidden states for this time and policy
              sx = x[[f]][, j, k]
              qL = numeric(Ns[f])
              v  = numeric(Ns[f])

              # evaluate free energy and gradients (v = dFdx)
              if (dF > exp(-8) || i > 4) {

                # marginal likelihood over outcome factors
                if (j <= t) {
                  qL = spm_dot(L[[j]], xq, f)
                  qL = spm_log(as.vector(qL))
                }

                # entropy
                qx = spm_log(sx)

                # empirical priors (forward messages)
                if (j < 2) {
                  px = spm_log(D[[f]])
                  v  = v + px + qL - qx
                } else {
                  px = spm_log(as.vector(sB[[f]][, , V[j - 1, k, f]] %*% x[[f]][, j - 1, k]))
                  v  = v + px + qL - qx
                }

                # empirical priors (backward messages)
                if (j < R) {
                  px = spm_log(as.vector(rB[[f]][, , V[j, k, f]] %*% x[[f]][, j + 1, k]))
                  v  = v + px + qL - qx
                }

                # (negative) free energy
                if (j == 1 || j == S) {
                  Fk[k] = Fk[k] + sum(sx*0.5*v)
                } else {
                  Fk[k] = Fk[k] + sum(sx*(0.5*v - (Nf - 1)*qL/Nf))
                }

                # update
                v  = v - sum(v)/length(v)
                sx = spm_softmax(qx + v/tau)

              } else {
                Fk[k] = Gk[k]
              }

              # store update neuronal activity
              x[[f]][, j, k]       = sx
              xq[[f]]              = sx
              xn[[f]][i, , j, t, k] = sx
              vn[[f]][i, , j, t, k] = v
            }
          }

          # convergence
          if (i > 1) dF = Fk[k] - Gk[k]
          Gk = Fk
        }
      }

      # accumulate expected free energy of policies (Q)
      #==================================================================
      pu = 1                               # empirical prior
      qu = 1                               # posterior
      Q  = numeric(Np)                     # expected free energy
      if (Np > 1) {
        for (k in p) {

          # Bayesian surprise about initial conditions
          if (!is.null(MDP[["d"]])) for (f in 1:Nf) Q[k] = Q[k] - sum(wD[[f]]*x[[f]][, 1, k])

          for (j in t:S) {

            # get expected states for this policy and time
            for (f in 1:Nf) xq[[f]] = x[[f]][, j, k]

            # (negative) expected free energy
            #==========================================================

            # Bayesian surprise about states
            Q[k] = Q[k] + spm_MDP_G(A, xq)

            for (g in 1:Ng) {
              # prior preferences about outcomes
              qo   = as.vector(spm_dot(A[[g]], xq))
              Q[k] = Q[k] + sum(qo*C[[g]][, j])

              # Bayesian surprise about parameters
              if (!is.null(MDP[["a"]])) Q[k] = Q[k] - spm_dot(wA[[g]], c(list(qo), xq))
            }
            if (!is.null(MDP[["b"]])) {
              for (f in 1:Nf) {
                # (as in Matlab: indexes B by the policy number k)
                if (j < S && k <= dim(wB[[f]])[3])
                  Q[k] = Q[k] - spm_dot(wB[[f]][, , k], list(xq[[f]], x[[f]][, j + 1, k]))
              }
            }
          }
        }

        # variational updates - policies and precision
        #==============================================================

        # previous expected precision
        if (t > 1) w[t] = w[t - 1]
        for (i in 1:Ni) {

          # posterior and prior beliefs about policies
          qu = spm_softmax(qE[p] + w[t]*Q[p] + Fk[p])
          pu = spm_softmax(qE[p] + w[t]*Q[p])

          # precision (w) with free energy gradients (v = -dF/dw)
          if (OPTIONS[["gamma"]]) {
            w[t] = 1/beta
          } else {
            eg   = sum((qu - pu)*Q[p])
            dFdg = qb - beta + eg
            qb   = qb - dFdg/2
            w[t] = 1/qb
          }

          # simulated dopamine responses (expected precision)
          n = (t - 1)*Ni + i
          wn[n]     = w[t]
          un[p, n]  = qu
          u[p, t]   = qu
        }
      } # end of loop over multiple policies

      # Bayesian model averaging of hidden states (over policies)
      for (f in 1:Nf) for (i in 1:S)
        X[[f]][, i] = matrix(x[[f]][, i, ], Ns[f], Np) %*% u[, t]

      # processing (i.e., reaction) time
      rt[t] = proc.time()[["elapsed"]] - tstart

      # record (negative) free energies
      F_[, t] = Fk
      G_[, t] = Q
      H_[1, t] = sum(qu*F_[p, t]) - sum(qu*(spm_log(qu) - spm_log(pu)))

      # check for residual uncertainty (in hierarchical schemes)
      if (!is.null(MDP[["factor"]])) {
        for (f in MDP[["factor"]]) {
          qx   = X[[f]][, 1]
          H[f] = sum(qx*spm_log(qx))
        }
        # break if there is no further uncertainty to resolve
        if (sum(H) > -chi) T = t
      }

      # action selection
      #==================================================================
      if (t < T) {

        # marginal posterior over action (for each factor)
        Pu = array(0, Nu)
        for (i in 1:Np) {
          sub = matrix(V[t, i, ], nrow = 1)
          Pu[sub] = Pu[sub] + u[i, t]
        }

        # action selection (softmax function of action potential)
        Pu[] = spm_softmax(alpha*log(as.vector(Pu)))
        P[(t - 1)*prod(Nu) + seq_len(prod(Nu))] = as.vector(Pu)

        # next action - sampled from marginal posterior (unless given)
        if (n_u_given < t) {
          ind = which(runif(1) < cumsum(as.vector(Pu)))[1]
          MDP[["u"]][, t] = spm_ind2sub(Nu, ind)
        }

        # update policy and states for moving policies
        if (!is.null(MDP[["U"]])) {
          for (f in 1:Nf) V[t, , f] = MDP[["u"]][f, t]
          if ((t + 1) < T) V[t + 1, , ] = MDP[["U"]]

          # and re-initialise expectations about hidden states
          for (f in 1:Nf) for (k in 1:Np) x[[f]][, , k] = 1/Ns[f]
        }
      } # end of state and action selection
    } # end of variational updates over time

    # terminate evidence accumulation
    if (t == T) {
      if (T == 1) MDP[["u"]] = matrix(0, Nf, 0)
      if (!HMM) {
        MDP[["o"]] = MDP[["o"]][, 1:T, drop = FALSE]           # outcomes at 1,...,T
        MDP[["s"]] = MDP[["s"]][, 1:T, drop = FALSE]           # states   at 1,...,T
        MDP[["u"]] = MDP[["u"]][, seq_len(T - 1), drop = FALSE]  # actions at 1,...,T - 1
      }
      break
    }
  } # end of loop over time

  # learning - accumulate concentration parameters
  #==========================================================================
  for (t in 1:T) {

    # mapping from hidden states to outcomes: a
    if (!is.null(MDP[["a"]])) {
      for (g in 1:Ng) {
        da = O[[g, t]]
        for (f in 1:Nf) da = spm_cross(da, X[[f]][, t])
        da = array(da, dims_of(MDP[["a"]][[g]]))*(MDP[["a"]][[g]] > 0)
        MDP[["a"]][[g]] = (MDP[["a"]][[g]] - MDP[["a_0"]][[g]])*(1 - omega) + MDP[["a_0"]][[g]] + da*eta
      }
    }

    # mapping from hidden states to hidden states: b(u)
    if (!is.null(MDP[["b"]]) && t > 1) {
      for (f in 1:Nf) {
        for (k in 1:Np) {
          vv = V[t - 1, k, f]
          db = u[k, t]*outer(x[[f]][, t, k], x[[f]][, t - 1, k])
          db = db*(MDP[["b"]][[f]][, , vv] > 0)
          MDP[["b"]][[f]][, , vv] = (MDP[["b"]][[f]][, , vv] - MDP[["b_0"]][[f]][, , vv])*(1 - omega) +
                                MDP[["b_0"]][[f]][, , vv] + db*eta
        }
      }
    }

    # accumulation of prior preferences: (c)
    if (!is.null(MDP[["c"]])) {
      for (g in 1:Ng) {
        dc = O[[g, t]]
        cg = as.matrix(MDP[["c"]][[g]]); c0 = matrix(MDP[["c_0"]][[g]], nrow = nrow(cg), ncol = ncol(cg))
        if (ncol(cg) > 1) {
          dc = dc*(cg[, t] > 0)
          cg[, t] = (cg[, t] - c0[, t])*(1 - omega) + c0[, t] + dc*eta
        } else {
          dc = dc*(cg > 0)
          cg = (cg - c0)*(1 - omega) + c0 + dc*eta
        }
        MDP[["c"]][[g]] = cg
      }
    }
  }

  # initial hidden states
  if (!is.null(MDP[["d"]])) {
    for (f in 1:Nf) {
      dd = as.vector(MDP[["d"]][[f]]); d0 = as.vector(MDP[["d_0"]][[f]])
      i  = dd > 0
      dd[i] = (dd[i] - d0[i])*(1 - omega) + d0[i] + X[[f]][i, 1]*eta
      MDP[["d"]][[f]] = dd
    }
  }

  # policies
  if (!is.null(MDP[["e"]])) {
    MDP[["e"]] = (as.vector(MDP[["e"]]) - as.vector(MDP[["e_0"]]))*(1 - omega) + as.vector(MDP[["e_0"]]) + eta*u[, T]
  }

  # (negative) free energy of parameters (complexity): outcome specific
  for (g in 1:Ng) {
    if (!is.null(MDP[["a"]])) MDP[["Fa"]][g] = -spm_KL_dir(MDP[["a"]][[g]], pA[[g]])
    if (!is.null(MDP[["c"]])) MDP[["Fc"]][g] = -spm_KL_dir(MDP[["c"]][[g]], pC[[g]])
  }

  # (negative) free energy of parameters: state specific
  for (f in 1:Nf) {
    if (!is.null(MDP[["b"]])) MDP[["Fb"]][f] = -spm_KL_dir(MDP[["b"]][[f]], pB[[f]])
    if (!is.null(MDP[["d"]])) MDP[["Fd"]][f] = -spm_KL_dir(MDP[["d"]][[f]], pD[[f]])
  }

  # (negative) free energy of parameters: policy specific
  if (!is.null(MDP[["e"]])) MDP[["Fe"]] = -spm_KL_dir(MDP[["e"]], pE)

  # simulated dopamine (or cholinergic) responses
  if (Np > 1) {
    dn = 8*gradient(wn) + wn/8
  } else {
    dn = numeric(0)
    wn = numeric(0)
  }

  # Bayesian model averaging of expected hidden states over policies
  Xn = Vn = vector("list", Nf)
  for (f in 1:Nf) {
    Xn[[f]] = array(0, c(Ni, Ns[f], T, T))
    Vn[[f]] = array(0, c(Ni, Ns[f], T, T))
    for (i in 1:T) for (k in 1:Np) {
      Xn[[f]][, , , i] = Xn[[f]][, , , i] + xn[[f]][, , 1:T, i, k]*u[k, i]
      Vn[[f]][, , , i] = Vn[[f]][, , , i] + vn[[f]][, , 1:T, i, k]*u[k, i]
    }
  }

  # use penultimate beliefs about moving policies
  if (!is.null(MDP[["U"]])) {
    u  = u[, -T, drop = FALSE]
    if (ncol(un) >= Ni) un = un[, seq_len(ncol(un) - Ni), drop = FALSE]
  }

  # assemble results and place in MDP structure
  MDP[["T"]]  = T                                  # number of belief updates
  MDP[["O"]]  = O[, 1:T, drop = FALSE]             # outcomes
  MDP[["P"]]  = array(P, c(Nu, max(T - 1, 0)))     # probability of action at time 1,...,T - 1
  MDP[["R"]]  = u[, seq_len(min(ncol(u), T)), drop = FALSE]  # conditional expectations over policies
  MDP[["Q"]]  = lapply(x, function(a) a[, 1:S, , drop = FALSE])  # expected states per policy
  MDP[["X"]]  = lapply(X, function(a) a[, 1:S, drop = FALSE])    # Bayesian model averages
  MDP[["C"]]  = C                                  # utility
  MDP[["F"]]  = F_[, 1:T, drop = FALSE]            # (negative) free energies
  MDP[["G"]]  = G_[, 1:T, drop = FALSE]            # (negative) expected free energies
  MDP[["H"]]  = H_[, 1:T, drop = FALSE]            # (negative) total free energy

  MDP[["w"]]  = w                                  # posterior expectations of precision (policy)
  MDP[["vn"]] = Vn                                 # simulated neuronal prediction error
  MDP[["xn"]] = Xn                                 # simulated neuronal encoding of hidden states
  MDP[["un"]] = if (Np > 1) un[, 1:min(ncol(un), Ni*T), drop = FALSE] else un  # neuronal encoding of policies
  MDP[["wn"]] = wn                                 # simulated neuronal encoding of precision
  MDP[["dn"]] = dn                                 # simulated dopamine responses (deconvolved)
  MDP[["rt"]] = rt[1:T]                            # simulated reaction time (seconds)
  MDP
}
