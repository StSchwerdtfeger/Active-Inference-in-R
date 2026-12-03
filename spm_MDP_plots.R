###########################################################################
# spm_MDP_plots.R                                                         #
#                                                                         #
# R translations of the SPM12 / tutorial plotting routines used with      #
# spm_MDP_VB_X_tutorial.R:                                                #
#   spm_MDP_VB_trial()         - spm_MDP_VB_trial.m (single trial)        #
#   spm_MDP_VB_LFP()           - spm_MDP_VB_LFP.m (neuronal responses)    #
#   spm_MDP_VB_game_tutorial() - spm_MDP_VB_game_tutorial.m (trials)      #
#   spm_MDP_VB_ERP_tutorial()  - spm_MDP_VB_ERP_tutorial.m (hierarch.)    #
# and of the SPM helpers they use (spm_conv, spm_wft, spm_iwft, spm_cat). #
#                                                                         #
# These are STRIPPED-DOWN versions: they contain only what the tutorial   #
# scripts need to reproduce the figures of the paper.                     #
#                                                                         #
# Original Matlab code: Karl Friston (SPM12); tutorial versions by Ryan   #
# Smith, Karl J. Friston, Christopher J. Whyte                            #
# R CONVERSION: Steffen Schwerdtfeger                                     #
#                                                                         #
# Needs spm_MDP_VB_X_tutorial.R (for is_mdp_list, gradient, spm_softmax). #
###########################################################################

# MATLAB colour scheme used in the SPM figures
matlab_gray  = gray(seq(0, 1, length.out = 64))          # colormap gray(64)
matlab_lines = c("#0000FF", "#008000", "#FF0000", "#00BFBF",
                 "#BF00BF", "#BFBF00", "#404040")         # line colour order

# Matlab-like image display with the gray colormap: low values black, high
# values white, row 1 at the top (axis ij) unless flip = FALSE (axis xy).
#   zlim = NULL      -> automatic colour scaling (Matlab imagesc)
#   zlim = c(lo, hi) -> fixed scaling (Matlab image(64*(1 - X)) == zlim c(0,1))
imagesc = function(M, x = NULL, y = NULL, zlim = NULL, flip = TRUE,
                   main = "", xlab = "", ylab = "", ylabels = NULL,
                   xticks = NULL, xticklabels = TRUE){
  M  = as.matrix(M)
  nr = nrow(M); nc = ncol(M)
  if (is.null(x)) x = 1:nc
  if (is.null(y)) y = 1:nr
  if (is.null(zlim)) {
    zlim = range(M, finite = TRUE)
    if (diff(zlim) == 0) zlim = zlim + c(-1, 1)*max(1e-8, abs(zlim[1]))
  }
  M  = pmin(pmax(M, zlim[1]), zlim[2])                    # clamp like Matlab
  dx = if (nc > 1) diff(range(x))/(nc - 1) else 1
  dy = if (nr > 1) diff(range(y))/(nr - 1) else 1
  zz = if (flip) t(M[nr:1, , drop = FALSE]) else t(M)
  image(x, y, zz, col = matlab_gray, zlim = zlim, axes = FALSE, useRaster = TRUE,
        main = main, xlab = xlab, ylab = ylab,
        xlim = range(x) + c(-.5, .5)*dx, ylim = range(y) + c(-.5, .5)*dy)
  box()
  if (is.null(xticks)) xticks = x
  axis(1, at = xticks, labels = if (isTRUE(xticklabels)) xticks else xticklabels, cex.axis = .8)
  if (!is.null(ylabels)) {
    at = if (flip) max(y) + min(y) - y else y
    axis(2, at = at, labels = ylabels, las = 1, cex.axis = .8)
  }
  invisible(list(nr = nr, ymin = min(y), ymax = max(y), flip = flip))
}

# Avoid "figure margins too large" on small devices (e.g. the RStudio plot
# pane): if the device is smaller than the size a figure was designed for
# (width x height in inches), scale the margin lines and text down.
fit_margins = function(width, height){
  s = min(1, dev.size("in")/c(width, height))
  if (s < 1) par(mex = max(s, .35), cex = par("cex")*max(s, .6))
  invisible(s)
}

# Open a separate window large enough for a figure (in RStudio this is an
# external window instead of the small plot pane).
open_figure = function(width, height, title = "R figure"){
  if (interactive()) dev.new(width = width, height = height, noRStudioGD = TRUE,
                             title = title)
}

# Points in imagesc coordinates (row 1 at the top)
mark_points = function(rows, cols = seq_along(rows), nr, col = "cyan", cex = 1.6){
  points(cols, nr - rows + 1, pch = 19, col = col, cex = cex)
}

# Gaussian convolution along rows (sx) and columns (sy) of a matrix, with
# reflected edges; sx, sy are kernel FWHM in bins (Matlab: spm_conv).
spm_conv = function(X, sx, sy = sx){
  X  = as.matrix(X)
  lx = nrow(X); ly = ncol(X)
  kern = function(s, l){
    s = abs(s)/sqrt(8*log(2)) + .Machine$double.eps
    E = min(trunc(6*s), l)
    k = exp(-(-E:E)^2/(2*s^2))
    list(E = E, k = k/sum(k))
  }
  smooth = function(u, K){
    E = K$E; l = length(u)
    if (E == 0) return(u*K$k)
    v = c(rev(u[1:E]), u, rev(u[(1:E) + l - E]))
    sapply(1:l, function(i) sum(v[i:(i + 2*E)]*K$k))
  }
  if (lx > 1) { K = kern(sx, lx); for (i in 1:ly) X[,i] = smooth(X[,i], K) }
  if (ly > 1) { K = kern(sy, ly); for (i in 1:lx) X[i,] = smooth(X[i,], K) }
  X
}

# Windowed Fourier wavelet transform (Matlab: spm_wft)
# s: time x channels; k: frequencies (cycles per window); n: window length
# returns complex array: frequencies x time x channels
spm_wft = function(s, k, n){
  s = as.matrix(s)
  TT = nrow(s); N = ncol(s); n = round(n)
  h = 0.5*(1 - cos(2*pi*(1:n)/(n + 1)))
  h = h/sum(h)
  C = array(0+0i, c(length(k), TT, N))
  for (i in seq_along(k)){
    # NOTE: spm_wft.m writes exp(-1j*...)' -- the ' is the conjugate
    # transpose in Matlab, so the kernel actually used is exp(+1j*...)
    W = exp(1i*(2*pi*k[i]*(0:(TT - 1))/n))
    for (j in 1:N){
      y = s[,j]*W
      w = complex(TT + n - 1)                      # full convolution
      for (p in 1:n) w[p:(p + TT - 1)] = w[p:(p + TT - 1)] + y*h[p]
      C[i,,j] = w[(1:TT) + n/2]
    }
  }
  C
}

# Inverse windowed Fourier wavelet transform (Matlab: spm_iwft)
# C: frequencies x time (complex)
spm_iwft = function(C, k, n){
  C = matrix(C, nrow = length(k))
  N = ncol(C)
  s = numeric(N)
  for (i in seq_along(k)){
    W = exp(-1i*(2*pi*k[i]*(0:(N - 1))/n))
    s = s + Re(W*Conj(C[i,]))
  }
  s
}


# Block matrix from a list-matrix of matrices (Matlab: spm_cat): blocks in
# the same row are joined side by side, block rows are stacked.
spm_cat = function(x){
  if (!is.list(x)) return(x)
  dx = dim(x); if (is.null(dx)) dx = c(length(x), 1)
  x = lapply(x, function(b) if (is.list(b)) spm_cat(b) else as.matrix(b))
  dim(x) = dx
  do.call(rbind, lapply(1:dx[1], function(i) do.call(cbind, x[i, ])))
}

# y-limits as SPM's "spm_axis tight": data range padded by 1/16 of the range
tight_ylim = function(y){
  r = range(y, finite = TRUE)
  if (diff(r) < 1e-12) r + c(-1, 1) else r + c(-1, 1)*diff(r)/16
}

# Equivalent of spm_MDP_VB_trial(MDP,gf,gg): beliefs about hidden states,
# actions, allowable policies, policy posteriors, outcomes/preferences and
# expected precision for a single trial.
# gf: factors to plot (default: first 3), gg: outcome modalities (first 3)
spm_MDP_VB_trial = function(MDP, gf = NULL, gg = NULL){
  if (is_mdp_list(MDP)) MDP = MDP[[1]]
  X  = MDP$X;  Nf = length(MDP[["B"]])
  C  = MDP$C;  Ng = length(MDP[["A"]])
  lb = MDP$label
  Tn = ncol(X[[1]])
  Nuf = sapply(MDP[["B"]], function(b) dim(b)[3])
  Nu  = which(Nuf > 1)
  if (is.null(gf)) gf = 1:min(Nf, 3)
  if (is.null(gg)) gg = 1:min(Ng, 3)
  nf = length(gf); ng = length(gg); Np = length(Nu)
  
  # Matlab subplot grid: left column = states (top third), policies (middle
  # third), outcomes (bottom third); right column = actions (top third),
  # posterior probability over policies (subplot(3,2,4)), precision (3,2,6)
  gcd2 = function(a, b) if (b == 0) a else gcd2(b, a %% b)
  lcm2 = function(a, b) a*b/gcd2(a, b)
  K   = Reduce(lcm2, c(nf, ng, max(Np, 1)))
  lay = matrix(0, 3*K, 2); id = 0
  for (f in 1:nf){ id = id + 1; lay[(f - 1)*(K/nf) + 1:(K/nf), 1] = id }
  for (f in seq_len(Np)){ id = id + 1; lay[(f - 1)*(K/Np) + 1:(K/Np), 2] = id
                          id = id + 1; lay[K + (f - 1)*(K/Np) + 1:(K/Np), 1] = id }
  id = id + 1; lay[K + 1:K, 2] = id
  for (g in 1:ng){ id = id + 1; lay[2*K + (g - 1)*(K/ng) + 1:(K/ng), 1] = id }
  id = id + 1; lay[2*K + 1:K, 2] = id
  op = par(no.readonly = TRUE); on.exit(par(op))
  layout(lay)
  par(mar = c(1.6, 9, 2, 1), mgp = c(1.6, .5, 0), cex.main = 1)
  fit_margins(10, 11)
  
  # labels: at most 8 tick labels (as in Matlab)
  lab8 = function(l){ i = if (length(l) > 8) round(seq(1, length(l), length.out = 8)) else seq_along(l); list(i = i, l = l[i]) }
  
  # posterior beliefs about hidden states (true states as red dots)
  for (f in 1:nf){
    Xf = X[[gf[f]]]
    L8 = lab8(lb$name[[gf[f]]])
    nr = nrow(Xf)
    imagesc(1 - Xf, zlim = c(0, 1), xticklabels = FALSE,
            main = if (f < 2) paste("Hidden states -", lb$factor[[gf[f]]]) else lb$factor[[gf[f]]])
    axis(2, at = nr - L8$i + 1, labels = L8$l, las = 1, cex.axis = .8)
    if (!is.null(MDP$s)) mark_points(MDP$s[gf[f], ], nr = nr, col = "red", cex = .9)
  }
  
  # posterior beliefs about control states and allowable policies
  for (f in seq_len(Np)){
    # marginal over the controllable factor (Matlab: sum over other dims)
    P  = array(MDP$P, c(Nuf, max(Tn - 1, 1)))
    P  = apply(P, c(Nu[f], Nf + 1), sum)
    L8 = lab8(lb$action[[Nu[f]]])
    nr = nrow(P)
    imagesc(1 - P, zlim = c(0, 1), xticks = 1:Tn, xticklabels = FALSE,
            main = if (f < 2) paste("Action -", lb$factor[[Nu[f]]]) else lb$factor[[Nu[f]]])
    axis(2, at = nr - L8$i + 1, labels = L8$l, las = 1, cex.axis = .8)
    if (!is.null(MDP$u) && length(MDP$u)) mark_points(MDP$u[Nu[f], ], nr = nr)
    
    imagesc(t(matrix(MDP$V[, , Nu[f]], nrow = dim(MDP$V)[1])), ylab = "policy",
            xticks = seq_len(Tn - 1), xticklabels = if (f < Np) FALSE else TRUE,
            main = if (f < 2) paste("Allowable policies -", lb$factor[[Nu[f]]]) else lb$factor[[Nu[f]]])
  }
  
  # expectations over policies
  par(mar = c(3.2, 4, 2, 1))
  if (!is.null(MDP$un)) {
    un = as.matrix(MDP$un)
    imagesc(1 - un, zlim = c(0, 1), main = "Posterior probability",
            xlab = "updates", ylab = "policy", xticks = pretty(c(1, ncol(un))))
    axis(2, at = 1:nrow(un), labels = nrow(un):1, las = 1, cex.axis = .8)
  } else plot.new()
  
  # sample (observation) and preferences
  par(mar = c(1.6, 9, 2, 1))
  for (g in 1:ng){
    if (g == ng) par(mar = c(3.2, 9, 2, 1))
    cg = as.matrix(C[[gg[g]]])
    if (ncol(cg) < ncol(MDP$o)) cg = matrix(cg[, 1], nrow(cg), ncol(MDP$o))
    L8 = lab8(lb$outcome[[gg[g]]])
    nr = nrow(cg)
    imagesc(1 - cg, xlab = if (g == ng) "time" else "", xticks = 1:Tn,
            xticklabels = if (g == ng) TRUE else FALSE,
            main = if (g < 2) paste("Outcomes and preferences -", lb$modality[[gg[g]]]) else lb$modality[[gg[g]]])
    axis(2, at = nr - L8$i + 1, labels = L8$l, las = 1, cex.axis = .8)
    mark_points(MDP$o[gg[g], ], nr = nr)
  }
  
  # expected precision
  par(mar = c(3.2, 4, 2, 1))
  if (length(MDP$dn) > 0 && length(MDP$wn) > 0){
    dn = as.matrix(MDP$dn); wn = as.numeric(MDP$wn); n = nrow(dn)
    plot(NULL, xlim = c(.45, n + .55), ylim = tight_ylim(c(dn, wn, 0)),
         main = "Expected precision (dopamine)", xlab = "updates", ylab = "precision",
         bty = "n", xaxs = "i", cex.axis = .8)
    if (ncol(dn) > 1) matlines(dn, col = "red", lty = 3)
    else rect(1:n - .55, 0, 1:n + .55, dn, col = "black", border = NA)
    lines(1:n, wn, col = "cyan", lwd = 2)
  } else plot.new()
}

# Equivalent of spm_MDP_VB_LFP(MDP,UNITS,f,SPECTRAL) for a single trial:
# simulated unit responses, firing rates, time-frequency response, local
# field potentials, spike raster and dopamine responses for factor f.
#   UNITS: 2 x n matrix of (state; time point) pairs; NULL = all units
#   SPECTRAL = TRUE replaces the unit-response image with spectral responses
# Returns (invisibly) the computed signals.
spm_MDP_VB_LFP = function(MDP, UNITS = NULL, f = 1, SPECTRAL = FALSE){
  if (is_mdp_list(MDP)) MDP = MDP[[1]]
  xn = MDP$xn[[f]]                     # iterations x states x tau x t
  Ne = dim(xn)[4]                      # number of epochs
  Nx = dim(MDP[["B"]][[f]])[1]              # number of states
  Nb = dim(xn)[1]                      # number of time bins per epoch

  # units to plot
  ALL = rbind(rep(1:Nx, Ne), rep(1:Ne, each = Nx))
  if (ncol(ALL) > 512) ALL = ALL[, round(seq(1, ncol(ALL), length.out = 512))]
  if (is.null(UNITS)) UNITS = ALL
  ii = 1:ncol(ALL)

  # firing rates: time x units (all units: z, selected units: v)
  rates = function(U){
    out = matrix(0, Nb*Ne, ncol(U))
    for (j in 1:ncol(U)) for (k in 1:Ne) out[(k - 1)*Nb + 1:Nb, j] = xn[, U[1,j], U[2,j], k]
    out
  }
  z   = rates(ALL)
  v   = rates(UNITS)
  str = sprintf("%s: t=%i", MDP$label$name[[f]][ALL[1,]], ALL[2,])
  dn  = rowMeans(as.matrix(MDP$dn))

  # phase amplitude coupling
  dt = 1/64                            # time bin (seconds)
  tt = (1:(Nb*Ne))*dt                  # time (seconds)
  Hz = 4:32                            # frequency range
  n  = 1/(4*dt)                        # window length
  w  = Hz*(dt*n)                       # cycles per window

  # bandpass filter log rates between 8 and 32 Hz: local field potential
  cc = 1/32
  x  = log(z + cc)
  u  = log(v + cc)
  x  = spm_conv(x, 2, 0) - spm_conv(x, 16, 0)
  u  = spm_conv(u, 2, 0) - spm_conv(u, 16, 0)

  # time frequency analysis and theta phase
  wft = spm_wft(x, w, n)
  csd = apply(Mod(wft), c(1, 2), sum)
  lfp = rowSums(x)
  phi = spm_iwft(apply(wft[1,,,drop = FALSE], 2, sum), w[1], n)
  lfp = 4*lfp/sd(lfp) + 16
  phi = 4*phi/sd(phi) + 16

  # plots (3 x 2 grid, square panels)
  op = par(no.readonly = TRUE); on.exit(par(op))
  par(mfrow = c(3, 2), pty = "s", mar = c(3.2, 8.5, 2.5, 1), mgp = c(1.8, .5, 0),
      cex.main = 1.3)
  fit_margins(9, 12)                   # shrink margins on small devices
  xt   = (1:Ne)*Nb*dt                   # grid lines at the end of each epoch
  vgrd = function() abline(v = xt, col = "grey70", lty = 3)
  ylab_units = if (length(str) < 16) str else NULL

  # 1: simulated firing rates (or spectral responses)
  if (!SPECTRAL){
    imagesc(t(1 - z), x = tt, y = ii, zlim = c(0, 1), main = MDP$label$factor[[f]],
            xlab = "time (sec)", ylabels = ylab_units, xticks = xt, xticklabels = TRUE)
    vgrd(); if (length(str) < 16) abline(h = ii, col = "grey70", lty = 3)
  } else {
    csdu = apply(Mod(wft), c(1, 3), sum)
    matplot(Hz, log(csdu), type = "l", lty = 1, col = matlab_lines, bty = "n",
            main = "Spectral response", xlab = "frequency (Hz)", ylab = "log power", xaxs = "i")
  }

  # 2: firing rates
  par(mar = c(3.2, 4, 2.5, 1))
  matplot(tt, v, type = "l", lty = 1, col = matlab_lines, main = "Firing rates",
          xlab = "time (sec)", ylab = "response", xaxs = "i", xaxt = "n", bty = "o")
  matlines(tt, z, lty = 3, col = matlab_lines)
  axis(1, at = xt, labels = xt); vgrd(); grid(nx = NA, ny = NULL, col = "grey70")

  # 3: time-frequency response with LFP (dotted) and theta phase (solid)
  imagesc(csd, x = tt, y = Hz, flip = FALSE, main = "Time-frequency response",
          xlab = "time (sec)", ylab = "frequency (Hz)", xticks = xt, xticklabels = TRUE)
  axis(2, cex.axis = .8, las = 1)
  lines(tt, lfp, col = "white", lty = 3, lwd = 1.5)
  lines(tt, phi, col = "white", lwd = 1.5)
  vgrd()

  # 4: local field potentials (axis limits from the selected units)
  matplot(tt, u, type = "n", main = "Local field potentials", xlab = "time (sec)",
          ylab = "response", xaxs = "i", xaxt = "n", bty = "l")
  matlines(tt, x, lty = 3, col = matlab_lines)
  matlines(tt, u, lty = 1, col = matlab_lines)
  axis(1, at = xt, labels = xt); vgrd(); grid(nx = NA, ny = NULL, col = "grey70")

  # 5: simulated rasters (spikes = black)
  if (length(ii) < 129){
    Nr = 16
    R  = kronecker(t(z), matrix(1, Nr, Nr))
    R  = (runif(length(R)) > R*(1 - 1/16))*1
    par(mar = c(3.2, 8.5, 2.5, 1))
    image(seq(min(tt), max(tt), length.out = ncol(R)),
          seq(1, Nx*Ne, length.out = nrow(R)), t(R[nrow(R):1, ]),
          col = c("black", "white"), zlim = c(0, 1), axes = FALSE, useRaster = TRUE,
          main = "Unit firing", xlab = "time (sec)", ylab = "")
    box(); axis(1, at = xt, labels = xt, cex.axis = .8)
    axis(2, at = Nx*Ne + 1 - ii, labels = str, las = 1, cex.axis = .8)
    vgrd(); abline(h = ii, col = "grey70", lty = 3)
  } else plot.new()

  # 6: simulated dopamine responses (positive part, with SPM's display jitter)
  par(mar = c(3.2, 4, 2.5, 1))
  dd = dn*(dn > 0)
  dd = dd + (dd + 1/16)*runif(length(dd))/8
  nd = length(dd)
  plot(NULL, xlim = c(.5, nd + .5), ylim = c(0, max(dd)), main = "Dopamine responses",
       xlab = "time (updates)", ylab = "change in precision", xaxs = "i", yaxs = "i",
       bty = "n", cex.axis = .8)
  rect(1:nd - .5, 0, 1:nd + .5, dd, col = "black", border = NA)

  invisible(list(v = v, z = z, x = x, u = u, csd = csd, lfp = lfp, phi = phi))
}


# Equivalent of spm_MDP_VB_game_tutorial(MDP): summary plot for a sequence
# of trials (list of MDPs), with action probabilities, wins/losses and
# performance, simulated ERPs, dopamine responses and context learning.
# Returns (invisibly) a summary of performance:
#   X - expected hidden states (ERPs), R - action probabilities at t = 1,
#   S - hidden states at t = 2, O - win/lose outcomes, p - performance,
#   q - reaction times
spm_MDP_VB_game_tutorial = function(MDP, plot = TRUE){
  if (!is_mdp_list(MDP)) MDP = list(MDP)
  Nf = length(MDP[[1]][["B"]])          # number of hidden state factors
  Ng = length(MDP[[1]][["A"]])          # number of outcome modalities
  Nt = length(MDP)                      # number of trials
  Ne = dim(MDP[[1]][["V"]])[1] + 1      # number of epochs per trial
  Np = dim(MDP[[1]][["V"]])[2] + 1      # number of policies (+1)
  
  x = vector("list", Nf)
  for (f in 1:Nf) {
    blocks = list()
    for (i in 1:Nt) for (k in 1:Ne) {
      # numerical derivative over iterations of the firing rates for all
      # states at all time points tau (Matlab: gradient(xn(:,:,j,k)')')
      blocks[[length(blocks) + 1]] = do.call(cbind, lapply(1:Ne, function(j)
        apply(matrix(MDP[[i]][["xn"]][[f]][, , j, k], nrow = dim(MDP[[i]][["xn"]][[f]])[1]), 2, gradient)))
    }
    x[[f]] = do.call(rbind, blocks)
  }
  s = sapply(MDP, function(M) M[["s"]][, 2])
  o = sapply(MDP, function(M) M[["o"]][2, ])
  act_prob = sapply(MDP, function(M) matrix(M[["P"]], ncol = Ne - 1)[, 1])
  act = sapply(MDP, function(M) M[["u"]][2, 1])
  w = sapply(MDP, function(M) rowMeans(as.matrix(M[["dn"]])))
  
  # assemble context learning
  d = vector("list", Nf)
  for (f in 1:Nf) d[[f]] = sapply(MDP, function(M) {
    Dm = if (!is.null(M[["d"]])) M[["d"]][[f]] else M[["D"]][[f]]
    Dm/sum(Dm) })
  
  # assemble performance
  p = q = numeric(Nt)
  for (i in 1:Nt) {
    for (g in 1:Ng) {
      Ug = spm_softmax(as.matrix(MDP[[i]][["C"]][[g]]))
      for (t in 1:Ne) p[i] = p[i] + log(Ug[MDP[[i]][["o"]][g, t], t])/Ne
    }
    q[i] = sum(MDP[[i]][["rt"]][-1])
  }
  Q = list(X = x, R = act_prob, S = s, O = o, p = p, q = q)
  if (!plot) return(invisible(Q))
  
  op = par(no.readonly = TRUE); on.exit(par(op))
  layout(matrix(c(1, 1, 2, 2, 3, 3, 4, 4, 5, 0), ncol = 1))
  par(mar = c(3, 9, 2, 1), mgp = c(1.8, .5, 0), cex.main = 1.1)
  fit_margins(10, 11)
  cex_pt = if (Nt < 64) 2.4 else 1.6
  
  # Initial states and expected policies (habit in red)
  nr = nrow(act_prob)
  imagesc(1 - act_prob, zlim = c(0, 1), main = "Action selection and action probabilities",
          xlab = "Trial", ylab = "", xticks = pretty(1:Nt), xticklabels = TRUE)
  axis(2, at = nr:1, labels = c("Start", "Hint", "Choose Left", "Choose Right")[1:nr],
       las = 1, cex.axis = .8)
  mtext("Action", side = 2, line = 7.5, cex = .7)
  mark_points(act, nr = nr, col = "blue", cex = cex_pt/1.6)
  if (!is.null(MDP[[1]][["e"]])) {      # habits (if learned): last policy
    E = spm_softmax(sapply(MDP, function(M) as.vector(M[["e"]])))
    lines(1:Nt, nr - Np*(1 - E[nrow(E), ]) + 1, col = "red", lty = 3)
  }
  
  # Performance
  par(mar = c(3, 9, 2, 1))
  j = jj = numeric(Nt)
  for (i in 1:Nt) {
    oi = MDP[[i]][["o"]]
    j[i]  = if (oi[3, 2] == 2) oi[2, 3] - 1 else oi[2, 2] - 1
    jj[i] = if (j[i] == 1) 1 else -2
  }
  yl = tight_ylim(c(p, 0, j, jj))
  plot(NULL, xlim = c(.5, Nt + .5), ylim = yl, main = "Win/Loss and Free energies",
       xlab = "", ylab = "", xaxs = "i", yaxt = "n", bty = "n", cex.axis = .8)
  rect(1:Nt - .4, 0, 1:Nt + .4, p, col = "black", border = NA)
  points(1:Nt, j,  pch = 19, col = "green3", cex = cex_pt/1.6)
  points(1:Nt, jj, pch = 19, col = "black",  cex = cex_pt/1.6)
  axis(2, at = -4:3, labels = c("", "", "", "Free Energy", "", "Loss", "Win", ""), las = 1, cex.axis = .8)
  mtext("Value and Win/Loss", side = 2, line = 7.5, cex = .7)
  
  # State estimation (ERPs)
  cols = c("red", "blue", "green3", "cyan", "magenta", "black")
  allx = do.call(cbind, x)
  plot(NULL, xlim = c(1, nrow(allx)), ylim = tight_ylim(allx), main = "State estimation (ERPs)",
       xlab = "", ylab = "", xaxs = "i", bty = "n", cex.axis = .8)
  mtext("Response", side = 2, line = 2.5, cex = .7)
  for (f in 1:Nf) matlines(x[[f]], lty = 1,
                           col = if (Nf > 1) cols[f] else matlab_lines)
  
  # Precision (dopamine)
  wv = as.vector(w); n = length(wv)
  yl = tight_ylim(c(wv, 0)); yl[1] = 0
  plot(NULL, xlim = c(1, n), ylim = yl, main = "Precision (dopamine)", xlab = "", ylab = "",
       xaxt = "n", xaxs = "i", yaxs = "i", bty = "n", cex.axis = .8)
  mtext("Precision", side = 2, line = 2.5, cex = .7)
  if (Nt > 8) {
    polygon(c(1, 1:n, n), c(0, wv*(wv > 0), 0), col = "black", border = "black")
  } else {
    rect(1:n - .55, 0, 1:n + .55, wv, col = "black", border = NA)
  }
  
  # learning - D
  par(mar = c(2.5, 9, 2, 1))
  for (f in 1) {
    nr = nrow(d[[f]])
    imagesc(1 - d[[f]], zlim = c(0, 1), main = "Context Learning",
            xticks = 1:Nt, xticklabels = TRUE)
    axis(2, at = nr:1, labels = c("Left-Win", "Right-Win")[1:nr], las = 1, cex.axis = .8)
  }
  invisible(Q)
}

# Equivalent of spm_MDP_VB_ERP_tutorial(MDP,FACTOR): hierarchical
# electrophysiological responses. First and second level expectations are
# synchronised, such that first level updating is followed by an epoch of
# second level updating (during which first level expectations are held
# constant). Simulated local field potentials are band-pass filtered
# (log) spike rates.
#   MDP    - hierarchical MDP (single trial or list of trials)
#   FACTOR - hidden factors to plot at the second and first level
#   plot   - draw the figure (unit responses and LFPs for both levels)
# Returns (invisibly) a list with
#   x     - simulated ERPs (high level; time x units)
#   y     - simulated ERPs (low level; time x units)
#   ind   - number of time bins per (synchronised) epoch
#   xx_yy - summed LFPs of both levels
spm_MDP_VB_ERP_tutorial = function(MDP, FACTOR = c(1, 1), plot = TRUE){
  f1 = FACTOR[1]
  f2 = if (length(FACTOR) > 1) FACTOR[2] else 1
  Ms = if (is_mdp_list(MDP)) MDP else list(MDP)
  
  # expectations about hidden states at time tau (cells: epoch x state)
  expectations = function(M, f, tau = 1){
    xn = M[["xn"]][[f]]
    Nx = dim(xn)[2]; Ne = dim(xn)[3]
    x  = vector("list", Ne*Nx); dim(x) = c(Ne, Nx)
    for (k in 1:Ne) for (j in 1:Nx) x[[k, j]] = matrix(xn[, j, tau, k], ncol = 1)
    x
  }
  
  U = V = list()
  for (m in seq_along(Ms)) {
    x  = expectations(Ms[[m]], f1)
    Ne = nrow(x)
    y  = lapply(1:Ne, function(k)
      if (!is.null(Ms[[m]][["mdp"]])) expectations(Ms[[m]][["mdp"]][[k]], f2) else NULL)
    
    # synchronise responses
    u = v = list()
    uu = spm_cat(x[1, , drop = FALSE])
    ind = numeric(Ne)
    for (k in 1:Ne) {
      # low-level
      vb = spm_cat(y[[k]])
      v[[length(v) + 1]] = vb
      last_u = if (k > 1) u[[length(u)]][nrow(u[[length(u)]]), ] else uu[1, ]
      u[[length(u) + 1]] = matrix(last_u, nrow(vb), length(last_u), byrow = TRUE)
      ind[k] = nrow(u[[length(u)]])        # time bin indices
      
      # high-level
      ub = spm_cat(x[k, , drop = FALSE])
      u[[length(u) + 1]] = ub
      last_v = v[[length(v)]][nrow(v[[length(v)]]), ]
      v[[length(v) + 1]] = matrix(last_v, nrow(ub), length(last_v), byrow = TRUE)
      ind[k] = ind[k] + nrow(ub)           # time bin indices
    }
    # accumulate over trials
    U[[m]] = do.call(rbind, u)
    V[[m]] = do.call(rbind, v)
  }
  
  # time bin (seconds)
  u  = do.call(rbind, U)
  v  = do.call(rbind, V)
  dt = 1/64
  tt = (1:nrow(u))*dt
  
  # bandpass filter between 8 and 32 Hz
  c0 = 1/32
  x  = log(u + c0)
  y  = log(v + c0)
  x  = spm_conv(x, 2, 0) - spm_conv(x, 16, 0)
  y  = spm_conv(y, 2, 0) - spm_conv(y, 16, 0)
  
  xx = rbind(t(x), colSums(t(x)))
  yy = rbind(t(y), colSums(t(y)))
  xx_yy = xx[nrow(xx), ] + yy[nrow(yy), ]
  out = list(x = x, y = y, ind = ind, xx_yy = xx_yy)
  if (!plot) return(invisible(out))
  
  # simulated firing rates and the local field potentials
  op = par(no.readonly = TRUE); on.exit(par(op))
  par(mfrow = c(4, 1), mar = c(3, 7, 2.5, 1), mgp = c(1.8, .5, 0), cex.main = 1.2)
  fit_margins(9, 10)
  
  # higher-level unit responses
  name = Ms[[1]]$label$name[[f1]]
  imagesc(t(1 - u), x = tt, zlim = c(0, 1), ylab = "Unit", xticks = pretty(tt),
          main = sprintf("Unit responses : %s", Ms[[1]]$label$factor[[f1]]),
          ylabels = if (length(name) < 16) name else NULL)
  
  # event related responses summed (level 2)
  plot(tt, xx[nrow(xx), ], type = "l", col = matlab_lines[1], ylim = c(-.2, 1.1),
       main = "Local field potentials (Level 2)", xlab = "", ylab = "Depolarisation",
       xaxs = "i", bty = "o", cex.axis = .8)
  grid(col = "grey80")
  
  # lower-level unit responses
  lower = Ms[[1]][["MDP"]]
  name  = lower$label$name[[f2]]
  imagesc(t(1 - v), x = tt, zlim = c(0, 1), ylab = "Unit", xticks = pretty(tt),
          main = sprintf("Unit responses : %s", lower$label$factor[[f2]]),
          ylabels = if (length(name) < 16) name else NULL)
  
  # event related responses summed (level 1)
  plot(tt, yy[nrow(yy), ], type = "l", col = matlab_lines[1], ylim = c(-1, 1),
       main = "Local field potentials (Level 1)", xlab = "", ylab = "Depolarisation",
       xaxs = "i", bty = "o", cex.axis = .8)
  grid(col = "grey80")
  invisible(out)
}
