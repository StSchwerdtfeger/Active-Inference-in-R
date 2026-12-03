###################################
#-- Hierarchical Model Tutorial --#
###################################

# Supplementary Code for: A Step-by-Step Tutorial on Active Inference
# Modelling and its Application to Empirical Data

# By: Ryan Smith, Karl J. Friston, Christopher J. Whyte

# R CONVERSION: Steffen Schwerdtfeger

# Step by step tutorial for building hierarchical POMDPs using the active
# inference framework. Here we simulate the now classic "Local Global" auditory
# mismatch paradigm. This will reproduce results similar to figs. 14-16.

# Notes on the R translation:
#  - Needs spm_MDP_VB_X_tutorial.R and spm_MDP_plots.R (in the same folder
#    as this script, or set the working directory accordingly).
#  - Forgetting: this script was written for the forgetting rule of the
#    published tutorial paper (Smith et al., 2022, eq. 34: a = omega*a +
#    eta*da, where omega = 1, the default of spm_MDP_VB_X_tutorial.m at the
#    time, means "no forgetting"). That rule needs no floor values. With the
#    8/28/2024 update of spm_MDP_VB_X_tutorial.m (decay towards floor values
#    a_0, d_0, ...) the main tutorial script was adapted, but this script was
#    not: it specifies no a_0 and d_0, so the updated Matlab function stops
#    with an error, and its unchanged default omega = 1 would now mean
#    complete forgetting after every trial. The R function therefore uses
#    the initial concentration parameters as floor values when they are
#    missing and defaults to omega = 0 (no forgetting), which reproduces the
#    behaviour intended in the paper; see spm_MDP_VB_X_tutorial.R.
#  - Level-2 likelihood: the Matlab script stores the noisy level-2
#    likelihood in the field "mdp.a2", which the inversion routine does not
#    read, so the level-2 model would use the precise A2. The tutorial paper
#    specifies mdp.a = a_2 (the reduced precision "results in a minor amount
#    of noise in the messages passed between levels"; multiplying by 100
#    "(effectively) prevent[s] learning"). This R script follows the paper:
#    mdp$a = a2. Results therefore differ from the Matlab script as
#    published; to reproduce it, replace mdp$a by mdp$a2.
#    NOTE: this matters for the P300. Fig. 16 of the paper shows a larger
#    level-2 response for the global deviant than for the global standard.
#    Only the script version (mdp$a2, i.e. precise level-2 likelihood)
#    reproduces this (peak 0.37 vs. 0.24 in the P300 window of trial 10).
#    With mdp$a = a2 as specified in the paper text, both responses have a
#    similar size (0.21 vs. 0.23). (Both versions are deterministic here, as
#    the true sequences are specified.) The MMN at level 1 is not affected.

## Close all open figure windows (Matlab: close all) and clear environment
graphics.off()
rm(list = ls())

source("spm_MDP_VB_X_tutorial.R")
source("spm_MDP_plots.R")

#=========================================================================#
# Level 1: Perception of individual stimuli                               #
#=========================================================================#

# prior beliefs about initial states
#--------------------------------------------------------------------------

D = list()
D[[1]] = c(1, 1)  # stimulus tone {high, low}

d = D

# Here we separate the generative process (the capital D)
# from the generative model (the lower case d) allowing learning to occur
# (i.e. to accumulate concentration parameters) in the generative model,
# independent of the generative process.

# probabilistic (likelihood) mapping from hidden states to outcomes: A
#--------------------------------------------------------------------------

# outcome modality 1: stimulus tone
A = list()
A[[1]] = rbind(c(1, 0),   # high tone
               c(0, 1))   # low tone

# separate generative model from generative process
a = A

# reduce precision
pr1 = 2  # precision (inverse temperature) parameter (lower = less precise)
a[[1]] = spm_softmax(pr1*log(A[[1]] + exp(-4)))

a = a[[1]]*100

# By passing the a matrix through a softmax function with a precision parameter
# of 2 we slightly reduce the precision of the generative model, analogous to
# introducing a degree of noise into our model of tone perception. We then
# multiply it by 100 so that the level of noise stays constant across trials.

# Transitions between states: B
#--------------------------------------------------------------------------

B = list()
B[[1]] = rbind(c(1, 0),   # high tone
               c(0, 1))   # low tone

# MDP Structure
#--------------------------------------------------------------------------
mdp_1 = list()
mdp_1$T = 1                       # number of updates
mdp_1$A = A                       # likelihood mapping
mdp_1$B = B                       # transition probabilities
mdp_1$D = D                       # prior over initial states
mdp_1$d = d
mdp_1$a = a
mdp_1$erp = 1

mdp_1$Aname = list("Stimulus")
mdp_1$Bname = list("Stimulus")

rm(a, d, A, B, D)

MDP_1 = spm_MDP_check(mdp_1)

rm(mdp_1)

#=========================================================================#
# Level 2: Slower-timescale representations of perceived stimulus         #
# sequences                                                               #
#=========================================================================#

# prior beliefs about initial states in generative process (D) and
# generative model (d) in terms of counts (i.e., concentration parameters)
#--------------------------------------------------------------------------
D2 = list()
D2[[1]] = c(1, 1, 1, 1)        # Sequence type: {high, low, high-low, low-high}
D2[[2]] = c(1, 0, 0, 0, 0, 0)  # time in trial
D2[[3]] = c(1, 0, 0)           # Report: {null, same, different}

d2 = D2
d2[[2]] = d2[[2]]*100
d2[[3]] = d2[[3]]*100

# Again, we here separate the generative model from the generative process,
# and multiply d2[[2]] and d2[[3]] by 100 to prevent learning in the model's
# representation of task phase (time in trial) and report state probabilities.

# probabilistic (likelihood) mapping from hidden states to outcomes: A
#--------------------------------------------------------------------------

# outcomes: A2[[1]] stim (2), A2[[2]] Report Feedback (3)
# dimensions: outcomes x sequence type (4) x time in trial (6) x report (3)

A2 = list()

#--- Stimulus
A2[[1]] = array(0, c(2, 4, 6, 3))
for (i in 1:6) {
  for (j in 1:3) {
    A2[[1]][, , i, j] = rbind(c(1, 0, 1, 0),   # high
                              c(0, 1, 0, 1))   # low
  }
}

# oddball at fourth timestep
for (i in 4) {
  for (j in 1:3) {
    A2[[1]][, , i, j] = rbind(c(1, 0, 0, 1),   # high
                              c(0, 1, 1, 0))   # low
  }
}

#--- Report
A2[[2]] = array(0, c(3, 4, 6, 3))
for (i in 1:6) {
  for (j in 1:3) {
    A2[[2]][, , i, j] = rbind(c(1, 1, 1, 1),   # null
                              c(0, 0, 0, 0),   # incorrect
                              c(0, 0, 0, 0))   # correct
  }
}

# report "same"
for (i in 6) {
  for (j in 2) {
    A2[[2]][, , i, j] = rbind(c(0, 0, 0, 0),   # null
                              c(0, 0, 1, 1),   # incorrect
                              c(1, 1, 0, 0))   # correct
  }
}

# report "different"
for (i in 6) {
  for (j in 3) {
    A2[[2]][, , i, j] = rbind(c(0, 0, 0, 0),   # null
                              c(1, 1, 0, 0),   # incorrect
                              c(0, 0, 1, 1))   # correct
  }
}

a2 = A2  # likelihood (concentration parameters) for generative model

# reduce precision
pr2 = 2  # precision (inverse temperature) parameter (lower = less precise)
a2[[1]] = spm_softmax(pr2*log(A2[[1]] + exp(-4)))

a2[[1]] = a2[[1]]*100
a2[[2]] = a2[[2]]*100

# Transition probabilities: B
#--------------------------------------------------------------------------

B2 = list()

# Precision of sequence mapping
B2[[1]] = diag(4)  # maximally precise identity matrix (i.e., the true
                   # sequence is stable within a trial)

B2[[2]] = rbind(c(0, 0, 0, 0, 0, 0),
                c(1, 0, 0, 0, 0, 0),
                c(0, 1, 0, 0, 0, 0),
                c(0, 0, 1, 0, 0, 0),
                c(0, 0, 0, 1, 0, 0),
                c(0, 0, 0, 0, 1, 1))  # Deterministically transition through trial sequence

# Report
B2[[3]] = array(0, c(3, 3, 3))
B2[[3]][, , 1] = rbind(c(1, 1, 1),
                       c(0, 0, 0),
                       c(0, 0, 0))  # Pre-report
B2[[3]][, , 2] = rbind(c(0, 0, 0),
                       c(1, 1, 1),
                       c(0, 0, 0))  # Report "same"
B2[[3]][, , 3] = rbind(c(0, 0, 0),
                       c(0, 0, 0),
                       c(1, 1, 1))  # Report "different"

# Policies
#--------------------------------------------------------------------------

T  = 6  # number of timesteps
Nf = 3  # number of factors
Pi = 2  # number of policies
V2 = array(1, c(T - 1, Pi, Nf))

# Report: "same" (left column) or "different" (right column)
V2[, , 3] = rbind(c(1, 1),
                  c(1, 1),
                  c(1, 1),
                  c(1, 1),
                  c(2, 3))

# C matrices (outcome modality by timestep)
#--------------------------------------------------------------------------
C2 = list()
C2[[1]] = matrix(0, 2, T)

# report
C2[[2]] = rbind(c(0, 0, 0, 0, 0,  0),   # no feedback yet
                c(0, 0, 0, 0, 0, -1),   # preference not to be incorrect at last timestep
                c(0, 0, 0, 0, 0,  1))   # preference for being correct at last timestep

# MDP Structure
#--------------------------------------------------------------------------
mdp = list()
mdp$MDP  = MDP_1
mdp$link = matrix(c(1, 0), nrow = 1)  # identifies lower level state factors (rows) with higher
                                      # level observation modalities (columns). Here this means the
                                      # first observation at the higher level corresponds to
                                      # the first state factor at the lower level.

mdp$T  = T                       # number of time points
mdp$A  = A2                      # likelihood mapping for generative process
mdp$a  = a2                      # likelihood mapping for generative model (as in the
                                 # paper; the Matlab script has mdp.a2, see top)
mdp$B  = B2                      # transition probabilities
mdp$C  = C2                      # preferred outcomes
mdp$D  = D2                      # priors over initial states for generative process
mdp$d  = d2                      # priors over initial states for generative model
mdp$V  = V2                      # policies
mdp$erp = 1                      # reset/decay parameter

mdp$Aname = list("Stimulus", "Report Feedback")
mdp$Bname = list("Sequence", "Time in trial", "Report")


# level one labels
label = list()
label$factor   = list("Stimulus");  label$name    = list(c("High", "Low"))
label$modality = list("Stimulus");  label$outcome = list(c("High", "Low"))
mdp$MDP$label = label

label$factor   = list("Sequence type", "Time in trial", "Report")
label$name     = list(c("High", "Low", "High-low", "Low-high"),
                      c("T1", "T2", "T3", "T4", "T5", "T6"),
                      c("Null", "Same", "Different"))
label$modality = list("Tone", "Feedback")
label$outcome  = list(c("High", "Low"), c("Null", "Incorrect", "Correct"))
label$action   = list(NULL, NULL, c("Null", "Same", "Different"))
mdp$label = label

mdp = spm_MDP_check(mdp)
MDP = spm_MDP_VB_X_tutorial(mdp)

# Plot trial
open_figure(10, 11, "trial")
spm_MDP_VB_trial(MDP)

#=========================================================================#
# Simulate all conditions                                                 #
#=========================================================================#

# Here we specify the number of trials N and use rep(list(mdp), N) (Matlab:
# deal, which copies the input to N outputs) to create 10 identical mdp
# structures. We can then pass this to spm_MDP_VB_X_tutorial(), which
# sequentially updates the concentration parameters acquired on each trial
# and passes them to the mdp structure for the next trial (allowing learning
# to occur).

N = 10  # number of trials

# Local deviation - global standard
mdp$s = 3                                # first nine trials are high-low
MDP_condition1 = rep(list(mdp), N)
MDP_condition1[[10]]$s = 3               # tenth trial is also high-low
MDP_LDGS = spm_MDP_VB_X_tutorial(MDP_condition1)

# Local standard - global deviation
mdp$s = 3                                # first nine trials are high-low
MDP_condition2 = rep(list(mdp), N)
MDP_condition2[[10]]$s = 1               # tenth trial is a high trial
MDP_LSGD = spm_MDP_VB_X_tutorial(MDP_condition2)

#=========================================================================#
# Plot ERPs using standard routines for each of the four conditions       #
#=========================================================================#

# These are slightly modified versions of the standard plotting scripts
# given in the SPM software.

open_figure(9, 10, "ERP T1 - Local deviation - global standard")
spm_MDP_VB_ERP_tutorial(MDP_LDGS[[1]])
open_figure(10, 11, "Trial T1 - Local deviation - global standard")
spm_MDP_VB_trial(MDP_LDGS[[1]])
open_figure(9, 10, "ERP T10 - Local deviation - global standard")
spm_MDP_VB_ERP_tutorial(MDP_LDGS[[10]])
open_figure(10, 11, "Trial T10 - Local deviation - global standard")
spm_MDP_VB_trial(MDP_LDGS[[10]])

open_figure(9, 10, "ERP T1 - Local standard - global deviation")
spm_MDP_VB_ERP_tutorial(MDP_LSGD[[1]])
open_figure(10, 11, "Trial T1 - Local standard - global deviation")
spm_MDP_VB_trial(MDP_LSGD[[1]])
open_figure(9, 10, "ERP T10 - Local standard  - global deviation")
spm_MDP_VB_ERP_tutorial(MDP_LSGD[[10]])
open_figure(10, 11, "Trial T10 - Local standard - global deviation")
spm_MDP_VB_trial(MDP_LSGD[[10]])

#=========================================================================#
# custom ERP plots                                                        #
#=========================================================================#

# The ERP plotting routine returns (invisibly) a list with:
# x = level 2 ERPs, y = level 1 ERPs, ind = indices
# (Matlab: [level 2 ERPs, level 1 ERPs, indices]). With plot = FALSE it only
# computes them. (In Matlab, calls with two outputs also redraw the ERP
# figure into the current figure window.)
# There are 32 time indices per time step/epoch: 16 iterations of gradient
# descent at level 1, followed by 16 at level 2. Here there are 6 timesteps,
# so there are 32x6 = 192 individual time indexes. The level 1 and 2 ERPs
# are the band-pass filtered (log) firing rates at each time index.

ERP1_1  = spm_MDP_VB_ERP_tutorial(MDP_LDGS[[1]],  FACTOR = 1, plot = FALSE)
ERP1_10 = spm_MDP_VB_ERP_tutorial(MDP_LDGS[[10]], FACTOR = 1, plot = FALSE)
ERP2_1  = spm_MDP_VB_ERP_tutorial(MDP_LSGD[[1]],  FACTOR = 1, plot = FALSE)
ERP2_10 = spm_MDP_VB_ERP_tutorial(MDP_LSGD[[10]], FACTOR = 1, plot = FALSE)

u1_1 = ERP1_1$x;  v1_1 = ERP1_1$y;  ind = ERP1_1$ind
u1_10 = ERP1_10$x; v1_10 = ERP1_10$y
u2_1 = ERP2_1$x;  v2_1 = ERP2_1$y
u2_10 = ERP2_10$x; v2_10 = ERP2_10$y

# The indexes below are arbitrarily chosen to best represent the ERPs at the
# 4th time step, which starts at bin 96 and ends at bin 128. To do this for
# yourself we recommend just plotting the ERPs and selecting the appropriate
# time window. For example, the 1st level ERPs start at the beginning of
# the epoch whereas the 2nd level ERPs appear towards the end of the epoch.
# So to include baseline periods in the plot you will likely have to select
# slightly different time windows for each level as we have done here.

# index into 2nd level
index = 96:140
u1_1  = u1_1[index, ]   # level 2
u1_10 = u1_10[index, ]

u2_1  = u2_1[index, ]   # level 2
u2_10 = u2_10[index, ]

# index into 1st level
index = 70:120
v1_1  = v1_1[index, ]   # level 1
v1_10 = v1_10[index, ]
v2_1  = v2_1[index, ]   # level 1
v2_10 = v2_10[index, ]

time_low  = 1:nrow(v1_1)
time_high = 1:nrow(u1_1)

#--- Lets make the plots!

erp_plot = function(time, ys, cols, limits, main, legend_txt = NULL){
  plot(NULL, xlim = limits[1:2], ylim = limits[3:4], main = main,
       xlab = "", ylab = "", bty = "o", cex.axis = .9)
  for (i in seq_along(ys)) lines(time, ys[[i]], col = cols[i], lwd = 4)
  if (!is.null(legend_txt)) legend("topright", legend_txt, col = cols, lwd = 4, bty = "n")
}

# low level plot
open_figure(7, 5.5, "Mismatch negativity")
erp_plot(time_low, list(rowSums(v2_10), rowSums(v1_10)), c("blue", "red"),  # local standard / deviation
         c(20, 45, -.5, 1.2), "Mismatch negativity", c("Local standard", "Local deviation"))

# high level plot
open_figure(7, 5.5, "P300")
erp_plot(time_high, list(rowSums(u1_10), rowSums(u2_10)), c("blue", "red"),  # global standard / deviation
         c(1, 45, -.5, .5), "P300", c("Global standard", "Global deviation"))

# MMN (standard - mismatch)
open_figure(7, 5.5, "MMN difference")
erp_plot(time_low, list(rowSums(v2_10 - v1_10)), "black",
         c(20, 45, -1.2, .5), "Mismatch negativity: local standard - local deviation")

# P300 (standard - mismatch)
open_figure(7, 5.5, "P300 difference")
erp_plot(time_high, list(rowSums(u1_10 - u2_10)), "black",
         c(1, 45, -.5, .5), "P300: Global standard - Global deviation")
