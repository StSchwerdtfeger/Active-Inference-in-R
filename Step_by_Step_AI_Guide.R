##########################################################################
# Step by step introduction to building and using active inference models
##########################################################################

# Supplementary Code for: A Step-by-Step Tutorial on Active Inference
# Modelling and its Application to Empirical Data

# By: Ryan Smith, Karl J. Friston, Christopher J. Whyte
# UPDATED: 8/28/2024 (modified forgetting rate implementation)

# R CONVERSION: Steffen Schwerdtfeger

##########################################################################

# The R translation consists of four files, which have to be in the working
# directory (or adjust the paths in the source() calls below):
#   spm_MDP_VB_X_tutorial.R - model inversion (spm_MDP_VB_X_tutorial.m) and
#                             the SPM12 helper functions it needs
#   spm_MDP_plots.R         - plotting routines (spm_MDP_VB_trial.m,
#                             spm_MDP_VB_LFP.m, spm_MDP_VB_game_tutorial.m,
#                             spm_MDP_VB_ERP_tutorial.m)
#   Estimate_parameters.R   - parameter estimation (Estimate_parameters.m,
#                             spm_nlsi_Newton.m) and model comparison
#                             (spm_BMS.m)
#   Step_by_Step_AI_Guide.R - this script
#
# The group-level analysis with Parametric Empirical Bayes (PEB = 1 in the
# Matlab script; spm_dcm_peb, spm_dcm_peb_bmc, spm_dcm_peb_review) is not
# translated.

## Close all open figure windows and clear environment
## (Matlab: clear all, close all)
graphics.off()
rm(list = ls())

source("spm_MDP_VB_X_tutorial.R")
source("spm_MDP_plots.R")
source("Estimate_parameters.R")

## rng('shuffle') in Matlab: R produces a different random sequence each
## session, which leads to variability in repeated simulation results. To
## produce the same random sequence each time (Matlab: rng('default')), set
## a fixed seed instead, e.g. set.seed(1)
set.seed(as.integer(Sys.time()) %% 100000)

# Simulation options after model building below:

# If Sim = 1, simulate single trial. This will reproduce fig. 8. (Although
            # note that, for this and the following simulations, results
            # will vary each time due to random sampling)

# If Sim = 2, simulate multiple trials where the left context is active
            # (D[[1]] = c(1, 0)). This will reproduce fig. 10.

# If Sim = 3, simulate reversal learning, where the left context is active
            # (D[[1]] = c(1, 0)) in early trials and then reverses in later
            # trials (D[[1]] = c(0, 1)). This will reproduce fig. 11.

# If Sim = 4, run parameter estimation on simulated data with reversal
            # learning. This will reproduce the top panel of fig. 17.

# If Sim = 5, run parameter estimation on simulated data with reversal
            # learning from multiple participants under different models
            # (i.e., different parameter values) and perform model comparison.
            # This will reproduce the bottom panel of fig. 17. This option
            # will also save two lists that include results of model
            # comparison, model fitting and parameter recoverability analyses
            # (and the fitted models, GCM_2 and GCM_3).

rs1 = 4  # Risk-seeking parameter (set to the variable rs below)
         # To reproduce fig. 8, use values of 4 or 8 (with Sim = 1)
         # To reproduce fig. 10, use values of 3 or 4 (with Sim = 2)
         # To reproduce fig. 11, use values of 3 or 4 (with Sim = 3)
         # This will have no effect on Sim = 4 or Sim = 5

Sim = 2

# Parallel computing (Sim = 4 and Sim = 5): number of CPU worker processes.
# NULL = automatic (number of physical CPU cores), 1 = no parallel computing.
# Sim = 4 runs the model evaluations of each fitting iteration in parallel
# (7 runs per iteration for 2 parameters); Sim = 5 fits the 12 simulated
# participants in parallel (one participant per worker). Uses the 'parallel'
# package that comes with R; works on Windows, macOS and Linux.
n_workers = NULL

# Note on running times: in R, one simulation of 32 trials takes about one
# second; without parallel computing, Sim = 4 (one model inversion) takes a
# few minutes and Sim = 5 (12 model inversions) takes about an hour. With
# 8 CPU cores, expect roughly a quarter to a sixth of that.

# You can also run the sections separately after building the model by
# selecting the code of a section and running it.

#=========================================================================#
# 1. Set up model structure                                               #
#=========================================================================#

# Number of time points or 'epochs' within a trial: T
# =========================================================================

# Here, we specify 3 time points (T), in which the agent 1) starts in a 'Start'
# state, 2) first moves to either a 'Hint' state or a 'Choose Left' or 'Choose
# Right' slot machine state, and 3) either moves from the Hint state to one
# of the choice states or moves from one of the choice states back to the
# Start state.

T = 3

# Priors about initial states: D and d
# =========================================================================

#--------------------------------------------------------------------------
# Specify prior probabilities about initial states in the generative
# process (D)
# Note: By default, these will also be the priors for the generative model
#--------------------------------------------------------------------------

D = list()

# For the 'context' state factor, we can specify that the 'left better' context
# (i.e., where the left slot machine is more likely to win) is the true context:

D[[1]] = c(1, 0)        # c('left better','right better')

# For the 'behavior' state factor, we can specify that the agent always
# begins a trial in the 'start' state (i.e., before choosing to either pick
# a slot machine or first ask for a hint:

D[[2]] = c(1, 0, 0, 0)  # c('start','hint','choose-left','choose-right')

#--------------------------------------------------------------------------
# Specify prior beliefs about initial states in the generative model (d)
# Note: This is optional, and will simulate learning priors over states
# if specified.
#--------------------------------------------------------------------------

# Note that these are technically what are called 'Dirichlet concentration
# parameters', which need not take on values between 0 and 1. These values
# are added to after each trial, based on posterior beliefs about initial
# states. For example, if the agent believed at the end of trial 1 that it
# was in the 'left better' context, then starting from d[[1]] = c(.5, .5),
# it would be c(1.5, .5) on trial 2 (although how large the increase in
# value is after each trial depends on a learning rate). In general, higher
# values indicate more confidence in one's beliefs about initial states, and
# entail that beliefs will change more slowly (e.g., the shape of the
# distribution encoded by c(25, 25) will change much more slowly than the
# shape of the distribution encoded by c(.5, .5) with each new observation).

d = list()

# For context beliefs, we can specify that the agent starts out believing
# that both contexts are equally likely, but with somewhat low confidence in
# these beliefs:

d[[1]] = c(.25, .25)    # c('left better','right better')

# For behavior beliefs, we can specify that the agent expects with
# certainty that it will begin a trial in the 'start' state:

d[[2]] = c(1, 0, 0, 0)  # c('start','hint','choose-left','choose-right')


# State-outcome mappings and beliefs: A and a
# =========================================================================

#--------------------------------------------------------------------------
# Specify the probabilities of outcomes given each state in the generative
# process (A)
# This includes one array per outcome modality
# Note: By default, these will also be the beliefs in the generative model
#--------------------------------------------------------------------------

# First we specify the mapping from states to observed hints (outcome
# modality 1). Here, the rows correspond to observations, the columns
# correspond to the first state factor (context), and the third dimension
# corresponds to behavior. Each column is a probability distribution
# that must sum to 1.

# We start by specifying that both contexts generate the 'No Hint'
# observation across all behavior states:

Ns = c(length(D[[1]]), length(D[[2]]))  # number of states in each state factor (2 and 4)

A = list()
A[[1]] = array(0, c(3, Ns[1], Ns[2]))
for (i in 1:Ns[2]) {
  A[[1]][, , i] = rbind(c(1, 1),   # No Hint
                        c(0, 0),   # Machine-Left Hint
                        c(0, 0))   # Machine-Right Hint
}

# Then we specify that the 'Get Hint' behavior state generates a hint that
# either the left or right slot machine is better, depending on the context
# state. In this case, the hints are accurate with a probability of pHA.

pHA = 1  # By default we set this to 1, but try changing its value to
         # see how it affects model behavior

A[[1]][, , 2] = rbind(c(0,       0),        # No Hint
                      c(pHA,     1 - pHA),  # Machine-Left Hint
                      c(1 - pHA, pHA))      # Machine-Right Hint

# Next we specify the mapping between states and wins/losses. The first two
# behavior states ('Start' and 'Get Hint') do not generate either win or
# loss observations in either context:

A[[2]] = array(0, c(3, Ns[1], Ns[2]))
for (i in 1:2) {
  A[[2]][, , i] = rbind(c(1, 1),   # Null
                        c(0, 0),   # Loss
                        c(0, 0))   # Win
}

# Choosing the left machine (behavior state 3) generates wins with
# probability pWin, which differs depending on the context state (columns):

pWin = .8  # By default we set this to .8, but try changing its value to
           # see how it affects model behavior

A[[2]][, , 3] = rbind(c(0,        0),         # Null
                      c(1 - pWin, pWin),      # Loss
                      c(pWin,     1 - pWin))  # Win

# Choosing the right machine (behavior state 4) generates wins with
# probability pWin, with the reverse mapping to context states from
# choosing the left machine:

A[[2]][, , 4] = rbind(c(0,        0),         # Null
                      c(pWin,     1 - pWin),  # Loss
                      c(1 - pWin, pWin))      # Win

# Finally, we specify an identity mapping between behavior states and
# observed behaviors, to ensure the agent knows that behaviors were carried
# out as planned. Here, each row corresponds to each behavior state.

A[[3]] = array(0, c(Ns[2], Ns[1], Ns[2]))
for (i in 1:Ns[2]) {
  A[[3]][i, , i] = c(1, 1)
}

#--------------------------------------------------------------------------
# Specify prior beliefs about state-outcome mappings in the generative model
# (a)
# Note: This is optional, and will simulate learning state-outcome mappings
# if specified.
#--------------------------------------------------------------------------

# We will not simulate learning the 'a' matrix here.
# However, similar to learning priors over initial states, this simply
# requires specifying an array (a) with the same structure as the
# generative process (A), but with Dirichlet concentration parameters that
# can encode beliefs (and confidence in those beliefs) that need not
# match the generative process. Learning then corresponds to
# adding to the values of array entries, based on what outcomes were
# observed when the agent believed it was in a particular state. For
# example, if the agent observed a win while believing it was in the
# 'left better' context and the 'choose left machine' behavior state,
# the corresponding concentration parameter would increase for that
# location in the state outcome-mapping (i.e., a[[2]][3, 1, 3] might change
# from .8 to 1.8).

# One simple way to set up this array is by:

# 1. initially identifying it with the generative process
# 2. multiplying the values by a large number to prevent learning all
#    aspects of the array (so the shape of the distribution changes very slowly)
# 3. adjusting the elements you want to differ from the generative process.

# For example, to simulate learning the reward probabilities, we could specify:

  # a = list()
  # a[[1]] = A[[1]]*200
  # a[[2]] = A[[2]]*200
  # a[[3]] = A[[3]]*200
  #
  # a[[2]][, , 3] = rbind(c( 0,  0),   # Null
  #                       c(.5, .5),   # Loss
  #                       c(.5, .5))   # Win
  #
  # a[[2]][, , 4] = rbind(c( 0,  0),   # Null
  #                       c(.5, .5),   # Loss
  #                       c(.5, .5))   # Win

# As another example, to simulate learning the hint accuracy one
# might specify:

  # a = list()
  # a[[1]] = A[[1]]*200
  # a[[2]] = A[[2]]*200
  # a[[3]] = A[[3]]*200
  #
  # a[[1]][, , 2] = rbind(c(  0,   0),   # No Hint
  #                       c(.25, .25),   # Machine-Left Hint
  #                       c(.25, .25))   # Machine-Right Hint


# Controlled transitions and transition beliefs: B[[f]][, , u] and b[[f]][, , u]
#==========================================================================

#--------------------------------------------------------------------------
# Next, we have to specify the probabilistic transitions between hidden states
# under each action (sometimes called 'control states').
# Note: By default, these will also be the transitions beliefs
# for the generative model
#--------------------------------------------------------------------------

# Columns are states at time t. Rows are states at t+1.

B = list()

# The agent cannot control the context state, so there is only 1 'action',
# indicating that contexts remain stable within a trial:

B[[1]] = array(0, c(2, 2, 1))
B[[1]][, , 1] = rbind(c(1, 0),    # 'Left Better' Context
                      c(0, 1))    # 'Right Better' Context

# The agent can control the behavior state, and we include 4 possible
# actions:

B[[2]] = array(0, c(4, 4, 4))

# Move to the Start state from any other state
B[[2]][, , 1] = rbind(c(1, 1, 1, 1),   # Start State
                      c(0, 0, 0, 0),   # Hint
                      c(0, 0, 0, 0),   # Choose Left Machine
                      c(0, 0, 0, 0))   # Choose Right Machine

# Move to the Hint state from any other state
B[[2]][, , 2] = rbind(c(0, 0, 0, 0),   # Start State
                      c(1, 1, 1, 1),   # Hint
                      c(0, 0, 0, 0),   # Choose Left Machine
                      c(0, 0, 0, 0))   # Choose Right Machine

# Move to the Choose Left state from any other state
B[[2]][, , 3] = rbind(c(0, 0, 0, 0),   # Start State
                      c(0, 0, 0, 0),   # Hint
                      c(1, 1, 1, 1),   # Choose Left Machine
                      c(0, 0, 0, 0))   # Choose Right Machine

# Move to the Choose Right state from any other state
B[[2]][, , 4] = rbind(c(0, 0, 0, 0),   # Start State
                      c(0, 0, 0, 0),   # Hint
                      c(0, 0, 0, 0),   # Choose Left Machine
                      c(1, 1, 1, 1))   # Choose Right Machine

#--------------------------------------------------------------------------
# Specify prior beliefs about state transitions in the generative model
# (b). This is a set of arrays with the same structure as B.
# Note: This is optional, and will simulate learning state transitions if
# specified.
#--------------------------------------------------------------------------

# For this example, we will not simulate learning transition beliefs.
# But, similar to learning d and a, this just involves accumulating
# Dirichlet concentration parameters. Here, transition beliefs are updated
# after each trial when the agent believes it was in a given state at time
# t and another state at t+1.

# Preferred outcomes: C and c
#==========================================================================

#--------------------------------------------------------------------------
# Next, we have to specify the 'prior preferences', encoded here as log
# probabilities.
#--------------------------------------------------------------------------

# One matrix per outcome modality. Each row is an observation, and each
# column is a time point. Negative values indicate lower preference,
# positive values indicate a high preference. Stronger preferences promote
# risky choices and reduced information-seeking.

# We can start by setting a 0 preference for all outcomes:

No = c(dim(A[[1]])[1], dim(A[[2]])[1], dim(A[[3]])[1])  # number of outcomes in
                                                         # each outcome modality
C = list()
C[[1]] = matrix(0, No[1], T)  # Hints
C[[2]] = matrix(0, No[2], T)  # Wins/Losses
C[[3]] = matrix(0, No[3], T)  # Observed Behaviors

# Then we can specify a 'loss aversion' magnitude (la) at time points 2
# and 3, and a 'reward seeking' (or 'risk-seeking') magnitude (rs). Here,
# rs is divided by 2 at the third time point to encode a smaller win ($2
# instead of $4) if taking the hint before choosing a slot machine.

la = 1    # By default we set this to 1, but try changing its value to
          # see how it affects model behavior

rs = rs1  # We set this value at the top of the script.
          # By default we set it to 4, but try changing its value to
          # see how it affects model behavior (higher values will promote
          # risk-seeking, as described in the main text)

C[[2]] = rbind(c(0,   0,   0),     # Null
               c(0, -la, -la),     # Loss
               c(0,  rs,  rs/2))   # win

# Note that, expanded out, this means that the other C-matrices will be:

# C[[1]] = rbind(c(0, 0, 0),   # No Hint
#                c(0, 0, 0),   # Machine-Left Hint
#                c(0, 0, 0))   # Machine-Right Hint
#
# C[[3]] = rbind(c(0, 0, 0),   # Start State
#                c(0, 0, 0),   # Hint
#                c(0, 0, 0),   # Choose Left Machine
#                c(0, 0, 0))   # Choose Right Machine

#--------------------------------------------------------------------------
# One can also optionally choose to simulate preference learning by
# specifying a Dirichlet distribution over preferences (c).
#--------------------------------------------------------------------------

# This will not be simulated here. However, this works by increasing the
# preference magnitude for an outcome each time that outcome is observed.
# The assumption here is that preferences naturally increase for entering
# situations that are more familiar. To do so, you can specify starting
# concentration parameters. For example:

# c = list()
# c[[1]] = matrix(0, No[1], T)  # Hints
# c[[2]] = matrix(0, No[2], T)  # Wins/Losses
# c[[3]] = matrix(0, No[3], T)  # Observed Behaviors
#
# c[[2]] = rbind(c(1, 1, 1),     # Null
#                c(1, 0, 0.5),   # Loss
#                c(1, 2, 1.5))   # win

# NOTE: These values must be non-negative; higher values = more preferred

# Allowable policies: U or V.
#==========================================================================

#--------------------------------------------------------------------------
# Each policy is a sequence of actions over time that the agent can
# consider.
#--------------------------------------------------------------------------

# Policies can be specified as 'shallow' (looking only one step
# ahead), as specified by U. Or policies can be specified as 'deep'
# (planning actions all the way to the end of the trial), as specified by
# V. Both U and V must be specified for each state factor (as the columns
# of U, or the third dimension of V). This will simply be all 1s if that
# state is not controllable.

# For example, specifying U could simply be:

  # Np = 4  # Number of policies
  # Nf = 2  # Number of state factors
  #
  # U = matrix(1, Np, Nf)
  #
  # U[, 1] = c(1, 1, 1, 1)  # Context state is not controllable
  # U[, 2] = c(1, 2, 3, 4)  # All four actions in B[[2]] are allowed

# For our simulations, we will specify V, where rows correspond to time
# points and should be length T-1 (here, 2 transitions, from time point 1
# to time point 2, and time point 2 to time point 3):

Np = 5  # Number of policies
Nf = 2  # Number of state factors

V = array(1, c(T - 1, Np, Nf))

V[, , 1] = rbind(c(1, 1, 1, 1, 1),
                 c(1, 1, 1, 1, 1))  # Context state is not controllable

V[, , 2] = rbind(c(1, 2, 2, 3, 4),
                 c(1, 3, 4, 1, 1))

# For V[, , 2], columns left to right indicate policies allowing:
# 1. staying in the start state
# 2. taking the hint then choosing the left machine
# 3. taking the hint then choosing the right machine
# 4. choosing the left machine right away (then returning to start state)
# 5. choosing the right machine right away (then returning to start state)


# Habits: E and e.
#==========================================================================

#--------------------------------------------------------------------------
# Optional: a column vector with one entry per policy, indicating the
# prior probability of choosing that policy (i.e., independent of other
# beliefs).
#--------------------------------------------------------------------------

# We will not equip our agent with habits in our example simulations,
# but this could be specified as follows if one wanted to include a
# strong habit to choose the 4th policy:

# E = c(.1, .1, .1, .6, .1)

# To incorporate habit learning, where policies become more likely after
# each time they are chosen, one can also specify concentration parameters
# by specifying e. For example:

# e = c(1, 1, 1, 1, 1)

# Additional optional parameters.
#==========================================================================

# Eta: learning rate (0-1) controlling the magnitude of concentration parameter
# updates after each trial (if learning is enabled).

eta = 0.5  # By default we here set this to 0.5, but try changing its value
           # to see how it affects model behavior

# Omega: forgetting rate (0-1) controlling the reduction in concentration parameter
# magnitudes after each trial (if learning is enabled). This controls the
# degree to which newer experience can 'over-write' what has been learned
# from older experiences. It is adaptive in environments where the true
# parameters in the generative process (priors, likelihoods, etc.) can
# change over time. A high value for omega can be seen as a prior that the
# world is volatile and that contingencies change over time.

omega = 0.0  # By default we here set this to 0 (indicating no forgetting),
             # but try changing its value to see how it affects model behavior.
             # Values approaching 1 indicate greater rates of forgetting.
             # NOTE: Trial 1 concentration parameter values are set as
             # floor values (forgetting cannot reduce counts below those
             # values - THIS IS MODIFIED FROM THE PUBLISHED TUTORIAL VERSION
             # SO THAT CONCENTRATION PARAMETERS ABOVE THE FLOOR VALUE
             # ARE MULTIPLIED BY 1-OMEGA)

# Beta: Expected precision of expected free energy (G) over policies (a
# positive value, with higher values indicating lower expected precision).
# Higher values (i.e., lower precision) increase the influence of habits (E)
# and otherwise make policy selection less deterministic. (The Matlab
# comment says "Lower values" here, which contradicts precision = 1/beta.)
# For our example simulations we will simply set this to its default value
# of 1:

beta = 1  # By default this is set to 1, but try increasing its value
          # to lower precision and see how it affects model behavior

# Alpha: An 'inverse temperature' or 'action precision' parameter that
# controls how much randomness there is when selecting actions (e.g., how
# often the agent might choose not to take the hint, even if the model
# assigned the highest probability to that action). This is a positive
# number, where higher values indicate less randomness. Here we set this to
# a high value:

alpha = 32  # Any positive number. 1 is very low, 32 is fairly high;
            # an extremely high value can be used to specify
            # deterministic action (e.g., 512)

# ERP: This parameter controls the degree of belief resetting at each
# time point in a trial when simulating neural responses. A value of 1
# indicates no resetting, in which priors smoothly carry over. Higher
# values indicate degree of loss in prior confidence at each time step.

erp = 1  # By default we here set this to 1, but try increasing its value
         # to see how it affects simulated neural (and behavioral) responses

# tau: Time constant for evidence accumulation. This parameter controls the
# magnitude of updates at each iteration of gradient descent. Larger values
# of tau will lead to smaller updates and slower convergence time,
# but will also promote greater stability in posterior beliefs.

tau = 12  # Here we set this to 12 to simulate smooth physiological responses,
          # but try adjusting its value to see how it affects simulated
          # neural (and behavioral) responses

# Note: If these values are left unspecified, they are assigned default
# values when running simulations. These default values can be found within
# spm_MDP_VB_X_tutorial() (spm_MDP_VB_X_tutorial.R).

# Other optional constants.
#==========================================================================

# Chi: Occam's window parameter for the update threshold in deep temporal
# models. In hierarchical models, this parameter controls how quickly
# convergence is 'cut off' during lower-level evidence accumulation.
# Specifically, it sets an uncertainty threshold, below which no additional
# trial epochs are simulated. By default, this is set to 1/64. Smaller
# numbers (e.g., 1/128) indicate lower uncertainty (greater confidence) is
# required before which the number of trial epochs are shortened.

# zeta: Occam's window for policies. This parameter controls the threshold
# at which a policy ceases to be considered if its free energy
# becomes too high (i.e., when it becomes too implausible to consider
# further relative to other policies). It is set to default at a value of
# 3. Higher values indicate a higher threshold. For example, a value of 6
# would indicate that a greater difference between a given policy and the
# best policy before that policy was 'pruned' (i.e., ceased to be
# considered). Policies will therefore be removed more quickly with smaller
# zeta values.

# Note: The Matlab function spm_MDP_VB_X is also equipped with broader
# functionality allowing incorporation of mixed (discrete and continuous)
# models, plotting, simulating Bayesian model reduction during simulated
# rest/sleep, among others. These are not part of the R translation.

# True states and outcomes: s and o.
#==========================================================================

#--------------------------------------------------------------------------
# Optionally, one can also specify true states and outcomes for some or all
# time points with s and o. If not specified, these will be
# generated by the generative process.
#--------------------------------------------------------------------------

# For example, this means the true states at time point 1 are left context
# and start state:

  #      s = matrix(c(1,
  #                   1), ncol = 1)  # the later time points (rows for each state
  #                                  # factor) are 0s, indicating not specified.

# And this means the observations at time point 1 are the No Hint, Null,
# and Start behavior observations.

  #      o = matrix(c(1,
  #                   1,
  #                   1), ncol = 1)  # the later time points (rows for each outcome
  #                                  # modality) are 0s, indicating not specified

#=========================================================================#
# 2. Define MDP Structure                                                 #
#=========================================================================#

mdp = list()
mdp$T = T                      # Number of time steps
mdp$V = V                      # allowable (deep) policies

  # mdp$U = U                  # We could have instead used shallow
                               # policies (specifying U instead of V).

mdp$A = A                      # state-outcome mapping
mdp$B = B                      # transition probabilities
mdp$C = C                      # preferred states
mdp$D = D                      # priors over initial states

mdp$d = d; mdp$d_0 = mdp$d     # enable learning priors over initial states
                               #     and set lower bound on concentration parameters (d_0)
mdp$eta = eta                  # learning rate
mdp$omega = omega              # forgetting rate
mdp$alpha = alpha              # action precision
mdp$beta = beta                # expected precision of expected free energy over policies
mdp$erp = erp                  # degree of belief resetting at each timestep
mdp$tau = tau                  # time constant for evidence accumulation

# Note, here we are not including habits:

  # mdp$E = E

# or learning other parameters:
  # mdp$a = a; mdp$a_0 = mdp$a
  # mdp$b = b; mdp$b_0 = mdp$b
  # mdp$c = c; mdp$c_0 = mdp$c
  # mdp$e = e; mdp$e_0 = mdp$e

# or specifying true states or outcomes:

  # mdp$s = s
  # mdp$o = o

# or specifying other optional parameters (described above):

  # mdp$chi = chi    # confidence threshold for ceasing evidence
                     # accumulation in lower levels of hierarchical models
  # mdp$zeta = zeta  # Occam's window for ceasing to consider implausible
                     # policies

# We can add labels to states, outcomes, and actions for subsequent plotting:

label = list()
label$factor   = list("contexts", "choice states")
label$name     = list(c("left-better", "right-better"),
                      c("start", "hint", "choose left", "choose right"))
label$modality = list("hint", "win/lose", "observed action")
label$outcome  = list(c("null", "left hint", "right hint"),
                      c("null", "lose", "win"),
                      c("start", "hint", "choose left", "choose right"))
label$action   = list(NULL, c("start", "hint", "left", "right"))
mdp$label = label

# We clear these so we can re-specify them in later simulations
rm(beta, alpha, eta, omega, la, rs)

#--------------------------------------------------------------------------
# Use a function to check if all matrix-dimensions are correct:
#--------------------------------------------------------------------------
mdp = spm_MDP_check(mdp)


if (Sim == 1) {
#=========================================================================#
# 3. Single trial simulations                                             #
#=========================================================================#

#--------------------------------------------------------------------------
# Now that the generative process and model have been generated, we can
# simulate a single trial using spm_MDP_VB_X_tutorial(). This tutorial-specific
# version of SPM's spm_MDP_VB_X adds the learning rate (eta) for initial state
# priors (d), and adds forgetting rate (omega), which are not included in the
# SPM version (as of 05/08/21).
#--------------------------------------------------------------------------

MDP = spm_MDP_VB_X_tutorial(mdp)

# We can then use standard plotting routines to visualize simulated neural
# responses

open_figure(9, 12, "Figure 1")     # display neural responses
spm_MDP_VB_LFP(MDP)

#  and to show posterior beliefs and behavior:

open_figure(10, 11, "Figure 2")    # display behavior
spm_MDP_VB_trial(MDP)

# Please see the main text for figure interpretations

} else if (Sim == 2) {
#=========================================================================#
# 4. Multi-trial simulations                                              #
#=========================================================================#

# Next, we can expand the mdp structure to include multiple trials

N = 30  # number of trials

MDP = rep(list(mdp), N)   # (Matlab: [MDP(1:N)] = deal(MDP))

MDP = spm_MDP_VB_X_tutorial(MDP)

# We can again visualize simulated neural responses

open_figure(10, 11, "Figure 3")    # display behavior
spm_MDP_VB_game_tutorial(MDP)

} else if (Sim == 3) {
#=========================================================================#
# 5. Simulate reversal learning                                           #
#=========================================================================#

N = 32  # number of trials (must be multiple of 8)

MDP = rep(list(mdp), N)

  for (i in 1:(N/8)) {
    MDP[[i]]$D[[1]] = c(1, 0)  # Start in the 'left-better' context for
                               # early trials
  }

  for (i in (N/8 + 1):N) {
    MDP[[i]]$D[[1]] = c(0, 1)  # Switch to 'right-better' context for
                               # the remainder of the trials
  }

MDP = spm_MDP_VB_X_tutorial(MDP)

# We can again visualize simulated neural responses

open_figure(10, 11, "Figure 4")    # display behavior
spm_MDP_VB_game_tutorial(MDP)

} else if (Sim == 4) {
#=========================================================================#
# 6. Model inversion to recover parameters (action precision and          #
#    risk-seeking)                                                        #
#=========================================================================#

graphics.off()

# Generate simulated behavior under specific parameter values:
#==========================================================================

# We will again use the reversal learning version

N = 32  # number of trials

MDP = rep(list(mdp), N)

  for (i in 1:(N/8)) {
    MDP[[i]]$D[[1]] = c(1, 0)  # Start in the 'left-better' context for
                               # early trials
  }

  for (i in (N/8 + 1):N) {
    MDP[[i]]$D[[1]] = c(0, 1)  # Switch to 'right-better' context for
                               # the remainder of the trials
  }

#==========================================================================
# true parameter values (to try to recover during estimation):
#==========================================================================

alpha = 4  # specify a lower action precision (4) than the prior value (16)
la = 1     # keep loss aversion at a value of 1
rs = 6     # specify higher risk-seeking (6) than the prior value (5)

C_fit = rbind(c(0,   0,   0),     # Null
              c(0, -la, -la),     # Loss
              c(0,  rs,  rs/2))   # Win

for (i in 1:N) {
  MDP[[i]]$alpha  = alpha
  MDP[[i]]$C[[2]] = C_fit
}

# If you wanted, you could also adjust the true value for other
# parameters in the same manner. For example:

  # beta = 5  # specify a lower expected policy precision (5) than the prior value (1)
  # for (i in 1:N) MDP[[i]]$beta = beta

  # eta = .9  # specify a higher learning rate (.9) than the prior value (.5)
  # for (i in 1:N) MDP[[i]]$eta = eta

#==========================================================================

MDP = spm_MDP_VB_X_tutorial(MDP)


# Invert model and try to recover original parameters:
#==========================================================================

#--------------------------------------------------------------------------
# This is where we do model inversion. Model inversion is based on variational
# Bayes. Here we will maximize (negative) variational free energy with
# respect to the free parameters (here: alpha and rs). This corresponds to
# maximising the likelihood of the data under these parameters (i.e., maximizing
# accuracy) and at the same time penalizing for strong deviations from the
# priors over the parameters (i.e., minimizing complexity), which prevents
# overfitting.
#
# You can specify the prior mean and variance of each parameter at the
# beginning of the Estimate_parameters() function.
#--------------------------------------------------------------------------
mdp$la_true = la   # Carries over true la value for use in estimation script
mdp$rs_true = rs   # Carries over true rs value for use in estimation script

DCM = list()
DCM$MDP   = mdp                  # MDP model that will be estimated
DCM$field = c("alpha", "rs")     # parameter (field) names to optimise

# Note: If you wanted to fit other parameters, you can simply add their
# field names, such as:

 # DCM$field = c("alpha", "rs", "eta")  # if you wanted to fit learning rate

# This requires that those parameters are also included in the possible
# parameters specified in Estimate_parameters().

# Next we add the true observations and actions of a (simulated)
# participant

DCM$U = lapply(MDP, `[[`, "o")   # include the observations made by (real
                                 # or simulated) participants

DCM$Y = lapply(MDP, `[[`, "u")   # include the actions made by (real or
                                 # simulated) participants

open_figure(9, 9, "SI")          # figure for the model inversion (Matlab: 'SI')
start_parallel(n_workers)        # start CPU workers (see n_workers above)
DCM = Estimate_parameters(DCM)   # Run the parameter estimation function
stop_parallel()                  # stop CPU workers

# Check deviation of prior and posterior means & posterior covariance
#==========================================================================

#--------------------------------------------------------------------------
# re-transform values and compare prior with posterior estimates
#--------------------------------------------------------------------------

field = names(DCM$M$pE)
prior = posterior = numeric(length(field))
for (i in seq_along(field)) {
  if (field[i] == "eta") {
    prior[i]     = 1/(1 + exp(-DCM$M$pE[[field[i]]]))
    posterior[i] = 1/(1 + exp(-DCM$Ep[[field[i]]]))
  } else if (field[i] == "omega") {
    prior[i]     = 1/(1 + exp(-DCM$M$pE[[field[i]]]))
    posterior[i] = 1/(1 + exp(-DCM$Ep[[field[i]]]))
  } else {
    prior[i]     = exp(DCM$M$pE[[field[i]]])
    posterior[i] = exp(DCM$Ep[[field[i]]])
  }
}

open_figure(7, 8, "Prior and posterior")
op = par(mfrow = c(2, 1), mar = c(3, 4, 2.5, 6))
b = barplot(prior, col = "grey50", border = NA, names.arg = DCM$field, main = "Means",
            ylim = c(0, max(c(prior, posterior))*1.1), xlim = c(0, length(prior)*1.2 + .2), space = .2)
rect(b - .25, 0, b + .25, posterior, col = "black", border = NA)
legend("topright", c("Prior", "Posterior"), fill = c("grey50", "black"), border = NA, bty = "n")
Cp = DCM$Cp; np = nrow(Cp)
image(1:np, 1:np, t(pmin(pmax(Cp, 0), 1)[np:1, , drop = FALSE]), zlim = c(0, 1), col = hcl.colors(64, "viridis"),  # clamped (Matlab: caxis([0 1]))
      axes = FALSE, xlab = "", ylab = "", main = "(Co-)variance")
axis(1, at = 1:np, labels = DCM$field); axis(2, at = np:1, labels = DCM$field, las = 1); box()
# simple colour bar
usr = par("usr"); xr = usr[2] + diff(usr[1:2])*c(.05, .12)
rect(xr[1], usr[3] + diff(usr[3:4])*(0:63)/64, xr[2], usr[3] + diff(usr[3:4])*(1:64)/64,
     col = hcl.colors(64, "viridis"), border = NA, xpd = TRUE)
text(xr[2], usr[3:4], c("0", "1"), pos = 4, xpd = TRUE, cex = .8)
par(op)

# To show evidence of recoverability, you may want to estimate parameters
# from simulated data generated by a range of parameters, and then check
# the strength of the correlation between the true parameters and estimated
# parameters to make sure there is a reasonably strong relationship. We try
# this at the end of section 7.

} else if (Sim == 5) {
#=========================================================================#
# 7. Model comparison                                                     #
#=========================================================================#

# Now we will simulate data for 6 participants and fit them to two models:
# One which only fits action precision (alpha) and risk-seeking (rs), and
# another that also fits learning rate (eta).

# Set up reversal learning trials like before

N = 32  # number of trials

MDP = rep(list(mdp), N)

  for (i in 1:(N/8)) {
    MDP[[i]]$D[[1]] = c(1, 0)  # Start in the 'left-better' context for
                               # early trials
  }

  for (i in (N/8 + 1):N) {
    MDP[[i]]$D[[1]] = c(0, 1)  # Switch to 'right-better' context for
                               # the remainder of the trials
  }

# Convert parameters back out of log- or logit-space
back_transform = function(DCM){
  field = names(DCM$M$pE)
  DCM$prior = DCM$posterior = numeric(length(field))
  for (i in seq_along(field)) {
    if (field[i] %in% c("eta", "omega")) {
      DCM$prior[i]     = 1/(1 + exp(-DCM$M$pE[[field[i]]]))
      DCM$posterior[i] = 1/(1 + exp(-DCM$Ep[[field[i]]]))
    } else {
      DCM$prior[i]     = exp(DCM$M$pE[[field[i]]])
      DCM$posterior[i] = exp(DCM$Ep[[field[i]]])
    }
  }
  DCM
}

# Sum of log-likelihoods and probabilities of the true actions across trials
action_LL = function(MDP_best){
  L = 0           # start (log) probability of actions given the model at 0
  total_prob = 0
  for (i in seq_along(MDP_best)) {             # Get probability of true actions for each trial
    for (j in seq_along(MDP_best[[1]]$u[2, ])) {  # Only get probability of the second (controllable) state factor
      Pij = MDP_best[[i]]$P[, MDP_best[[i]]$u[2, j], j]
      L = L + log(Pij + .Machine$double.eps)   # sum the (log) probabilities of each action
                                               # given a set of possible parameter values
      total_prob = total_prob + Pij            # sum the probabilities of each action
                                               # given a set of possible parameter values
    }
  }
  list(L = L, total_prob = total_prob)
}

# Simulate and fit one participant
#==========================================================================
# n_params = 2: fit alpha and rs (model without eta)
# n_params = 3: fit alpha, rs and eta (model with learning rate)
# rs, alpha:    true parameter values used to simulate the participant
# seed:         random seed for simulating this participant's behaviour
#
# The 12 participants (6 per model) are independent of each other, so they
# are fitted in parallel below (one participant per worker; the Matlab
# script fits them one after another in two loops). Each participant gets
# its own random seed, so the results do not depend on the number of
# workers, and sequential runs (n_workers = 1) give the same results.
fit_participant = function(n_params, rs, alpha, seed){

set.seed(seed)

MDP_temp = MDP

la = 1  # keep loss aversion at a value of 1

if (n_params == 3) {
  if (rs == rs_sequence[1]) {
    eta = .2  # set lower value of eta than the estimation prior (.5) for 3 participants
  } else if (rs == rs_sequence[2]) {
    eta = .8  # set higher value of eta than the estimation prior (.5) for 3 participants
  }
}

C_fit = rbind(c(0,   0,   0),     # Null
              c(0, -la, -la),     # Loss
              c(0,  rs,  rs/2))   # Win

for (i in 1:N) {
  MDP_temp[[i]]$alpha  = alpha
  if (n_params == 3) MDP_temp[[i]]$eta = eta
  MDP_temp[[i]]$C[[2]] = C_fit
}

mdp$la_true = la   # Carries over true la value for use in estimation script
mdp$rs_true = rs   # Carries over true rs value for use in estimation script

MDP_temp = spm_MDP_VB_X_tutorial(MDP_temp)

DCM = list()
DCM$MDP   = mdp                       # MDP model that will be estimated
DCM$field = if (n_params == 2) c("alpha", "rs") else c("alpha", "rs", "eta")
                                      # parameter (field) names to optimise
DCM$nograph = 1                       # no fitting graphics (workers have no screen)

DCM$U = lapply(MDP_temp, `[[`, "o")   # include the observations made by (real
                                      # or simulated) participants

DCM$Y = lapply(MDP_temp, `[[`, "u")   # include the actions made by (real or
                                      # simulated) participants

DCM = Estimate_parameters(DCM)        # Run the parameter estimation function

# Convert parameters back out of log- or logit-space

DCM = back_transform(DCM)

# Get Log-likelihood and action probabilities for best-fit model

MDP_best = MDP

C_fit_best = rbind(c(0,   0,                   0),                     # Null
                   c(0, -la,                 -la),                     # Loss
                   c(0,  DCM$posterior[2],    DCM$posterior[2]/2))     # Win

# NOTE: as in the Matlab script, the true eta (not the estimated eta,
# DCM$posterior[3]) is used here for the "best-fit" 3-parameter model.
for (i in 1:N) {
  MDP_best[[i]]$alpha  = DCM$posterior[1]
  MDP_best[[i]]$C[[2]] = C_fit_best
  if (n_params == 3) MDP_best[[i]]$eta = eta
  MDP_best[[i]]$o      = MDP_temp[[i]]$o
  MDP_best[[i]]$u      = MDP_temp[[i]]$u
}

MDP_best = spm_MDP_VB_X_tutorial(MDP_best)  # run model with best parameter values

# Get sum of log-likelihoods for each action across trials

LLs = action_LL(MDP_best)

# Get the average log-likelihood for each participant and average action
# probability of each participant under best-fit parameters

list(MDP_temp = MDP_temp,                                # simulated behaviour (for plotting)
     DCM      = DCM,                                     # fitted model
     avg_LL   = LLs$L/(length(MDP_best)*2),              # average log-likelihood
     avg_prob = LLs$total_prob/(length(MDP_best)*2),     # average action probability
     true     = if (n_params == 2) c(alpha, rs) else c(alpha, rs, eta))  # true params
}

# Specify the simulated participants
#==========================================================================

rs_sequence = c(4, 6)          # specify different true risk-seeking values (prior = 5)
alpha_sequence = c(4, 16, 24)  # specify different true action precisions (prior = 16)

# all combinations of rs and alpha, first for the 2-parameter model (without
# eta), then for the 3-parameter model (with eta); same order as the loops of
# the Matlab script
jobs = expand.grid(alpha = alpha_sequence, rs = rs_sequence, n_params = c(2, 3))
jobs$seed = sample.int(1e8, 1) + seq_len(nrow(jobs))   # one seed per participant

# Fit all participants (in parallel if more than one worker)
#==========================================================================

start_parallel(n_workers, files = c("spm_MDP_VB_X_tutorial.R", "Estimate_parameters.R"))
cl = .par$cl
run_job = function(k) fit_participant(jobs$n_params[k], jobs$rs[k], jobs$alpha[k], jobs$seed[k])
order_run = order(-jobs$n_params)      # start with the slower 3-parameter fits
cat(sprintf("Fitting %i participants on %i worker(s) ...\n", nrow(jobs),
            if (is.null(cl)) 1L else length(cl)))
if (is.null(cl)) {
  results = lapply(seq_len(nrow(jobs)), run_job)
} else {
  parallel::clusterExport(cl, c("mdp", "MDP", "N", "rs_sequence", "jobs",
                                "fit_participant", "back_transform", "action_LL"))
  results = vector("list", nrow(jobs))
  results[order_run] = parallel::parLapplyLB(cl, order_run, run_job)
}
stop_parallel()

# display behavior that was fitted (Matlab: one figure per participant,
# drawn before each fit)
for (k in seq_len(nrow(jobs))) {
  open_figure(10, 11, sprintf("Figure %i - %i-parameter model, alpha = %g, rs = %g",
                              if (jobs$n_params[k] == 2) 5 else 6, jobs$n_params[k],
                              jobs$alpha[k], jobs$rs[k]))
  spm_MDP_VB_game_tutorial(results[[k]]$MDP_temp)
}

# Collect results
#==========================================================================

res_2 = results[jobs$n_params == 2]
res_3 = results[jobs$n_params == 3]

F_2_params = sapply(res_2, function(r) r$DCM$F)      # Get free energies for each participant's model
F_3_params = sapply(res_3, function(r) r$DCM$F)

GCM_2 = lapply(res_2, `[[`, "DCM")                    # Save DCM for each participant
GCM_3 = lapply(res_3, `[[`, "DCM")

avg_LL_2_params   = matrix(sapply(res_2, `[[`, "avg_LL"))
avg_prob_2_params = matrix(sapply(res_2, `[[`, "avg_prob"))
avg_LL_3_params   = matrix(sapply(res_3, `[[`, "avg_LL"))
avg_prob_3_params = matrix(sapply(res_3, `[[`, "avg_prob"))

# Store true and estimated parameters to assess recoverability

Sim_params_2  = do.call(rbind, lapply(res_2, function(r) r$DCM$posterior))  # Get posteriors
true_params_2 = do.call(rbind, lapply(res_2, `[[`, "true"))                 # Get true params
Sim_params_3  = do.call(rbind, lapply(res_3, function(r) r$DCM$posterior))
true_params_3 = do.call(rbind, lapply(res_3, `[[`, "true"))

rm(results, res_2, res_3)

# Separately store true and simulated parameters

True_alpha_2 = true_params_2[, 1]
Estimated_alpha_2 = Sim_params_2[, 1]
True_rs_2 = true_params_2[, 2]
Estimated_rs_2 = Sim_params_2[, 2]

True_alpha_3 = true_params_3[, 1]
Estimated_alpha_3 = Sim_params_3[, 1]
True_rs_3 = true_params_3[, 2]
Estimated_rs_3 = Sim_params_3[, 2]
True_eta_3 = true_params_3[, 3]
Estimated_eta_3 = Sim_params_3[, 3]

# Random Effects Bayesian Model Comparison (of Free Energies of best-fit
# models per participant):

BMS = spm_BMS(cbind(F_2_params, F_3_params))
pxp = BMS$pxp

cat("\n\nProtected exceedance probability (pxp):\n")
print(pxp)
cat("\n")

# The pxp value is the protected exceedance probability (pxp), which will
# provide a probability of each model being the best-fit model. For example,
# pxp = c(.37, .63) would indicate a higher probability of the 3-parameter model

#--------------------------------------------------------------------------

# We can also calculate the average probability and log-likelihood (LL) of the
# actions under the 2- and 3-parameter models:

average_LL_2p = mean(avg_LL_2_params)
average_action_probability_2p = mean(avg_prob_2_params)
average_LL_3p = mean(avg_LL_3_params)
average_action_probability_3p = mean(avg_prob_3_params)

# (The Matlab script prints the 2-parameter values a second time in the
# lines for the 3-parameter model; corrected here.)
cat("\n")
cat(sprintf("Average log-likelihood under the 2-parameter model: %.2g\n", average_LL_2p))
cat(sprintf("Average action probability under the 2-parameter model: %.2g\n", average_action_probability_2p))
cat("\n")
cat(sprintf("Average log-likelihood under the 3-parameter model: %.2g\n", average_LL_3p))
cat(sprintf("Average action probability under the 3-parameter model: %.2g\n", average_action_probability_3p))
cat("\n")

#==========================================================================
# Brief continuation of section 6 on recoverability
#==========================================================================
# Here we can also compute the strength of the relationship between true
# and estimated parameters to check recoverability.
#==========================================================================

# Assemble matrices for correlation (2-parameter model)
recover_check_alpha_2 = cbind(True_alpha_2, Estimated_alpha_2)
recover_check_rs_2 = cbind(True_rs_2, Estimated_rs_2)

# Get correlations and significance (Matlab: corrcoef)
ct_alpha_2 = cor.test(True_alpha_2, Estimated_alpha_2)
ct_rs_2    = cor.test(True_rs_2, Estimated_rs_2)

# In this case, the correlations appear quite high for rs, and moderate for
# alpha

cat("\n2-parameter model:\n\n")
cat(sprintf("Alpha recoverability: r = %.2g\n", ct_alpha_2$estimate))
cat(sprintf("Correlation significance: p = %.2g\n", ct_alpha_2$p.value))
cat("\n")
cat(sprintf("Risk-seeking recoverability: r = %.2g\n", ct_rs_2$estimate))
cat(sprintf("Correlation significance: p = %.2g\n", ct_rs_2$p.value))
cat("\n")

# Assemble matrices for correlation (3-parameter model)
recover_check_alpha_3 = cbind(True_alpha_3, Estimated_alpha_3)
recover_check_rs_3 = cbind(True_rs_3, Estimated_rs_3)
recover_check_eta_3 = cbind(True_eta_3, Estimated_eta_3)

# Get correlations and significance
ct_alpha_3 = cor.test(True_alpha_3, Estimated_alpha_3)
ct_rs_3    = cor.test(True_rs_3, Estimated_rs_3)
ct_eta_3   = cor.test(True_eta_3, Estimated_eta_3)

# In this case, the correlations appear high for rs and alpha, and moderate for
# learning rate. Note, however, that a wider range of values should be simulated to
# confirm recoverability in actual studies (and with a larger number of subjects).

cat("\n3-parameter model:\n\n")
cat(sprintf("Alpha recoverability: r = %.2g\n", ct_alpha_3$estimate))
cat(sprintf("Correlation significance: p = %.2g\n", ct_alpha_3$p.value))
cat("\n")
cat(sprintf("Risk-seeking recoverability: r = %.2g\n", ct_rs_3$estimate))
cat(sprintf("Correlation significance: p = %.2g\n", ct_rs_3$p.value))
cat("\n")
cat(sprintf("Learning rate recoverability: r = %.2g\n", ct_eta_3$estimate))
cat(sprintf("Correlation significance: p = %.2g\n", ct_eta_3$p.value))
cat("\n")

#==========================================================================
# Organize and save results
#==========================================================================

two_parameter_model_estimates = list(
  alpha_true = recover_check_alpha_2[, 1],
  alpha_estimated = recover_check_alpha_2[, 2],
  risk_seeking_true = recover_check_rs_2[, 1],
  risk_seeking_estimated = recover_check_rs_2[, 2],
  final_log_likelihoods = avg_LL_2_params,
  final_action_probabilities = avg_prob_2_params,
  protected_exceedance_probability = pxp)

three_parameter_model_estimates = list(
  alpha_true = recover_check_alpha_3[, 1],
  alpha_estimated = recover_check_alpha_3[, 2],
  risk_seeking_true = recover_check_rs_3[, 1],
  risk_seeking_estimated = recover_check_rs_3[, 2],
  learning_rate_true = recover_check_eta_3[, 1],
  learning_rate_estimated = recover_check_eta_3[, 2],
  final_log_likelihoods = avg_LL_3_params,
  final_action_probabilities = avg_prob_3_params,
  protected_exceedance_probability = pxp)

save(two_parameter_model_estimates, file = "Two_parameter_model_estimates.RData")
save(three_parameter_model_estimates, file = "Three_parameter_model_estimates.RData")
save(GCM_2, file = "GCM_2.RData")
save(GCM_3, file = "GCM_3.RData")

# (r and p are shown in the top left corner; the Matlab script places them
# at fixed coordinates, which can lie outside the plotted range)
recover_plot = function(true, est, main, xlab, ylab){
  open_figure(6, 5.5, main)
  plot(true, est, pch = 19, col = "#0072BD", main = main, xlab = xlab, ylab = ylab)
  abline(lm(est ~ true), col = "grey30")          # Matlab: lsline
  ct = cor.test(true, est)
  legend("topleft", c(paste("r =", signif(ct$estimate, 4)), paste("p =", signif(ct$p.value, 4))),
         bty = "n")
}

recover_plot(two_parameter_model_estimates$alpha_true, two_parameter_model_estimates$alpha_estimated,
             "Recoverability: Alpha (two-parameter model)",
             "True (Generative) Alpha", "Estimated Alpha")
recover_plot(two_parameter_model_estimates$risk_seeking_true, two_parameter_model_estimates$risk_seeking_estimated,
             "Recoverability: Risk-Seeking (two-parameter model)",
             "True (Generative) Risk-Seeking", "Estimated Risk-Seeking")
recover_plot(three_parameter_model_estimates$alpha_true, three_parameter_model_estimates$alpha_estimated,
             "Recoverability: Alpha (three-parameter model)",
             "True (Generative) Alpha", "Estimated Alpha")
recover_plot(three_parameter_model_estimates$risk_seeking_true, three_parameter_model_estimates$risk_seeking_estimated,
             "Recoverability: Risk-Seeking (three-parameter model)",
             "True (Generative) Risk-Seeking", "Estimated Risk-Seeking")
recover_plot(three_parameter_model_estimates$learning_rate_true, three_parameter_model_estimates$learning_rate_estimated,
             "Recoverability: Learning Rate (three-parameter model)",
             "True (Generative) Learning Rate", "Estimated Learning Rate")

#=========================================================================#
# 10. Hierarchical Bayes (between-subjects)                               #
#=========================================================================#

# The group-level analysis with Parametric Empirical Bayes (PEB) from the
# Matlab script (PEB = 1: spm_dcm_peb, spm_dcm_peb_bmc, spm_dcm_peb_review)
# is not translated to R. The fitted models are saved in GCM_2.RData and
# GCM_3.RData (lists of DCMs with Ep, Cp, F, prior and posterior).

}

#==========================================================================
# This completes the tutorial script. By adapting these scripts you can
# now build a generative model of a task, run simulations, assess parameter
# recoverability, and do Bayesian model comparison. See the main text for
# further explanation of other aspects of these steps.
