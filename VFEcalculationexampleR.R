#################################################
#-----------------------------------------------#
# Variational free energy calculation example   #
#-----------------------------------------------#
#################################################

# R conversion of the Supplementary Matlab code (VFE_calculation_example.m)
# for: "A Step-by-Step Tutorial on Active Inference Modelling and its
# Application to Empirical Data", by Ryan Smith, Karl J. Friston,
# Christopher J. Whyte

# Conversion by Steffen Schwerdtfeger

rm(list = ls())

True_observation = c(1, 0)  # Set observation; Note that this could be set
                            # to include more observations. For example,
                            # it could be set to c(0, 0, 1) to present a third
                            # observation. Note that this would require
                            # adding a corresponding third row to the
                            # Likelihood matrix below to specify the
                            # probabilities of the third observation under
                            # each state. One could similarly add a third
                            # state by adding a third entry into the Prior
                            # and a corresponding third column into the
                            # likelihood.

####################
# Generative Model #
####################

# Specify Prior and likelihood

Prior = c(.5, .5)  # Prior distribution p(s)

Likelihood = matrix(c(.8, .2,
                      .2, .8),
                    nrow = 2, byrow = TRUE)  # Likelihood distribution p(o|s):
                                             # columns = states, rows = observations

Likelihood_of_observation = as.vector(t(Likelihood) %*% True_observation)

Joint_probability = Prior*Likelihood_of_observation  # Joint probability
                                                     # distribution p(o,s)

Marginal_probability = sum(Joint_probability)  # Marginal observation
                                               # probabilities p(o)

#################################
# Bayes theorem: exact posterior #
#################################

# This is the distribution we want to approximate using variational
# inference. In many practical applications, we can not solve for this
# directly.

Posterior = Joint_probability/Marginal_probability  # Posterior given true observation p(s|o)

cat("\nExact Posterior:\n")
print(Posterior)

###########################
# Variational Free Energy #
###########################

# Note: q(s) = approximate posterior belief: we want to get this as close as
# possible to the true posterior p(s|o) after a new observation.

# Different decompositions of Free Energy (F)

# 1. F = E_q(s)[ln(q(s)/p(o,s))]

# 2. F = E_q(s)[ln(q(s)/p(s))] - E_q(s)[ln(p(o|s))]  # Complexity-accuracy
#                                                    # version

# The first term can be interpreted as a complexity term (the KL divergence
# between prior beliefs p(s) and approximate posterior beliefs q(s)). In
# other words, how much beliefs have changed after a new observation.

# The second term (excluding the minus sign) is the accuracy or (including the
# minus sign) the entropy (= expected surprisal) of observations given
# approximate posterior beliefs q(s). Written in this way
# free-energy-minimisation is equivalent to a statistical Occam's razor,
# where the agent tries to find the most accurate posterior belief that also
# changes its beliefs as little as possible.

# 3. F = E_q(s)[ln(q(s)) - ln(p(s|o)p(o))]

# 4. F = E_q(s)[ln(q(s)/p(s|o))] - ln(p(o))

# These two versions similarly show F in terms of a difference between
# q(s) and the true posterior p(s|o). Here we focus on #4.

# The first term is the KL divergence between the approximate posterior q(s)
# and the unknown exact posterior p(s|o), also called the relative entropy.

# The second term (excluding the minus sign) is the log evidence or (including
# the minus sign) the surprisal of observations. Note that ln(p(o)) does
# not depend on q(s), so its expectation value under q(s) is simply ln(p(o)).

# Since this term does not depend on q(s), minimizing free energy means that
# q(s) comes to approximate p(s|o), which is our unknown, desired quantity.

# 5. F = E_q(s)[ln(q(s)) - ln(p(o|s)p(s))]

# We will use this decomposition for convenience when doing variational
# inference below. Note how this decomposition is equivalent to the expression
# shown in Figure 3 - F = E_q(s)(ln(q(s)/p(o,s)) - because ln(x)-ln(y) = ln(x/y)
# and p(o|s)p(s) = p(o,s)

##########################
# Variational inference #
##########################

Initial_approximate_posterior = Prior  # Initial approximate posterior distribution.
                                       # Set this to match generative model prior

# Calculate F (written out for both states, as in the Matlab script;
# equivalent: sum(q*(log(q) - log(Joint_probability))))
Initial_F = Initial_approximate_posterior[1]*(log(Initial_approximate_posterior[1]) -
              log(Joint_probability[1])) + Initial_approximate_posterior[2]*
              (log(Initial_approximate_posterior[2]) - log(Joint_probability[2]))

Optimized_approximate_posterior = Posterior  # Set approximate distribution to true posterior

# Calculate F
Minimized_F = Optimized_approximate_posterior[1]*(log(Optimized_approximate_posterior[1]) -
                log(Joint_probability[1])) + Optimized_approximate_posterior[2]*
                (log(Optimized_approximate_posterior[2]) - log(Joint_probability[2]))

# We see that F is lower when the approximate posterior q(s) is closer to
# the true distribution p(s|o)

cat("\nInitial Approximate Posterior:\n")
print(Initial_approximate_posterior)

cat("\nInitial Variational Free Energy:\n")
print(Initial_F)

cat("\nOptimized Approximate Posterior:\n")
print(Optimized_approximate_posterior)

cat("\nMinimized Variational Free Energy:\n")
print(Minimized_F)

# Note: at the exact posterior, F equals the surprisal of the observation,
# -log(p(o)) (decomposition 4, with the KL term equal to zero):
cat("\nSurprisal -log(p(o)):\n")
print(-log(Marginal_probability))
