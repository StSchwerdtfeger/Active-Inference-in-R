#########################################################################
#-----------------------------------------------------------------------#
# Calculating the novelty term in expected free energy when learning    #
# 'A' matrix concentration parameters (which drives parameter           #
# exploration)                                                          #
#-----------------------------------------------------------------------#
#########################################################################

# R conversion of the Supplementary Matlab code (EFE_learning_novelty_term.m)
# for: "A Step-by-Step Tutorial on Active Inference Modelling and its
# Application to Empirical Data", by Ryan Smith, Karl J. Friston,
# Christopher J. Whyte

# Conversion by Steffen Schwerdtfeger

rm(list = ls())

#############
# Functions #
#############

# normalize columns of 'a' to get the likelihood matrix 'A'
# (Matlab: col_norm at the end of the script)
col_norm = function(A_norm){
  norm_constant = colSums(A_norm)          # normalizing constant from sum of columns
  sweep(A_norm, 2, norm_constant, "/")     # divide columns by constant
}

#-- 'a' = concentration parameters for likelihood matrix 'A'

# small concentration parameter values
a1 = matrix(c(.25, 1,
              .75, 1),
            nrow = 2, byrow = TRUE)

# intermediate concentration parameter values
a2 = matrix(c(2.5, 10,
              7.5, 10),
            nrow = 2, byrow = TRUE)

# large concentration parameter values
a3 = matrix(c(25, 100,
              75, 100),
            nrow = 2, byrow = TRUE)

# normalize columns in 'a' to get likelihood matrix 'A' (see col_norm
# function above)
A1 = col_norm(a1)
A2 = col_norm(a2)
A3 = col_norm(a3)

# calculate 'a_sum': each entry is the sum of its column
# (written out entry by entry in the Matlab script)
a1_sum = matrix(colSums(a1), nrow = 2, ncol = 2, byrow = TRUE)
a2_sum = matrix(colSums(a2), nrow = 2, ncol = 2, byrow = TRUE)
a3_sum = matrix(colSums(a3), nrow = 2, ncol = 2, byrow = TRUE)

# element wise inverse for 'a' and 'a_sum'
inv_a1 = 1/a1
inv_a2 = 1/a2
inv_a3 = 1/a3

inv_a1_sum = 1/a1_sum
inv_a2_sum = 1/a2_sum
inv_a3_sum = 1/a3_sum

# 'W' term for 'a' matrix
W1 = .5*(inv_a1 - inv_a1_sum)
W2 = .5*(inv_a2 - inv_a2_sum)
W3 = .5*(inv_a3 - inv_a3_sum)

# Note: W is the same quantity as spm_wnorm() in the simulation scripts
# (SimpSimScript.R, spm_MDP_VB_X_tutorial.R), with the opposite sign:
# spm_wnorm(a) = (1/colsum - 1/a)/2 = -W. There, the novelty term is
# subtracted from the (negative) expected free energy G, which amounts to the
# same thing.

# beliefs over states under a policy at a time point
s_pi_tau = c(.9, .1)

# predictive posterior over outcomes (A %*% s_pi_tau = predicted o_pi_tau)
A1s = as.vector(A1 %*% s_pi_tau)
A2s = as.vector(A2 %*% s_pi_tau)
A3s = as.vector(A3 %*% s_pi_tau)

# W term multiplied by beliefs over states under a policy at a time point
W1s = as.vector(W1 %*% s_pi_tau)
W2s = as.vector(W2 %*% s_pi_tau)
W3s = as.vector(W3 %*% s_pi_tau)

# compute novelty using the dot product (Matlab: dot)
Novelty_smallCP        = sum(A1s*W1s)
Novelty_intermediateCP = sum(A2s*W2s)
Novelty_largeCP        = sum(A3s*W3s)

# show results
cat("\nNovelty term for small concentration parameter values:\n")
print(Novelty_smallCP)
cat("\nNovelty term for intermediate concentration parameter values:\n")
print(Novelty_intermediateCP)
cat("\nNovelty term for large concentration parameter values:\n")
print(Novelty_largeCP)

# Smaller concentration parameters (less confident beliefs about the
# likelihood) give a larger novelty term, i.e. a stronger drive to explore
# and learn about the state-outcome mapping.
