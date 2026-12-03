# Active-Inference-in-R

 R conversion of matlab code from the supplemantary material
 of the paper "A Tutorial on Active Inference Modelling and its Application to Empirical Data" 
 by Ryan Smith, Karl Friston and Christopher J. Whyte.

 Link to paper: https://www.sciencedirect.com/science/article/pii/S0022249621000973
 
 Original Matlab code also available here (Ryan Smith's github):  https://github.com/rssmith33/Active-Inference-Tutorial-Scripts

 Conversion to R by Steffen Schwerdtfeger

 Feedback or contributions always welcome.
 
After some years of delay, the code has been finally revised, optimized and completed (will still do some testing in the near future). The new version of the SimpSimScript now finally includes plotting routines that look identical to the matlab output. The rest of the scripts of the active inference tutorial are also finally finished (exceptions: the PEB / group level part in the AI_guide script, which however is also not necessarily needed and not performed via the scripts, but potentially there to use...).
A R test script (test_equivalence.R) is also included to check for equivalence between the Matlab and R output. The SimpSimScript and other scripts were also optimized for performance (multi-core use etc.). The test_equivalence script also checks the time, however, this is something I might optimize the future, since I am not sure how valid the matlab results are (need quite some tweeking). I also still have to test the Sim = 4 and Sim 5 for the AI_guide script, but will do so soon.


# Note on AI usage:
AI helped a lot by sorting out the plotting routines (was very difficult, since not every part of the respective SPM functions were used), fixing bugs I got stuck a few years ago (e.g. for the translation of B_norm function) and performance optimizations of the scripts and in general helped with the last steps, given previously finished scripts and incomplete scetches I had written for the more complex scripts in the past (Step_by_Step_AI_guide...)... I still have go through most of the comments of the AI_guide and the Hierarchical model script a couple of times again after I optimized the code several times (to make sure AI usage for the optimization hasn't added anything weird/false), delete only Matlab specific comments and check those that are R specific, but so far it seems to be a well performing translation and I am happy that I was able to finally finish it. The performance test results I did on my machine have also been added to the repo. The next weeks I will get back to this to do some final checks... 
 

# CONVERTED SO FAR (finally all tutorial scripts of the repository, whoop!!):

| Matlab script | R script |
|---|---|
| Pencil_and_paper_exercise_solutions.m | PencilandPaperExampleinR.R |
| Prediction_error_example.m | PredictionerrorexampleR.R |
| Message_passing_example.m | MessagepassingexampleR.R |
| EFE_Precision_Updating.m | EFEprecisionupdatingR.R |
| VFE_calculation_example.m | VFEcalculationexampleR.R |
| EFE_learning_novelty_term.m | EFElearningnoveltytermR.R |
| Simplified_simulation_script.m | SimpSimScript.R (complete, incl. plots) and SimpSimScript.Rmd |
| spm_MDP_VB_X_tutorial.m | ActiveInference_R/spm_MDP_VB_X_tutorial.R |
| spm_MDP_VB_trial.m, spm_MDP_VB_LFP.m, spm_MDP_VB_ERP_tutorial.m, spm_MDP_VB_game_tutorial.m | ActiveInference_R/spm_MDP_plots.R |
| Estimate_parameters.m (incl. the SPM functions it needs) | ActiveInference_R/Estimate_parameters.R |
| Step_by_Step_AI_Guide.m | ActiveInference_R/Step_by_Step_AI_Guide.R |
| Step_by_Step_Hierarchical_Model.m | ActiveInference_R/Step_by_Step_Hierarchical_Model.R |

All scripts now use base R only (exception: optionally MessagepassingexampleR.R calls `matlab::imagesc()`, if given, for one plot without attaching the package). The results were checked against the Matlab originals with SPM12 functions.


# Notes / fixes for theh R code/version:
- The functions in the R scripts (simulation engine, SPM helpers, plotting routines,
  parameter estimation) are often stripped-down versions of the Matlab/SPM originals: they
  contain only what the tutorial scripts and the paper use. This was very daunting to translate...
- PredictionerrorexampleR.R: the ambiguity term had a missing minus sign (now 0.656
  and 0.518, as in Matlab). `B_t2` is now normalised as in Matlab (column softmax of
  the transpose); the old version gave the same numbers only because the result is
  symmetric.
- MessagepassingexampleR.R: `library(matlab)` removed, since it masks base functions
  like `sum()`, `find()`, `fix()` and `reshape()` for the whole R session.
- SimpSimScript.R: see the changelog at the top of the script (bug fixes, the updated
  forgetting rule, softmaxCOL kept as a commented relic imcl. B_norm2 that I was finally able to solve...).


## Corrections and deliberate differences to the Matlab code:

I am not sure about some of the details of the issues I found below. I stumbled across them myself during translation (due to some of them I got stuck and quit a few years ago) and so far I mostly checked the problems only myself and via AI analysis, not via confirmation of the original authors:

**Corrections of the Matlab code** (R follows the correct version):

* `MDP.Fc` (free energy of `c`): wrong indices in the Matlab code? The line " MDP(m).Fc(f) = - spm_KL_dir(MDP(m).c{g},pC{g});" uses f as index, even though there is no f in the loop?

* Learning of `c` (prior preferences; optional), when `mdp.c` has one column: the engine repeats `MDP.c` to all `T` time points at the start, but not `MDP.c_0`, so the learning rule then indexes `c_0{g}(:,t)` beyond its single column and stops with an index error (for `T = 1` the other branch is used, which refers to an undefined variable `c_0`). Learning works in Matlab only if `mdp.c` and `mdp.c_0` both have `T` columns. In R the floor `c_0` is repeated together with `c`, so both cases work...

* `Step_by_Step_AI_Guide.m`, `Sim = 5`: the printed average log-likelihood and action probability of the 3-parameter model are the 2-parameter values (printed twice).
* `Simplified_simulation_script.m`: outcomes are sampled from the agent's model `a` instead of the generative process `A` (with `Gen_model = 2` the hints shown to the agent were random, meaning 50/50 for left/right for the whole trial, where A gives correct hints). The R script uses `A` and the test script patches the temporary Matlab copy in the same way in order to fit the results.

* Corrections of earlier R versions (details in the header of
`SimpSimScript.R`): preferences `C[, t]` vs `C[, timestep]` in the expected free
energy, the column sums in `spm_wnorm`, `MDP$u` returning the initial zeros,
the column-wise normalisations (pitfall 1).

* Forgetting. The paper (eq. 34) uses `a = omega*a + eta*da`, with
`omega = 1` meaning no forgetting. The Matlab update of 8/28/2024 changed this
to a decay towards floor values `a_0`, `d_0`, …, with `omega = 0` meaning no
forgetting. The main script was adapted in Matlab, the hierarchical script
was not: it has no floor values, so the updated Matlab function stops with an
error, and the unchanged default `omega = 1` would erase all learning after
each trial. In R, missing floor values are set to the initial concentration
parameters and the default `omega` is 0, which reproduces the behaviour intended
in the tutorial paper (at least as far as I understood it, which is limited since 80-90%% of the code was translated years ago and I just tried to get correct intermediate results and can't say, I fully understood all of the processes to be able to explain them on the fly, due to the complexity of math and code...).

* Hierarchical model, level-2 likelihood (paper text and Matlab script differ).
The paper (code box before Fig. 16) specifies `mdp.a = a_2` for the second-level
model, i.e. the agent's likelihood is `a_2`, a noisy (less precise) version of
`A_2`. The published Matlab script defines the same `a2` but stores it as
`mdp.a2`, which turns out to be a field the inversion routine never reads, so there the agent simply uses the exact `A_2`. The R script follows the paper (`mdp$a = a2`), so its
results differ from the published Matlab script; replace `mdp$a` by `mdp$a2`
to reproduce the script. The two versions also give different ERPs (summed
level-2 ERP of trial 10, as in Fig. 16): with `mdp$a2` (script) the response
to the global deviant peaks at 0.37 against 0.24 for the global standard (the
larger P300 of Fig. 16). with `mdp$a = a2` (paper text) the two responses are
similar (0.21 for the deviant, 0.23 for the standard). 

* Kept as in Matlab (marked with comments): the "best-fit" 3-parameter model in
`Sim = 5` uses the true learning rate where the paper describes this check as using
the best-fit parameters.

* SPM version. `spm_KL_dir` and `spm_betaln` follow the SPM12 release
(`spm_KL_dir.m` revision 7382, 2018). The current version of these two files on
the SPM GitHub page floors the concentration parameters at exp(-16)/exp(-32)
and omits the 1/32 in the digamma term. This changes the reported free energies
of the parameters (`Fa to Fe`) by a few percent when such an SPM version is on
the Matlab path...


# Testing against Matlab:
test_equivalence.R runs every R script and its Matlab original (Matlab R2019a+ with SPM12) with the same random numbers, compares the results (e.g. MDP.X, F, G,
learned parameters, ERPs) and reports the running times of both versions. Set the pats
at the top of the script. Documented differences between the versions (e.g. the outcome sampling bug of the Matlab Simplified script) are applied to temporary copies only; see the NOTES in the script. Timing: with `warm_up = TRUE` (default) every script runs twice in the same session and the second run is timed, because the first Matlab run includes the start-up of graphics, the path search and the first call of each function. The first-run times are in the csv file (`*_cold`). `time_matlab` is the computation only (a third run with the SPM plot functions switched off). The column `time_matlab_with_plots` includes plotting. Besides the beliefs and free energies the test also compares the predicted outcomes `O`, the per-policy beliefs `Q` and the policy precision `w`. The values Fa to Fe depend on the SPM version (newer `spm_KL_dir`/`spm_betaln` floor the parameters and omit the 1/32); the test used the SPM12 version...


## Tutorial for some basic math/physics (information theory) of active inference (I hadn't touched this in a while, I will update it in the next weeks/month when I find time): https://journal.medicine.berlinexchange.de/pub/bi7ccdsa 
