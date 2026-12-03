###########################################################################
# test_equivalence.R                                                      #
#                                                                         #
# Tests the R translations of the active inference tutorial scripts       #
# against the Matlab originals (Smith, Friston & Whyte, 2022), and        #
# compares their running times.                                           #
#                                                                         #
# How it works:                                                           #
#  - Every test copies the Matlab and the R script into a temporary       #
#    folder and applies small, documented patches to the copies (settings #
#    such as Sim or Gen_model, and the documented differences between the #
#    versions, see NOTES below). The original files are not changed.      #
#  - Both versions run in their own process (Matlab or Octave in batch    #
#    mode, R via Rscript) and draw the SAME random numbers: rand (Matlab) #
#    and runif (R) are replaced by a function that reads a shared stream  #
#    of uniform random numbers.                                           #
#  - After each run, selected results (e.g. MDP.X, MDP.F, learned         #
#    parameters, ERPs) are written to text files with 17 significant      #
#    digits and compared: maximum absolute difference and a relative      #
#    difference (absolute difference / max(1, largest absolute value)).   #
#  - Running times are measured inside each process (script only,         #
#    without starting Matlab/R). They include the small overhead of the   #
#    shared random numbers on both sides.                                 #
#                                                                         #
# Requirements: R (base only; knitr for the .Rmd test), and Matlab        #
# (R2019a or later, for -batch) with SPM12 incl. toolbox/DEM, or GNU      #
# Octave as a fallback.                                                   #
#                                                                         #
# Usage: set the paths under "Settings", then run the whole file, e.g.    #
#   Rscript test_equivalence.R      (or source() it in RStudio)           #
# The scripts under test run in separate processes, so your R session is  #
# not affected. Results: console summary, equivalence_summary.csv and     #
# equivalence_details.csv in the working directory.                       #
#                                                                         #
# Reading the results:                                                    #
#  - PASS: relative difference <= tol. Values that agree to about 1e-15   #
#    are identical up to floating point rounding.                         #
#  - The last comparison of each test ("getappdata(0,'eq_pos')") is the   #
#    number of random numbers used: if it differs, the two versions drew  #
#    random numbers in a different order, and every later random choice   #
#    differs too.                                                         #
#  - An error in the note column after all comparisons passed usually     #
#    comes from a plot at the end of a script (e.g. a missing SPM plot    #
#    function); the compared results were computed before.                #
#                                                                         #
# Author: Steffen Schwerdtfeger (with Claude)                             #
###########################################################################


###########################################################################
# Settings                                                                #
###########################################################################

# PATHS: use forward slashes, e.g. "C:/Users/name/Documents/...", or double
# backslashes ("C:\\Users\\..."). A single backslash starts an escape
# sequence in R strings, so "C:\Users\..." gives the error
# "'\U' used without hex digits in character string".

# Matlab or Octave executable (full path if it is not on the system PATH),
# e.g. "C:/Program Files/MATLAB/R2024a/bin/matlab.exe"
matlab_cmd = "matlab"

# Folder with the original Matlab tutorial scripts (Step_by_Step_AI_Guide.m,
# spm_MDP_VB_X_tutorial.m, Simplified_simulation_script.m, ...)
matlab_dir = "C:/Users/stsch/Documents/MATLAB/Active-Inference-Tutorial-Scripts-main"

# SPM12 folder (spm12/ and spm12/toolbox/DEM are added to the Matlab path);
# NULL if SPM12 is already on the Matlab path
spm_dir = "C:/Users/stsch/Documents/MATLAB/spm12-main"

# Folder with the R scripts. The scripts are found by their file names
# anywhere inside this folder (all in one folder, or in subfolders such as
# OtherScripts/ and ActiveInference_R/). Scripts that use the simulation
# engine need spm_MDP_VB_X_tutorial.R etc. in the same folder.
r_dir = "C:/Users/stsch/Dropbox/R_wd/Active-Inference-in-R-main/Active-Inference-in-R-main"

# Run the long simulations as well (Sim = 4: one model inversion, Sim = 5:
# 12 model inversions; together about an hour per language)?
run_long = FALSE

# Number of runs per script for the timing (the median is reported; the
# results are compared for the first run). 1 = single run.
timing_runs = 1

# Run every script twice in the same Matlab/R session and report the time of
# the second run? The first run then only warms up: Matlab needs seconds for
# the first figure, for searching the path (SPM has thousands of files) and
# for the first call of each function; R needs less, but also profits. The
# times of the first runs are listed separately (columns *_cold of the
# csv file). FALSE = time only the first run. (Never for the long tests.)
warm_up = TRUE

# Time limit (seconds) for one Matlab or R run of a short test; a run that
# takes longer is stopped and reported as an error (the long tests have none)
timeout_s = 900

# Tolerance for the relative difference (default for all comparisons; some
# comparisons use a larger value, see the test definitions)
tol = 1e-10

# Only run tests whose name contains one of these strings (NULL = all)
only = NULL

# Keep the temporary folders (for inspection)?
keep_tmp = FALSE


###########################################################################
# NOTES: documented differences, applied to the TEMPORARY copies          #
###########################################################################
#  1. Simplified_simulation_script.m samples the outcomes from the agent's
#     model 'a' instead of the generative process 'A' (bug 4 in the
#     changelog of SimpSimScript.R). The Matlab copy is patched to use A.
#  2. Forgetting: the updated spm_MDP_VB_X_tutorial.m (8/28/2024) needs floor
#     values a_0, d_0, ... (the hierarchical script has none) and defaults to
#     omega = 1, which now means complete forgetting. The R engine sets
#     missing floors to the initial concentration parameters and defaults to
#     omega = 0 (no forgetting). The Matlab copy of the engine is patched the
#     same way. Scripts that set omega and the floors themselves are not
#     affected.
#  3. Step_by_Step_Hierarchical_Model.R uses mdp$a = a2 as in the paper; the
#     Matlab script uses mdp.a2. The R copy is patched to the Matlab version.
#  4. Parallel computing (n_workers) is switched off in the R copy of the AI
#     guide, so that all random numbers come from the shared stream.
#  5. Sim = 5: inside the parameter fitting, the engine also draws random
#     numbers (hidden states that do not affect the likelihood), and the R
#     fitting needs fewer model runs per iteration (7 instead of 9). To keep
#     the random numbers aligned, both versions restart the shared stream at
#     a fixed position for each simulated participant.
#  6. Octave only: local functions at the end of a script are moved to their
#     own files, commas are added in matrices like [p 1-p], figures are not
#     shown, and three plot functions are replaced (spm_figure, which needs
#     the SPM GUI [also replaced in Matlab, see NOTE 8], spm_MDP_VB_game_tutorial, which uses fill() in a way that
#     Octave does not support, and spm_plot_ci, which is very slow in Octave).
#     None of this changes the compared results.
#  7. spm_KL_dir.m and spm_betaln.m (values Fa...Fe) are put in front of the
#     Matlab path in the SPM12 version. Newer SPM versions (2022 and later)
#     floor the concentration parameters at exp(-16)/exp(-32) and leave out
#     the 1/32, which changes Fa...Fe by a few percent (the F values are
#     only reported, they do not influence the simulation). The R scripts
#     follow the SPM12 version that the tutorial was written with.
#  8. spm_figure.m (plots only) is replaced by one invisible figure in Matlab
#     as well: SPM's builds a full GUI per figure (seconds each), which
#     would dominate the timing of scripts that are fast to compute.
#  9. Timing: with warm_up = TRUE every script runs twice in one session and
#     the second run is timed (see Settings). The random numbers are
#     restarted for the second run, so the compared results come from it.
#     A third Matlab run (after the values were saved) uses empty versions of
#     the SPM plot functions (spm_MDP_VB_trial, spm_MDP_VB_LFP,
#     spm_MDP_VB_game_tutorial, spm_plot_ci), so that time_matlab is the
#     computation only; time_matlab_with_plots is the second run including
#     the plots. The R time includes its plots (base R graphics into a null
#     device, which is cheap), so the ratio is, if anything, unfavourable to R.
#     Not compared: MDP.rt (simulated reaction time, measured with tic/toc).


###########################################################################
# Test definitions                                                        #
###########################################################################
# name, Matlab script, R script (relative to r_dir), patches for the
# Matlab and R copies (regular expression -> replacement; each must match),
# and the comparisons: Matlab expression, R expression [, tolerance].

cmp = function(...) {
  x = list(...)
  data.frame(m   = sapply(x, `[`, 1),
             r   = sapply(x, `[`, 2),
             tol = sapply(x, function(e) if (length(e) > 2) as.numeric(e[3]) else NA),
             stringsAsFactors = FALSE)
}

# results of spm_MDP_VB_X_tutorial (single trial): Matlab name, R name
mdp_fields = function(m, r, tolx = NA) {
  # (rt, the simulated reaction time, is not compared: it is measured with tic/toc)
  f = c("X{1}", "X{2}", "Q{1}", "Q{2}", "R", "P", "F", "G", "H", "w", "un", "wn", "dn",
        "xn{1}", "xn{2}", "vn{1}", "vn{2}", "O", "o", "s", "u")
  fr = c('X[[1]]', 'X[[2]]', 'Q[[1]]', 'Q[[2]]', 'R', 'P', 'F', 'G', 'H', 'w', 'un', 'wn', 'dn',
         'xn[[1]]', 'xn[[2]]', 'vn[[1]]', 'vn[[2]]', 'O', 'o', 's', 'u')
  do.call(cmp, lapply(seq_along(f), function(i)
    if (f[i] == "O")     # predicted outcomes of all modalities, stacked
      c(sprintf("vertcat(%s.O{:})", m), sprintf("unlist(%s$O)", r), tolx)   # (cell [g,t] of one-hot vectors)
    else c(paste0(m, ".", f[i]), paste0(r, "$", fr[i]), tolx)))
}

# results of a sequence of trials, concatenated over trials
mdp_trials = function(m, r, fields = c("o", "s", "u", "R", "F", "G")) {
  do.call(cmp, lapply(fields, function(f)
    c(sprintf("[%s.%s]", m, f),
      sprintf('do.call(cbind, lapply(%s, function(x) x[["%s"]]))', r, f))))
}

# Simplified simulation script: patches for the Matlab copy (Gen_model and
# NOTE 1) and the comparisons (Gen_model = 2 adds the learned a and e)
simp_patch_m = function(gen) list(
  c("^Gen_model = [0-9];", sprintf("Gen_model = %d;", gen)),
  c("a\\{modality ?\\}\\(:,true_states\\(1,t\\),true_states\\(2,t\\)\\)",
    "A{modality}(:,true_states(1,t),true_states(2,t))"))

simp_compare = function(gen) {
  x = cmp(c("MDP.X{1}", "MDP$X[[1]]"), c("MDP.X{2}", "MDP$X[[2]]"),
          c("MDP.R", "MDP$R"), c("MDP.P", "MDP$P"),
          c("MDP.F", "MDP$VFE"), c("MDP.G", "MDP$EFE"),
          c("MDP.w", "MDP$w"), c("MDP.un", "MDP$un"), c("MDP.wn", "MDP$wn"),
          c("MDP.dn", "MDP$dn"), c("MDP.xn{1}", "MDP$xn[[1]]"), c("MDP.xn{2}", "MDP$xn[[2]]"),
          c("MDP.vn{1}", "MDP$vn[[1]]"), c("MDP.s", "MDP$s"),
          c("MDP.o", "MDP$o"), c("MDP.u", "MDP$u"),
          c("MDP.d{1}", "MDP$d[[1]][[1]]"), c("MDP.Fd", "MDP$Fd"))
  if (gen == 2) x = rbind(x, cmp(c("MDP.a{1}", "unlist(MDP$a[[1]])"), c("MDP.a{2}", "unlist(MDP$a[[2]])"),
                                 c("MDP.e", "MDP$e"), c("MDP.Fa", "MDP$Fa"), c("MDP.Fe", "MDP$Fe")))
  x
}

tests = list(

  list(name = "Pencil and paper, static perception",
       m = "Pencil_and_paper_exercise_solutions.m",
       r = "PencilandPaperExampleinR.R",
       compare = cmp(c("s", "s"))),

  list(name = "Pencil and paper, dynamic perception",
       m = "Pencil_and_paper_exercise_solutions.m",
       r = "PencilandPaperExampleinR.R",
       patch_m = list(c("DROP_RETURNS", "1")),
       compare = cmp(c("Qs(:,end)", "qs"))),

  list(name = "Prediction errors, state",
       m = "Prediction_error_example.m",
       r = "PredictionerrorexampleR.R",
       compare = cmp(c("B_t2_cross", "Bt2cross"), c("state_error", "stateError"),
                     c("v", "v"), c("s", "s"))),

  list(name = "Prediction errors, outcome (risk, ambiguity)",
       m = "Prediction_error_example.m",
       r = "PredictionerrorexampleR.R",
       patch_m = list(c("DROP_RETURNS", "1")),
       compare = cmp(c("risk_1", "risk1"), c("risk_2", "risk2"),
                     c("ambiguity_1", "amb1"), c("ambiguity_2", "amb2"))),

  list(name = "Message passing, example 1",
       m = "Message_passing_example.m",
       r = "MessagepassingexampleR.R",
       patch_m = list(c("TRUNCATE_AT", "^%% Example 2")),
       compare = cmp(c("qs_plot", "as.matrix(qsPLOT)"))),

  list(name = "Message passing, example 2",
       m = "Message_passing_example.m",
       r = "MessagepassingexampleR.R",
       compare = cmp(c("xn", "aperm(array(unlist(xn), c(2, 16, 2, 2)), c(2, 1, 3, 4))"),
                     c("ERP", "as.matrix(ERPplusZERO)"))),

  list(name = "EFE precision updating",
       m = "EFE_Precision_Updating.m",
       r = "EFEprecisionupdatingR.R",
       compare = cmp(c("gamma", "gamma"), c("pi_0", "pi_0"), c("pi_posterior", "pi_posterior"),
                     c("gamma_dopamine", "unlist(gamma_dopamineLIST)"),
                     c("policies_neural", "x"))),

  list(name = "VFE calculation",
       m = "VFE_calculation_example.m",
       r = "VFEcalculationexampleR.R",
       compare = cmp(c("Posterior", "Posterior"), c("Initial_F", "Initial_F"),
                     c("Minimized_F", "Minimized_F"))),

  list(name = "EFE novelty term",
       m = "EFE_learning_novelty_term.m",
       r = "EFElearningnoveltytermR.R",
       compare = cmp(c("Novelty_smallCP", "Novelty_smallCP"),
                     c("Novelty_intermediateCP", "Novelty_intermediateCP"),
                     c("Novelty_largeCP", "Novelty_largeCP"))),

  list(name = "Simplified simulation, Gen_model = 1",
       m = "Simplified_simulation_script.m", r = "SimpSimScript.R",
       patch_m = simp_patch_m(1),
       patch_r = list(c("^Gen_model = [0-9]", "Gen_model = 1"), c("^run_seed  = .*", "run_seed = 1")),
       compare = simp_compare(1)),

  list(name = "Simplified simulation, Gen_model = 2",
       m = "Simplified_simulation_script.m", r = "SimpSimScript.R",
       patch_m = simp_patch_m(2),
       patch_r = list(c("^Gen_model = [0-9]", "Gen_model = 2"), c("^run_seed  = .*", "run_seed = 1")),
       compare = simp_compare(2)),

  # R Markdown version: the R code is extracted with knitr::purl (needs knitr)
  list(name = "SimpSimScript.Rmd, Gen_model = 1",
       m = "Simplified_simulation_script.m", r = "SimpSimScript.Rmd",
       patch_m = simp_patch_m(1),
       patch_r = list(c("^list\\(Gen_model = [0-9]L\\)", "list(Gen_model = 1L, seed = 1)")),
       compare = simp_compare(1)),

  list(name = "SimpSimScript.Rmd, Gen_model = 2",
       m = "Simplified_simulation_script.m", r = "SimpSimScript.Rmd",
       patch_m = simp_patch_m(2),
       patch_r = list(c("^list\\(Gen_model = [0-9]L\\)", "list(Gen_model = 2L, seed = 1)")),
       compare = simp_compare(2)),

  list(name = "AI guide, Sim = 1 (single trial)",
       m = "Step_by_Step_AI_Guide.m",
       r = "Step_by_Step_AI_Guide.R",
       patch_m = list(c("^Sim = [0-9];", "Sim = 1;")),
       patch_r = list(c("^Sim = [0-9]", "Sim = 1"), c("^n_workers = NULL", "n_workers = 1")),
       compare = mdp_fields("MDP", "MDP")),

  list(name = "AI guide, Sim = 2 (learning)",
       m = "Step_by_Step_AI_Guide.m",
       r = "Step_by_Step_AI_Guide.R",
       patch_m = list(c("^Sim = [0-9];", "Sim = 2;")),
       patch_r = list(c("^Sim = [0-9]", "Sim = 2"), c("^n_workers = NULL", "n_workers = 1")),
       compare = rbind(mdp_trials("MDP", "MDP"),
                       cmp(c("MDP(end).d{1}", 'MDP[[length(MDP)]]$d[[1]]'),
                           c("[MDP.Fd]", 'unlist(lapply(MDP, function(x) x$Fd))')))),

  list(name = "AI guide, Sim = 3 (reversal learning)",
       m = "Step_by_Step_AI_Guide.m",
       r = "Step_by_Step_AI_Guide.R",
       patch_m = list(c("^Sim = [0-9];", "Sim = 3;")),
       patch_r = list(c("^Sim = [0-9]", "Sim = 3"), c("^n_workers = NULL", "n_workers = 1")),
       compare = rbind(mdp_trials("MDP", "MDP"),
                       cmp(c("MDP(end).d{1}", 'MDP[[length(MDP)]]$d[[1]]')))),

  list(name = "AI guide, Sim = 4 (parameter estimation)", long = TRUE, random_count = FALSE,
       m = "Step_by_Step_AI_Guide.m",
       r = "Step_by_Step_AI_Guide.R",
       patch_m = list(c("^Sim = [0-9];", "Sim = 4;")),
       patch_r = list(c("^Sim = [0-9]", "Sim = 4"), c("^n_workers = NULL", "n_workers = 1")),
       compare = cmp(c("[MDP.o]", 'do.call(cbind, lapply(MDP, function(x) x$o))'),
                     c("[DCM.Ep.alpha DCM.Ep.rs]", "unlist(DCM$Ep)", 1e-6),
                     c("DCM.Cp", "DCM$Cp", 1e-6), c("DCM.F", "DCM$F", 1e-6))),

  list(name = "AI guide, Sim = 5 (model comparison)", long = TRUE, random_count = FALSE,
       m = "Step_by_Step_AI_Guide.m",
       r = "Step_by_Step_AI_Guide.R",
       patch_m = list(c("^Sim = [0-9];", "Sim = 5;"), c("^PEB = [0-9];", "PEB = 0;"),
                      # restart the shared random numbers for each participant
                      c("^(\\s*)MDP_temp = MDP;", "\\1eq_seek(); MDP_temp = MDP;")),
       patch_r = list(c("^Sim = [0-9]", "Sim = 5"), c("^n_workers = NULL", "n_workers = 1"),
                      c("^set\\.seed\\(seed\\)", "set.seed(seed); eq_seek()")),
       compare = cmp(c("F_2_params", "F_2_params", 1e-6), c("F_3_params", "F_3_params", 1e-6),
                     c("Sim_params_2", "Sim_params_2", 1e-6),
                     c("Sim_params_3", "Sim_params_3", 1e-6))),

  list(name = "Hierarchical model",
       m = "Step_by_Step_Hierarchical_Model.m",
       r = "Step_by_Step_Hierarchical_Model.R",
       patch_r = list(c("^mdp\\$a  = a2 ", "mdp$a2 = a2 ")),
       # the level-2 prior d2[[2]] = c(100, 0, ...) makes the novelty terms
       # extremely large (about 1e8), so rounding differences of about 1e-7
       # are expected in some quantities (see ActiveInference_R/README.md)
       compare = rbind(mdp_fields("MDP", "MDP", 1e-6),
                       cmp(c("MDP_LDGS(10).X{1}", "MDP_LDGS[[10]]$X[[1]]", 1e-6),
                           c("MDP_LSGD(10).X{1}", "MDP_LSGD[[10]]$X[[1]]", 1e-6),
                           c("[MDP_LDGS.o]", 'do.call(cbind, lapply(MDP_LDGS, function(x) x$o))'),
                           c("[MDP_LSGD.o]", 'do.call(cbind, lapply(MDP_LSGD, function(x) x$o))'),
                           c("u1_10", "u1_10", 1e-6), c("u2_10", "u2_10", 1e-6),
                           c("v1_10", "v1_10", 1e-6), c("v2_10", "v2_10", 1e-6))))
)


###########################################################################
# Helpers                                                                 #
###########################################################################

is_octave = grepl("octave", basename(matlab_cmd), ignore.case = TRUE)
fs = function(p) gsub("\\\\", "/", normalizePath(p, mustWork = FALSE))
shq = function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
# (system2() quotes the program path itself, so paths with spaces such as
# C:/Program Files/... work as they are)

# find an R script by its file name anywhere inside r_dir (the shallowest
# match if there are several)
find_r_script = function(name) {
  f = list.files(r_dir, pattern = paste0("^", gsub(".", "\\.", name, fixed = TRUE), "$"),
                 recursive = TRUE, full.names = TRUE)
  if (!length(f)) stop("R script not found in r_dir: ", name)
  f[order(lengths(strsplit(f, "/")), f)][1]
}

# apply patches (regular expression -> replacement) to a file
patch_file = function(file, patches, optional = FALSE) {
  if (!length(patches)) return(invisible(TRUE))
  txt = readLines(file, warn = FALSE)
  crlf = any(grepl("\r$", txt)); txt = sub("\r$", "", txt)
  for (p in patches) {
    if (p[1] == "DROP_RETURNS") {          # run past the first k 'return's
      r = grep("^\\s*return\\s*;?\\s*(%.*)?$", txt)
      k = as.integer(p[2]); if (length(r) < k) stop("not enough 'return' lines in ", basename(file))
      txt = txt[-r[seq_len(k)]]; next
    }
    if (p[1] == "TRUNCATE_AT") {           # drop the section(s) from this line on,
      s = grep(p[2], txt, perl = TRUE)[1]  # but keep local functions at the end
      if (is.na(s)) stop(sprintf("TRUNCATE_AT did not match in %s: %s", basename(file), p[2]))
      fn = grep("^function\\b", txt); fn = fn[fn > s][1]
      txt = txt[-(s:(if (is.na(fn)) length(txt) else fn - 1))]; next
    }
    hit = grepl(p[1], txt, perl = TRUE)
    if (!any(hit) && optional) next
    if (!any(hit)) stop(sprintf("patch did not match in %s: %s", basename(file), p[1]))
    # (base:: explicitly: objects named 'sub' or 'gsub' in the R session, e.g.
    # the matrix 'sub' of SimpSimScript.R, must not be used here)
    txt[hit] = (if (optional) base::gsub else base::sub)(p[1], p[2], txt[hit], perl = TRUE)
  }
  writeLines(if (crlf) paste0(txt, "\r") else txt, file)
}

# Octave: move local functions at the end of a script into their own files
split_local_functions = function(file) {
  txt = readLines(file, warn = FALSE)
  first_code = which(!grepl("^\\s*(%.*)?\\s*$", txt))[1]
  if (is.na(first_code) || grepl("^\\s*function\\b", txt[first_code])) return(invisible())
  fstart = which(grepl("^function\\b", txt))
  if (!length(fstart)) return(invisible())
  writeLines(txt[seq_len(fstart[1] - 1)], file)
  ends = c(fstart[-1] - 1, length(txt))
  for (i in seq_along(fstart)) {
    nm = sub("^function\\s*(\\[[^]]*\\]|[A-Za-z0-9_]+)?\\s*=?\\s*([A-Za-z0-9_]+).*", "\\2", txt[fstart[i]])
    writeLines(txt[fstart[i]:ends[i]], file.path(dirname(file), paste0(nm, ".m")))
  }
}

# Matlab/Octave helper files: shared random numbers and result dump
write_matlab_helpers = function(dir) {
  # spm_KL_dir / spm_betaln as in SPM12 (r7771): newer SPM versions floor the
  # concentration parameters at exp(-16)/exp(-32) and omit the 1/32, so the
  # values Fa...Fe differ a little (NOTE 7). The R scripts follow SPM12.
  writeLines(c(
    "function d = spm_KL_dir(q,p)",
    "% SPM12 version, for the comparison with R (test_equivalence.R)",
    "d = spm_betaln(p) - spm_betaln(q) - sum((p - q).*spm_psi(q + 1/32),1);",
    "d = sum(d(:));"), file.path(dir, "spm_KL_dir.m"))
  writeLines(c(
    "function y = spm_betaln(z)",
    "% SPM12 version, for the comparison with R (test_equivalence.R)",
    "if isvector(z)",
    "  z = z(find(z)); y = sum(gammaln(z)) - gammaln(sum(z));",
    "else",
    "  sz = size(z); sz(1) = 1; y = zeros(sz);",
    "  for i = 1:prod(sz), y(i) = spm_betaln(z(:,i)); end",
    "end"), file.path(dir, "spm_betaln.m"))
  writeLines(c(
    "function r = rand(varargin)",
    "% shared stream of uniform random numbers (test_equivalence.R)",
    "persistent s",
    "% calls such as rand('state',...) or rand('seed') (e.g. from rng) go to the built-in",
    "c = varargin(cellfun(@ischar, varargin));",
    "if ~isempty(c) && ~all(ismember(lower(c), {'double','single'}))",
    "  if nargout, r = builtin('rand', varargin{:}); else, builtin('rand', varargin{:}); end, return",
    "end",
    "if isempty(s), s = load(getappdata(0,'eq_stream_file'), '-ascii'); s = s(:); end",
    "a = varargin(cellfun(@isnumeric, varargin));",
    "if isempty(a), d = [1 1];",
    "elseif numel(a) == 1, d = a{1}; if isscalar(d), d = [d d]; end",
    "else, d = cellfun(@(x) x, a); end",
    "n = prod(d); pos = getappdata(0,'eq_pos');",
    "r = reshape(s(mod(pos + (0:n-1), numel(s)) + 1), d);",
    "setappdata(0,'eq_pos', pos + n);"), file.path(dir, "rand.m"))
  writeLines(c(
    "function eq_seek()",
    "% restart the shared random numbers at the next fixed position",
    "k = getappdata(0,'eq_seek') + 1; setappdata(0,'eq_seek', k);",
    "setappdata(0,'eq_pos', k*50000);"), file.path(dir, "eq_seek.m"))
  writeLines(c(
    "function eq_dump(file, exprfile, elapsed, err, cold)",
    "% write the values of the expressions in exprfile (one per line)",
    "fid = fopen(file, 'w');",
    "fprintf(fid, 'ELAPSED\\t%.6f\\n', elapsed);",
    "fprintf(fid, 'COLD\\t%.6f\\n', cold);",
    "if ~isempty(err), fprintf(fid, 'ERROR\\t%s\\n', strrep(strrep(err, sprintf('\\n'), ' '), sprintf('\\t'), ' ')); end",
    "ex = strsplit(fileread(exprfile), sprintf('\\n'));",
    "for i = 1:numel(ex)",
    "  e = strtrim(ex{i}); if isempty(e), continue, end",
    "  try",
    "    v = evalin('base', e);",
    "    if iscell(v), error('cell array'); end",
    "    v = double(full(v));",
    "    fprintf(fid, '%d\\t%s\\t%s\\n', i, sprintf('%d ', size(v)), sprintf('%.17g ', v(:)));",
    "  catch err2",
    "    fprintf(fid, '%d\\tNA\\t%s\\n', i, strrep(err2.message, sprintf('\\n'), ' '));",
    "  end",
    "end",
    "fclose(fid);"), file.path(dir, "eq_dump.m"))
}

# read a result file (ELAPSED, ERROR and one line per expression)
read_dump = function(file, n) {
  out = list(elapsed = NA, cold = NA, compute = NA, error = NA, values = vector("list", n), msg = rep(NA, n))
  if (!file.exists(file)) { out$error = "no result file (run failed)"; return(out) }
  for (l in readLines(file, warn = FALSE)) {
    p = strsplit(l, "\t", fixed = TRUE)[[1]]
    if (p[1] == "ELAPSED") out$elapsed = as.numeric(p[2])
    else if (p[1] == "COLD") out$cold = as.numeric(p[2])
    else if (p[1] == "COMPUTE") out$compute = as.numeric(p[2])
    else if (p[1] == "ERROR") out$error = paste(p[-1], collapse = " ")
    else {
      i = as.integer(p[1])
      if (p[2] == "NA") out$msg[i] = paste(p[-(1:2)], collapse = " ")
      else out$values[[i]] = as.numeric(strsplit(trimws(if (length(p) > 2) p[3] else ""), " ")[[1]])
    }
  }
  out
}

# R runner script: shared random numbers, run the script, dump the results
write_r_runner = function(file, script, exprs, stream, result, warm = FALSE) {
  writeLines(c(
    "eq_state = new.env()",
    sprintf("eq_state$s = scan(%s, quiet = TRUE); eq_state$pos = 0; eq_state$k = 0", deparse(stream)),
    "attach(list(",
    "  runif = local({st = eq_state; function(n, min = 0, max = 1) {",
    "    if (length(n) > 1) n = length(n)",
    "    i = (st$pos + seq_len(n) - 1) %% length(st$s) + 1; st$pos = st$pos + n",
    "    min + (max - min)*st$s[i] }}),",
    "  eq_seek = local({st = eq_state; function() { st$k = st$k + 1; st$pos = st$k*50000 }}),",
    "  eq_state = eq_state), name = 'eq_test', warn.conflicts = FALSE)",
    "pdf(NULL)",
    sprintf("setwd(%s)", deparse(dirname(script))),
    "eq_state$cold = NA",
    if (warm) c(                                     # warm-up run (first run is not timed for the result)
      "eq_state$err = NA; eq_state$t0 = proc.time()[['elapsed']]",
      sprintf("tryCatch(suppressMessages(source(%s, local = globalenv())), error = function(e) eq_state$err = conditionMessage(e))",
              deparse(script)),
      "eq_state$cold = proc.time()[['elapsed']] - eq_state$t0",
      "graphics.off(); pdf(NULL); eq_state$pos = 0; eq_state$k = 0"),
    "eq_state$err = NA; eq_state$t0 = proc.time()[['elapsed']]",
    sprintf("tryCatch(suppressMessages(source(%s, local = globalenv())), error = function(e) eq_state$err = conditionMessage(e))",
            deparse(script)),
    "eq_state$el = proc.time()[['elapsed']] - eq_state$t0",
    "if (is.na(eq_state$cold)) eq_state$cold = eq_state$el",
    sprintf("eq_state$ex = %s", paste(deparse(exprs), collapse = " ")),
    sprintf("eq_state$con = file(%s, 'w')", deparse(result)),
    "writeLines(sprintf('ELAPSED\\t%.6f', eq_state$el), eq_state$con)",
    "writeLines(sprintf('COLD\\t%.6f', eq_state$cold), eq_state$con)",
    "if (!is.na(eq_state$err)) writeLines(paste0('ERROR\\t', gsub('[\\t\\n]', ' ', eq_state$err)), eq_state$con)",
    "# (all helper variables live in eq_state, so no variable of the script is overwritten)",
    "eq_state$i = 0",
    "while ((eq_state$i = eq_state$i + 1) <= length(eq_state$ex)) {",
    "  eq_state$v = tryCatch(eval(parse(text = eq_state$ex[eq_state$i]), envir = globalenv()), error = function(e) e)",
    "  if (inherits(eq_state$v, 'error') || is.list(eq_state$v) && !is.data.frame(eq_state$v)) {",
    "    writeLines(paste0(eq_state$i, '\\tNA\\t', if (inherits(eq_state$v, 'error')) gsub('[\\t\\n]', ' ', conditionMessage(eq_state$v)) else 'list'), eq_state$con)",
    "  } else {",
    "    eq_state$d = if (is.null(dim(eq_state$v))) length(eq_state$v) else dim(eq_state$v)",
    "    writeLines(paste0(eq_state$i, '\\t', paste(eq_state$d, collapse = ' '), '\\t', paste(sprintf('%.17g', as.numeric(as.matrix(eq_state$v))), collapse = ' ')), eq_state$con)",
    "  }",
    "}",
    "close(eq_state$con)"), file)
}


###########################################################################
# Run the tests                                                           #
###########################################################################

run_test = function(tst) {
  root = if (keep_tmp) file.path(getwd(), "eqtest_tmp") else tempdir()
  dir.create(root, showWarnings = FALSE)
  tmp = tempfile("eqtest_", tmpdir = root); dir.create(tmp)
  mdir = file.path(tmp, "m"); rdir = file.path(tmp, "r"); hdir = file.path(tmp, "helpers")
  dir.create(mdir); dir.create(rdir); dir.create(hdir)
  if (!keep_tmp) on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  # shared random numbers
  set.seed(1)
  stream = file.path(tmp, "stream.txt")
  writeLines(sprintf("%.17g", runif(1e6)), stream)

  # Matlab copy: all tutorial files, then the patches
  file.copy(list.files(matlab_dir, pattern = "\\.m$", full.names = TRUE), mdir)
  mfile = file.path(mdir, tst$m)
  patch_file(mfile, tst$patch_m)
  eng = file.path(mdir, "spm_MDP_VB_X_tutorial.m")          # NOTE 2
  if (file.exists(eng)) patch_file(eng, list(
    c("^try, omega = MDP\\(1\\)\\.omega; catch, omega = 1; *end",
      "try, omega = MDP(1).omega; catch, omega = 0; end"),
    c("^( *)MDP = spm_MDP_check\\(MDP\\);",
      paste0("\\1MDP = spm_MDP_check(MDP); for f_ = {'a','b','c','d','e'}, ",
             "if isfield(MDP,f_{1}), for i_ = 1:numel(MDP), if ~isfield(MDP,[f_{1} '_0']) || ",
             "isempty(MDP(i_).([f_{1} '_0'])), MDP(i_).([f_{1} '_0']) = MDP(i_).(f_{1}); ",
             "end, end, end, end"))))
  if (is_octave) {                                   # NOTE 6 (only the script under test)
    # Octave reads [p 1-p] as [p, 1, -p] in some contexts: add commas
    patch_file(mfile, list(c("([A-Za-z0-9_)])[ \t]+(1-[A-Za-z])", "\\1, \\2"),
                           c("(1-[A-Za-z][A-Za-z0-9_]*)[ \t]+([A-Za-z(])", "\\1, \\2")),
               optional = TRUE)
    split_local_functions(mfile)
    writeLines(c("function spm_MDP_VB_game_tutorial(varargin)",  # Octave's fill() differs
                 "% plots only; not drawn under Octave (test_equivalence.R)"),
               file.path(mdir, "spm_MDP_VB_game_tutorial.m"))  # (current folder wins)
    writeLines(c("function spm_plot_ci(varargin)",          # plots only (slow in Octave)
                 "% plots only; not drawn under Octave (test_equivalence.R)"),
               file.path(hdir, "spm_plot_ci.m"))
  }
  # spm_figure (plots only): SPM's builds its whole GUI (menus, toolbars) for every
  # figure, which takes seconds in Matlab and needs the SPM GUI in Octave. Replaced
  # by one invisible figure in both, so that the timing measures the computation.
  writeLines(c("function F = spm_figure(varargin)",
               "% minimal replacement (test_equivalence.R): one invisible figure",
               "F = findobj(0, 'Type', 'figure', 'Tag', 'eq_fig');",
               "if isempty(F), F = figure('Visible', 'off', 'Tag', 'eq_fig'); end",
               "F = F(1); set(0, 'CurrentFigure', F);",
               "if nargin && ischar(varargin{1}) && strcmpi(varargin{1}, 'Clear'), clf(F); end"),
             file.path(hdir, "spm_figure.m"))
  write_matlab_helpers(hdir)

  # R copy: the R files of the script's folder (it may source other files)
  rsrc = find_r_script(tst$r)
  file.copy(list.files(dirname(rsrc), pattern = "\\.(R|Rmd)$", full.names = TRUE), rdir)
  rfile = file.path(rdir, basename(tst$r))
  if (grepl("\\.Rmd$", rfile)) {                     # R Markdown: extract the R code
    if (!requireNamespace("knitr", quietly = TRUE)) stop("package knitr is needed for .Rmd files")
    knitr::purl(rfile, output = sub("\\.Rmd$", "_code.R", rfile), quiet = TRUE, documentation = 0)
    rfile = sub("\\.Rmd$", "_code.R", rfile)
  }
  patch_file(rfile, tst$patch_r)

  # expressions (plus a diagnostic: number of random numbers used)
  # (not for the parameter fits: the R fit needs fewer model runs, see NOTE 5)
  if (!isFALSE(tst$random_count))
    tst$compare = rbind(tst$compare, data.frame(m = "getappdata(0,'eq_pos')", r = "eq_state$pos",
                                                tol = 0, stringsAsFactors = FALSE))
  writeLines(tst$compare$m, file.path(tmp, "expr_m.txt"))

  warm = isTRUE(warm_up) && !isTRUE(tst$long)
  # no-op versions of the SPM plot functions for the third (computation-only) run
  sdir = file.path(tmp, "plotstubs"); dir.create(sdir, showWarnings = FALSE)
  for (f in c("spm_MDP_VB_trial", "spm_MDP_VB_LFP", "spm_MDP_VB_game_tutorial", "spm_plot_ci"))
    writeLines(c(sprintf("function varargout = %s(varargin)", f),
                 "% plots only: not drawn in the timing run (test_equivalence.R)",
                 "for i_ = 1:nargout, varargout{i_} = []; end"), file.path(sdir, paste0(f, ".m")))
  # a second copy of the Matlab folder with these stubs, for the third run
  # (prepared here, so that nothing has to be copied inside Matlab)
  mdir3 = file.path(tmp, "m_noplots"); dir.create(mdir3, showWarnings = FALSE)
  file.copy(list.files(mdir, full.names = TRUE), mdir3)
  stubs = list.files(sdir, full.names = TRUE)
  suppressWarnings(file.remove(file.path(mdir3, basename(stubs))))
  file.copy(stubs, mdir3, overwrite = TRUE)

  # Matlab driver
  spm_paths = if (is.null(spm_dir)) character(0) else
    c(sprintf("addpath('%s');", fs(spm_dir)),
      sprintf("if exist('%s','dir'), addpath('%s'); end",
              fs(file.path(spm_dir, "toolbox", "DEM")), fs(file.path(spm_dir, "toolbox", "DEM"))))
  writeLines(c(
    if (is_octave) c("warning('off','all'); more off;", "set(0,'defaultfigurevisible','off');")
    else "set(0,'DefaultFigureVisible','off'); warning('off','MATLAB:dispatcher:nameConflict');",
    spm_paths,
    sprintf("addpath('%s'); addpath('%s', '-begin');", fs(mdir), fs(hdir)),
    sprintf("setappdata(0,'eq_stream_file','%s'); setappdata(0,'eq_pos',0); setappdata(0,'eq_seek',0);", fs(stream)),
    sprintf("cd('%s'); setappdata(0,'eq_err',''); setappdata(0,'eq_cold',NaN);", fs(mdir)),
    if (warm) c(                                     # warm-up run
      "setappdata(0,'eq_t0',tic);",
      sprintf("try, run('%s'); catch eq_e, end", fs(mfile)),
      "setappdata(0,'eq_cold',toc(getappdata(0,'eq_t0'))); close all force;",
      "setappdata(0,'eq_pos',0); setappdata(0,'eq_seek',0);"),
    "setappdata(0,'eq_t0',tic);",
    sprintf("try, run('%s'); catch eq_e, setappdata(0,'eq_err',eq_e.message); end", fs(mfile)),
    "eq_el = toc(getappdata(0,'eq_t0')); eq_cold = getappdata(0,'eq_cold'); if isnan(eq_cold), eq_cold = eq_el; end",
    sprintf("eq_dump('%s', '%s', eq_el, getappdata(0,'eq_err'), eq_cold);",
            fs(file.path(tmp, "out_m.txt")), fs(file.path(tmp, "expr_m.txt"))),
    if (warm) c(                                     # third run: computation only (no plotting)
      sprintf("cd('%s'); addpath('%s', '-begin');", fs(mdir3), fs(mdir3)),
      "setappdata(0,'eq_err',''); setappdata(0,'eq_pos',0); setappdata(0,'eq_seek',0); close all force;",
      "setappdata(0,'eq_t0',tic);",
      sprintf("try, run('%s'); catch eq_e, setappdata(0,'eq_err',eq_e.message); end", fs(file.path(mdir3, basename(mfile)))),
      "eq_t3 = toc(getappdata(0,'eq_t0')); if ~isempty(getappdata(0,'eq_err')), eq_t3 = NaN; end",
      sprintf("eq_fid = fopen('%s', 'a'); fprintf(eq_fid, 'COMPUTE\\t%%.6f\\n', eq_t3); fclose(eq_fid);",
              fs(file.path(tmp, "out_m.txt")))),
    if (!is_octave) "exit;"), file.path(tmp, "eq_driver.m"))

  drv = sprintf("cd('%s'); eq_driver", fs(tmp))
  args = if (is_octave) c("--no-gui", "--quiet", "--eval", shq(drv)) else c("-batch", shq(drv))
  write_r_runner(file.path(tmp, "runner.R"), rfile, tst$compare$r, stream, file.path(tmp, "out_r.txt"), warm)

  n = nrow(tst$compare)
  tm = tr = tmc = trc = tmp3 = numeric(0)
  for (k in seq_len(max(1, timing_runs))) {
    tmo = if (isTRUE(tst$long)) 0 else timeout_s
    log_m = suppressWarnings(system2(matlab_cmd, args, stdout = TRUE, stderr = TRUE, timeout = tmo))
    log_r = suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                     shq(file.path(tmp, "runner.R")), stdout = TRUE, stderr = TRUE, timeout = tmo))
    Mk = read_dump(file.path(tmp, "out_m.txt"), n); Rk = read_dump(file.path(tmp, "out_r.txt"), n)
    if (k == 1) { M = Mk; R = Rk; log_m1 = log_m }
    tm = c(tm, Mk$elapsed); tr = c(tr, Rk$elapsed); tmc = c(tmc, Mk$cold); trc = c(trc, Rk$cold); tmp3 = c(tmp3, Mk$compute)
  }
  M$elapsed = median(tm); R$elapsed = median(tr); M$cold = median(tmc); R$cold = median(trc); M$compute = median(tmp3, na.rm = TRUE); log_m = log_m1
  if (identical(attr(log_m, "status"), 124L))
    M$error = sprintf("Matlab stopped after %d s (timeout_s); last output: %s", timeout_s,
                      paste(tail(log_m, 3), collapse = " | "))
  else if (!is.na(M$error) && M$error == "no result file (run failed)")
    M$error = paste(c(M$error, tail(log_m, 5)), collapse = " | ")
  if (identical(attr(log_r, "status"), 124L) && is.na(R$error))
    R$error = sprintf("R stopped after %d s (timeout_s)", timeout_s)

  res = data.frame(test = tst$name, matlab = tst$compare$m, r = tst$compare$r,
                   n = NA, max_abs = NA, rel = NA, tol = ifelse(is.na(tst$compare$tol), tol, tst$compare$tol),
                   status = NA, note = "", stringsAsFactors = FALSE)
  for (i in seq_len(n)) {
    a = M$values[[i]]; b = R$values[[i]]
    if (is.null(a) || is.null(b)) {
      res$status[i] = "ERROR"
      res$note[i] = paste(c(if (is.null(a)) paste("Matlab:", M$msg[i]), if (is.null(b)) paste("R:", R$msg[i])), collapse = "; ")
    } else if (length(a) != length(b)) {
      res$status[i] = "SIZE"; res$note[i] = sprintf("%d vs %d values", length(a), length(b))
    } else {
      res$n[i] = length(a)
      d = abs(a - b); d[is.na(d) & is.na(a) & is.na(b)] = 0
      res$max_abs[i] = if (length(d)) max(d) else 0
      res$rel[i] = res$max_abs[i]/max(1, abs(a), na.rm = TRUE)
      res$status[i] = if (is.finite(res$rel[i]) && res$rel[i] <= res$tol[i]) "PASS" else "FAIL"
    }
  }
  list(result = res, time_m = if (is.finite(M$compute)) M$compute else M$elapsed, plots_m = M$elapsed, time_r = R$elapsed, cold_m = M$cold, cold_r = R$cold, has_compute = is.finite(M$compute),
       err_m = M$error, err_r = R$error, tmp = tmp)
}


###########################################################################
# Main                                                                    #
###########################################################################

for (eq_p in c("matlab_dir", "r_dir", if (!is.null(spm_dir)) "spm_dir"))
  if (!dir.exists(get(eq_p))) stop(sprintf("%s not found: %s  (check the path under Settings)", eq_p, get(eq_p)))
if (!file.exists(file.path(matlab_dir, "spm_MDP_VB_X_tutorial.m")))
  stop("matlab_dir does not contain the Matlab tutorial scripts (spm_MDP_VB_X_tutorial.m): ", matlab_dir)
if (!length(list.files(r_dir, pattern = "\\.R$", recursive = TRUE)))
  stop("no R scripts found in r_dir: ", r_dir)
if (Sys.which(matlab_cmd) == "" && !file.exists(matlab_cmd))
  stop("Matlab/Octave not found: ", matlab_cmd, "  (give the full path to the executable)")

sel = Filter(function(t) (run_long || !isTRUE(t$long)) &&
               (is.null(only) || any(sapply(only, grepl, t$name, fixed = TRUE))), tests)

cat(sprintf("Testing %d scripts with %s\n\n", length(sel), matlab_cmd))
all_res = list(); summary_rows = list()
for (tst in sel) {
  cat(sprintf("%-45s ", tst$name)); flush.console()
  out = tryCatch(run_test(tst), error = function(e) list(error = conditionMessage(e)))
  if (!is.null(out$error)) {
    cat("ERROR:", out$error, "\n")
    summary_rows[[length(summary_rows) + 1]] = data.frame(test = tst$name, passed = NA, compared = NA,
      max_rel_diff = NA, time_matlab = NA, time_r = NA, ratio_r_matlab = NA, note = out$error,
      time_matlab_with_plots = NA, time_matlab_cold = NA, time_r_cold = NA)
    next
  }
  r = out$result; all_res[[length(all_res) + 1]] = r
  np = sum(r$status == "PASS"); nt = nrow(r)
  note = paste(c(if (!is.na(out$err_m)) paste("Matlab error:", out$err_m),
                 if (!is.na(out$err_r)) paste("R error:", out$err_r)), collapse = "; ")
  cat(sprintf("%2d/%2d passed   Matlab %8.2f s   R %8.2f s%s\n", np, nt, out$time_m, out$time_r,
              if (nzchar(note)) paste0("   ", note) else ""))
  if (keep_tmp) cat("   (files in", out$tmp, ")\n")
  summary_rows[[length(summary_rows) + 1]] = data.frame(test = tst$name, passed = np, compared = nt,
    max_rel_diff = suppressWarnings(max(r$rel, na.rm = TRUE)),
    time_matlab = out$time_m, time_r = out$time_r, ratio_r_matlab = out$time_r/out$time_m, note = note,
    time_matlab_with_plots = out$plots_m, time_matlab_cold = out$cold_m, time_r_cold = out$cold_r)
}

eq_details = do.call(rbind, all_res)
eq_summary = do.call(rbind, summary_rows)

cat(sprintf("\nSummary (times in seconds, without starting Matlab/R; %s)\n",
  if (warm_up) "warm = after a warm-up run; Matlab without plotting; *_cold = first run; *_with_plots = warm, incl. plotting" else "first run"))
op = options(width = max(getOption("width"), 160))
print(format(eq_summary[, c(1:7, if (warm_up) 9:11)], digits = 3), row.names = FALSE)

failed_runs = eq_summary$test[nzchar(eq_summary$note)]
bad = if (is.null(eq_details)) NULL else
  eq_details[eq_details$status != "PASS" & !(eq_details$test %in% failed_runs),
             c("test", "matlab", "status", "rel", "note")]
if (length(failed_runs)) {
  cat("\nRuns with errors (see the note column of equivalence_summary.csv)\n")
  for (t in failed_runs) cat(" -", t, ":", substr(eq_summary$note[eq_summary$test == t], 1, 200), "\n")
}
if (NROW(bad)) { cat("\nComparisons that did not pass\n"); print(bad, row.names = FALSE) }

if (!is.null(eq_details)) write.csv(eq_details, "equivalence_details.csv", row.names = FALSE)
write.csv(eq_summary, "equivalence_summary.csv", row.names = FALSE)
cat("\nResults written to equivalence_summary.csv and equivalence_details.csv\n")
options(op)
