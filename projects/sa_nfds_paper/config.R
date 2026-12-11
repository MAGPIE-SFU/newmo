results_dir <- "projects/sa_nfds_paper/results"
META_RAW_PATH <- "raw_data/SouthAfrica/metadata.csv"
INV_CHILDREN_PATH <- "raw_data/Invasiveness/nick-inv-sts-children.xlsx"
INV_ADULTS_PATH <- "raw_data/Invasiveness/nick-inv-sts-adults.xlsx"

# Selecting number of available cores, if not in slurm use one less than max
N_CORES <- parallelly::availableCores(
  omit = if (nzchar(Sys.getenv("SLURM_JOB_ID"))) 0 else 1
)

NON_TYPEABLE <- c("untypable", "Swiss_NT")
FIRST_MODEL_YEAR <- 2009 # calendar year of model year 1 (= first fitted data year)

# Renames: the isolate IS this serotype from here on (applied in clean_metadata)
SEROTYPE_RENAMES <- c(
  "11C" = "11B", # Nick has 11B only; group 11B/11C under that name
  "10X" = "10B",
  "23B1" = "23B", # 23B1 is a 23B variant
  "33A/33F" = "33F",
  "15B/15C" = "15B/C", # Nick's spelling
  "20A" = "20", # 20 was split into 20A/20B after Nick's data
  "20B" = "20",
  "35D" = "35B" # 35D isolates were typed as 35B until recently
)

# Invasiveness donors: the serotype stays itself but borrows the donor's estimate
INVASIVENESS_DONORS <- c(
  "11BC" = "11B",
  "6G" = "6B",
  "24" = "24F",
  "33D" = "33A"
)

# Cross immunity, if vaccine contains first ST then second ST is also protected
CROSS_IMMUNITY <- list(
  "6B" = "6G",
  "6A" = "6C"
)

LOCUS_STABILITY_TOP_PLOT <- 0.1

# Carriage reweighting ----------------------------------------------------------
# sept 22: omega was the weight for carriage compared to IPD; set to 0.27 because that's the
# fraction of the data that's from carriage. Sept 24: replaced by the Dirichlet prior k below
# (better statistical interpretation, works out very similarly).
# Leonie's paper notes NFDS datasets to date only had data from children, so tauA ~ 0.
REWEIGHT_TAU_A <- 0 # weight for adult IPD, should be v small
REWEIGHT_TAU_U <- 272 / (3865 + 1386) # prop of the dataset that is unknown age; REDO if new dataset
REWEIGHT_K <- 100 # Dirichlet prior strength, in equivalent child carriage swabs

# Group definitions
PREVAX_YEARS <- 2000:2009
MIN_SERO_FRAC <- 0.001 # NVT serotypes below this share of pre-vaccine synthetic carriage -> rare_NVT
MIN_SG_FRAC <- 0.005 # serotype-GPSC pairs below this share -> serotype_other

# x(t) uncertainty
# PSEUDOCOUNT was deleted; it was bringing all the _other groups too high and
# pushing things too much towards the mean
XT_LAMBDA <- 0.01 # prior mean smoothed toward uniform; fraction of the prior mean that is uniform
XT_N_REPS <- 1000 # repetitions for the invasiveness uncertainty

GENE_MATRIX_RAW_PATH <- "raw_data/SouthAfrica/pa_matrix_final.csv"

# Locus statistics: pre- and post-vaccine windows
LOCUS_PRE_YEARS <- 2000:2008
LOCUS_POST_YEARS <- 2012:2014
LOCUS_ALL_YEARS <- 2000:2014

# This is for the initial conditions of the simulation
X0_YEARS <- 2005:2009 # pre-vaccine years averaged for x0

# Model time setup
NYEARS <- 6
T_SWITCH <- 2 * 12 # 2 years between PCV7 (2009) and PCV13 (2011), 12 time units per year

# Default (CC_MAGIC) parameters: fit starting values and the baseline
DEFAULT_PARS <- list(
  v1 = -log(1 - 0.065),
  sigma = log(1 + 0.13),
  migr = 0.00001,
  portion = 0.3,
  whigh = 0.1363,
  wfrac = 0.0023 / 0.1363
)

# Sequential fits
FIT_SEEDS <- c(42, 4224, 1337, 69)
FIT_USE_SWITCH <- TRUE
FIT_USE_LOG <- TRUE
FIT_CHAIN_METHODS <- c("nmkb", "lbfgsb", "hjkb")
FIT_N_ROUNDS <- 3 # Number of cycles through all methods above (setting it to 1 would run all optimizers once not just the first one time)
FIT_START_FROM <- "screen"
FIT_N_SCREEN <- 20000
FIT_MAXFEVAL <- 5000
FIT_REL_TOL <- NULL # 1e-6
FIT_PARALLEL <- TRUE # parallelise the start screen
FIT_N_WORKERS <- N_CORES
# This floor is to avoid weighting small (rare) groups insanely high
FIT_SD_FLOOR <- 0.004 # minimum frac_sd for the fit weights (median of frac_sd)
SD_FLOOR_N_ROUNDS <- 3 # Total number of rounds, i.e. 3 will run through a list of three optimizers once, not comparable to the above FIT_N_ROUNDS!

# Fit diagnostics
DIAG_N_CORES <- N_CORES
PROFILE_DECADES <- 1.5 # log-scale parameters: +/- this many decades around the fit
PROFILE_N_GRID <- 50 # grid points per parameter
PROFILE_YMAX <- 10 # cap on the loss ratio
PROFILE_RELATIVE_TO <- "best_seed" # or "own"
LANDSCAPE_N_SCREEN <- 20000 # random starts (the default start is added too)
LANDSCAPE_SEED <- 1337

# Fit figures used to be run_and_plot.R
FIG_SETTINGS <- list(
  vax_start = FIRST_MODEL_YEAR,
  prevax_years = 2000:2009,
  n_groups = 36,
  n_serotypes = 65,
  n_gpsc = 30, # number taken from the paper, added 4 to fill the plot grid.
  vaccine = nfdsmodelling::VACCINE_TYPES[["PCV13"]] # this is used for coloring of the ST-SC group labels
)

# Sensitivity analysis
SENS_N_GROUPS <- 16 # number of groups to plot
SENS_QTILE <- 0.95 # summary quantile for the ribbons
SENS_N_SIMS <- 100 # parameter draws per loss function
SENS_START_YEAR <- FIRST_MODEL_YEAR - 1 # year prior to start of model evaluation
SENS_N_CORES <- N_CORES
SENS_SD_PARS <- data.frame(
  par = c("logv1", "logsigma", "portion"),
  SD = c(0.1, 0.25, 0.01),
  # bounds on the sampling scale: portion in [0,1]
  lo = c(-Inf, -Inf, 0.01),
  hi = c(Inf, Inf, 0.99)
)

# Projected IPD
IPD_N_REPS <- 1000
IPD_N_CARRIAGE <- 100000
FIRST_SIM_CALENDAR_YEAR <- FIRST_MODEL_YEAR # corresponds to year.1 in the simulation
# IPD Plot
IPD_CARRIAGE_SEED <- 1337
IPD_DOT_TOP_N <- FIG_SETTINGS$n_groups # number of serotypes in the IPD dot plot
VACCINE_COLOURS <- c(
  "PCV13" = "#A94C22",
  "Greedy" = "#4292C6",
  "Exhaustive" = "#084594"
)

# for fig 4
VAX_STRATEGY_COLOURS <- c(
  "PCV13" = "#315A78",
  "Greedy" = "#39804A",
  "Exhaustive" = "#C56820"
)

VAX_COMPOSITION_TOP_N <- 20L

VAX_COMPOSITION_YEAR <- 5L


# Vaccine design
VD_CANDIDATE_VACCINES <- c(
  "PCV7",
  "PCV10_pneumosil",
  "PCV10_synflorix",
  "PCV13",
  "PCV15",
  "PCV20",
  "PCV23"
) # in priority order
VD_DIRECT_SIZE <- 13 # valency of the ipdfrac / mostinvasive vaccines
VD_TARGET_SIZE <- 13 # valency of the greedy / exhaustive vaccines
VD_N_EXTRA <- 5 # top NVT serotypes (by IPD contribution, and by invasiveness) added as candidates
VD_EXCLUDE_SEROTYPES <- c("6G") # STs never put into an invented vaccine
VD_SCORE_YEARS <- 6:10 # simulation years to average the IPD over
# The exhaustive search takes quite a long time so using multiple cores is recommendend
# Single core runtime probably 1-4 hours for 13 valency
VD_N_CORES <- N_CORES
VD_RANK_N_TOP <- 100 # best exhaustive vaccines shown individually
VD_RANK_N_SAMPLE <- 1000 # evenly spaced ranks from the rest
VD_RANK_VALENCIES <- NULL # e.g. 15 to rank only 15-valent vaccines; NULL = all

# Vaccine heatmap
HEATMAP_VACCINES <- VD_CANDIDATE_VACCINES
HEATMAP_N_EXHAUSTIVE <- 25 # exhaustive vaccines to show, lowest IPD first
HEATMAP_METHOD_LABELS <- c(
  greedy = "Greedy",
  exhaustive = "Exhaustive",
  ipdfrac = "Top IPD contributors",
  mostinvasive = "Most invasive"
)
# Additional exhaustive search heatmap for supplement
# We decided to not use this and instead have top 25 in figure 3
SUPP_HEATMAP_N_EXHAUSTIVE <- 50

TABLE_VD_N_TOP <- 10 # best exhaustive vaccines in the vaccine design table

FIT_TABLE_COLS <- c(
  "Loss function",
  "Seed",
  "Optimizer",
  "Round",
  "$v_1$",
  "$\\sigma$",
  "$p$",
  "Loss",
  "Score"
)
FIT_TABLE_ALIGN <- "lllrrrrrr"


NO_NFDS_N_GRID <- 200 # log-spaced v1 values scanned before refining

NO_NFDS_FIG_SETTINGS <- list(
  vax_start = FIRST_MODEL_YEAR,
  prevax_years = 2000:2009,
  n_groups = 84, # include all groups in this supplementary figure
  n_serotypes = 64,
  vaccine = nfdsmodelling::VACCINE_TYPES[["PCV13"]]
)


# THIS HAS TO STAY AT THE END OF THE FILE
# ---- Debug mode: quick run of the whole pipeline -----------------------------
# Active when TAR_PROJECT = "sa_nfds_paper_debug". Separate cache and results folder,
# so the real results are never touched.
DEBUG <- Sys.getenv("TAR_PROJECT") == "sa_nfds_paper_debug"

if (DEBUG) {
  results_dir <- "projects/sa_nfds_paper/results_debug"

  # fitting
  FIT_SEEDS <- c(42, 69)
  FIT_N_SCREEN <- 50
  FIT_CHAIN_METHODS <- c("nmkb")
  FIT_N_ROUNDS <- 1
  FIT_MAXFEVAL <- 20
  SD_FLOOR_N_ROUNDS <- 1

  # x(t) uncertainty, sensitivity, projected IPD
  XT_N_REPS <- 20
  SENS_N_SIMS <- 5
  IPD_N_REPS <- 20

  # diagnostics
  LANDSCAPE_N_SCREEN <- 50
  PROFILE_N_GRID <- 5

  # vaccine design: PCV7 + 2 serotypes, so the exhaustive search is choose(candidates, 2)
  VD_TARGET_SIZE <- 9
  VD_RANK_N_SAMPLE <- 50
}
