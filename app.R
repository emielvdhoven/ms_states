library(plyr)
library(dplyr)
library(magrittr)
library(tidyr)
library(data.table)
library(shiny)
library(bslib)
library(mvtnorm)
library(expm)
library(ellipse)
library(alphahull)

#setwd("/afs/fbi.ukl.uni-freiburg.de/home/hoven/FAHMM/CombiRX_data/")

load("CombiRXv2_FAHMM_Relapse_Indp_6.RData", verbose = T)
#load("interim_tables/FA_baseline_Relapse.Rdata", verbose = T)

dat_cols <- c("EDSS", "T25FWM", "HPT9M", "PASAT",
              "VOLT2", "NBV2", "NUMGDT1", "RELAPSE")

# Make sure factor loadings have the expected order (disability, brain, relapse,
# Gd), and the expected sign (result_5$B hardcoded)
factor_loadings <- matrix(
  c(
    0, 0.000000000, 0.02967155, 0.04321753, 0, 0, 0, -0.51841064,
    0, 0.003841963, 0.00000000, 0.13360384, 0, 0, 0, -0.56414256,
    0, -0.113400888, -0.06065178, -0.02399300, 0, 0, 0, -0.69014785,
    0, 0.045242926, 0.00000000, -0.26226655, 0, 0, 0, 0.42069418,
    0, -0.580327316, -0.03890488, 0.05981370, 0, 0, 0, -0.17916960,
    0, 0.000000000, 0.00000000, -0.58031686, 0, 0, 0, 0.11662784,
    0, -0.593569143, 0.12842487, -0.02261566, 0, 0, 0, 0.05262717,
    0, -0.044265784, 0.57200128, 0.00000000, 0, 0, 0, 0.00000000
  ),
  nrow = 8, byrow = TRUE
)

rownames(factor_loadings) <- dat_cols
factor_loadings <- factor_loadings[, c(8, 4, 3, 2)]
factor_loadings[, 1] <- -factor_loadings[, 1]
factor_loadings[, 4] <- -factor_loadings[, 4]

#psi <- result_5$sigma
psi <- c(
  EDSS     = 0.7803268,
  T25FWM   = 0.7208507,
  HPT9M    = 0.5684975,
  PASAT    = 0.7816657,
  VOLT2    = 0.6396081,
  NBV2     = 0.6297967,
  NUMGDT1  = 0.6424512,
  RELAPSE  = 0.6571535
)


# Read in data
# follow <- read_delim("interim_tables/follow_FAhmm_Relapse_ALL.csv") %>% setDT()
# follow <- follow[order(randomized_id, month_imp), ]
# follow[, delta_month := (-dplyr::lag(month_imp) + month_imp)/3, by = "randomized_id"]
# follow[is.na(delta_month), delta_month := 0]
# 
# shiny_dat <- follow[, .(PAT_ID = randomized_id,
#                         TIME = delta_month,
#                         EDSS, T25FWM, HPT9M, PASAT, VOLT2 = VOLT2^3,
#                         NBV2, NUMGDT1 = round(NUMGDT1^2), RELAPSE)]
# write.csv(shiny_dat, file = "interim_tables/shiny_data.csv", row.names = F, quote = F)

# Use NO.MS sample means and standard deviations
# load("noms_sample_m_sd.rda", verbose = T)
# # Add relapse to estimates of population mean and SD
# m_sd$m <- c(m_sd$m, "relapse" = 5504/59810)
# m_sd$sd <- c(m_sd$sd, "relapse" = sd(c(rep(1, 5504), rep(0, (59810 - 5504)))))
# For now, use CombiRX sample mean and SD
m_sd <- list(
  m = c(
    EDSS = 1.96373626,
    T25FWM = 5.09750856,
    HPT9M = 20.02362706,
    PASAT = 52.25137363,
    VOLT2 = 1.95725904,
    NBV2 = 1.50056205,
    NUMGDT1 = 0.41711337,
    RELAPSE = 0.05659341
  ),
  sd = c(
    EDSS = 1.1476840,
    T25FWM = 1.8298344,
    HPT9M = 4.7778025,
    PASAT = 8.9044421,
    VOLT2 = 0.7134419,
    NBV2 = 0.0894299,
    NUMGDT1 = 0.6228569,
    RELAPSE = 0.2310958
  )
)

fa_sd <- c(
  disability = 0.8007899,
  brain      = 0.6365575,
  relapse    = 0.5873003,
  Gd         = 0.6354096
)


# --- HMM helper functions
dthmmTrans <- function(deltaT, A) {
  nu <- length(deltaT)
  K <- nrow(A)
  Ptdelta <- array(0, c(K, K, nu))
  for (t in 1:nu) {
    Ptdelta[,,t] <- A %^% deltaT[t]
  }
  return(Ptdelta)
}

ctdthmm_viterbi <- function(pi, Ptdelta, emission) {
  K <- ncol(emission)
  N <- nrow(emission)
  emission <- t(emission) + 1e-06 # zero-emissions may cause errors
  delta <- matrix(0, K, N)
  psi <- matrix(0, K, N)
  path <- matrix(0, 1, N)
  t <- 1 
  delta[ , t] <- (pi * emission[ , t]) / sum(pi * emission[ , t])
  # cat("delta:\n")
  # print(delta)
  for (t in 2:N) {
    for (j in 1:K) {
      ind <- which.max(delta[ , t - 1] * Ptdelta[ , j, t])
      psi[j, t] <- ind
      delta[j, t] <- max(delta[, t - 1] * Ptdelta[ , j, t]) * emission[j, t]
    }
    delta[, t] <- delta[, t] / sum(delta[, t])
    # cat("delta:\n")
    # print(delta)
  }
  
  # Traceback
  path[N] <- which.max(delta[ , N])
  for (t in (N - 1):1) {
    path[t] <- psi[path[t + 1], t + 1]
  }
  
  return(path)
}

ctdthmm_MultSubj_viterbi <- function(hmmDT, y, seq, Time) {
  A <- hmmDT$A
  pi <- hmmDT$pi
  mu <- hmmDT$mu
  sigma <- hmmDT$sigma
  
  # cat("mu:\n")
  # print(mu)
  # cat("sigma:\n")
  # print(sigma)
  # cat("y:\n")
  # print(y)
  
  nT <- nrow(y)
  nS <- length(seq)
  K <- nrow(A)
  seqidx <- cumsum(c(1, seq))
  path <- vector('numeric', nT)
  
  emission <- matrix(0, nT, K)
  for (k in 1:K) {
    emission[ , k] <- dmvnorm(y, mean = mu[ , k], sigma = sigma[ , , k])
  }
  for (n in 1:nS) {
    ndx <- seqidx[n]:(seqidx[n + 1] - 1)
    if (length(ndx) > 1) { # only gets called when >1 visit for a patient
      deltaT <- Time[ndx]
      # cat("deltaT:\n")
      # print(deltaT)
      Ptdelta <- dthmmTrans(deltaT, A)
      Bi <- emission[ndx, ]
      # cat("Bi:\n")
      # print(Bi)
      path[ndx] <- ctdthmm_viterbi(pi, Ptdelta, Bi)
    } else {
      path[ndx] <- which.max(emission[ndx, ])
    }
  }
  
  return(path)
}

parse_numeric <- function(x) {
  if (any(grepl("^[Nn][Aa][Nn]?$", trimws(x)))) {
    x[grep("^[Nn][Aa][Nn]?$", trimws(x))] <- NA_real_
  }
  as.numeric(x)
}

censor <- function (x, lb = NULL, ub = NULL) {
  if (!is.null(lb)) x[x < lb] <- lb
  if (!is.null(ub)) x[x > ub] <- ub
  return(x)
}

log_weighted_sum <- function(log_probs, w, K) {
  
  log_w <- log(w)
  log_weighted <- sweep(log_probs, 1, log_w, FUN = "+")  # add log(w_k) to each row
  
  # log-sum-exp across K rows for each column
  apply(log_weighted, 2, function(x) {
    m <- max(x)
    m + log(sum(exp(x - m)))
  })
}

# Estimate posterior factor mean and covariance to impute missing data
factor_posteriors <- function(B, sigma, x) {
  
  n <- nrow(x)
  p <- ncol(x)
  k <- ncol(B)
  
  results <- vector("list", n)
  
  for (i in 1:n) {
    x_obs <- x[i, ]
    obs_idx <- which(!is.na(x_obs))
    
    if (length(obs_idx) == 0) {
      results[[i]] <- list(mean = rep(NA, k), cov = matrix(NA, k, k))
      next
    }
    
    x_o <- x[i, obs_idx]
    B_o <- B[obs_idx, , drop = FALSE]
    sigma_o <- diag(x = sigma[obs_idx], nrow = length(obs_idx))
    
    inv_term <- solve(B_o %*% t(B_o) + sigma_o)
    B_n <- t(B_o) %*% inv_term
    
    f_mean <- B_n %*% x_o
    f_cov <- diag(k) - B_n %*% B_o
    
    results[[i]] <- list(mean = drop(f_mean), cov = f_cov)
  }
  
  return(results)
}


c_theme <- bs_theme(
  version = 5,              
  bootswatch = "darkly",    
  primary = "#0d6efd",      
  secondary = "#6c757d",    
  warning = "#cb4b16",
  danger = "#d33682"
)

# --- UI ---
ui <- fluidPage(
  theme = c_theme,
  
  tags$head(tags$style(HTML("
  input.form-control::placeholder {
    color: #cccccc !important;
    font-style: italic;
  }

  input.form-control {
    color: #cccccc !important;
  }

  .selectize-input {
    color: #cccccc !important;
  }

  .selectize-input:not(.has-items) {
    color: #cccccc !important;
    font-style: italic;
  }
 
  .column-selector {
    background-color: #222222 !important;
  }
"))),
  
  fluidRow(
    column(width = 8, offset = 2,
           titlePanel("MS agnostic state calculator"),
           sidebarLayout(
             sidebarPanel(
               actionButton("help", label = NULL, icon = icon("question-circle"), 
                            style = "color: #337ab7; background: none; border: none; float: right;"),
               
               selectInput("input_mode", "Select Input Mode:",
                           choices = c("Upload CSV" = "csv", "Manual Entry" = "manual")),
               
               conditionalPanel(
                 condition = "input.input_mode == 'csv'",
                 fileInput("file", "Upload CSV File",
                           accept = c(".csv"),
                           placeholder = "Select a CSV file")
               ),
               
               conditionalPanel(
                 condition = "input.input_mode == 'manual'",
                 textInput("EDSS", "EDSS (total score)", "e.g. 3 or NA"),
                 textInput("T25FWM", "Timed 25-Foot Walking Test (s)", ""),
                 textInput("HPT9M", "9-Hole Peg Test (s)", ""),
                 textInput("PASAT", "PASAT (number correct out of max 60)", ""),
                 textInput("VOLT2", "Volume T2 lesions (mL)", ""),
                 textInput("NBV2", "Normalised brain volume (L)", ""),
                 textInput("NUMGDT1", "Number of Gd+ T1 lesions", ""),
                 textInput("RELAPSE", "Relapse (0 = no, 1 = yes)", ""),
                 actionButton("run_manual", "Calculate agnostic state")
               )
             ),
             
             mainPanel(
               fluidRow(
                 column(width = 4,
                        tags$div(
                          tableOutput("viterbi_result"),
                          br(),
                          tags$div(
                            (conditionalPanel(
                              condition = "output.show_download",
                              downloadButton("download_result", "Download Result")
                            )),
                            uiOutput("crop_button_ui"),
                            style = "display: flex; justify-content: center; gap: 20px; margin-top: 10px;"
                          ),
                          style = "display: flex; flex-direction: column; justify-content: center; align-items: center; text-align: center;"
                        )),
                 column(width = 8,
                        style = "background-color: #222222; padding: 0;",
                        plotOutput("ellipse_plot", height = "600px", width = "100%"))
               )
               #,
               #verbatimTextOutput("debug_processed")
               
             )
           )
    )
  )
)

# Validation
validate_inputs <- function (df = NULL, mode = NULL) {
  
  required_cols <- c("PAT_ID", "TIME", "EDSS", "T25FWM",
                     "HPT9M", "PASAT", "VOLT2", "NBV2",
                     "NUMGDT1", "RELAPSE")
  dat_cols <- setdiff(required_cols, c("PAT_ID", "TIME"))
  
  if (mode == "csv") {
    if (!all(required_cols %in% colnames(df))) {
      missing_cols <- paste(setdiff(required_cols, colnames(df)), collapse = ", ")
      suffix <- ifelse(length(setdiff(required_cols, colnames(df))) == 1, "", "s")
      return(sprintf("Missing required column%s: %s", suffix, missing_cols))
    }
    if (any(!sapply(df[, dat_cols], is.numeric) &
            !sapply(df[, dat_cols], function (c_col) all(is.na(c_col))))) {
      col_idx <- which(!sapply(df[, dat_cols], is.numeric))
      for (col_i in col_idx) {
        col_vals <- df[, dat_cols][, col_i]
        if (any(!grepl("^(([Nn][Aa][Nn]?)|(\\d+\\.?\\d*))$", col_vals))) {
          idx <- setdiff(seq_along(col_vals), grep("^(([Nn][Aa][Nn]?)|(\\d+\\.?\\d*))$", col_vals))[1]
          return(sprintf("Invalid input in column \"%s\", row %d: use numbers or \"NA\" only.", dat_cols[col_i], idx))
        }
      }
    }
    if (any(apply(df[, dat_cols], 1, function (x) all(is.na(x))))) {
      idx <- as.integer(which(apply(df[, dat_cols], 1, function (x) all(is.na(x))))[1])
      return(sprintf("Error in row %d: At least one non-missing value required.", idx))
    }
    if (any(!is.na(unlist(df["EDSS"])) & (unlist(df["EDSS"]) < 0 | unlist(df["EDSS"]) > 10))) {
      idx <- as.integer(which(!is.na(unlist(df["EDSS"])) & (unlist(df["EDSS"]) < 0 | unlist(df["EDSS"]) > 10))[1])
      val <- unlist(df["EDSS"])[idx]
      return(sprintf("Error in row %d: \"EDSS (total score)\" must be between 0 and 10 (not \"%.2f\").", idx, val))
    }
    if (any(!is.na(unlist(df["T25FWM"])) & unlist(df["T25FWM"]) < 0)) {
      idx <- as.integer(which(!is.na(unlist(df["T25FWM"])) & unlist(df["T25FWM"]) <= 0)[1])
      val <- unlist(df["T25FWM"])[idx]
      return(sprintf("Error in row %d: T25FWM \"Timed 25-Foot Walking Test (s)\" must be greater than 0 (not \"%.2f\").", idx, val))
    }
    if (any(!is.na(unlist(df["HPT9M"])) & unlist(df["HPT9M"]) < 0)) {
      idx <- as.integer(which(!is.na(unlist(df["HPT9M"])) & unlist(df["HPT9M"]) <= 0)[1])
      val <- unlist(df["HPT9M"])[idx]
      return(sprintf("Error in row %d: HPT9M \"9-Hole Peg Test (s)\" must be greater than 0 (not \"%.2f\").", idx, val))
    }
    if (any(!is.na(unlist(df["PASAT"])) & (unlist(df["PASAT"]) < 0 | unlist(df["PASAT"]) > 60))) {
      idx <- as.integer(which(!is.na(unlist(df["PASAT"])) & (unlist(df["PASAT"]) < 0 | unlist(df["PASAT"]) > 60))[1])
      val <- unlist(df["PASAT"])[idx]
      return(sprintf("Error in row %d: \"PASAT (number correct out of max 60)\" must be between 0 and 60 (not \"%.2f\").", idx, val))
    }
    if (any(!is.na(unlist(df["VOLT2"])) & (unlist(df["VOLT2"]) < 0 | unlist(df["VOLT2"]) > 100))) {
      idx <- as.integer(which(!is.na(unlist(df["VOLT2"])) & (unlist(df["VOLT2"]) < 0 | unlist(df["VOLT2"]) > 100))[1])
      val <- unlist(df["VOLT2"])[idx]
      return(sprintf("Error in row %d: Implausible value (\"%.2f\") for VOLT2 \"Volume T2 lesions (mL)\".", idx, val))
    }
    if (any(!is.na(unlist(df["NBV2"])) & (unlist(df["NBV2"]) < 0 | unlist(df["NBV2"]) > 3))) {
      idx <- as.integer(which(!is.na(unlist(df["NBV2"])) & (unlist(df["NBV2"]) < 0 | unlist(df["NBV2"]) > 2))[1])
      val <- unlist(df["NBV2"])[idx]
      return(sprintf("Error in row %d: Implausible value (\"%.2f\") for NBV2 \"Normalized brain volume (L)\".", idx, val))
    }
    if (any(!is.na(unlist(df["NUMGDT1"])) & (unlist(df["NUMGDT1"]) %% 1 != 0))) {
      idx <- as.integer(which(!is.na(unlist(df["NUMGDT1"])) & (unlist(df["NUMGDT1"]) %% 1 != 0))[1])
      val <- unlist(df["NUMGDT1"])[idx]
      return(sprintf("Error in row %d: NUMGDT1 \"Number of Gd+ T1 lesions\" must be an integer (not \"%.2f\").", idx, val))
    } else if (any(!is.na(unlist(df["NUMGDT1"])) & (unlist(df["NUMGDT1"]) < 0 | unlist(df["NUMGDT1"]) > 100))) {
      idx <- as.integer(which(!is.na(unlist(df["NUMGDT1"])) & (unlist(df["NUMGDT1"]) < 0 | unlist(df["NUMGDT1"]) > 100))[1])
      val <- unlist(df["NUMGDT1"])[idx]
      return(sprintf("Error in row %d: Implausible value (\"%.2f\") for NUMGDT1 \"Number of Gd+ T1 lesions\".", idx, val))
    }
    if (any(!is.na(unlist(df["RELAPSE"])) & !(unlist(df["RELAPSE"]) %in% c(0, 1)))) {
      idx <- as.integer(which(!is.na(unlist(df["RELAPSE"])) & !unlist(df["RELAPSE"]) %in% c(0, 1))[1])
      val <- unlist(df["RELAPSE"])[idx]
      return(sprintf("Error in row %d: RELAPSE \"Relapse (0 = no, 1 = yes)\" must be 0 or 1 (not \"%s\").", idx, val))
    }
  } else if (mode == "manual") {
    dfp <- sapply(c(
      df$EDSS, df$T25FWM, df$HPT9M, df$PASAT,
      df$VOLT2, df$NBV2, df$NUMGDT1, df$RELAPSE
    ), parse_numeric)
    names(dfp) <- dat_cols
    if (any(is.na(dfp) & toupper(trimws(c(df))) != "NA")) {
      return("Invalid input: use numbers or \"NA\" only.")
    }
    if (!is.na(dfp["EDSS"]) && (dfp["EDSS"] < 0 || dfp["EDSS"] > 10)) {
      return("\"EDSS (total score)\" must be between 0 and 10.")
    }
    if (!is.na(dfp["T25FWM"]) && dfp["T25FWM"] <= 0) {
      return("\"Timed 25-Foot Walking Test (s)\" must be greater than 0.")
    }
    if (!is.na(dfp["HPT9M"]) && dfp["HPT9M"] <= 0) {
      return("\"9-Hole Peg Test (s)\" must be greater than 0.")
    }
    if (!is.na(dfp["PASAT"]) && (dfp["PASAT"] < 0 || dfp["PASAT"] > 60)) {
      return("\"PASAT (number correct out of max 60)\" must be between 0 and 60.")
    }
    if (!is.na(dfp["VOLT2"]) && (dfp["VOLT2"] < 0 || dfp["VOLT2"] > 100)) {
      return("Implausible value for \"Volume T2 lesions (mL)\".")
    }
    if (!is.na(dfp["NBV2"]) && (dfp["NBV2"] < 0 || dfp["NBV2"] > 3)) {
      return("Implausible value for \"Normalized brain volume (L)\".")
    }
    if (!is.na(dfp["NUMGDT1"]) && (dfp["NUMGDT1"] %% 1 != 0)) {
      return("\"Number of Gd+ T1 lesions\" must be an integer.")
    } else if (!is.na(dfp["NUMGDT1"]) && (dfp["NUMGDT1"] < 0 || dfp["NUMGDT1"] > 100)) {
      return("Implausible value for \"Number of Gd+ T1 lesions\".")
    }
    if (!is.na(dfp["RELAPSE"]) && !(dfp["RELAPSE"] %in% c(0, 1))) {
      return("\"Relapse (0 = no, 1 = yes)\" must be 0 or 1.")
    }
  }
  return(NULL)
}

# --- Server ---
server <- function(input, output, hmmDT = hmm_CTDC, scl = m_sd,
                   fa = factor_loadings, psi = psi,
                   fa_scl = fa_sd, K = ncol(hmm_CTDC$mu),
                   state_order = order(c(6, 5, 2, 1, 3, 4)),
                   metastate = c(1, 1, 2, 3, 4, 4),
                   n_imp = 1000) {
  
  # Helper functions
  process_input_data <- function(input, mode, dat_cols, hmmDT, fa, K) {
    if (is.null(input) || nrow(input) == 0) stop("No result data to process")
    
    fac_cols <- c("disability", "brain", "relapse", "Gd")
    fac_labs <- c("Physical\ndisability", "Brain\ndamage", "Relapse\n", "Asymptomatic\nactivity")
    
    y <- input[, dat_cols]
    
    # missing_rows <- sample(1:nrow(y), 30)
    # missing_cols <- lapply(seq_along(missing_rows), function (x) {
    #   n <- sample(1:7, 1)
    #   sample(1:8, n)
    # })
    # for (i in 1:30) y[missing_rows[i], missing_cols[[i]]] <- NA
    
    # Transform VOLT2 and NUMGDT1
    y[, "VOLT2"] <- y[, "VOLT2"]^(1/3)
    y[, "NUMGDT1"] <- y[, "NUMGDT1"]^(1/2)
    
    # Scale and shift according to NO.MS sample standard deviations and means
    yc <- pmap_dfr(list(apply(y, 2, identity, simplify = F),
                        scl$m,
                        scl$sd),
                   function (x, m, s) {
                     (x - m) / s
                   }) %>% as.matrix()
    
    # Impute missing data
    if (any(is.na(yc))) {
      mvals <- T
      missing_rows <- which(apply(yc, 1, function (x) any(is.na(x))))
      missing_pats <- unique(input[missing_rows, "PAT_ID"])
      missing_cols <- lapply(missing_rows, function (i) which(is.na(yc[i, ])))
      yc_m <- yc[missing_rows, , drop = F]
      post_means_cov <- factor_posteriors(B = fa, sigma = psi, x = yc_m)
      gdt1_vals <- sqrt(0:100)
      yc_imp <- pmap(list(post_means_cov, missing_rows, missing_cols),
                     function (pmc, mr, mc) {
                       y_sim <- mvrnorm(n = n_imp, mu = fa %*% pmc$mean, Sigma = diag(psi))
                       colnames(y_sim) <- dat_cols
                       # Ensure imputed values are plausible
                       y_sim_raw <- sapply(dat_cols,
                                           function (dc)
                                             y_sim[, dc] * scl$sd[dc] + scl$m[dc])
                       y_sim_raw[, "EDSS"] <- ((y_sim_raw[, "EDSS"] + 0.25) %/% 0.5) * 0.5
                       y_sim_raw[, "EDSS"] <- censor(y_sim_raw[, "EDSS"], lb = 0, ub = 10)
                       y_sim_raw[, "T25FWM"] <- censor(y_sim_raw[, "T25FWM"], lb = 0)
                       y_sim_raw[, "HPT9M"] <- censor(y_sim_raw[, "HPT9M"], lb = 0)
                       y_sim_raw[, "PASAT"] <- censor(y_sim_raw[, "PASAT"], lb = 0, ub = 60)
                       y_sim_raw[, "VOLT2"] <- censor(y_sim_raw[, "VOLT2"], lb = 0)
                       y_sim_raw[, "NBV2"] <- censor(y_sim_raw[, "NBV2"], lb = 0)
                       gdt1_dist <- outer(y_sim_raw[, "NUMGDT1"], gdt1_vals, function(x, y) (x - y)^2)
                       y_sim_raw[, "NUMGDT1"] <- gdt1_vals[apply(gdt1_dist, 1, which.min)]
                       y_sim_raw[, "RELAPSE"] <- ifelse(y_sim_raw[, "RELAPSE"] < 0.5, 0, 1)
                       y_sim <- sapply(dat_cols,
                                       function (dc)
                                         (y_sim_raw[, dc] - scl$m[dc]) / scl$sd[dc])
                       y_imp <- yc[rep(mr, n_imp), ]
                       for (c_mc in mc) y_imp[, c_mc] <- y_sim[, c_mc]
                       return(y_imp)
                     })
      rep_idx <- unlist(lapply(1:nrow(yc), # Repeat each of a patient's observations n_imp times
                               function (i) {
                                 if (i %in% which(input$PAT_ID %in% missing_pats)) {
                                   rep(i, n_imp)
                                 } else {
                                   i
                                 }
                               }))
      yc <- yc[rep_idx, ]
      for (mr in missing_rows) {
        yc[rep_idx == mr, ] <- yc_imp[[which(missing_rows == mr)]]
      }
      rep_time <- input$TIME[rep_idx]
      rep_pat_id <- input$PAT_ID[rep_idx]
      rep_visits <- unlist(lapply(rle(input$PAT_ID)$lengths, function(x, y) seq(1, length.out = x)))
      rep_visits <- rep_visits[rep_idx]
      
      y_fs <- rawdat_to_scores(yc, factor_loadings = fa)
      y_fs <- t(t(y_fs) / fa_scl)
      colnames(y_fs) <- fac_cols  
      path <- compute_path(fs = y_fs, Time = rep_time, Pat_id = rep_pat_id,
                           input_mode = mode, hmm = hmmDT, imp_idx = rep_idx,
                           miss_pat = missing_pats)  
      y_fs <- data.table(y_fs, Pat_id = rep_pat_id, visit = rep_visits)
      y_fs <- y_fs[, lapply(.SD, mean), .SDcols = fac_cols, by = c("Pat_id", "visit")]
      y_fs <- as.matrix(y_fs[, ..fac_cols])
    } else {
      mvals <- F
      y_fs <- rawdat_to_scores(yc, factor_loadings = fa)
      y_fs <- t(t(y_fs) / fa_scl)
      colnames(y_fs) <- fac_cols  
      path <- compute_path(fs = y_fs, Time = input$TIME, Pat_id = input$PAT_ID,
                           input_mode = mode, hmm = hmmDT)  
    }
    
    if (mode == "csv") {
      dat <- data.frame(PAT_ID = path$PAT_ID, y_fs, state = as.integer(path$STATE), time = input$TIME) %>% setDT()
    } else {
      dat <- data.frame(PAT_ID = 0, y_fs, state = as.integer(path$STATE), time = 0) %>% setDT()
    }
    
    dat_long <- melt(dat, id.vars = c("PAT_ID", "state", "time"), measure.vars = fac_cols)
    
    dat_long[, factor_1 := as.integer(factor(variable, levels = fac_cols))]
    #dat_long[, value := value, by = variable]                                           # Scale value by large sample M and SD
    
    factor_combs <- expand.grid(f1 = 1:4, f2 = 1:4) %>% setDT()
    factor_combs <- factor_combs[f2 > f1, ]
    
    dat_long <- rbindlist(lapply(seq_len(nrow(factor_combs)), function (i) {
      c_f1 <- factor_combs[i, f1]
      c_f2 <- factor_combs[i, f2]
      d1 <- dat_long[factor_1 == c_f1, .(PAT_ID, state, time, x = value, factor_1)]
      d2 <- dat_long[factor_1 == c_f2, .(y = value, factor_2 = factor_1)]
      return(setDT(data.frame(d1, d2)))
    }))
    
    dat_long$factor_1 <- factor(fac_cols[dat_long$factor_1], levels = fac_cols, labels = fac_labs)
    dat_long$factor_2 <- factor(fac_cols[dat_long$factor_2], levels = fac_cols, labels = fac_labs)
    
    dat_long$state <- factor(state_order[dat_long$state], levels = 1:K)
    
    if (mvals == T) {
      frac <- path[, paste0("P_STATE_", state_order)]
      colnames(frac) <- paste0("P_STATE_", 1:K)
      return(list(fs = y_fs, path = state_order[path$STATE], dat_long = dat_long, frac = frac))
    } else {
      return(list(fs = y_fs, path = state_order[path$STATE], dat_long = dat_long))
    }
  }
  
  make_ellipses <- function(hmmDT, K, factors = 1:4) {
    combs <- as.data.table(t(combn(factors, 2)))
    setnames(combs, c("f1", "f2"))
    
    ellipses <- rbindlist(lapply(1:nrow(combs), function(i) {
      f1 <- combs[i, f1]
      f2 <- combs[i, f2]
      rbindlist(lapply(1:K, function(k) {
        as.data.frame(ellipse(
          hmmDT$sigma[c(f1, f2), c(f1, f2), k],
          centre = hmmDT$mu[c(f1, f2), k],
          level = 0.95
        )) %>%
          mutate(state = k, factor_1 = f1, factor_2 = f2)
      }))
    }))
    return(ellipses)
  }
  
  make_density <- function(hmmDT, K, factors = 1:4, dat = processed()$dat_long, r,
                           boundaries = F) {
    fac_labs <- factor(c("Physical\ndisability", "Brain\ndamage", "Relapse\n", "Asymptomatic\nactivity"))
    combs <- as.data.table(t(combn(fac_labs, 2)))
    setnames(combs, c("f1", "f2"))
    
    
    sample_points <- expand.grid(x = seq(r$min_lim, r$max_lim, length.out = 100),
                                 y = seq(r$min_lim, r$max_lim, length.out = 100))
    
    dens <- rbindlist(lapply(1:nrow(combs), function(i) {
      f1 <- combs[i, f1]
      f2 <- combs[i, f2]
      f1n <- which(fac_labs == f1)
      f2n <- which(fac_labs == f2)
      rbindlist(lapply(1:K, function(k) {
        data.frame(x = sample_points[, "x"],
                   y = sample_points[, "y"],
                   d = dmvnorm(x = sample_points,
                               mean = hmmDT$mu[c(f1n, f2n), k],
                               sigma =  hmmDT$sigma[c(f1n, f2n), c(f1n, f2n), k],
                               log = T)) %>%
          mutate(state = k, factor_1 = f1, factor_2 = f2, k = k)
      }))  
    }))
    dens$w <- log(hmmDT$pi[dens$k])
    dens$dw <- dens$d + dens$w
    if (boundaries == T) {
      dens <- dens[, .(k = k[which.max(dw)]), by = c("factor_1", "factor_2", "x", "y")]
    } else {
      dens <- dens[, .(d = max(dw) + log(sum(exp(dw - max(dw))))), by = c("factor_1", "factor_2", "x", "y")]
    }
    dens$factor_1 <- factor(dens$factor_1, levels = fac_labs)
    dens$factor_2 <- factor(dens$factor_2, levels = fac_labs)
    return(dens)
  }
  
  result_data <- reactive({
    req(input$input_mode)
    if (input$input_mode == "csv") {
      req(csv_submitted())
      df <- read.csv(input$file$datapath)
      colnames(df) <- toupper(trimws(colnames(df)))
      
      # VALIDATION
      
      file_uploaded(TRUE)
      #cat("Factor scores computed\nfs:\n")
      # print(y_fs)
      # cat("Time:\n")
      # print(df$TIME)
      # cat("Patient ID:\n")
      # print(df$PAT_ID)
      # cat("hmm:\n")
      # print(hmmDT)
      #result <- compute_path(fs = y_fs, Time = df$TIME, Pat_id = df$PAT_ID, input_mode = "csv", hmm = hmmDT)
      prc <- processed()
      
      #result$STATE <- state_order[result$STATE]
      result_cols <- c("PAT_ID", "TIME", "STATE", "METASTATE") 
      if (!is.null(prc$frac)) {
        result <- data.frame(PAT_ID = df$PAT_ID, TIME = df$TIME, STATE = as.integer(prc$path), prc$frac)
        result$METASTATE <- as.integer(metastate[result$STATE])
        cat("Result computed\n")
        frac_cols <- paste0("P_STATE_", 1:K)
        result_table <- result[, c(result_cols, frac_cols)]
      } else {
        result <- data.frame(PAT_ID = df$PAT_ID, TIME = df$TIME, STATE = as.integer(prc$path))
        result$METASTATE <- as.integer(metastate[result$STATE])
        cat("Result computed\n")
        result_table <- result[, result_cols]
      }
    } else {
      req(manual_submitted())
      inputs <- sapply(c(
        input$EDSS, input$T25FWM, input$HPT9M, input$PASAT,
        input$VOLT2, input$NBV2, input$NUMGDT1, input$RELAPSE
      ), parse_numeric)
      
      names(inputs) <- c("EDSS", "T25FWM", "HPT9M", "PASAT",
                         "VOLT2", "NBV2", "NUMGDT1", "RELAPSE")
      
      prc <- processed()
      
      result_cols <- c("STATE", "METASTATE") 
      
      if (!is.null(prc$frac)) {
        result <- data.frame(STATE = as.integer(prc$path), prc$frac)
        result$METASTATE <- as.integer(metastate[result$STATE])
        frac_cols <- paste0("P_STATE_", 1:K)
        result_table <- result[, c(result_cols, frac_cols)]
      } else {
        result <- data.frame(STATE = as.integer(prc$path))
        result$METASTATE <- as.integer(metastate[result$STATE])
        result_table <- result[, result_cols]
      }
    }
    return(result_table)
  })
  
  processed <- reactive({
    dat_cols <- c("EDSS", "T25FWM", "HPT9M", "PASAT",
                  "VOLT2", "NBV2", "NUMGDT1", "RELAPSE")
    if (input$input_mode == "csv") {
      input_df <- read.csv(input$file$datapath)
      req(!is.null(input_df), nrow(input_df) > 0)  
    } else {
      inputs <- sapply(c(
        input$EDSS, input$T25FWM, input$HPT9M, input$PASAT,
        input$VOLT2, input$NBV2, input$NUMGDT1, input$RELAPSE
      ), parse_numeric)
      input_df <- as.data.frame(t(inputs))
      colnames(input_df) <- dat_cols
      input_df$PAT_ID = 1
      input_df$TIME = 0
    }
    process_input_data(input_df, mode = input$input_mode, dat_cols, hmmDT, fa, K)
  })
  
  ellipses <- make_ellipses(hmmDT, K)
  
  file_uploaded <- reactiveVal(FALSE)
  output$show_download <- reactive({
    if (input$input_mode == "csv" ) {
      req(csv_submitted())
      err <- csv_input_error()
      return(is.null(err)) 
    } else {
      req(manual_submitted())
      err <- manual_input_error()
      return(is.null(err))
    }
  })
  
  outputOptions(output, "show_download", suspendWhenHidden = FALSE)
  
  # Reactive value to keep track of crop state
  crop_state <- reactiveVal(FALSE)  # FALSE = uncropped, TRUE = cropped
  manual_submitted <- reactiveVal(FALSE)
  csv_submitted <- reactiveVal(FALSE)
  
  # UI rendering for the button
  output$crop_button_ui <- renderUI({
    req(result_data())
    if (input$input_mode == "csv") {
      req(csv_submitted())
      err <- csv_input_error()
      if (!is.null(err)) {
        return(NULL)
      }
    } else {
      req(manual_submitted())
      err <- manual_input_error()
      if (!is.null(err)) {
        return(NULL)
      }
    }
    actionButton("crop_toggle", label = if (crop_state()) "Uncrop" else "Crop")
  })
  
  # Toggle crop state when button is pressed
  observeEvent(input$crop_toggle, {
    crop_state(!crop_state())
  })
  
  observeEvent(input$input_mode, {
    if (input$input_mode != "manual") {
      manual_submitted(FALSE)
    }
    if (input$input_mode != "csv") {
      csv_submitted(FALSE)
    }
  })
  
  # output$debug_processed <- renderPrint({
  #   try(str(processed()), silent = T)
  # })
  
  output$ellipse_plot <- renderPlot({
    req(input$input_mode)
    if (input$input_mode == "csv") {
      req(csv_submitted())
      err <- csv_input_error()
      if (!is.null(err)) {
        return(NULL)
      }
    } else {
      req(manual_submitted())
      err <- manual_input_error()
      if (!is.null(err)) {
        return(NULL)
      }
    }
    req(result_data())
    req(processed())
    prc <- processed()
    
    fac_cols <- c("disability", "brain", "relapse", "Gd")
    fac_labs <- c("Physical\ndisability", "Brain\ndamage", "Relapse\n", "Asymptomatic\nactivity")
    dat_cols <- c("EDSS", "T25FWM", "HPT9M", "PASAT", "VOLT2", "NBV2", "NUMGDT1", "RELAPSE")
    factor_combs <- expand.grid(f1 = 1:4, f2 = 1:4) %>% setDT()
    factor_combs <- factor_combs[f2 > f1, ]
    
    ellipses <- make_ellipses(hmmDT, K)
    c_fs <- prc$fs
    colnames(c_fs) <- fac_cols
    
    ellipses[, factor_1 := factor(fac_cols[factor_1], levels = fac_cols, labels = fac_labs)]
    ellipses[, factor_2 := factor(fac_cols[factor_2], levels = fac_cols, labels = fac_labs)]
    
    factor_colors <- c(
      "#3182bd",  # blue
      "#faef8f",  # yellow
      "#fc7f5d",  # orange
      "#cb181d"   # red
    )
    
    ellipses[, state := state_order[state]]
    ellipses[, state := factor(state, levels = 1:K, labels = 1:K)]
    
    rects <- data.frame(factor_1 = factor(c("brain", "relapse", "relapse"), levels = fac_cols, labels = fac_labs),
                        factor_2 = factor(c("brain", "brain", "relapse"), levels = fac_cols, labels = fac_labs),
                        x = 0, y = 0)
    
    cropped <- crop_state()
    
    # if (cropped) {
    #   ranges <- list(min_x = min(ellipses$x),
    #                  max_x = max(ellipses$x),
    #                  min_y = min(ellipses$y),
    #                  max_y = max(ellipses$y))
    # } else {
    #   ranges <- list(min_x = pmin(min(prc$dat_long$x), min(ellipses$x)),
    #                  max_x = pmax(max(prc$dat_long$x), max(ellipses$x)),
    #                  min_y = pmin(min(prc$dat_long$y), min(ellipses$y)),
    #                  max_y = pmax(max(prc$dat_long$y), max(ellipses$y)))
    # }
    #
    # margin_x <- (ranges$max_x - ranges$min_x) * 0.05
    # margin_y <- (ranges$max_y - ranges$min_y) * 0.05
    # 
    # ranges$min_x <- ranges$min_x - margin_x
    # ranges$max_x <- ranges$max_x + margin_x
    # ranges$min_y <- ranges$min_y - margin_y
    # ranges$max_y <- ranges$max_y + margin_y
    
    if (cropped) {
      ranges <- list(min_lim = min(c(ellipses$x, ellipses$y)),
                     max_lim = max(c(ellipses$x, ellipses$y)))
    } else {
      ranges <- list(min_lim = min(c(ellipses$x, ellipses$y, prc$dat_long$x, prc$dat_long$y)),
                     max_lim = max(c(ellipses$x, ellipses$y, prc$dat_long$x, prc$dat_long$y)))
    }
    
    margin <- (ranges$max_lim - ranges$min_lim) * 0.05
    
    ranges$min_lim <- ranges$min_lim - margin
    ranges$max_lim <- ranges$max_lim + margin
    
    dens <- make_density(hmmDT, K, factors = 1:4, dat = prc$dat_long, r = ranges)
    
    # ashapes <- lapply(1:nrow(factor_combs),
    #                   function (i) {
    #                     lapply(1:K, function (ck) {
    #                       points <- dens[as.integer(factor(factor_1, levels = fac_labs)) == factor_combs[i, f1] &
    #                                        as.integer(factor(factor_2, levels = fac_labs)) == factor_combs[i, f2] &
    #                                        k == ck, .(x, y)] %>% as.matrix()
    #                       if (nrow(points) > 3) {
    #                         c_alpha <- as.numeric(names(sort(table(diff(dens$x)), decreasing = T)[1])) * 2
    #                         points <- points +
    #                           matrix(runif(length(points), -c_alpha / 100, c_alpha / 100),
    #                                  nrow = nrow(points), ncol = ncol(points))
    #                         ash <- ashape(points, alpha = c_alpha)$edges[, c("x1", "y1", "x2", "y2")]
    #                         dt <- data.table(state = ck, f1 = factor_combs[i, f1], f2 = factor_combs[i, f2], ash)
    #                         return(dt)
    #                         #return(points)
    #                       } else {
    #                         NULL
    #                       }
    #                     }) %>% rbindlist()
    #                   })  %>% rbindlist()
    # ashapes[, factor_1 := factor(fac_cols[f1], levels = fac_cols, labels = fac_labs)]
    # ashapes[, factor_2 := factor(fac_cols[f2], levels = fac_cols, labels = fac_labs)]
    # ashapes[, state := state_order[state]]
    # ashapes[, state := factor(state, levels = 1:K, labels = 1:K)]
    
    n_dp <- length(prc$path)
    lty_vec <- unlist(sapply(rle(metastate)$lengths, function (x) seq(from = 1, to = x)))
    shp_vec <- unlist(sapply(rle(metastate)$lengths, function (x) c(4, 3, 5, 0, 2, 1, 6, 8, 7, 9:19)[1:x]))
    
    ggplot(dens) +
      #geom_tile(aes(fill = d), show.legend = F) +
      geom_contour(aes(x = x, y = y, z = d), color = "#cccccc", breaks = seq(-1, -17, by = -4),
                   linewidth = 0.4) +
      # geom_segment(aes(x = x1, xend = x2, y = y1, yend = y2, group = interaction(state, f1, f2), color = state),
      #                  data = ashapes) +
      geom_point(aes(x = x, y = y, color = state, group = state, shape = state),
                 data = prc$dat_long[sample(1:nrow(prc$dat_long), nrow(prc$dat_long)),],
                 size = 2/sqrt(n_dp) + 1,
                 alpha = if (n_dp < 100) 1 else 0.5/sqrt(n_dp) + 0.5,
                 show.legend = T) +
      # geom_polygon(aes(group = state), color = "#cccccc", fill = NA, key_glyph = "vpath",
      #              linewidth = 0.95) +
      # geom_polygon(aes(color = state, group = state, linetype = state), fill = NA, key_glyph = "vpath",
      #              linewidth = 0.8) +
      geom_rect(xmin = ranges$min_lim, xmax = ranges$max_lim,
                ymin = ranges$min_lim, ymax = ranges$max_lim,
                fill = NA, color =  "#cccccc") +
      geom_rect(xmin = ranges$min_lim, xmax = ranges$max_lim,
                ymin = ranges$min_lim, ymax = ranges$max_lim,
                fill = "#222222", color =  "#222222", data = rects) +
      scale_fill_gradient(low = "#222222", high = "#cccccc") +
      scale_color_discrete(type = factor_colors[metastate],
                           guide = guide_legend(nrow = 1),
                           limits = factor(1:K)) +
      scale_shape_manual(values = shp_vec,
                         guide = guide_legend(nrow = 1),
                         limits = factor(1:K)) +
      # scale_linetype_manual(values = lty_vec,
      #                       guide = guide_legend(nrow = 1),
      #                       limits = factor(1:K)) +
      labs(x = "Factor 1", y = "Factor 2", color = "State", linetype = "State", shape = "State") +
      guides(color = guide_legend(override.aes = list(alpha = 1, size = 3), nrow = 1),
             fill = "none") +
      coord_fixed(expand = F, xlim = c(ranges$min_lim, ranges$max_lim), ylim = c(ranges$min_lim, ranges$max_lim)) +
      facet_grid(factor_2 ~ factor_1, switch = "both") +
      theme(plot.background = element_rect(fill = "#222222", color =  "#222222"),
            panel.background = element_rect(fill = "#222222", color =  "#222222"),
            legend.background = element_blank(),
            legend.title = element_text(color = "#cccccc", face = "bold", size = 14),
            legend.text = element_text(color = "#cccccc", face = "bold", size = 14),
            legend.position = "bottom",
            legend.key.width = unit(0.5, "cm"),
            legend.key.height = unit(0.5, "cm"),
            legend.key = element_rect(fill = "#222222", color =  "#222222"),
            axis.title = element_blank(),
            axis.text = element_blank(),
            axis.ticks = element_blank(),
            panel.grid = element_blank(),
            strip.background = element_rect(fill = "#222222", color =  "#222222"),
            strip.text = element_text(color = "#cccccc", face = "bold", size = 14),
            plot.margin = margin(0, 0, 0, 0))
  },
  bg = "#222222")
  
  rawdat_to_scores <- function (y_matrix, factor_loadings = fa, fa_s = fa_scl) {
    tmp <- as.matrix(y_matrix) %*% factor_loadings
    fs <- tmp[, apply(factor_loadings, 2, function(x) var(x) > 0), drop = F]
    return(fs)
  }
  
  compute_path <- function(fs, Time = NULL, Pat_id = NULL,
                           input_mode = "csv", hmm =  hmmDT, imp_idx = NULL,
                           miss_pat = NULL) {
    
    if (input_mode == "manual" & is.null(imp_idx)) {
      seq_lengths <- 1
      Time <- 0
    } else if (input_mode == "manual" & !is.null(imp_idx)) {
      unq_idx <- 1
      seq_lengths <- rep(1, n_imp)
      pat_unq <- 1
      Time <- rep(0, n_imp)
    } else if (input_mode == "csv" & is.null(imp_idx)) {
      seq_lengths <- rle(Pat_id)$lengths
    } else {
      unq_idx <- sapply(unique(imp_idx), function (x) match(x, imp_idx))
      seq_lengths <- rle(Pat_id[unq_idx])$lengths
      pat_unq <- rle(Pat_id[unq_idx])$values
    }
    
    if (is.null(miss_pat)) {
      # Data without missing values
      path <- ctdthmm_MultSubj_viterbi(hmmDT = hmm, y = fs, seq = seq_lengths, Time = Time)
    } else {
      # Patients without missing values in data with missing values
      fs_nomiss <- fs[which(!(Pat_id %in% miss_pat)), ]
      if (nrow(fs_nomiss) > 0) {
        seq_lengths_nomiss <- seq_lengths[!pat_unq %in% miss_pat]
        Time_nomiss <- Time[which(!(Pat_id %in% miss_pat))]
        path_nomiss <- ctdthmm_MultSubj_viterbi(hmmDT = hmm, y = fs_nomiss,
                                                seq = seq_lengths_nomiss,
                                                Time = Time_nomiss)  
      }
      # Patients with missing values
      imp_idx_miss <- imp_idx[Pat_id %in% miss_pat]
      fs_miss <- fs[imp_idx_miss, ]
      seq_lengths_miss <- seq_lengths[pat_unq %in% miss_pat]
      Time_miss <- Time[Pat_id %in% miss_pat]
      if (input_mode == "csv") {
        path_all <- sapply(1:n_imp, function (i) {
          c_idx <- unq_idx[Pat_id[unq_idx] %in% miss_pat] + i - 1
          ctdthmm_MultSubj_viterbi(hmmDT = hmm, y = fs[c_idx, , drop = F],
                                   seq = seq_lengths_miss,
                                   Time = Time_miss)
        })
      } else {
        path_all <- matrix(sapply(1:n_imp, function (i) {
          ctdthmm_MultSubj_viterbi(hmmDT = hmm, y = fs[i, , drop = F],
                                   seq = 1, Time = 0)
        }), ncol = n_imp)
      }
      path_tab <- t(apply(path_all, 1, function (x) table(factor(x, levels = 1:K), exclude = "", useNA = "no")))
      path_frac_miss <- path_tab / rowSums(path_tab)
      path_miss <- apply(path_tab, 1, which.max)
      path <- rep(NA, length(unq_idx))
      if (nrow(fs_nomiss) > 0) path[which(!Pat_id[unq_idx] %in% miss_pat)] <- path_nomiss 
      path[which(Pat_id[unq_idx] %in% miss_pat)] <- path_miss
      path_frac <- matrix(rep(NA, length(unq_idx) * K), ncol = K)
      path_frac[which(Pat_id[unq_idx] %in% miss_pat), ] <- path_frac_miss
      colnames(path_frac) <- paste0("P_STATE_", 1:K)
      
    }
    
    if (input_mode == "manual" & is.null(imp_idx)) {
      return(data.frame(STATE = as.integer(path)))
    } else if (input_mode == "manual" & !is.null(imp_idx)) {
      return(data.frame(STATE = as.integer(path), path_frac))
    } else if (input_mode == "csv" & is.null(imp_idx)) {
      return(data.frame(PAT_ID = Pat_id, TIME = Time, STATE = path)) 
    } else {
      return(data.frame(PAT_ID = Pat_id[unq_idx], TIME = Time[unq_idx], STATE = path, path_frac)) 
    }
  }
  
  # Help
  observeEvent(input$help, {
    showModal(modalDialog(
      HTML("
      <h4>Entering Data</h4>
      Enter data from a single visit manually, or upload a CSV with data from multiple visits (potentially nested in patients) at once. CSV data should list each patient's visits in consecutive, chronological rows. All entries can be \"NA\" if missing, in which case they will be multiply imputed (see below). However, for a given patient-visit, at least one of the variables must be non-missing.
      <ul>
        <li><strong>PAT_ID</strong> (CSV only): unique patient identifier</li>
        <li><strong>TIME</strong> (CSV only): 0 at baseline; otherwise, the number of 4-week months that have passed since the patient's previous visit, divided by 3 and rounded to the nearest integer</li>
        <li><strong>EDSS</strong>: Total EDSS score from 0 to 10</li>
        <li><strong>T25FWM</strong> and <strong>HPT9M</strong>: Time in seconds on the Timed 25-Foot Walk and 9-Hole Peg Test, respectively; for multiple trials, take the average</li>
        <li><strong>PASAT</strong>: Number of correct responses on the PASAT; for multiple trials, take the best score</li>
        <li><strong>VOLT2</strong>: Volume of T2 lesions in mL</li>
        <li><strong>NBV2</strong>: Normalized brain volume in L after transformation into MNI space (as estimated by FSL's SIENAX tool)</li>
        <li><strong>NUMGDT1</strong>: Number of Gd+ T1 lesions</li>
        <li><strong>RELAPSE</strong>: 1 if the patient suffered a relapse during the time window from 30 days prior to the visit until 90 days after the visit; 0 if not</li>
        <li>For CSV: ensure header names match <code>PAT_ID, TIME, EDSS, T25FWM, HPT9M, PASAT, VOLT2, NBV2, NUMGDT1, RELAPSE</code> and use <code>.</code> as the decimal separator</li>
      </ul>
      <h4>Interpreting the Output</h4>
      The table includes the following columns.
      <ul>
        <li><strong>PAT_ID</strong> and <strong>TIME</strong>: as in input</li>
        <li><strong>STATE</strong>: The patient's <i>a posteriori</i> most probable hidden state <i>k</i> ∈ 1, 2, ..., <i>K</i> = 8, as determined by the Viterbi algorithm with parameters from the HMM fitted to the NO.MS dataset<sup>1</sup> </li>
        <li><strong>METASTATE</strong>: Corresponding meta-state (1: Early/Mild/Evolving MS; 2: Asymptomatic MS; 3: Relapse; 4: Advanced MS)</li>
      </ul>
      <h4>Missing value imputation</h4>
      Imputation is performed using the factor loadings and corresponding residual variances of the FA model reported in <sup>1</sup>. From the joint multivariate normal distribution of factor scores and non-missing raw data, the conditional distribution of missing scores is derived. Note that for large datasets with many missing values, imputation takes some time.
      <!--The figure shows ellipses corresponding to the 95% bivariate marginal probability regions per factor-pair (rows and columns) and MS state (color). Entered data points appear as x's.-->
      The figure shows entered data points, colored by meta-state, and contours of bivariate marginal log probability density regions (density thresholds: -1, -5, -9, -13) per factor-pair (rows and columns). Probabilities are derived from the fitted HMM model. The figure can be cropped to the area encompassing all individual states' 95% probability regions (not shown).
      <hr>
      <sup>1</sup> Ganjgahi, H, Häring, DA, Aarden, P, Graham, G, Sun, Y, Gardiner, S, ..., Wiendl, H, & Holmes, CC. Reclassification of multiple sclerosis using probabilistic machine learning. <i>Nat Med</i>. Forthcoming 2025.
    "),
      easyClose = TRUE,
      footer = modalButton("Close")
    ))
  })
  
  csv_input_error <- reactive({
    
    req(input$input_mode == "csv")
    req(input$file$datapath)
    
    validate_inputs(read.csv(input$file$datapath), mode = "csv")
    
  })
  
  manual_input_error <- reactive({
    
    req(input$input_mode == "manual")
    
    inputs_raw <- data.frame(
      input$EDSS, input$T25FWM, input$HPT9M, input$PASAT,
      input$VOLT2, input$NBV2, input$NUMGDT1, input$RELAPSE
    )
    colnames(inputs_raw) <- c("EDSS", "T25FWM", "HPT9M", "PASAT",
                              "VOLT2", "NBV2", "NUMGDT1", "RELAPSE")
    
    validate_inputs(inputs_raw, mode = "manual")
    
  })
  
  # CSV Mode
  observeEvent(input$file, {
    # cat("File uploaded\n")
    req(input$input_mode == "csv")
    
    manual_submitted(FALSE)
    csv_submitted(TRUE)
    
  })
  
  # Manual Mode
  observeEvent(input$run_manual, {
    req(input$input_mode == "manual")
    manual_submitted(TRUE)
    csv_submitted(FALSE)
    
  })
  
  output$viterbi_result <- renderTable({
    req(input$input_mode)
    
    if (input$input_mode == "csv") {
      req(csv_submitted())
      err <- csv_input_error()
      if (!is.null(err)) {
        return(data.frame(Error = err))
      }
      result_table <- result_data()
      result_cols <- c("PAT_ID", "TIME", "STATE", "METASTATE") 
      if (nrow(result_table) > 11) {
        rbind(result_table[1:pmin(nrow(result_table), 10), result_cols],
              data.frame(PAT_ID = "...", TIME = "...", STATE = "...", METASTATE = "..."))
      } else  {
        output$viterbi_result <- renderTable(result_table[, result_cols])
      }
    } else {
      req(manual_submitted())
      err <- manual_input_error()
      if (!is.null(err)) {
        return(data.frame(Error = err))
      }
      result_table <- result_data()
      result_cols <- c("STATE", "METASTATE") 
      return(result_table[, result_cols])
    }
  })
  
  # Download handler
  output$download_result <- downloadHandler(
    filename = function() {
      paste0("ms_agnostic_states_", gsub("(\\d{4}-\\d{2}-\\d{2}) (\\d{2}):(\\d{2}).*", "\\1_\\2\\3", Sys.time()), ".csv")
    },
    content = function(file) {
      data <- result_data()
      if (!is.null(data)) {
        write.csv(data, file, row.names = FALSE)
      }
    }
  )
}

shinyApp(ui = ui, server = server)
