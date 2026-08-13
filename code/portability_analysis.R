#Determine whether population stratification correction strategies during GWAS/PRS influence the ancestry portability of polygenic risk scores.
#
#Check if varying the number of principal components (PCs) included as covariates during European discovery GWAS improves the transferability of resulting PRS to different ancestry groups
#
#The PRS are mainly generated from standard GWAS models (GLM) with varying levels of PC adjustment (0, 2, 4, 6, 8, 10, 12, 14, and 16 PCs).
#Linear mixed model (LMM) PRS results evaluated separately through comparison (delongs test) with the GLM with 16 PCs
#


#clear current workspace
rm(list = ls())

packages <- c("data.table", "tidyverse", "pROC", "DescTools", "boot","sandwich", "lmtest", "clubSandwich", "car", "future.apply")

bootstrap_iterations <- 1000
random_seed <- 42
set.seed(random_seed)

phenotypes <- c("CAD", "T2D")
ancestries <- c("african", "south_asian", "latin_american1", "euro_holdout")
pc_levels  <- c(0, 2, 4, 6, 8, 10, 12, 14, 16)
target_ancestries <- c("african", "south_asian", "latin_american1")

pc_file      <- "population_data/ukbb_pc1_16.txt"
results_dir  <- "results"
output_dir   <- "results/portability_analysis"
residual_dir <- file.path(output_dir, "residualized_prs")

dir.create(output_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(residual_dir, recursive = TRUE, showWarnings = FALSE)


#Load packages
invisible(lapply(packages, require, character.only = TRUE))


#Parallel jobs (for bootstrap loops)
plan(multisession)
options(future.seed = TRUE)   #reproducible parallel Random Number Generator


#Load in PC data
pcs <- fread(pc_file,sep = " ",strip.white = TRUE,fill = TRUE)

#Correct Raw PRS for PCs through residualization
#e.g. PRS ~ PC1 + PC2 + PC3 + PC4
residualise_prs <- function(data, prs_col, n_pc) {
  if (n_pc == 0) {
    return(data[[prs_col]])
  }
  fmla <- paste(
    prs_col, "~",
    paste(paste0("PC", 1:n_pc), collapse = " + ")
  )
  fit <- lm(as.formula(fmla), data = data)
  return(resid(fit))
}


#Calculate AUC
calc_auc <- function(df) {
  if (length(unique(df$case)) != 2) {
    cat("Problem in calc_auc()\n")
    print(table(df$case, useNA = "ifany"))
    stop("Phenotype does not have two values (1/2)")
  }
  roc_obj <- roc(
    response = df$case,
    predictor = df$PRS_adj,
    quiet = TRUE
  )
  as.numeric(auc(roc_obj))
}


#Calculate adjusted-R2
calc_r2 <- function(df) {
  fit <- glm(case ~ PRS_adj,
             family = binomial(),
             data = df)
  as.numeric(
    DescTools::PseudoR2(
      fit,
      which = "Nagelkerke"
    )
  )
}


#Bootstrap the AUC calculation with confidence intervals calculated
#sampling individuals with replacement
bootstrap_auc <- function(df, R = bootstrap_iterations) {
  auc_fun <- function(data, idx) {
    d <- data[idx, ]
    if (length(unique(d$case)) != 2) {
      cat("Bootstrap sample with one class\n")
      print(table(d$case, useNA = "ifany"))
      stop("Error: Bootstrap sample has only one phenotype state")
    }
    as.numeric(auc(roc(d$case, d$PRS_adj, quiet = TRUE)))
  }
  observed_auc <- calc_auc(df)
  boot_obj <- boot(df, auc_fun, R = R)
  boot_mean_auc <- mean(boot_obj$t)
  ci <- boot.ci(boot_obj, type = "perc")$percent[4:5]
  tibble(
    observed_auc     = observed_auc,
    bootstrap_mean   = boot_mean_auc,
    auc_lower        = ci[1],
    auc_upper        = ci[2]
  )
}


#file existence check
check_file <- function(path) {
  if (!file.exists(path)) {
    stop("file not found: ", path)
  }
  invisible(TRUE)
}


#Pre-compute residualised PRS

for (pheno in phenotypes) {
  for (anc in ancestries) {
    for (pc in pc_levels) {
      infile <- sprintf(
        "%s/%s_glm_%s_pc%s_prs_10k.sscore",
        results_dir, pheno, anc, pc
      )
      check_file(infile)
      dat <- fread(infile)
      n_before <- nrow(dat)
      dat <- merge(dat, pcs, by = "IID")
      if (nrow(dat) < n_before) {
        warning(
          sprintf(
            "%s %s pc%s: %d individuals lost after PC merge",
            pheno, anc, pc, n_before - nrow(dat)
          )
        )
      }

      dat$case    <- ifelse(dat$PHENO1 == 2, 1L, 0L)
      dat$PRS_adj <- residualise_prs(dat, "SCORE1_AVG", pc)

      outfile <- file.path(
        residual_dir,
        sprintf("%s_%s_pc%s_residualized.rds", pheno, anc, pc)
      )
      saveRDS(dat, outfile)
    }
  }
}




#AUC Performance analysis (bootstrap CIs)
# Parallelise over phenotype × ancestry × PC
perf_jobs <- expand.grid(
  phenotype = phenotypes,
  ancestry  = ancestries,
  pc_level  = pc_levels,
  stringsAsFactors = FALSE
)

performance_list <- future_lapply(
  seq_len(nrow(perf_jobs)),
  function(i) {
    pheno <- perf_jobs$phenotype[i]
    anc   <- perf_jobs$ancestry[i]
    pc    <- perf_jobs$pc_level[i]
    file <- file.path(
      residual_dir,
      sprintf("%s_%s_pc%s_residualized.rds", pheno, anc, pc)
    )
    d <- readRDS(file)

    auc_ci <- bootstrap_auc(d)

    tibble(
      phenotype     = pheno,
      ancestry      = anc,
      pc_level      = pc,
      auc           = auc_ci$observed_auc,
      auc_lower     = auc_ci$auc_lower,
      auc_upper     = auc_ci$auc_upper,
      nagelkerke_r2 = calc_r2(d),
      n             = nrow(d),
      cases         = sum(d$case == 1),
      controls      = sum(d$case == 0)
    )
  },
  future.seed = TRUE
)

#Collect and write AUC bootstrapped results
performance_df <- bind_rows(performance_list)
fwrite(
  performance_df,
  file.path(output_dir, "PRS_Performance_Summary.tsv"),
  sep = "\t"
)



pub_theme <- theme_bw(base_size = 14) +
  theme(
    # Axis titles
    axis.title.x = element_text(
      size = 16,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 16,
      face = "bold"
    ),

    # Axis tick labels
    axis.text.x = element_text(
      size = 13,
      colour = "black"
    ),
    axis.text.y = element_text(
      size = 13,
      colour = "black"
    ),

    # Phenotype labels at top of each panel
    strip.text = element_text(
      size = 16,
      face = "bold"
    ),

    # Legend
    legend.title = element_text(
      size = 14,
      face = "bold"
    ),
    legend.text = element_text(
      size = 13
    ),

    # Remove minor gridlines
    panel.grid.minor = element_blank(),

    # Make panel borders more defined
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      size = 0.8
    )
  )


#WITH EUROPEANS

p1 <- ggplot(
  performance_df,
  aes(
    x = pc_level,
    y = auc,
    colour = ancestry,
    shape = ancestry,
    linetype = ancestry,
    group = ancestry
  )
) +
  geom_line(size = 0.8) +
  geom_point(
    size = 3.5,
    stroke = 0.8
  ) +
  facet_wrap(~ phenotype) +
  scale_x_continuous(
    breaks = c(4, 8, 12, 16)
  ) +
  pub_theme +
  labs(
    x = "Number of Included PCs",
    y = "AUC",
    colour = "Ancestry",
    shape = "Ancestry",
    linetype = "Ancestry"
  )

ggsave(
  file.path(output_dir, "Figure1_AUC_points_withEUR.png"),
  p1,
  width = 10,
  height = 6,
  dpi = 300
)


#WITH EUROPEANS + BOOTSTRAP CIs

p2 <- ggplot(
  performance_df,
  aes(
    x = pc_level,
    y = auc,
    colour = ancestry,
    shape = ancestry,
    linetype = ancestry,
    group = ancestry
  )
) +
  geom_ribbon(
    aes(
      ymin = auc_lower,
      ymax = auc_upper,
      fill = ancestry
    ),
    alpha = 0.15,
    colour = NA
  ) +
  geom_line(size = 0.8) +
  geom_point(
    size = 3.5,
    stroke = 0.8
  ) +
  facet_wrap(~ phenotype) +
  scale_x_continuous(
    breaks = c(4, 8, 12, 16)
  ) +
  pub_theme +
  labs(
    x = "Number of Included PCs",
    y = "AUC",
    colour = "Ancestry",
    shape = "Ancestry",
    linetype = "Ancestry",
    fill = "Ancestry"
  )

ggsave(
  file.path(output_dir, "Figure1_AUC_CI_withEUR.png"),
  p2,
  width = 10,
  height = 6,
  dpi = 300
)


#EXCLUDING EUROPEANS

non_eur <- performance_df %>%
  filter(ancestry != "euro_holdout")


p3 <- ggplot(
  non_eur,
  aes(
    x = pc_level,
    y = auc,
    colour = ancestry,
    shape = ancestry,
    linetype = ancestry,
    group = ancestry
  )
) +
  geom_line(size = 0.8) +
  geom_point(
    size = 3.5,
    stroke = 0.8
  ) +
  facet_wrap(~ phenotype) +
  scale_x_continuous(
    breaks = c(4, 8, 12, 16)
  ) +
  pub_theme +
  labs(
    x = "Number of Included PCs",
    y = "AUC",
    colour = "Ancestry",
    shape = "Ancestry",
    linetype = "Ancestry"
  )

ggsave(
  file.path(output_dir, "Figure1_AUC_points_noEUR.png"),
  p3,
  width = 10,
  height = 6,
  dpi = 300
)


#EXCLUDING EUROPEANS + BOOTSTRAP CIs

p4 <- ggplot(
  non_eur,
  aes(
    x = pc_level,
    y = auc,
    colour = ancestry,
    shape = ancestry,
    linetype = ancestry,
    group = ancestry
  )
) +
  geom_ribbon(
    aes(
      ymin = auc_lower,
      ymax = auc_upper,
      fill = ancestry
    ),
    alpha = 0.15,
    colour = NA
  ) +
  geom_line(size = 0.8) +
  geom_point(
    size = 3.5,
    stroke = 0.8
  ) +
  facet_wrap(~ phenotype) +
  scale_x_continuous(
    breaks = c(4, 8, 12, 16)
  ) +
  pub_theme +
  labs(
    x = "Number of Included PCs",
    y = "AUC",
    colour = "Ancestry",
    shape = "Ancestry",
    linetype = "Ancestry",
    fill = "Ancestry"
  )

ggsave(
  file.path(output_dir, "Figure1_AUC_CI_noEUR.png"),
  p4,
  width = 10,
  height = 6,
  dpi = 300
)


#Portability ratios (point estimates)
eur_df <- performance_df %>%
  filter(ancestry == "euro_holdout") %>%
  select(phenotype, pc_level, auc_eur = auc)

portability_df <- performance_df %>%
  filter(ancestry != "euro_holdout") %>%
  left_join(eur_df, by = c("phenotype", "pc_level")) %>%
  mutate(portability = (auc - 0.5) / (auc_eur - 0.5))

#Bootstrap: resample individuals within EUR and target ancestry then recompute the ratio each time (with CI generated)
bootstrap_portability <- function(pheno, target_anc, R = bootstrap_iterations) {
  portability_results <- vector("list", length(pc_levels))
  for (j in seq_along(pc_levels)) {
    pc <- pc_levels[j]
    eur_pc <- readRDS(file.path(
      residual_dir,
      sprintf("%s_euro_holdout_pc%s_residualized.rds", pheno, pc)
    ))
    tar_pc <- readRDS(file.path(
      residual_dir,
      sprintf("%s_%s_pc%s_residualized.rds", pheno, target_anc, pc)
    ))
    table(eur_pc$case)
    table(tar_pc$case)
    #The individual is the sampling unit
    eur_ids <- unique(eur_pc$IID)
    tar_ids <- unique(tar_pc$IID)

    port_boot <- numeric(R)
    for (i in seq_len(R)) {
      #Sample IIDs with replacement
      eur_sample_ids <- sample(eur_ids, replace = TRUE)
      tar_sample_ids <- sample(tar_ids, replace = TRUE)
      eur_boot <- eur_pc[match(eur_sample_ids, eur_pc$IID), ]
      tar_boot <- tar_pc[match(tar_sample_ids, tar_pc$IID), ]
      auc_eur_b <- calc_auc(eur_boot)
      auc_tar_b <- calc_auc(tar_boot)
      denom <- auc_eur_b - 0.5
      port_boot[i] <- if (abs(denom) < 1e-8) NA_real_ else (auc_tar_b - 0.5) / denom
    }
    portability_results[[j]] <- tibble(
      pc_level          = pc,
      portability_lower = as.numeric(quantile(port_boot, 0.025, na.rm = TRUE)),
      portability_upper = as.numeric(quantile(port_boot, 0.975, na.rm = TRUE))
    )
  }
  bind_rows(portability_results)
}


#Parallelize over phenotype × target ancestry
port_jobs <- expand.grid(
  phenotype = phenotypes,
  ancestry  = target_ancestries,
  stringsAsFactors = FALSE
)

portability_boot_list <- future_lapply(
  seq_len(nrow(port_jobs)),
  function(i) {
    pheno <- port_jobs$phenotype[i]
    anc   <- port_jobs$ancestry[i]
    cat("Bootstrap portability CIs:", pheno, anc, "\n")
    tmp <- bootstrap_portability(pheno, anc)
    tmp$phenotype <- pheno
    tmp$ancestry  <- anc
    tmp
  },
  future.seed = TRUE
)

portability_boot_df <- bind_rows(portability_boot_list)

portability_df <- portability_df %>%
  left_join(portability_boot_df, by = c("phenotype", "ancestry", "pc_level"))

fwrite(
  portability_df,
  file.path(output_dir, "PortabilityRatios.tsv"),
  sep = "\t"
)


p5 <- ggplot(
  portability_df,
  aes(
    x = pc_level,
    y = portability,
    colour = ancestry,
    shape = ancestry,
    linetype = ancestry,
    group = ancestry
  )
) +
  geom_ribbon(
    aes(
      ymin = portability_lower,
      ymax = portability_upper,
      fill = ancestry
    ),
    alpha = 0.15,
    colour = NA
  ) +
  geom_line(
    size = 0.8
  ) +
  geom_point(
    size = 3.5,
    stroke = 0.8
  ) +
  facet_wrap(~ phenotype) +
  scale_x_continuous(
    breaks = c(4, 8, 12, 16)
  ) +
  pub_theme +
  labs(
    x = "Number of Included PCs",
    y = expression(
      (AUC[target] - 0.5) / (AUC[EUR] - 0.5)
    ),
    colour = "Ancestry",
    shape = "Ancestry",
    linetype = "Ancestry",
    fill = "Ancestry"
  )

ggsave(
  file.path(output_dir, "Figure2_PortabilityRatio_CI.png"),
  p5,
  width = 10,
  height = 6,
  dpi = 300
)



#Point-estimate

p5_pts <- ggplot(
  portability_df,
  aes(
    x = pc_level,
    y = portability,
    colour = ancestry,
    shape = ancestry,
    linetype = ancestry,
    group = ancestry
  )
) +
  geom_line(
    size = 0.8
  ) +
  geom_point(
    size = 3.5,
    stroke = 0.8
  ) +
  facet_wrap(~ phenotype) +
  scale_x_continuous(
    breaks = c(4, 8, 12, 16)
  ) +
  pub_theme +
  labs(
    x = "Number of Included PCs",
    y = expression(
      (AUC[target] - 0.5) / (AUC[EUR] - 0.5)
    ),
    colour = "Ancestry",
    shape = "Ancestry",
    linetype = "Ancestry"
  )

ggsave(
  file.path(output_dir, "Figure2_PortabilityRatio_points.png"),
  p5_pts,
  width = 10,
  height = 6,
  dpi = 300
)


#Cluster-robust logistic regression model
long_data <- list()
counter <- 1L

for (pheno in phenotypes) {
  for (anc in ancestries) {
    for (pc in pc_levels) {
      d <- readRDS(file.path(
        residual_dir,
        sprintf("%s_%s_pc%s_residualized.rds", pheno, anc, pc)
      ))
      d$phenotype_name <- pheno
      d$ancestry       <- anc
      d$pc_factor      <- factor(pc, levels = pc_levels)  #keep numeric order
      d$PRS_z          <- as.numeric(d$PRS_adj)          #placeholder
      long_data[[counter]] <- d
      counter <- counter + 1L
    }
  }
}

long_data <- bind_rows(long_data)

#Standardize PRS within phenotype × ancestry × PC level
long_data <- long_data %>%
  group_by(phenotype_name, ancestry, pc_factor) %>%
  mutate(PRS_z = as.numeric(scale(PRS_adj))) %>%
  ungroup()

#Specify reference levels
long_data$ancestry  <- relevel(factor(long_data$ancestry),  ref = "euro_holdout")
long_data$pc_factor <- relevel(factor(long_data$pc_factor), ref = "0")

for (pheno in phenotypes) {
  model_data <- long_data %>% filter(phenotype_name == pheno)
  fit <- glm(
    case ~ PRS_z * ancestry * pc_factor,
    family = binomial(),
    data   = model_data
  )

  robust_vcov <- vcovCL(fit, cluster = ~ IID)
  robust_output <- coeftest(fit, vcov. = robust_vcov)

  write.csv(
    robust_output,
    file.path(output_dir, paste0(pheno, "_ClusterRobustModel.csv"))
  )
  #Omnibus Wald test for all three-way interaction terms
  #(PRS_z : ancestry : pc_factor)
  coef_names <- names(coef(fit))
  three_way  <- grep("^PRS_z:ancestry.*:pc_factor", coef_names, value = TRUE)

  if (length(three_way) > 0) {
    #Build hypothesis matrix (each three-way term = 0)
    hyp <- paste(three_way, "= 0")
    wald <- linearHypothesis(
      fit,
      hyp,
      vcov. = robust_vcov,
      test  = "Chisq"
    )
    write.csv(
      wald,
      file.path(output_dir, paste0(pheno, "_OmnibusWald_3way.csv"))
    )
    cat("Omnibus Wald (3-way) for", pheno, ":\n")
    print(wald)
  } else {
    warning("No three-way interaction terms found for ", pheno)
  }
}

#LMM comparison using residualised scores

#Residualise LMM PRS as before
lmm_residual_dir <- file.path(output_dir, "residualized_prs_lmm")
dir.create(lmm_residual_dir, recursive = TRUE, showWarnings = FALSE)

for (pheno in phenotypes) {
  for (anc in ancestries) {
    infile <- sprintf(
      "%s/%s_lmm_%s_pc16_prs_10k.sscore",
      results_dir, pheno, anc
    )
    check_file(infile)
    cat("Residualising LMM:", pheno, anc, "\n")

    dat <- fread(infile)
    n_before <- nrow(dat)
    dat <- merge(dat, pcs, by = "IID")
    if (nrow(dat) < n_before) {
      warning(
        sprintf(
          "LMM %s %s: %d individuals lost after PC merge",
          pheno, anc, n_before - nrow(dat)
        )
      )
    }
    dat$case    <- ifelse(dat$PHENO1 == 2, 1L, 0L)
    dat$PRS_adj <- residualise_prs(dat, "SCORE1_AVG", 16)

    saveRDS(
      dat,
      file.path(
        lmm_residual_dir,
        sprintf("%s_%s_pc16_residualized.rds", pheno, anc)
      )
    )
  }
}

lmm_results <- list()
counter <- 1L

for (pheno in phenotypes) {
  for (anc in ancestries) {
    glm_file <- file.path(
      residual_dir,
      sprintf("%s_%s_pc16_residualized.rds", pheno, anc)
    )
    lmm_file <- file.path(
      lmm_residual_dir,
      sprintf("%s_%s_pc16_residualized.rds", pheno, anc)
    )

    glm_dat <- readRDS(glm_file)
    lmm_dat <- readRDS(lmm_file)

    # Keep only individuals present in both (paired DeLong)
    common_ids <- intersect(glm_dat$IID, lmm_dat$IID)
    glm_dat <- glm_dat[match(common_ids, glm_dat$IID), ]
    lmm_dat <- lmm_dat[match(common_ids, lmm_dat$IID), ]
    stopifnot(identical(glm_dat$IID, lmm_dat$IID))
    stopifnot(identical(glm_dat$case, lmm_dat$case))

    roc_glm <- roc(glm_dat$case, glm_dat$PRS_adj, quiet = TRUE)
    roc_lmm <- roc(lmm_dat$case, lmm_dat$PRS_adj, quiet = TRUE)

    test <- roc.test(roc_glm, roc_lmm, paired = TRUE, method = "delong")

    lmm_results[[counter]] <- tibble(
      phenotype      = pheno,
      ancestry       = anc,
      auc_glm16      = as.numeric(auc(roc_glm)),
      auc_lmm16      = as.numeric(auc(roc_lmm)),
      auc_difference = as.numeric(auc(roc_lmm)) - as.numeric(auc(roc_glm)),
      p_value        = test$p.value
    )
    counter <- counter + 1L
  }
}

lmm_df <- bind_rows(lmm_results)
lmm_df$p_adj <- p.adjust(lmm_df$p_value, method = "BH")

fwrite(
  lmm_df,
  file.path(output_dir, "GLM16_vs_LMM16.tsv"),
  sep = "\t"
)
