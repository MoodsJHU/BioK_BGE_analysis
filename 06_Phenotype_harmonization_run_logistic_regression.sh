#!/usr/bin/env Rscript

# Purpose:
# 1) Harmonize IDs between phenotype data and genotype PCA output.
# 2) Build a PRSice covariate file.
# 3) Merge PRSice *.best scores into ma_wide.
# 4) Run PRS logistic models for remission and export a summary table.
# 5) Generate summary figures (forest + signed delta R2, SCZ tertile figure).
#
# Interactive usage:
#   source("/users/fgoes/lieber/hydeGoes_scSeq_mdd/FSG/Ket/code/12_Phenotype_harmonization_run_logistic_regression.sh")

options(width = 200)

### Library

  library(data.table)
  library(tidyverse)
  library(tidyr)
  library(ggplot2)
  library(fastDummies)
  library(cowplot)
  library(scales)
  library(broom)
  library(DescTools)
  library(purrr)
  library(rcompanion)
  library(performance)

###File locations 

  PROJECT_ROOT <- "/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket"
  PRSICE_OUT_DIR <- "/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/PRSice/out"
  GENOTYPE_DIR <- file.path(PROJECT_ROOT, "genotype")
  PLOT_DIR <- file.path(PROJECT_ROOT, "plots")

  MA_WIDE_RDA <- file.path(PROJECT_ROOT, "ma_wide.Rda")
  PCA_EIGENVEC <- file.path(GENOTYPE_DIR, "BioK_merged_QC_EA.eigenvec")
  COVARIATE_OUT <- file.path(PROJECT_ROOT, "BioK_covariate_EA_111825.txt")
  UPDATED_MA_WIDE_OUT <- file.path(PROJECT_ROOT, "ma_wide.Rda")
  PRS_RESULTS_CSV <- file.path(PROJECT_ROOT, "PRS_logistic_results.csv")
  PRS_RESULTS_XLSX <- file.path(PROJECT_ROOT, "PRS_logistic_results.xlsx")
  PRS_MODEL_DEBUG_CSV <- file.path(PROJECT_ROOT, "PRS_logistic_model_debug.csv")
  PRS_COEF_DEBUG_CSV <- file.path(PROJECT_ROOT, "PRS_logistic_coef_debug.csv")
  PRS_FOREST_DELTA_PDF <- file.path(PLOT_DIR, "PRS_forest_and_deltaR2.pdf")
  SCZ_TERTILE_PDF <- file.path(PLOT_DIR, "PRS_Scz_tertiles_forest_plus_remission.pdf")

###Helper function to harmonize IDs across files
  assert_file <- function(path, label = basename(path)) {
    if (file.exists(path)) return(invisible(TRUE))
    stop(sprintf("Missing %s: %s", label, path))
  }

  clean_id <- function(id) {
    if (is.na(id)) return(NA_character_)
    x <- trimws(as.character(id))
    as_pnr <- function(num) sprintf("PNR_%03d", as.integer(num))

    if (grepl("(?i)bio\\s*[-_]?\\s*k", x, perl = TRUE)) {
      num <- sub(".*(?i)bio\\s*[-_]?\\s*k\\s*0*([0-9]+).*", "\\1", x, perl = TRUE)
      if (grepl("^[0-9]+$", num)) return(sprintf("Bio-K%03d", as.integer(num)))
    }

    if (grepl("^WB_(JHU|MU)_", x)) return(sub(".*WB_(JHU|MU)_0*([0-9]+).*", "\\2", x, perl = TRUE))

    if (grepl("^WB_PNC_", x)) {
      num <- sub(".*WB_PNC_0*([0-9]+).*", "\\1", x, perl = TRUE)
      return(as_pnr(num))
    }

    if (grepl("^PNR", x)) {
      y <- gsub(" ", "_", x)
      num <- sub("^PNR_?0*([0-9]+).*", "\\1", y, perl = TRUE)
      if (grepl("^[0-9]+$", num)) return(as_pnr(num))
      return(y)
    }

    sub("^00", "", x)
  }

  label_trait <- function(x) {
    key <- sub("_PRS$", "", x)
    lookup <- c(
      EA = "Educational Attainment",
      SCZ = "Schizophrenia",
      ASD = "Autism Spectrum Disorder",
      ADHD = "ADHD",
      PTSD = "PTSD",
      MDD = "MDD",
      BD = "Bipolar Disorder",
      COGNITIVE = "Cognitive Performance",
      INSOMNIA = "Insomnia"
    )
    out <- unname(lookup[key])
    ifelse(is.na(out), key, out)
  }

###Load phenotype and PCA input

  message("Loading ma_wide and PCA...")
  load(MA_WIDE_RDA)
  if (!exists("ma_wide")) {
    stop("Loaded RData does not contain object 'ma_wide'.")
  }

  pca <- data.table::fread(PCA_EIGENVEC, header = TRUE)
  if (ncol(pca) < 3L) {
    stop("PCA file has too few columns: expected FID, IID, and >=1 PC.")
  }
  colnames(pca) <- c("FID", "IID", paste0("PC", seq_len(ncol(pca) - 2L)))
  pca <- pca %>% mutate(NewID = vapply(IID, clean_id, character(1)))
  pca <- pca %>% mutate(NewID = if_else(NewID == "3016", "3015", NewID))

  if (!"ID" %in% names(ma_wide)) {
    stop("ma_wide must contain an 'ID' column.")
  }
  missing_in_pca <- setdiff(unique(ma_wide$ID), unique(pca$NewID))
  if (length(missing_in_pca) > 0L) {
    warning(
      sprintf(
        "IDs in ma_wide not found in PCA NewID: n=%d. Example(s): %s",
        length(missing_in_pca),
        paste(head(missing_in_pca, 10L), collapse = ", ")
      )
    )
  }




### Merge PCA + covariate and PRS output files  

    message("Updating ma_wide with PCA and phenotype-derived covariates...")
    pc_cols_existing <- grep("^PC[0-9]+$", names(ma_wide), value = TRUE)
    if (length(pc_cols_existing) > 0L) {
      ma_wide <- ma_wide %>% select(-all_of(pc_cols_existing))
    }


    ma_wide <- ma_wide %>%
      left_join(
        pca %>% select(NewID, FID, IID, starts_with("PC")),
        by = c("ID" = "NewID")
      )

    bd_case_ids <- c("12", "3001", "Bio-K001", "Bio-K014", "PNR_005")
    ma_wide <- ma_wide %>% mutate(BD_dx = if_else(ID %in% bd_case_ids, 1L, 0L))


### Read PRS files and merge into ma_wide (Done) Start here
  traits <- c("INSOMNIA", "SCZ", "PTSD", "MDD", "BD", "EA", "ADHD", "ASD", "COGNITIVE")

  prs_best_paths <- c(
    INSOMNIA = file.path(PRSICE_OUT_DIR, "INSOMNIA", "INSOMNIA_BioK_PRSice_1000Gld.best"),
    SCZ = file.path(PRSICE_OUT_DIR, "SCZ", "SCZ_BioK_PRSice_1000Gld.best"),
    PTSD = file.path(PRSICE_OUT_DIR, "PTSD", "PTSD_BioK_PRSice_1000Gld.best"),
    MDD = file.path(PRSICE_OUT_DIR, "MDD", "MDD_BioK_PRSice_1000Gld.best"),
    BD = file.path(PRSICE_OUT_DIR, "BD", "BD_BioK_PRSice_1000Gld.best"),
    EA = file.path(PRSICE_OUT_DIR, "EA", "EA_BioK_PRSice_1000Gld.best"),
    ADHD = file.path(PRSICE_OUT_DIR, "ADHD", "ADHD_BioK_PRSice_1000Gld.best"),
    ASD = file.path(PRSICE_OUT_DIR, "ASD", "ASD_BioK_PRSice_1000Gld.best"),
    COGNITIVE = file.path(PRSICE_OUT_DIR, "Cognitive", "Cognitive_BioK_PRSice_1000Gld.best")
  )

  prs_summary_paths <- c(
    INSOMNIA = file.path(PRSICE_OUT_DIR, "INSOMNIA", "INSOMNIA_BioK_PRSice_1000Gld.summary"),
    SCZ = file.path(PRSICE_OUT_DIR, "SCZ", "SCZ_BioK_PRSice_1000Gld.summary"),
    PTSD = file.path(PRSICE_OUT_DIR, "PTSD", "PTSD_BioK_PRSice_1000Gld.summary"),
    MDD = file.path(PRSICE_OUT_DIR, "MDD", "MDD_BioK_PRSice_1000Gld.summary"),
    BD = file.path(PRSICE_OUT_DIR, "BD", "BD_BioK_PRSice_1000Gld.summary"),
    EA = file.path(PRSICE_OUT_DIR, "EA", "EA_BioK_PRSice_1000Gld.summary"),
    ADHD = file.path(PRSICE_OUT_DIR, "ADHD", "ADHD_BioK_PRSice_1000Gld.summary"),
    ASD = file.path(PRSICE_OUT_DIR, "ASD", "ASD_BioK_PRSice_1000Gld.summary"),
    COGNITIVE = file.path(PRSICE_OUT_DIR, "Cognitive", "Cognitive_BioK_PRSice_1000Gld.summary")
  )

    invisible(lapply(prs_best_paths, assert_file))
    invisible(lapply(prs_summary_paths, assert_file))

  message("Reading PRS .best files and merging into ma_wide...")
  prs_tables <- lapply(names(prs_best_paths), function(trait) {
    dt <- data.table::fread(prs_best_paths[[trait]])
    if (!all(c("IID", "PRS") %in% names(dt))) {
      stop("PRS file missing IID/PRS columns: ", prs_best_paths[[trait]])
    }
    dplyr::select(dt, IID, !!paste0(trait, "_PRS") := PRS)
  })

  prs_all <- Reduce(
    f = function(x, y) dplyr::left_join(x, y, by = "IID"),
    x = c(list(pca %>% select(IID, NewID)), prs_tables)
  )

  old_prs_cols <- grep("_PRS$", names(ma_wide), value = TRUE)
  if (length(old_prs_cols) > 0L) {
    ma_wide <- ma_wide %>% select(-all_of(old_prs_cols))
  }

  ma_wide <- ma_wide %>%
    left_join(prs_all %>% select(NewID, ends_with("_PRS")), by = c("ID" = "NewID"))

#### Logistic regression across PRS traits

    load("/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/ma_wide.Rda")

      ma_sub = ma_wide |> dplyr::filter(race == 4)  #71 
      ma_sub |> names()
 

  ## -------------------------------------------------------------------------
  ## Subset to EA subjects
  ## -------------------------------------------------------------------------


  ma_sub <- ma_wide |> dplyr::filter(race == 4) |> dplyr::rename(MADRS_pre = `1_pre`)


  cat("N after race == 4 filter:", nrow(ma_sub), "\n") #71

   ma_sub |> str()

  ## -------------------------------------------------------------------------
  ## PRS variables
  ## -------------------------------------------------------------------------

  traits <- c("INSOMNIA", "SCZ", "PTSD", "MDD", "BD",
    "EA", "ADHD", "ASD", "COGNITIVE" )

  prs_vars <- paste0(traits, "_PRS")

  covars <- c(
    "age", "sex", "bmi", "site",
    "PC1", "PC2", "PC3", "PC4", "PC5", "BD_dx",
    "MADRS_pre"
  )

  missing_covars <- setdiff(covars, names(ma_sub))

  base_formula <- remission ~ age + sex + bmi + site + PC1 + PC2 + PC3 + PC4 + PC5 + BD_dx + MADRS_pre

  ## -------------------------------------------------------------------------
  ## Function to extract Nagelkerke R2 from rcompanion and perform CI bootstrapping
  ## -------------------------------------------------------------------------
      
      fit_one_prs <- function(df, prs_var, base_formula, covars,
                              boot_r2 = TRUE, B = 1000, conf = 0.95) {

        # ── NA result row ──────────────────────────────────────────────────
        na_row <- function(n = NA_integer_) {
          data.frame(
            PRS            = prs_var,
            N              = n,
            N_rem0         = NA_integer_,
            N_rem1         = NA_integer_,
            OR             = NA_real_,
            OR_CI_low      = NA_real_,
            OR_CI_high     = NA_real_,
            p_value        = NA_real_,
            Base_R2        = NA_real_,
            Full_R2        = NA_real_,
            Delta_R2       = NA_real_,
            Delta_R2_CI_low  = NA_real_,
            Delta_R2_CI_high = NA_real_
          )
        }

        # ── Data prep ──────────────────────────────────────────────────────
        vars_needed <- c("remission", covars, prs_var)
        dd <- df |>
          dplyr::select(all_of(vars_needed)) |>
          tidyr::drop_na() |>
          mutate(
            remission = as.numeric(remission),
            sex       = as.factor(sex),
            site      = as.factor(site),
            PRS_Z     = as.numeric(scale(.data[[prs_var]]))
          )

        n <- nrow(dd)
        if (n < 20L) return(na_row(n))          # raised from 10

        n1 <- sum(dd$remission == 1)
        n0 <- sum(dd$remission == 0)
        if (n1 < 1L || n0 < 1L) {
          warning("Only one remission class for ", prs_var)
          return(na_row(n) |> mutate(N_rem0 = n0, N_rem1 = n1))
        }

        # ── Fit models ─────────────────────────────────────────────────────
        full_formula <- update(base_formula, . ~ . + PRS_Z)

        fit_null <- glm(remission ~ 1,     data = dd, family = binomial())
        fit_base <- glm(base_formula,      data = dd, family = binomial())
        fit_full <- glm(full_formula,      data = dd, family = binomial())

        # ── Point estimates ────────────────────────────────────────────────
        nagelkerke_val <- function(fit, null) {
          tab <- rcompanion::nagelkerke(fit, null = null)$Pseudo.R.squared.for.model.vs.null
          as.numeric(tab[grep("Nagelkerke", rownames(tab)), "Pseudo.R.squared"])
        }

        base_r2  <- nagelkerke_val(fit_base, fit_null)
        full_r2  <- nagelkerke_val(fit_full, fit_null)
        delta_r2 <- full_r2 - base_r2

        co <- summary(fit_full)$coefficients
        if ("PRS_Z" %in% rownames(co)) {
          beta  <- co["PRS_Z", "Estimate"]
          se    <- co["PRS_Z", "Std. Error"]
          pval  <- co["PRS_Z", "Pr(>|z|)"]
          z     <- qnorm(1 - (1 - conf) / 2)
          or    <- exp(beta)
          or_lo <- exp(beta - z * se)
          or_hi <- exp(beta + z * se)
        } else {
          or <- or_lo <- or_hi <- pval <- NA_real_
        }

        # ── Bootstrap CI on delta R² ───────────────────────────────────────
        if (boot_r2) {
          alpha <- (1 - conf) / 2

          delta_boot <- vapply(seq_len(B), function(i) {
            dd_b <- dd[sample(n, replace = TRUE), ]
            tryCatch({
              f_null <- glm(remission ~ 1, data = dd_b, family = binomial())
              fb     <- glm(base_formula,  data = dd_b, family = binomial())
              ff     <- glm(full_formula,  data = dd_b, family = binomial())
              nagelkerke_val(ff, f_null) - nagelkerke_val(fb, f_null)
            }, error = function(e) NA_real_)
          }, numeric(1))

          delta_r2_lo <- unname(quantile(delta_boot, alpha,     na.rm = TRUE))
          delta_r2_hi <- unname(quantile(delta_boot, 1 - alpha, na.rm = TRUE))
        } else {
          delta_r2_lo <- delta_r2_hi <- NA_real_
        }

        # ── Return ─────────────────────────────────────────────────────────
        data.frame(
          PRS            = prs_var,
          N              = n,
          N_rem0         = n0,
          N_rem1         = n1,
          OR             = or,
          OR_CI_low      = or_lo,
          OR_CI_high     = or_hi,
          p_value        = pval,
          Base_R2        = base_r2,
          Full_R2        = full_r2,
          Delta_R2       = delta_r2,
          Delta_R2_CI_low  = delta_r2_lo,
          Delta_R2_CI_high = delta_r2_hi
        )
      }
  ## -------------------------------------------------------------------------
  ## Run all PRS models
  ## -------------------------------------------------------------------------


    prs_results <- bind_rows(
      lapply(prs_vars, function(x) fit_one_prs(ma_sub, x, base_formula = base_formula, covars = covars))
    ) |>
      mutate(
        PRS = gsub("_PRS$", "", PRS),
        p_Bonf = p.adjust(p_value, method = "bonferroni")
      ) |> dplyr::arrange(p_value)

            print(prs_results)

      write.csv(prs_results, PRS_RESULTS_CSV, row.names = FALSE)
      if (requireNamespace("openxlsx", quietly = TRUE)) {
        openxlsx::write.xlsx(prs_results, PRS_RESULTS_XLSX, asTable = TRUE)
      }
      message("Wrote logistic results: ", PRS_RESULTS_CSV)

  ma_wide |> head()

##### Plot 1: Forest + signed delta R2

  plot_df <- prs_results %>%
    filter(!is.na(OR), !is.na(OR_CI_low), !is.na(OR_CI_high), !is.na(Delta_R2)) %>%
    mutate(
      Trait = label_trait(PRS),
      SignedDeltaR2     = sign(log(OR)) * Delta_R2,
      SignedDeltaR2_lo  = sign(log(OR)) * Delta_R2_CI_low,
      SignedDeltaR2_hi  = sign(log(OR)) * Delta_R2_CI_high,
      Direction = if_else(SignedDeltaR2 >= 0, "Positive", "Negative")
    ) %>%
    arrange(desc(OR)) %>%
    mutate(Trait = factor(Trait, levels = Trait))

  if (nrow(plot_df) > 0L) {
    plot_df$p_label <- paste0("p=", scales::pvalue(plot_df$p_value, accuracy = 0.001))

    pA <- ggplot(plot_df, aes(y = Trait, x = OR)) +
      geom_vline(xintercept = 1, linetype = 2, linewidth = 0.5, alpha = 0.7) +
      geom_pointrange(aes(xmin = OR_CI_low, xmax = OR_CI_high), size = 0.5) +
      geom_text(aes(x = OR_CI_high * 1.1, label = p_label), hjust = 0, size = 3) +
      scale_x_log10(
        breaks = c(0.25, 0.5, 1, 2, 4),
        labels = c("0.25", "0.5", "1", "2", "4")
      ) +
      coord_cartesian(
        xlim = c(
          min(plot_df$OR_CI_low, na.rm = TRUE) * 0.9,
          max(plot_df$OR_CI_high, na.rm = TRUE) * 1.8
        )
      ) +
      labs(x = "Odds ratio (per 1 SD PRS)", y = NULL, title = "A") +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank())

    pB <- ggplot(plot_df, aes(y = Trait, x = SignedDeltaR2 * 100, fill = Direction)) +
      geom_col(width = 0.6) +
      geom_errorbar(
        aes(xmin = SignedDeltaR2_lo * 100, xmax = SignedDeltaR2_hi * 100),
        width = 0.25, linewidth = 0.5, color = "grey20"
      ) +
      geom_vline(xintercept = 0, linewidth = 0.4, color = "grey40") +
      scale_fill_manual(values = c(Positive = "#2C7FB8", Negative = "#CB181D"), guide = "none") +
      labs(x = expression(paste("Signed ", Delta, R^2, " (percentage points)")), y = NULL, title = "B") +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank())

    combo <- cowplot::plot_grid(pA, pB, nrow = 1, rel_widths = c(1.2, 1))
    ggsave("/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/plots/PRS_forest_and_deltaR2_052926.pdf", combo, width = 9, height = 5)
  }


  #############################################
  # Plot 2: SCZ tertile analysis
  #############################################
  needed_tertile <- c("remission", covars, "SCZ_PRS")
  if (all(needed_tertile %in% names(ma_sub))) {
    qq_df <- ma_sub %>%
      select(all_of(needed_tertile)) %>%
      drop_na() %>%
      mutate(
        sex = as.factor(sex),
        site = as.factor(site)
      )

    resid_fit <- lm(SCZ_PRS ~ age + sex + bmi + site + PC1 + PC2 + PC3 + PC4 + PC5, data = qq_df)
    qq_df <- qq_df %>% mutate(PRS_resid = as.numeric(scale(residuals(resid_fit))))

    qq_df <- qq_df %>%
      mutate(PRS_tertile = ntile(PRS_resid, 3L)) %>%
      mutate(PRS_tertile = factor(paste0("T", PRS_tertile), levels = c("T1", "T2", "T3")))
    qq_df$PRS_tertile <- stats::relevel(qq_df$PRS_tertile, ref = "T2")

    prop_remission_by_tertile <- qq_df %>%
      group_by(PRS_tertile) %>%
      summarise(
        N = n(),
        N_remit = sum(remission == 1),
        Proportion_remit = mean(remission == 1),
        .groups = "drop"
      )

    fit_t <- glm(
      remission ~ PRS_tertile + age + sex + bmi + site + PC1 + PC2 + PC3 + PC4 + PC5,
      data = qq_df,
      family = binomial()
    )

    tidy_t <- broom::tidy(fit_t, conf.int = TRUE, conf.method = "wald", exponentiate = TRUE)
    terts <- tidy_t %>%
      filter(grepl("^PRS_tertile", term)) %>%
      mutate(Tertile = gsub("PRS_tertile", "", term)) %>%
      select(Tertile, OR = estimate, CI_low = conf.low, CI_high = conf.high, p_value = p.value)

    ref_row <- data.frame(Tertile = "T2", OR = 1, CI_low = 1, CI_high = 1, p_value = NA_real_)
    prs_tertile_or <- bind_rows(terts, ref_row) %>%
      mutate(Tertile = factor(Tertile, levels = c("T1", "T2", "T3"))) %>%
      arrange(Tertile)

    p_forest_tertile <- ggplot(prs_tertile_or, aes(x = Tertile, y = OR)) +
      geom_hline(yintercept = 1, linetype = 2, linewidth = 0.5, alpha = 0.7) +
      geom_pointrange(aes(ymin = CI_low, ymax = CI_high), size = 0.6) +
      scale_y_log10(
        breaks = c(0.25, 0.5, 1, 2, 4),
        labels = c("0.25", "0.5", "1", "2", "4")
      ) +
      labs(x = "PRS SCZ tertile", y = "Odds ratio for remission", title = "A") +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank())

    p_bar <- ggplot(
      prop_remission_by_tertile %>%
        mutate(PRS_tertile = factor(PRS_tertile, levels = c("T1", "T2", "T3"))),
      aes(x = PRS_tertile, y = Proportion_remit)
    ) +
      geom_col(width = 0.6, fill = "grey90") +
      geom_text(aes(label = sprintf("%d/%d", N_remit, N)), vjust = -0.4, size = 4) +
      scale_y_continuous(
        labels = scales::percent_format(accuracy = 1),
        limits = c(0, max(prop_remission_by_tertile$Proportion_remit) * 1.25)
      ) +
      labs(x = "PRS SCZ tertile", y = "Proportion remitted", title = "B") +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank())

    combo_tertile <- cowplot::plot_grid(p_forest_tertile, p_bar, nrow = 1, rel_widths = c(1.1, 1))
    ggsave("/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/plots/SCZ_Tertile.pdf", combo_tertile, width = 9, height = 4)
  }

  message("Pipeline completed successfully.")


### Figure 3 RV plot 

  load("/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/ma_wide.Rda", verbose =T)

  ma_wide |> dplyr::group_by(remission) |> dplyr::summarise(sum_SCZ_PRS = sum(SCZ_PRS, na.rm = TRUE)) |>
  dplyr::filter(remission %in% c(1, 0))

  ma_wide |> dplyr::group_by(remission) |> dplyr::summarise(sum_SCZ_PRS = sum(SCZ_PRS, na.rm = TRUE))

  ma_wide |>
  dplyr::mutate(constrained_combined_carrier = constrained_combined_variant_count > 0) |>
  dplyr::group_by(constrained_combined_carrier) |>
  dplyr::summarise(sum_SCZ_PRS = sum(SCZ_PRS, na.rm = TRUE), .groups = "drop")

   ma_wide |>
  dplyr::mutate(constrained_combined_carrier = constrained_combined_variant_count > 0) |>
  dplyr::group_by(constrained_combined_carrier) |>
  dplyr::summarise(sum_SCZ_PRS = sum(SCZ_PRS, na.rm = TRUE), .groups = "drop")



    p <- ma_wide |>
      dplyr::filter(!is.na(changeMADRS), !is.na(constrained_combined_variant_count)) |>
      dplyr::mutate(
        constrained_combined_variant_count = as.factor(constrained_combined_variant_count)
      ) |>
      ggplot(aes(x = constrained_combined_variant_count, y = changeMADRS)) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.15, alpha = 0.6, size = 1) +
      labs(
        x = "Ultra Rare Variants in Constrained Genes",
        y = "Change in MADRS",
        title = stringr::str_wrap("Change in MADRS score with Ketamine by constrained combined variant count", width = 45)
      ) +
      theme_bw() +
      theme(
        panel.grid   = element_blank(),
        plot.title   = element_text(size = 8),
        axis.title   = element_text(size = 8),
        axis.text    = element_text(size = 7)
      )

    ggsave(
      filename = "/dcs04/lieber/lcolladotor/hydeGoes_LIBD3010/hydeGoes_scSeq_mdd/FSG/Ket/plots/delta_MADRS_by_RV_burden.pdf",
      plot = p,
      width = 4,
      height = 4
    )


t.test(changeMADRS ~ RV_carrier, data = ma_wide)


## Supplemental figure : residualized prs for each of 9 scores. 

    covar_formula_rhs <- ~ age + sex + bmi + site + PC1 + PC2 + PC3 + PC4 + PC5 + BD_dx + MADRS_pre

    prs_resid_df <- prs_vars |>
      purrr::set_names() |>
      purrr::map(function(prs) {
        f <- update(covar_formula_rhs, paste(prs, "~ ."))
        residuals(lm(f, data = ma_sub, na.action = na.exclude))
      }) |>
      as.data.frame() |>
      bind_cols(ma_sub |> select(remission))

    p_prs_adjusted <- prs_resid_df |>
      pivot_longer(cols = all_of(prs_vars), names_to = "trait", values_to = "prs_resid") |>
      filter(!is.na(remission), !is.na(prs_resid)) |>
      mutate(remission = factor(remission, labels = c("No remission", "Remission"))) |>
      ggplot(aes(x = remission, y = prs_resid, fill = remission)) +
      geom_boxplot(outlier.shape = 21, alpha = 0.8) +
      geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
      facet_wrap(~ trait, scales = "free_y") +
      labs(
        x = NULL, y = "Covariate-adjusted PRS (residual)",
        title = "Polygenic risk scores by remission status (adjusted for covariates)"
      ) +
      theme_minimal() +
      theme(legend.position = "none")

    ggsave(
      filename = file.path(PLOT_DIR, "PRS_adjusted_by_remission.pdf"),
      plot = p_prs_adjusted,
      width = 10, height = 6
    )

library(gt)

prs_table <- ma_sub |>
  pivot_longer(cols = all_of(prs_vars), names_to = "Trait", values_to = "prs") |>
  filter(!is.na(remission), !is.na(prs)) |>
  mutate(remission = factor(remission, labels = c("No remission", "Remission"))) |>
  group_by(Trait, remission) |>
  summarise(
    n    = n(),
    mean = mean(prs, na.rm = TRUE),
    sd   = sd(prs, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(label = sprintf("%.3f (%.3f)", mean, sd)) |>
  select(Trait, remission, label) |>
  pivot_wider(names_from = remission, values_from = label) |>
  gt() |>
  tab_header(title = "Mean PRS (SD) by Remission Status") |>
  cols_label(Trait = "PRS Trait")

gtsave(prs_table, file.path(PLOT_DIR, "PRS_mean_by_remission.pdf"))


### P-Threshold for supplementary Table 

  prs_summary_paths <- c(
    INSOMNIA  = file.path(PRSICE_OUT_DIR, "INSOMNIA",  "INSOMNIA_BioK_PRSice_1000Gld.summary"),
    SCZ       = file.path(PRSICE_OUT_DIR, "SCZ",       "SCZ_BioK_PRSice_1000Gld.summary"),
    PTSD      = file.path(PRSICE_OUT_DIR, "PTSD",      "PTSD_BioK_PRSice_1000Gld.summary"),
    MDD       = file.path(PRSICE_OUT_DIR, "MDD",       "MDD_BioK_PRSice_1000Gld.summary"),
    BD        = file.path(PRSICE_OUT_DIR, "BD",        "BD_BioK_PRSice_1000Gld.summary"),
    EA        = file.path(PRSICE_OUT_DIR, "EA",        "EA_BioK_PRSice_1000Gld.summary"),
    ADHD      = file.path(PRSICE_OUT_DIR, "ADHD",      "ADHD_BioK_PRSice_1000Gld.summary"),
    ASD       = file.path(PRSICE_OUT_DIR, "ASD",       "ASD_BioK_PRSice_1000Gld.summary"),
    COGNITIVE = file.path(PRSICE_OUT_DIR, "Cognitive", "Cognitive_BioK_PRSice_1000Gld.summary")
  )

    purrr::imap_dfr(prs_summary_paths, function(path, trait) {
      dt <- data.table::fread(path)
      best <- dt[which.max(dt$PRS.R2), ]
      tibble::tibble(
        Trait     = trait,
        Threshold = best$Threshold,
        PRS.R2    = best$PRS.R2,
        P         = best$P,
        n_SNPs    = best$Num_SNP
      )
    })
