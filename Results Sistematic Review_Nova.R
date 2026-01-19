# ==============================================================================
# SYSTEMATIC REVIEW: NEONATAL DEATH & STILLBIRTH PREDICTION MODELS
# Author: Audencio Victor
# Date: 2026-01-19
# Description: Full pipeline GLOBAL + SSA + COMBINED
# ==============================================================================

# ----------------------------
# 0) Working directory + Packages
# ----------------------------
setwd("~/Desktop/AUDENCIO/LSHTM -Researcher Assistent/Article 1 Sistematic Review ML Neonatal Death")

pkgs <- c(
  "readxl","tidyverse","janitor","stringr","scales",
  "sf","rnaturalearth","rnaturalearthdata","countrycode",
  "officer","magrittr"
)
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if(length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# ----------------------------
# 1) Inputs + output folders
# ----------------------------
# >>> AJUSTE AQUI <<<
path <- "Global level data extraction.xlsx"  # ou "C:/.../Global level data extraction.xlsx"

out_root    <- "outputs_paper"
out_global  <- file.path(out_root, "global")
out_ssa     <- file.path(out_root, "ssa")
out_combo   <- file.path(out_root, "combined")

fig_global  <- file.path(out_global, "figures")
fig_ssa     <- file.path(out_ssa, "figures")
fig_combo   <- file.path(out_combo, "figures")

dir.create(fig_global, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_ssa,    showWarnings = FALSE, recursive = TRUE)
dir.create(fig_combo,  showWarnings = FALSE, recursive = TRUE)

# ----------------------------
# 2) Style, colors, helpers
# ----------------------------
COL_LOW  <- "#C9DCEB"
COL_HIGH <- "#4E79A7"
COL_NA   <- "#AFAFAF"

save_plot <- function(p, filename, w=9, h=5.5, dpi=300){
  ggsave(filename = filename, plot = p, width = w, height = h, dpi = dpi)
}

clean_text <- function(x){
  x %>% as.character() %>% replace_na("") %>%
    str_replace_all("[\r\n\t]+", " ") %>% str_squish()
}

clean_list_field <- function(x){
  x <- clean_text(x)
  x <- str_replace_all(x, "•|·|\\u2022|◦|▪", "; ")
  x <- str_replace_all(x, "\\s*\\*+\\s*", "; ")
  x <- str_replace_all(x, "\\s*\\d+\\)\\s*", "; ")
  x <- str_replace_all(x, "\\s*\\d+\\.\\s*", "; ")
  x <- str_replace_all(x, "\\s*,\\s*", "; ")
  x <- str_replace_all(x, "\\s*/\\s*", "; ")
  x <- str_replace_all(x, "\\s*\\|\\s*", "; ")
  x <- str_replace_all(x, regex("\\s+[-–—]\\s+"), "; ")
  x <- str_replace_all(x, regex("\\b(predictors?|variables?|covariates?|features?)\\b\\s*:?\\s*", ignore_case = TRUE), "")
  x <- str_replace_all(x, ";\\s*;+", "; ")
  x <- str_replace_all(x, "^;\\s*|;\\s*$", "")
  na_if(str_squish(x), "")
}

theme_acad <- theme_classic(base_size = 12) +
  theme(
    plot.title   = element_blank(),
    axis.title   = element_text(face="bold"),
    legend.title = element_text(face="bold"),
    legend.position = "top"
  )

theme_paper <- theme_classic(base_size = 12) +
  theme(
    plot.title   = element_blank(),
    axis.title   = element_text(face="bold"),
    legend.title = element_text(face="bold"),
    legend.position = "top"
  )

# ----------------------------
# 3) Predictor cleaning helpers
# ----------------------------
is_bad_token <- function(x){
  low <- tolower(x)
  is.na(low) | low == "" |
    str_detect(low, "^n/?a$|^na$|^none$|^not reported$|^unknown$") |
    str_detect(low, "^\\d+(\\.\\d+)?\\)?$") |
    str_detect(low, "^\\(?\\d+(\\.\\d+)?\\s*%\\)?$") |
    str_detect(low, "\\b95\\s*%\\s*ci\\b|confidence\\s*interval") |
    str_detect(low, "\\bp\\s*[=<>]") |
    str_detect(low, "\\bor\\b\\s*[=<>]?\\s*\\d") |
    str_detect(low, "\\b(total of \\d+|\\d+\\s*vars|variables|predictors|covariates|features)\\b") |
    str_detect(low, "refer to|depending on|was used in the final model|most important|selected")
}

std_predictor <- function(x){
  low <- tolower(str_squish(x))
  case_when(
    str_detect(low, "\\bga\\b|gestational age") ~ "Gestational age",
    str_detect(low, "\\bbw\\b|birth weight|brithweight") ~ "Birth weight",
    str_detect(low, "maternal age|age of mother|mother'?s age") ~ "Maternal age",
    str_detect(low, "^age$|child age|infant age|neonatal age|baby age") ~ "Infant age",
    str_detect(low, "bmi|body mass index") ~ "Maternal BMI",
    str_detect(low, "apgar") ~ "APGAR score",
    str_detect(low, "antenatal care|prenatal (care )?visits|\\banc\\b|#anc") ~ "Antenatal care visits",
    str_detect(low, "parity|primipar|primigrav") ~ "Parity",
    str_detect(low, "gravidity|gravida") ~ "Gravidity",
    str_detect(low, "hypertension|preeclampsia|eclampsia") ~ "Hypertensive disorders",
    str_detect(low, "birth interval|interpregnancy interval|preceding birth interval|delivery interval") ~ "Birth interval",
    str_detect(low, "region|geographic|\\bzone\\b|\\barea\\b") ~ "Geographic region",
    str_detect(low, "mode of delivery|delivery mode|c[- ]?section|cesarean") ~ "Mode of delivery",
    TRUE ~ str_to_sentence(low)
  )
}

# ----------------------------
# 4) Model mapping helpers
# ----------------------------
model_label_map <- function(x){
  z <- tolower(str_squish(x))
  case_when(
    str_detect(z, "logistic") ~ "LR",
    str_detect(z, "generalized linear|\\bglm\\b") ~ "GLM",
    str_detect(z, "\\bcox\\b") ~ "Cox regression",
    str_detect(z, "random forest|\\brf\\b") ~ "RF",
    str_detect(z, "xgboost|\\bxgb\\b|extreme gradient") ~ "XGBoost",
    str_detect(z, "lightgbm|\\blgbm\\b|light gradient") ~ "LightGBM",
    str_detect(z, "catboost") ~ "CatBoost",
    str_detect(z, "gradient boost|\\bgbm\\b|\\bgbdt\\b|boosted tree|boosting|hist-gradient") ~ "Gradient Boosting",
    str_detect(z, "decision tree|\\bcart\\b|\\bdt\\b|c4\\.5|chaid") ~ "Decision Tree",
    str_detect(z, "support vector|\\bsvm\\b") ~ "SVM",
    str_detect(z, "\\bknn\\b|k-nearest") ~ "KNN",
    str_detect(z, "naive bayes|\\bnb\\b|\\bgnb\\b") ~ "Naive Bayes",
    str_detect(z, "adaboost|\\bada\\b") ~ "AdaBoost",
    str_detect(z, "tabpfn") ~ "TabPFN",
    str_detect(z, "\\bcnn\\b") ~ "CNN",
    str_detect(z, "\\blstm\\b") ~ "LSTM",
    str_detect(z, "\\bdnn\\b|deep neural|deep learning") ~ "DNN",
    str_detect(z, "\\bmlp\\b|multilayer perceptron") ~ "MLP",
    str_detect(z, "\\bann\\b|artificial neural|\\bneural network\\b") ~ "ANN",
    TRUE ~ NA_character_
  )
}

model_group_map <- function(model_label){
  case_when(
    model_label %in% c("LR","GLM","Cox regression") ~ "Classical",
    model_label %in% c("TabPFN","ANN","MLP","DNN","CNN","LSTM") ~ "AI",
    TRUE ~ "ML"
  )
}

extract_best_metric <- function(txt, pattern, scale_100 = TRUE){
  if(is.na(txt) || str_squish(txt) == "") return(NA_real_)
  m <- str_match_all(txt, pattern)[[1]]
  if(is.null(m) || nrow(m) == 0) return(NA_real_)
  vals <- suppressWarnings(as.numeric(gsub(",", "", m[,2])))
  vals <- vals[!is.na(vals)]
  if(length(vals) == 0) return(NA_real_)
  if(scale_100) vals <- ifelse(vals > 1 & vals <= 100, vals/100, vals)
  max(vals, na.rm = TRUE)
}

summ_auc_bar <- function(df, group_var){
  df %>%
    group_by(across(all_of(group_var))) %>%
    summarise(
      n = sum(!is.na(auc_best)),
      median = median(auc_best, na.rm = TRUE),
      q1 = quantile(auc_best, 0.25, na.rm = TRUE),
      q3 = quantile(auc_best, 0.75, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(n > 0)
}

# ==============================================================================
# 5) Import + core cleaning
# ==============================================================================
dados_raw <- read_excel(path, sheet = "Data extraction")

dados <- dados_raw %>%
  clean_names() %>%
  mutate(study_uid = row_number()) %>%
  mutate(
    study = str_squish(as.character(study)),
    author = str_squish(as.character(author)),
    author_year = str_squish(as.character(author_year)),
    years = suppressWarnings(as.integer(years)),
    location = str_squish(as.character(location)),
    design = str_squish(as.character(design)),
    objective = str_squish(as.character(objective)),
    outcome = str_squish(as.character(outcome)),
    predictors_used = clean_list_field(predictors_used),
    models = clean_list_field(models),
    model_evaluation = clean_text(model_evaluation) %>% str_to_lower(),
    data_used = str_squish(as.character(data_used)),
    type_of_model = str_squish(as.character(type_of_model)),
    funding = str_squish(as.character(funding)),
    ref = ifelse("note" %in% names(.), str_squish(as.character(note)), NA_character_),
    tested_ssa_raw = str_squish(tolower(as.character(tested_transported_to_ssa_countries))),
    tested_ssa_std = case_when(
      tested_ssa_raw %in% c("yes","y","sim","s","true","1") ~ "Yes",
      tested_ssa_raw %in% c("no","n","nao","não","false","0") ~ "No",
      TRUE ~ NA_character_
    )
  )

dir.create(out_global, showWarnings = FALSE, recursive = TRUE)
write_csv(dados, file.path(out_global, "00_raw_import_clean_names.csv"))

cat("N rows in Excel:", nrow(dados), "\n")
cat("N unique studies:", n_distinct(dados$study_uid), "\n")

# ==============================================================================
# 6) Sample size + funding_std + standardisations
# ==============================================================================
dados <- dados %>%
  mutate(
    sample_size_raw   = str_replace_all(str_squish(as.character(sample_size)), ",", ""),
    sample_nums       = str_extract_all(sample_size_raw, "\\b\\d+(?:\\.\\d+)?\\b"),
    sample_nums_num   = lapply(sample_nums, function(x) suppressWarnings(as.numeric(x))),
    sample_size_total = sapply(sample_nums_num, function(x) if(length(x)==0) NA_real_ else sum(x, na.rm = TRUE)),
    sample_size_max   = sapply(sample_nums_num, function(x) if(length(x)==0) NA_real_ else max(x, na.rm = TRUE)),
    sample_size_std   = case_when(
      !is.na(sample_size_total) & sample_size_total > 0 ~ sample_size_total,
      !is.na(sample_size_max)   & sample_size_max > 0   ~ sample_size_max,
      TRUE ~ NA_real_
    ),
    author_year_std = case_when(
      !is.na(author_year) & author_year != "" ~ as.character(author_year),
      !is.na(author) & author != "" & !is.na(years) ~ paste0(author, " ", years),
      TRUE ~ NA_character_
    ),
    funding_raw = str_squish(as.character(funding)),
    funding_low = tolower(funding_raw),
    funding_std = case_when(
      is.na(funding_raw) | funding_raw == "" ~ "Not reported",
      str_detect(funding_low, "not mentioned|not reported|no information|not stated|not provided") ~ "Not reported",
      str_detect(funding_low, "no funding|no funds|no financial support|no external funding|received no funding|not funded|none") &
        !str_detect(funding_low, "supported by|funded by|grant|award|fellowship") ~ "No funding",
      str_detect(funding_low, "industry|company|commercial|inc\\.|ltd\\.|gsk|perigen") ~ "Industry",
      str_detect(funding_low, "foundation|charity|wellcome|gates|unicef|unfpa|ngo|sands") ~ "NGO/Foundation",
      str_detect(funding_low, "ministry|government|public|national|commission|council|department|\\bnih\\b|nihr|mrc|nhmrc|nsf") ~ "Public/Government",
      str_detect(funding_low, "university|academic|college|school|scholarship|program") ~ "Academic",
      TRUE ~ "Funding reported (unspecified)"
    )
  ) %>%
  select(-sample_nums, -sample_nums_num, -funding_low)

dados <- dados %>%
  mutate(
    outcome_dual = str_detect(tolower(outcome), "stillbirth") & str_detect(tolower(outcome), "neonatal"),
    outcome_std = case_when(
      outcome_dual ~ "Stillbirth + Neonatal death",
      str_detect(tolower(outcome), "stillbirth") ~ "Stillbirths",
      str_detect(tolower(outcome), "neonatal") ~ "Neonatal death",
      str_detect(tolower(outcome), "perinatal") ~ "Perinatal mortality",
      is.na(outcome) | outcome == "" ~ "Not reported",
      TRUE ~ "Other"
    ),
    data_std = case_when(
      str_detect(tolower(data_used), "hospital|emr|record|facility|registry") ~ "Hospital record/EMR",
      str_detect(tolower(data_used), "dhs|survey|population") ~ "Population-based survey (DHS/other)",
      str_detect(tolower(data_used), "mnhr|maternal newborn") ~ "MNHR registry",
      str_detect(tolower(data_used), "vital|civil|birth|death registration") ~ "Vital registration",
      str_detect(tolower(data_used), "claims|insurance") ~ "Claims/Insurance",
      is.na(data_used) | data_used == "" ~ "Not reported",
      TRUE ~ "Other/Not clear"
    ),
    design_std = case_when(
      str_detect(tolower(design), "retrospective") ~ "Retrospective",
      str_detect(tolower(design), "prospective") ~ "Prospective",
      str_detect(tolower(design), "cohort") ~ "Cohort",
      str_detect(tolower(design), "case[- ]control") ~ "Case-control",
      str_detect(tolower(design), "cross[- ]sectional") ~ "Cross-sectional",
      str_detect(tolower(design), "secondary") ~ "Secondary analysis",
      is.na(design) | design == "" ~ "Not reported",
      TRUE ~ "Other"
    ),
    objective_std = case_when(
      str_detect(tolower(objective), "development") & str_detect(tolower(objective), "validation") ~ "Model development + validation",
      str_detect(tolower(objective), "development") ~ "Model development",
      str_detect(tolower(objective), "validation") ~ "Model validation",
      str_detect(tolower(objective), "comparison|compare") ~ "Model comparison",
      str_detect(tolower(objective), "evaluation|assess") ~ "Model evaluation",
      str_detect(tolower(objective), "predictor") ~ "Predictor evaluation",
      is.na(objective) | objective == "" ~ "Not reported",
      TRUE ~ "Other"
    )
  )

# ==============================================================================
# 7) Model evaluation flags + AUC best
# ==============================================================================
dados <- dados %>%
  mutate(
    auc_best = map_dbl(
      model_evaluation,
      ~extract_best_metric(.x, regex("\\b(?:auc|auroc|c[- ]?statistic|cstat)\\b[^0-9]{0,25}([0-9]{1,3}(?:\\.[0-9]+)?)",
                                     ignore_case = TRUE))
    ),
    auc_best = ifelse(!is.na(auc_best) & auc_best > 1 & auc_best <= 100, auc_best/100, auc_best),
    m_auc       = str_detect(model_evaluation, "\\b(auc|auroc|c[- ]?statistic|cstat)\\b"),
    m_roc       = str_detect(model_evaluation, "\\broc\\b"),
    m_auprc     = str_detect(model_evaluation, "\\b(auprc|pr[- ]?auc|precision[- ]?recall|pr\\s*curve|average\\s*precision|\\bap\\b)\\b"),
    m_sens      = str_detect(model_evaluation, "\\b(sensitivity|recall|tpr|true\\s*positive)\\b"),
    m_spec      = str_detect(model_evaluation, "\\b(specificity|tnr|true\\s*negative)\\b"),
    m_acc       = str_detect(model_evaluation, "\\b(accuracy|balanced\\s*accuracy|acc)\\b"),
    m_precision = str_detect(model_evaluation, "\\b(precision|ppv|positive\\s*predictive)\\b"),
    m_npv       = str_detect(model_evaluation, "\\b(npv|negative\\s*predictive)\\b"),
    m_f1        = str_detect(model_evaluation, "\\b(f1|f1[- ]?score)\\b"),
    m_mcc       = str_detect(model_evaluation, "\\b(mcc|matthews)\\b"),
    m_cal       = str_detect(model_evaluation, "\\b(calibration|calibrat|hosmer|lemeshow|hl\\s*test|brier)\\b"),
    m_brier     = str_detect(model_evaluation, "\\bbrier\\b"),
    m_ci        = str_detect(model_evaluation, "\\b(95\\s*%\\s*ci|confidence\\s*interval|\\bci\\b)\\b")
  )

# ==============================================================================
# 8) Study-level datasets (GLOBAL / SSA)
# ==============================================================================
global_studies <- dados %>% group_by(study_uid) %>% slice(1) %>% ungroup()
ssa_studies    <- global_studies %>% filter(tested_ssa_std == "Yes")

cat("GLOBAL studies:", n_distinct(global_studies$study_uid), "\n")
cat("SSA studies   :", n_distinct(ssa_studies$study_uid), "\n")

write_csv(global_studies, file.path(out_global, "01_global_study_level.csv"))
write_csv(ssa_studies,    file.path(out_ssa,   "01_ssa_study_level.csv"))

# ==============================================================================
# 9) FIGURES (1–7): year, models, dataset types, metrics, AUC, predictors
# ==============================================================================
# ----------------------------
# Fig1: studies by year (GLOBAL / SSA / COMBO)
# ----------------------------
year_global <- global_studies %>% filter(!is.na(years)) %>% count(years) %>% mutate(group="GLOBAL")
year_ssa    <- ssa_studies    %>% filter(!is.na(years)) %>% count(years) %>% mutate(group="SSA")
year_combo  <- bind_rows(year_global, year_ssa)

p1_combo <- ggplot(year_combo, aes(x=years, y=n, fill=group)) +
  geom_col(position="dodge", width=0.8) +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.3, size = 3.5) +
  scale_fill_manual(values=c("GLOBAL"=COL_LOW,"SSA"=COL_HIGH)) +
  scale_x_continuous(breaks = unique(year_combo$years)) +
  labs(x="Year", y="Number of studies", fill=NULL) +
  theme_acad
save_plot(p1_combo, file.path(fig_combo, "Fig1_year_GLOBAL_vs_SSA.png"), w=9, h=5)

p1_global <- ggplot(year_global, aes(years, n)) +
  geom_col(width=0.8, fill=COL_HIGH) +
  geom_text(aes(label = n), vjust = -0.3, size = 3.5) +
  labs(x="Year", y="Number of studies") + theme_acad
save_plot(p1_global, file.path(fig_global, "Fig1_year_GLOBAL.png"), w=9, h=5)

p1_ssa <- ggplot(year_ssa, aes(years, n)) +
  geom_col(width=0.8, fill=COL_HIGH) +
  geom_text(aes(label = n), vjust = -0.3, size = 3.5) +
  labs(x="Year", y="Number of studies") + theme_acad
save_plot(p1_ssa, file.path(fig_ssa, "Fig1_year_SSA.png"), w=9, h=5)

# ----------------------------
# Fig2: algorithm frequency by outcome (GLOBAL / SSA / COMBO)
# ----------------------------
make_models_long <- function(df){
  df %>%
    filter(outcome_std %in% c("Stillbirths","Neonatal death","Stillbirth + Neonatal death")) %>%
    mutate(outcome_list = case_when(
      outcome_std == "Stillbirth + Neonatal death" ~ "Stillbirths;Neonatal death",
      TRUE ~ outcome_std
    )) %>%
    separate_rows(outcome_list, sep=";") %>%
    separate_rows(models, sep=";") %>%
    mutate(model_raw=str_squish(models), model_label=model_label_map(model_raw)) %>%
    filter(!is.na(model_label), model_label!="") %>%
    mutate(model_group = factor(model_group_map(model_label), levels=c("Classical","ML","AI"))) %>%
    count(model_group, model_label, outcome_list, name="n")
}

models_long_global <- make_models_long(global_studies)
models_long_ssa    <- make_models_long(ssa_studies)

ord_global <- models_long_global %>%
  group_by(model_group, model_label) %>%
  summarise(total=sum(n), .groups="drop") %>%
  arrange(model_group, desc(total))

models_long_global <- models_long_global %>%
  left_join(ord_global, by=c("model_group","model_label")) %>%
  mutate(model_label = factor(model_label, levels=unique(ord_global$model_label)))

p2_global <- ggplot(models_long_global, aes(x=model_label, y=n, fill=outcome_list)) +
  geom_col(position=position_dodge(width=0.75), width=0.7) +
  geom_text(aes(label=n), position=position_dodge(width=0.75), hjust=-0.2, size = 3.5) +
  coord_flip() +
  facet_grid(model_group ~ ., scales="free_y", space="free_y") +
  scale_fill_manual(values=c("Stillbirths"=COL_LOW, "Neonatal death"=COL_HIGH)) +
  labs(x=NULL, y="Number of models", fill=NULL) +
  expand_limits(y = max(models_long_global$n, na.rm=TRUE) + 1) +
  theme_acad
save_plot(p2_global, file.path(fig_global, "Fig2_models_by_outcome_GLOBAL.png"), w=10, h=9)

ord_ssa <- models_long_ssa %>%
  group_by(model_group, model_label) %>%
  summarise(total=sum(n), .groups="drop") %>%
  arrange(model_group, desc(total))

models_long_ssa <- models_long_ssa %>%
  left_join(ord_ssa, by=c("model_group","model_label")) %>%
  mutate(model_label = factor(model_label, levels=unique(ord_ssa$model_label)))

p2_ssa <- ggplot(models_long_ssa, aes(x=model_label, y=n, fill=outcome_list)) +
  geom_col(position=position_dodge(width=0.75), width=0.7) +
  geom_text(aes(label=n), position=position_dodge(width=0.75), hjust=-0.2, size=3.0) +
  coord_flip() +
  facet_grid(model_group ~ ., scales="free_y", space="free_y") +
  scale_fill_manual(values=c("Stillbirths"=COL_LOW, "Neonatal death"=COL_HIGH)) +
  labs(x=NULL, y="Number of models", fill=NULL) +
  expand_limits(y = max(models_long_ssa$n, na.rm=TRUE) + 1) +
  theme_acad
save_plot(p2_ssa, file.path(fig_ssa, "Fig2_models_by_outcome_SSA.png"), w=10, h=9)

models_long_combo <- bind_rows(
  models_long_global %>% mutate(group="GLOBAL"),
  models_long_ssa %>% mutate(group="SSA")
)

p2_combo <- ggplot(models_long_combo, aes(x=model_label, y=n, fill=group)) +
  geom_col(position="dodge", width=0.75) +
  geom_text(aes(label=n), position=position_dodge(width=0.75), hjust=-0.2, size = 3.5) +
  coord_flip() +
  facet_grid(model_group ~ outcome_list, scales="free_y", space="free_y") +
  scale_fill_manual(values=c("GLOBAL"=COL_LOW,"SSA"=COL_HIGH)) +
  labs(x=NULL, y="Number of models", fill=NULL) +
  theme_acad
save_plot(p2_combo, file.path(fig_combo, "Fig2_models_GLOBAL_vs_SSA_combo.png"), w=12, h=10)

# ----------------------------
# Fig3: dataset types (GLOBAL / SSA / COMBO)
# ----------------------------
make_fig3 <- function(df, group){
  df %>%
    filter(!data_std %in% c("Other/Not clear","Not reported")) %>%
    count(data_std) %>%
    mutate(pct=n/sum(n), group=group)
}

fig3_global <- make_fig3(global_studies, "GLOBAL")
fig3_ssa    <- make_fig3(ssa_studies, "SSA")
fig3_combo  <- bind_rows(fig3_global, fig3_ssa)

p3_combo <- ggplot(fig3_combo, aes(x=data_std, y=pct, fill=group)) +
  geom_col(position="dodge", width=0.7) +
  geom_text(aes(label=percent(pct, accuracy=1)),
            position=position_dodge(width=0.7), vjust=-0.35, size = 3.5) +
  scale_y_continuous(labels=percent_format(accuracy=1), limits=c(0,1)) +
  scale_fill_manual(values=c("GLOBAL"=COL_LOW,"SSA"=COL_HIGH)) +
  labs(x=NULL, y="Percentage", fill=NULL) +
  theme_acad +
  theme(axis.text.x = element_text(angle=15, hjust=1))
save_plot(p3_combo, file.path(fig_combo, "Fig3_dataset_GLOBAL_vs_SSA.png"), w=11, h=6)

p3_global <- ggplot(fig3_global, aes(data_std, pct)) +
  geom_col(width=0.7, fill=COL_HIGH) +
  geom_text(aes(label=percent(pct, accuracy=1)), vjust=-0.35, size = 3.5) +
  scale_y_continuous(labels=percent_format(accuracy=1), limits=c(0,1)) +
  labs(x=NULL, y="Percentage") + theme_acad +
  theme(axis.text.x = element_text(angle=15, hjust=1))
save_plot(p3_global, file.path(fig_global, "Fig3_dataset_GLOBAL.png"), w=9, h=5.5)

p3_ssa <- ggplot(fig3_ssa, aes(data_std, pct)) +
  geom_col(width=0.7, fill=COL_HIGH) +
  geom_text(aes(label=percent(pct, accuracy=1)), vjust=-0.35, size = 3.5) +
  scale_y_continuous(labels=percent_format(accuracy=1), limits=c(0,1)) +
  labs(x=NULL, y="Percentage") + theme_acad +
  theme(axis.text.x = element_text(angle=15, hjust=1))
save_plot(p3_ssa, file.path(fig_ssa, "Fig3_dataset_SSA.png"), w=9, h=5.5)

# ----------------------------
# Fig4: metrics reported (GLOBAL / SSA / COMBO)
# ----------------------------
metrics_summary <- function(df, group){
  df %>%
    summarise(
      AUC = mean(m_auc, na.rm=TRUE),
      AUPRC = mean(m_auprc, na.rm=TRUE),
      ROC = mean(m_roc, na.rm=TRUE),
      `Sensitivity (Recall)` = mean(m_sens, na.rm=TRUE),
      Specificity = mean(m_spec, na.rm=TRUE),
      Accuracy = mean(m_acc, na.rm=TRUE),
      Precision = mean(m_precision, na.rm=TRUE),
      NPV = mean(m_npv, na.rm=TRUE),
      `F1-Score` = mean(m_f1, na.rm=TRUE),
      MCC = mean(m_mcc, na.rm=TRUE),
      Calibration = mean(m_cal, na.rm=TRUE),
      `Brier score` = mean(m_brier, na.rm=TRUE),
      `95% CI` = mean(m_ci, na.rm=TRUE)
    ) %>%
    pivot_longer(everything(), names_to="metric", values_to="pct") %>%
    mutate(group=group)
}

fig4_combo <- bind_rows(
  metrics_summary(global_studies,"GLOBAL"),
  metrics_summary(ssa_studies,"SSA")
)

p4_combo <- ggplot(fig4_combo, aes(x=metric, y=pct, fill=group)) +
  geom_col(position="dodge", width=0.75) +
  geom_text(aes(label=percent(pct, accuracy=1)),
            position=position_dodge(width=0.75), hjust=-0.15, size = 3.5) +
  coord_flip() +
  scale_fill_manual(values=c("GLOBAL"=COL_LOW,"SSA"=COL_HIGH)) +
  scale_y_continuous(labels=percent_format(accuracy=1),
                     limits=c(0, max(fig4_combo$pct, na.rm=TRUE)+0.08)) +
  labs(x=NULL, y="Percentage", fill=NULL) +
  theme_acad
save_plot(p4_combo, file.path(fig_combo, "Fig4_metrics_GLOBAL_vs_SSA.png"), w=11, h=7)

# ----------------------------
# Fig5A: AUC by model type (GLOBAL / SSA / COMBO)
# ----------------------------
perf_type <- function(df, group){
  df %>%
    mutate(
      models_low = tolower(models),
      has_ai = str_detect(models_low, "tabpfn|neural|ann|mlp|dnn|deep|cnn|lstm|rnn"),
      has_ml = str_detect(models_low, "random forest|\\brf\\b|xgboost|svm|knn|naive bayes|boost|gbm|lightgbm|catboost|adaboost|decision tree|cart|hist-gradient"),
      has_classical = str_detect(models_low, "logistic|\\blr\\b|glm|regression|cox"),
      model_group_best = case_when(
        has_ai ~ "AI",
        has_ml ~ "ML",
        has_classical ~ "Classical",
        TRUE ~ "Other"
      ),
      model_group_best = factor(model_group_best, levels=c("Classical","ML","AI","Other"))
    ) %>%
    select(study_uid, model_group_best, auc_best) %>%
    mutate(group=group)
}

perf_global <- perf_type(global_studies, "GLOBAL")
perf_ssa    <- perf_type(ssa_studies, "SSA")

fig5A_bar <- bind_rows(perf_global, perf_ssa) %>%
  filter(model_group_best!="Other", !is.na(auc_best)) %>%
  summ_auc_bar(c("group","model_group_best")) %>%
  mutate(model_group_best = factor(model_group_best, levels=c("Classical","ML","AI")))

p5A_combo_bar <- ggplot(fig5A_bar, aes(x=model_group_best, y=median, fill=group)) +
  geom_col(position=position_dodge(width=0.7), width=0.65) +
  geom_errorbar(aes(ymin=q1, ymax=q3),
                position=position_dodge(width=0.7), width=0.15,
                colour="#6E6E6E", linewidth=0.6) +
  geom_text(aes(y = q3, label = sprintf("%.2f", median)),
            position = position_dodge(width = 0.7),
            vjust = -0.4, size = 3) +
  coord_cartesian(ylim=c(0,1)) +
  scale_fill_manual(values=c("GLOBAL"=COL_LOW,"SSA"=COL_HIGH)) +
  labs(x=NULL, y="AUC-ROC (median, IQR)", fill=NULL) +
  theme_acad
save_plot(p5A_combo_bar, file.path(fig_combo, "Fig5A_BAR_modeltype_GLOBAL_vs_SSA.png"), w=9, h=5.5)

# ----------------------------
# Fig5B: AUC by algorithm (GLOBAL / SSA / COMBO)
# ----------------------------
perf_by_algo <- function(studies_df){
  studies_df %>%
    filter(!is.na(models), models!="", !is.na(auc_best)) %>%
    separate_rows(models, sep=";") %>%
    mutate(model_raw=str_squish(models), model_label=model_label_map(model_raw)) %>%
    filter(!is.na(model_label)) %>%
    distinct(study_uid, model_label, auc_best)
}

algo_global <- perf_by_algo(global_studies) %>% mutate(group="GLOBAL")
algo_ssa    <- perf_by_algo(ssa_studies)    %>% mutate(group="SSA")
algo_combo  <- bind_rows(algo_global, algo_ssa)

top_algo_combo <- algo_combo %>%
  count(model_label, sort=TRUE) %>%
  slice_head(n=12) %>%
  pull(model_label)

fig5B_combo_bar <- algo_combo %>%
  filter(model_label %in% top_algo_combo, !is.na(auc_best)) %>%
  summ_auc_bar(c("group","model_label")) %>%
  group_by(model_label) %>% mutate(ord = max(median, na.rm=TRUE)) %>% ungroup() %>%
  mutate(model_label = fct_reorder(model_label, ord))

p5B_combo_bar <- ggplot(fig5B_combo_bar, aes(x=model_label, y=median, fill=group)) +
  geom_col(position=position_dodge(width=0.7), width=0.65) +
  geom_errorbar(aes(ymin=q1, ymax=q3),
                position=position_dodge(width=0.7), width=0.15,
                colour="#6E6E6E", linewidth=0.6) +
  geom_text(aes(y = q3, label = sprintf("%.2f", median)),
            position = position_dodge(width = 0.7),
            vjust = -0.4, size = 3) +
  coord_flip() +
  coord_cartesian(ylim=c(0,1)) +
  scale_fill_manual(values=c("GLOBAL"=COL_LOW,"SSA"=COL_HIGH)) +
  labs(x=NULL, y="AUC-ROC (median, IQR)", fill=NULL) +
  theme_acad
save_plot(p5B_combo_bar, file.path(fig_combo, "Fig5B_BAR_algorithm_GLOBAL_vs_SSA.png"), w=12, h=8)

# ----------------------------
# Fig7: Top 20 predictors (GLOBAL + SSA + COMBO)
# ----------------------------
make_top_predictors <- function(df){
  df %>%
    filter(!is.na(predictors_used), predictors_used!="") %>%
    separate_rows(predictors_used, sep=";") %>%
    mutate(token = str_squish(predictors_used)) %>%
    mutate(token = str_replace_all(token, "^[-–—]+\\s*", "")) %>%
    mutate(
      bad = vapply(token, is_bad_token, logical(1)),
      token = ifelse(bad, NA_character_, token),
      token = ifelse(!str_detect(token, "[A-Za-z]"), NA_character_, token),
      token = ifelse(nchar(token) < 3 | nchar(token) > 80, NA_character_, token),
      predictor_std = std_predictor(token)
    ) %>%
    filter(!is.na(predictor_std), predictor_std!="") %>%
    count(predictor_std, sort=TRUE) %>%
    slice_head(n=20)
}

pred_global <- make_top_predictors(global_studies) %>% mutate(group="GLOBAL")
pred_ssa    <- make_top_predictors(ssa_studies)    %>% mutate(group="SSA")
pred_combo  <- bind_rows(pred_global, pred_ssa)

write_csv(pred_global, file.path(out_global, "Fig7_top20_predictors_GLOBAL_table.csv"))
write_csv(pred_ssa,    file.path(out_ssa,   "Fig7_top20_predictors_SSA_table.csv"))
write_csv(pred_combo,  file.path(out_combo, "Fig7_top20_predictors_GLOBAL_vs_SSA_table.csv"))

p_pred_global <- ggplot(pred_global, aes(x=reorder(predictor_std, n), y=n)) +
  geom_col(width=0.7, fill=COL_LOW) +
  geom_text(aes(label=n), hjust=-0.2, size = 3.5) +
  coord_flip() +
  labs(x=NULL, y="Frequency") +
  theme_acad
save_plot(p_pred_global, file.path(fig_global, "Fig7_top20_predictors_GLOBAL.png"), w=10, h=7)

p_pred_ssa <- ggplot(pred_ssa, aes(x=reorder(predictor_std, n), y=n)) +
  geom_col(width=0.7, fill=COL_HIGH) +
  geom_text(aes(label=n), hjust=-0.2, size = 3.5) +
  coord_flip() +
  labs(x=NULL, y="Frequency") +
  theme_acad
save_plot(p_pred_ssa, file.path(fig_ssa, "Fig7_top20_predictors_SSA.png"), w=10, h=7)

p_pred_combo <- ggplot(pred_combo, aes(x=reorder(predictor_std, n), y=n, fill=group)) +
  geom_col(position=position_dodge(width=0.75), width=0.7) +
  geom_text(aes(label=n), position=position_dodge(width=0.75), hjust=-0.2, size = 3.5) +
  coord_flip() +
  scale_fill_manual(values=c("GLOBAL"=COL_LOW,"SSA"=COL_HIGH)) +
  labs(x=NULL, y="Frequency", fill=NULL) +
  theme_acad +
  theme(plot.margin = margin(10, 20, 10, 10))
save_plot(p_pred_combo, file.path(fig_combo, "Fig7_top20_predictors_GLOBAL_vs_SSA.png"), w=12, h=8)

# ==============================================================================
# 10) FIG 8: MAPS (WORLD + SSA) + BARPLOTS (ORGANIZADO)
# ==============================================================================
world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>%
  mutate(iso3 = iso_a3) %>%
  filter(!admin %in% c("Antarctica")) %>%
  filter(!is.na(iso3), iso3 != "-99") %>%
  st_make_valid()

world_meta <- world %>%
  st_drop_geometry() %>%
  transmute(
    iso3 = iso3,
    continent,
    subregion
  ) %>%
  distinct(iso3, .keep_all = TRUE)

# África inteira (inclui Norte)
africa <- world %>%
  filter(continent == "Africa") %>%
  st_make_valid()

colnames(world)
# ----------------------------
# 10.2 LOCATION -> country -> iso3 (sem “subtrair países”)
# ----------------------------
loc_clean <- dados %>%
  transmute(
    study_uid, tested_ssa_std,
    location_clean = location %>%
      as.character() %>% replace_na("") %>%
      iconv(from = "", to = "ASCII//TRANSLIT", sub = "") %>%
      str_replace_all("\\(.*?\\)", " ") %>%
      str_replace_all("\\s*&\\s*", " and ") %>%
      str_replace_all("\\s*/\\s*", ", ") %>%
      str_replace_all("\\s+and\\s+", ", ") %>%
      str_replace_all("[;:]", ",") %>%
      str_squish()
  ) %>%
  # expande texto “26 sub-saharan african countries” (se existir)
  mutate(
    location_clean = case_when(
      str_detect(tolower(location_clean), "26 sub-saharan african countries") ~
        "Angola, Benin, Burkina Faso, Burundi, Cameroon, Chad, Comoros, Cote d'Ivoire, Democratic Republic of the Congo, Ethiopia, Gabon, Gambia, Ghana, Guinea, Kenya, Liberia, Malawi, Mali, Mozambique, Namibia, Niger, Rwanda, Senegal, Tanzania, Togo, Zambia",
      TRUE ~ location_clean
    )
  ) %>%
  separate_rows(location_clean, sep = ",") %>%
  mutate(country = str_squish(location_clean)) %>%
  mutate(
    country = case_when(
      # remove só “regiões”, não países
      country %in% c("Africa", "South Asia", "Sub-Saharan Africa") ~ NA_character_,
      str_detect(tolower(country), "sub-saharan|^africa$|^south asia$|countries$") ~ NA_character_,
      
      # correções comuns
      country %in% c("USA","U.S.A","US","U.S.","United States","states of the United States") ~ "United States of America",
      country %in% c("UK","U.K.","Great Britain","Britain") ~ "United Kingdom",
      country %in% c("Ivory Coast","Cote d'Ivoire","Cote dIvoire") ~ "Côte d'Ivoire",
      country == "Russia" ~ "Russian Federation",
      country %in% c("DRC","Congo (DRC)","Democratic Republic of Congo") ~ "Democratic Republic of the Congo",
      country %in% c("Republic of Congo","Republic of the Congo","Congo") ~ "Republic of the Congo",
      country %in% c("Swaziland","Eswatini (Swaziland)") ~ "Eswatini",
      country == "Cape Verde" ~ "Cabo Verde",
      country == "Laos" ~ "Lao PDR",
      country == "Vietnam" ~ "Viet Nam",
      country %in% c("Shanghai","Beijing") ~ "China",
      
      # FIX warning: Virgin Islands (ambíguo) -> melhor remover (território)
      str_detect(tolower(country), "virgin islands") ~ NA_character_,
      
      # vazios
      country %in% c("", "NA", "N/A", "Unknown", "Not reported") ~ NA_character_,
      
      TRUE ~ country
    ),
    iso3 = countrycode(country, origin = "country.name", destination = "iso3c", warn = TRUE)
  )

# DEBUG: países não mapeados (não apaga nada, só exporta)
debug_unmatched <- loc_clean %>%
  filter(!is.na(country), is.na(iso3)) %>%
  count(country, sort = TRUE)

write_csv(debug_unmatched, file.path(out_root, "DEBUG_unmatched_countries.csv"))

# Para contagens/mapas, usa só iso3 válido
loc_ok <- loc_clean %>% filter(!is.na(country), !is.na(iso3))

# ----------------------------
# 10.3 COUNTS: GLOBAL + AFRICA
# ----------------------------
countries_global <- loc_ok %>%
  group_by(study_uid, iso3, country) %>% slice(1) %>% ungroup() %>%
  count(country, iso3, sort = TRUE, name = "n")

countries_africa_all <- loc_ok %>%
  left_join(world_meta, by = "iso3") %>%
  filter(continent == "Africa") %>%
  group_by(study_uid, iso3, country) %>% slice(1) %>% ungroup() %>%
  count(country, iso3, sort = TRUE, name = "n")

# ----------------------------
# 10.4 MAPS
# ----------------------------
world <- rnaturalearth::ne_countries(scale="medium", returnclass="sf") %>%
  mutate(iso3 = iso_a3) %>%
  filter(!admin %in% c("Antarctica"))

map_global <- world %>% left_join(countries_global, by="iso3")

p_map_global <- ggplot(map_global) +
  geom_sf(aes(fill = n), color = "black", linewidth = 0.20) +
  scale_fill_gradient(low = COL_LOW, high = COL_HIGH,na.value = "white") +
  coord_sf(expand=FALSE) +
  theme_void(base_size=12) +
  theme(
    legend.position="right",
    legend.title = element_text(face="bold"),
    legend.key.height = unit(0.85,"cm"))

save_plot(p_map_global, file.path(fig_global, "Fig8_map_WORLD.png"), w = 11, h = 6)

# --- AFRICA map (África inteira, inclui Norte; vazio em azul claro)
join_fill <- function(sf_base, counts_df){
  sf_base %>%
    left_join(counts_df %>% select(iso3, n), by = "iso3")
}
map_africa <- join_fill(africa, countries_africa_all)

p8_map_africa <- ggplot(map_africa) +
  geom_sf(aes(fill = n), color = "black", linewidth = 0.20) +
  scale_fill_gradient(low = COL_LOW, high = COL_HIGH,na.value = "white",
    name = "No. studies") +
  coord_sf(expand = FALSE) +
  theme_void(base_size = 12) +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.key.height = unit(1.0, "cm"))

save_plot(p8_map_africa, file.path(fig_ssa, "Fig8_map_AFRICA_full.png"), w = 9, h = 7)

# ----------------------------
# 10.5 BARPLOTS (GLOBAL + AFRICA)
# ----------------------------
p8_bar_global <- map_global %>%
  slice_max(n, n = 25, with_ties = TRUE) %>%
  ggplot(aes(x = reorder(country, n), y = n)) +
  geom_col(width = 0.7, fill = COL_HIGH) +
  geom_text(aes(label = n), hjust = -0.15, size = 3.1) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "No. of studies") +
  theme_paper

save_plot(p8_bar_global, file.path(fig_global, "Fig8_bar_GLOBAL_top25.png"), w = 9, h = 10)

# AFRICA barplot 
p8_bar_africa <- countries_africa_all %>%
  slice_max(n, n = 25, with_ties = TRUE) %>%
  ggplot(aes(x = reorder(country, n), y = n)) +
  geom_col(width = 0.7, fill = COL_HIGH) +
  geom_text(aes(label = n), hjust = -0.15, size = 3.1) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "No. of studies") +
  theme_paper

save_plot(p8_bar_africa, file.path(fig_ssa, "Fig8_bar_AFRICA_top25.png"), w = 9, h = 10)

# ----------------------------
# 10.6 EXPORTS (tabelas)
# ----------------------------
write_csv(countries_global,     file.path(out_global, "Fig8_country_counts_GLOBAL.csv"))
write_csv(countries_africa_all, file.path(out_ssa,    "Fig8_country_counts_AFRICA_full.csv"))

              
# ==============================================================================
# 11) WORD EXPORT (GLOBAL / SSA / COMBINED)
# ==============================================================================
export_figures_to_word <- function(fig_dir, out_doc){
  imgs <- list.files(fig_dir, pattern="\\.png$", full.names = TRUE)
  stopifnot(length(imgs) > 0)
  doc <- read_docx()
  for(f in imgs){
    doc <- doc %>%
      body_add_par(basename(f), style="heading 2") %>%
      body_add_img(src=f, width=6.5, height=4.2) %>%
      body_add_break()
  }
  print(doc, target=out_doc)
  cat("✅ Word criado em:", out_doc, "\n")
}

export_figures_to_word(fig_global, file.path(out_root, "Figures_GLOBAL.docx"))
export_figures_to_word(fig_ssa,    file.path(out_root, "Figures_SSA.docx"))
export_figures_to_word(fig_combo,  file.path(out_root, "Figures_COMBINED.docx"))

cat("\n✅ FINALIZADO!\n")
cat("GLOBAL figures :", fig_global, "\n")
cat("SSA figures    :", fig_ssa, "\n")
cat("COMBINED figs  :", fig_combo, "\n")








