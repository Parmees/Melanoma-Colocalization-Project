library(tidyverse)
library(caret)
library(survival)
library(survminer)
library(dplyr)

set.seed(121212) 
qNorm = 1
prop_test = 0.35

safe_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

one_sided_p <- function(z, p_two_sided, alternative = c("greater", "less")) {
  alternative <- match.arg(alternative)
  if (is.na(z) || is.na(p_two_sided)) return(NA_real_)
  if (alternative == "greater") {
    if (z >= 0) return(p_two_sided / 2) else return(1 - p_two_sided / 2)
  } else {
    if (z <= 0) return(p_two_sided / 2) else return(1 - p_two_sided / 2)
  }
}

# discovery

data0 <- read.csv("376_469_NO_MET_DISCOVERY(Sheet1).csv")

vals <- data0$Tumor.Events.in.px.mm.2.redundant

qTrainValsNorm = quantile(vals, probs = qNorm, na.rm = TRUE)

PFS_idx  <- data0$PFS_Index_2Years
PFS_days <- data0$PFS_2Years

data0$vals  <- vals
data0$event <- PFS_idx
data0$time  <- PFS_days

disc <- data0

## read validation

val <- read.csv("719_NO_MET_VALIDATION(Sheet1).csv")

# drop NAs
vvals <- val$Tumor.Events.in.px.mm.2.redundant
qVValsNorm = quantile(vvals, probs = qNorm, na.rm = TRUE)
val$vals  <- vvals
val$event <- val$PFS_Index_2Years
val$time  <- val$PFS_2Years

qValCommon = (qTrainValsNorm * qVValsNorm) ^ 0.5 # geometric mean

disc$vals  = (disc$vals / qTrainValsNorm) * qValCommon
val$vals  = (val$vals / qVValsNorm) * qValCommon

#### merge cohorts

data_all = rbind(disc,val)

nPat = dim(data_all)[1]
idxs = sample(nPat)
test_idx = idxs[1:round(prop_test*nPat)]
train_idx = setdiff(idxs,test_idx)
train_data = data_all[train_idx,]
test_data = data_all[test_idx,]

### train model

propLevels <- seq(0.01, 0.49, by = 0.01)
nLevel <- length(propLevels)

### Output directory

outdir <- dir.create("KM_Plots_ThresholdSplits_AllProps_Tumor", showWarnings = FALSE, recursive = TRUE)
one_sided_alt <- "greater"  # keep "greater" for hypothesis HR(groupLow) > 1

### training

# Per-threshold storage for this fold
levels_vec <- rep(NA_real_, nLevel)
pvals      <- rep(NA_real_, nLevel)
hrs        <- rep(NA_real_, nLevel)

for (i in seq_len(nLevel)) {
  
  cat("Level:", i, "\n")
  
  # Threshold derived from train only
  q <- quantile(train_data$vals, probs = 1 - propLevels[i], na.rm = TRUE)
  
  # Train groups
  group_train <- ifelse(train_data$vals < q, "Low", "High")
  group_train <- factor(group_train, levels = c("High", "Low"))  # High ref
  if (nlevels(droplevels(group_train)) < 2) next
  train_data$group <- group_train
  
  
  # KM plot (train)
  fit <- survfit(Surv(time, event) ~ group, data = train_data)
  
  p <- ggsurvplot(
    fit,
    data = train_data,
    pval = TRUE,
    risk.table = TRUE,
    legend.title = "Marker Group",
    legend.labs = c("High", "Low"),
    palette = c("firebrick", "steelblue"),
    title = paste0(
      " Quantile ", formatC(propLevels[i], format = "f", digits = 2),
      " | Threshold ", formatC(q, format = "f", digits = 2)
    )
  )
  
  out_plot <- file.path(
    outdir,
    paste0(
      "quantile_", formatC(propLevels[i], format = "f", digits = 2),
      "_absolute_", formatC(q, format = "f", digits = 2),
      ".pdf"
    )
  )
  ggsave(out_plot, plot = p$plot, width = 6, height = 5)
  
  # Cox TRAIN
  cox_train <- coxph(Surv(time, event) ~ group, data = train_data)
  s_train <- summary(cox_train)
  
  z_train <- s_train$coefficients["groupLow", "z"]
  p2_train <- s_train$coefficients["groupLow", "Pr(>|z|)"]
  hr_train <- s_train$coefficients["groupLow", "exp(coef)"]
  
  hrs[i] <- 1 / hr_train
  pvals[i] <- one_sided_p(z_train, p2_train, alternative = one_sided_alt)
  levels_vec[i] <- q
  
}

selIdx <- which.min(pvals)

print("training")
print("pval")
print(pvals[selIdx])
print("hr")
print(hrs[selIdx])
print("q")
print(levels_vec[selIdx])


# -----------------------------
# Common theme for KM + risk table
# -----------------------------
base_size <- 10

km_theme <- theme_bw(base_size = base_size) +
  theme(
    plot.title   = element_text(size = base_size, face = "plain", colour = "black"),
    axis.title.x = element_text(size = base_size, face = "plain", colour = "black"),
    axis.title.y = element_text(size = base_size, face = "plain", colour = "black"),
    axis.text.x  = element_text(size = base_size, face = "plain", colour = "black"),
    axis.text.y  = element_text(size = base_size, face = "plain", colour = "black"),
    legend.title = element_text(size = base_size, face = "plain", colour = "black"),
    legend.text  = element_text(size = base_size, face = "plain", colour = "black"),
    text         = element_text(size = base_size, face = "plain", colour = "black")
  )

table_theme <- theme_cleantable(base_size = base_size) +
  theme(
    axis.title.x = element_text(size = base_size, face = "plain", colour = "black"),
    axis.title.y = element_text(size = base_size, face = "plain", colour = "black"),
    axis.text.x  = element_text(size = base_size, face = "plain", colour = "black"),
    axis.text.y  = element_text(size = base_size, face = "plain", colour = "black"),
    text         = element_text(size = base_size, face = "plain", colour = "black")
  )

# -----------------------------
# TRAINING PLOT
# -----------------------------
train_data$group <- ifelse(train_data$vals < levels_vec[selIdx], "Low", "High")
train_data$group <- factor(train_data$group, levels = c("High", "Low"))

fit_train <- survfit(Surv(time, event) ~ group, data = train_data)

Train <- ggsurvplot(
  fit_train,
  data = train_data,
  pval = FALSE,
  risk.table = TRUE,
  risk.table.height = 0.3,
  legend.title = "Overlapping Pixels",
  legend.labs = c("High", "Low"),
  palette = c("firebrick", "steelblue"),
  title = "Training set (Tumor)",
  xlab = "PFS (years)",
  ylab = "Survival probability",
  ggtheme = km_theme,
  tables.theme = table_theme,
  font.title = c(base_size, "plain", "black"),
  font.x = c(base_size, "plain", "black"),
  font.y = c(base_size, "plain", "black"),
  font.tickslab = c(base_size, "plain", "black"),
  font.legend = c(base_size, "plain", "black"),
  risk.table.fontsize = base_size / 3
)

Train$plot <- Train$plot +
  theme(
    plot.title   = element_text(size = base_size, face = "plain", colour = "black"),
    axis.title.x = element_text(size = base_size, face = "plain", colour = "black"),
    axis.title.y = element_text(size = base_size, face = "plain", colour = "black"),
    axis.text.x  = element_text(size = base_size, face = "plain", colour = "black"),
    axis.text.y  = element_text(size = base_size, face = "plain", colour = "black"),
    legend.title = element_text(size = base_size, face = "plain", colour = "black"),
    legend.text  = element_text(size = base_size, face = "plain", colour = "black"),
    
    # REMOVE GRID + BACKGROUND
    panel.grid = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank()
  )


Train$table <- Train$table +
  theme_bw(base_size = base_size) %+replace%
  theme(
    axis.title.x = element_text(size = base_size, face = "plain", colour = "black"),
    axis.title.y = element_text(
      size = base_size,
      face = "plain",
      colour = "black",
      angle = 90,
      vjust = 0.5,
      hjust = 0.5
    ),
    
    axis.text.x  = element_text(size = base_size, face = "plain", colour = "black"),
    axis.text.y  = element_text(size = base_size, face = "plain", colour = "black"),
    
    text         = element_text(size = base_size, face = "plain", colour = "black"),
    panel.grid   = element_blank(),
    panel.background = element_blank(),
    plot.background  = element_blank(),
    legend.position  = "none"
  )

cox_train <- coxph(Surv(time, event) ~ group, data = train_data)
s_train <- summary(cox_train)

z_train  <- s_train$coefficients["groupLow", "z"]
p2_train <- summary(cox_train)$logtest["pvalue"]
hr_train <- s_train$coefficients["groupLow", "exp(coef)"]
lcl_train <- s_train$conf.int["groupLow", "lower .95"]
ucl_train <- s_train$conf.int["groupLow", "upper .95"]

p1_train <- one_sided_p(z_train, p2_train, alternative = one_sided_alt)

Train$plot <- Train$plot +
  annotate(
    "text",
    x = 1, y = 0.15,
    label = paste0(
      "HR = ", round(1 / hr_train, 2),
      " (95% CI: ", round(1 / lcl_train, 2), "-", round(1 / ucl_train, 2), ")",
      "\n p = ", signif(p1_train, 2)
    ),
    size = base_size / 3
  ) +
  theme(plot.margin = margin(t = 5, b = 5))

print(Train)


# -----------------------------
# VALIDATION / TEST PLOT
# -----------------------------
q_final <- levels_vec[selIdx]

test_data$group <- ifelse(test_data$vals < q_final, "Low", "High")
test_data$group <- factor(test_data$group, levels = c("High", "Low"))

if (nlevels(droplevels(test_data$group)) < 2) {
  stop("Validation/test set collapses to a single group at the chosen threshold; cannot fit KM/Cox.")
}

fit_val <- survfit(Surv(time, event) ~ group, data = test_data)

Val_Cox <- ggsurvplot(
  fit_val,
  data = test_data,
  pval = FALSE,
  risk.table = TRUE,
  risk.table.height = 0.3,
  legend.title = "Overlapping Pixels",
  legend.labs = c("High", "Low"),
  palette = c("firebrick", "steelblue"),
  title = "Test set (Tumor)",
  xlab = "PFS (years)",
  ylab = "Survival probability",
  ggtheme = km_theme,
  tables.theme = table_theme,
  font.title = c(base_size, "plain", "black"),
  font.x = c(base_size, "plain", "black"),
  font.y = c(base_size, "plain", "black"),
  font.tickslab = c(base_size, "plain", "black"),
  font.legend = c(base_size, "plain", "black"),
  risk.table.fontsize = base_size / 3
)

Val_Cox$plot <- Val_Cox$plot +
  theme(
    plot.title   = element_text(size = base_size, face = "plain", colour = "black"),
    axis.title.x = element_text(size = base_size, face = "plain", colour = "black"),
    axis.title.y = element_text(size = base_size, face = "plain", colour = "black"),
    axis.text.x  = element_text(size = base_size, face = "plain", colour = "black"),
    axis.text.y  = element_text(size = base_size, face = "plain", colour = "black"),
    legend.title = element_text(size = base_size, face = "plain", colour = "black"),
    legend.text  = element_text(size = base_size, face = "plain", colour = "black"),
    
    # REMOVE GRID + BACKGROUND
    panel.grid = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank()
  )

Val_Cox$table <- Val_Cox$table +
  theme_bw(base_size = base_size) %+replace%
  theme(
    axis.title.x = element_text(size = base_size, face = "plain", colour = "black"),
    axis.title.y = element_text(
      size = base_size,
      face = "plain",
      colour = "black",
      angle = 90,
      vjust = 0.5,
      hjust = 0.5
    ),
    
    axis.text.x  = element_text(size = base_size, face = "plain", colour = "black"),
    axis.text.y  = element_text(size = base_size, face = "plain", colour = "black"),
    
    text         = element_text(size = base_size, face = "plain", colour = "black"),
    panel.grid   = element_blank(),
    panel.background = element_blank(),
    plot.background  = element_blank(),
    legend.position  = "none"
  )

cox_val2 <- coxph(Surv(time, event) ~ group, data = test_data)
s_val <- summary(cox_val2)

z_val   <- s_val$coefficients["groupLow", "z"]
p2_val  <- summary(cox_val2)$logtest["pvalue"]
hr_val  <- s_val$coefficients["groupLow", "exp(coef)"]
lcl_val <- s_val$conf.int["groupLow", "lower .95"]
ucl_val <- s_val$conf.int["groupLow", "upper .95"]
p1_val  <- one_sided_p(z_val, p2_val, alternative = one_sided_alt)

Val_Cox$plot <- Val_Cox$plot +
  annotate(
    "text",
    x = 1, y = 0.15,
    label = paste0(
      "HR = ", round(1 / hr_val, 2),
      " (95% CI: ", round(1 / lcl_val, 2), "-", round(1 / ucl_val, 2), ")",
      "\n p = ", signif(p1_val, 2)
    ),
    size = base_size / 3
  ) +
  theme(plot.margin = margin(t = 5, b = 5))

print(Val_Cox)


