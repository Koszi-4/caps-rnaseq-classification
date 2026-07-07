# ============================================================================
# 04_classification.R
# Classifies CAPS vs Control samples from the top-30-gene expression profiles.
#
#   A. Manual 5-fold cross-validation for Random Forest and linear SVM,
#      reporting Accuracy, Sensitivity, Specificity, ROC-AUC and PR-AUC.
#   B. (Optional) The same evaluation with caret, if it is installed.
#   C. Random Forest trained on the full dataset: OOB error curve,
#      in-sample confusion matrix and gene-importance ranking.
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(randomForest)
  library(e1071)
  library(pROC)
  library(PRROC)
})

# Make sure the feature matrix exists (allows running this script on its own).
if (!exists("df_pca")) source("R/02_differential_expression.R")

results_dir <- "results"
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

set.seed(123)

y <- group                       # Control / CAPS factor from step 02
n <- length(y)
k <- 5

# --- A. Manual 5-fold cross-validation (no external ML framework) -----------
# Assign folds within each class so every fold stays roughly balanced.
folds <- as.integer(
  ave(seq_len(n), y, FUN = function(idx) rep(1:k, length.out = length(idx)))
)

cv_metrics <- function(scores, obs, thr = 0.5) {
  pred <- factor(ifelse(scores >= thr, "CAPS", "Control"), levels = levels(obs))
  cm   <- table(obs, pred)
  acc  <- sum(diag(cm)) / sum(cm)
  sens <- if (sum(obs == "CAPS") > 0)    cm["CAPS", "CAPS"] / sum(obs == "CAPS")       else NA
  spec <- if (sum(obs == "Control") > 0) cm["Control", "Control"] / sum(obs == "Control") else NA
  roc  <- pROC::roc(obs, scores, levels = c("Control", "CAPS"), quiet = TRUE)$auc
  pr   <- PRROC::pr.curve(scores.class0 = scores[obs == "CAPS"],
                          weights.class0 = rep(1, sum(obs == "CAPS")))$auc.integral
  c(Accuracy = acc, Sensitivity = sens, Specificity = spec,
    ROC_AUC = unname(roc), PR_AUC = unname(pr))
}

run_cv_model <- function(model = c("rf", "svm")) {
  model      <- match.arg(model)
  scores_all <- rep(NA_real_, n)
  for (f in 1:k) {
    test_idx  <- which(folds == f)
    train_idx <- setdiff(seq_len(n), test_idx)
    x_train <- df_pca[train_idx, , drop = FALSE]
    x_test  <- df_pca[test_idx,  , drop = FALSE]
    y_train <- y[train_idx]

    if (model == "rf") {
      fit    <- randomForest(x = x_train, y = y_train, ntree = 500, importance = TRUE)
      scores <- predict(fit, x_test, type = "prob")[, "CAPS"]
    } else {
      fit    <- e1071::svm(x = x_train, y = y_train, kernel = "linear",
                           probability = TRUE, scale = TRUE)
      scores <- attr(predict(fit, x_test, probability = TRUE),
                     "probabilities")[, "CAPS"]
    }
    scores_all[test_idx] <- scores
  }
  list(scores = scores_all, metrics = cv_metrics(scores_all, y))
}

rf_cv  <- run_cv_model("rf")
svm_cv <- run_cv_model("svm")

cv_table <- rbind(RandomForest = rf_cv$metrics, SVMlinear = svm_cv$metrics)
cat("\n[TABLE] 5-fold cross-validation metrics:\n")
print(round(cv_table, 3))
write.csv(cv_table, file.path(results_dir, "cv_metrics.csv"))

# --- B. Optional caret-based cross-validation -------------------------------
caret_ok <- requireNamespace("caret", quietly = TRUE) &&
            requireNamespace("recipes", quietly = TRUE)

if (caret_ok) {
  set.seed(123)
  ctrl <- caret::trainControl(
    method = "repeatedcv", number = 5, repeats = 5,
    classProbs = TRUE, summaryFunction = caret::twoClassSummary,
    savePredictions = "final"
  )
  ml_df <- as.data.frame(df_pca); ml_df$label <- y

  rf_fit  <- caret::train(label ~ ., data = ml_df, method = "rf",
                          trControl = ctrl, metric = "ROC", importance = TRUE)
  svm_fit <- caret::train(label ~ ., data = ml_df, method = "svmLinear",
                          trControl = ctrl, metric = "ROC")

  perf <- rbind(
    cbind(Model = "Random Forest",
          rf_fit$results[which.max(rf_fit$results$ROC), c("ROC", "Sens", "Spec")]),
    cbind(Model = "SVM (linear)",
          svm_fit$results[which.max(svm_fit$results$ROC), c("ROC", "Sens", "Spec")])
  )
  cat("\n[TABLE] caret CV (ROC, Sens, Spec):\n"); print(perf)
} else {
  cat("\n[INFO] caret/recipes not installed -- using the manual 5-fold CV above.\n")
}

# --- C. Random Forest on the full dataset -----------------------------------
set.seed(123)
rf_full <- randomForest(x = df_pca, y = y, ntree = 1000,
                        importance = TRUE, keep.forest = TRUE)

png(file.path(results_dir, "rf_oob_error.png"), width = 1000, height = 800, res = 130)
plot(rf_full, main = "Random Forest OOB error vs trees")
dev.off()

pred_in <- predict(rf_full, df_pca)
cm <- table(True = y, Pred = pred_in)
cat("\n[TABLE] Confusion matrix (in-sample):\n"); print(cm)

imp <- importance(rf_full)
imp_df <- data.frame(gene = rownames(imp),
                     MeanDecreaseGini = imp[, "MeanDecreaseGini"]) |>
  dplyr::arrange(dplyr::desc(MeanDecreaseGini))
write.csv(imp_df, file.path(results_dir, "rf_gene_importance.csv"), row.names = FALSE)

cat("\n[TABLE] RF Top 20 gene importance:\n"); print(utils::head(imp_df, 20))

importance_plot <- ggplot(utils::head(imp_df, 20),
                          aes(reorder(gene, MeanDecreaseGini), MeanDecreaseGini)) +
  geom_col() + coord_flip() +
  theme_minimal() +
  labs(title = "Top 20 Gene Importance (Random Forest)",
       x = "Gene", y = "Mean decrease in Gini")
ggsave(file.path(results_dir, "rf_gene_importance.png"), importance_plot,
       width = 8, height = 6, dpi = 150)

cat("\nSaved classification outputs to '", results_dir, "/'.\n", sep = "")
