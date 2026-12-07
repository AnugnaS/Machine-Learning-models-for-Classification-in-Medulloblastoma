# ========================================================================================================================
#----------------------------Supervised Omic Integration with DIABLO and Semi-supervised Integrated models with MOGONET---------------------------------------------------
# =======================================================================================================================

#-----------------Combining RNAseq and Methylation data --------------------------------------------

# ----------------------Load packages and data -------------------------------

# Please make sure the updated version of methylClass is loaded on every session
 
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
devtools::document("~/methylClass-fork") 
devtools::load_all("~/methylClass-fork")


DIABLO_dir<-"~/Thesis_models/DIABLO/"

dir.create(DIABLO_dir, recursive = TRUE, showWarnings = FALSE)

required_pgs <- c("dplyr", "limma","ggplot2")

required_bioc_pgs<-c("DESeq2","edgeR", "biomaRt","org.Hs.eg.db","mixOmics","caret","BiocParallel")

missing_pgs  <- required_pgs[!sapply(required_pgs, requireNamespace, quietly = TRUE)]

missing_bioc_pgs  <- required_bioc_pgs[!sapply(required_bioc_pgs, requireNamespace, quietly = TRUE)]

if (length(missing_pgs) > 0) install.packages(missing_pgs, dependencies = TRUE)

if (length(missing_bioc_pgs) > 0) BiocManager::install(missing_bioc_pgs)

invisible(sapply(required_pgs, library, character.only = TRUE, quietly = TRUE))

invisible(sapply(required_bioc_pgs, library, character.only = TRUE, quietly = TRUE))


# RNAseq- Normalised count matrix - after batch correction and after removing low count genes and genes on sex chromosomes

NMB_RNAseq<-readRDS("~/Thesis_models/RNA_dir/Train_RNAseq.rds")

NMB_RNAseq<-NMB_RNAseq[,!colnames(NMB_RNAseq) %in% "histo"]

RNAseq_other<-readRDS(file.path("~/Thesis_models/RNA_dir/Test_RNAseq.rds")) 

RNAseq_other_pheno<-colData(readRDS(file.path("~/Thesis_models/RNA_dir/Test_RNAseq_vst.rds")))

Northcott_RNA_pheno<-RNAseq_other_pheno[RNAseq_other_pheno$Cohort == "Northcott",]

Northcott_RNAseq<-RNAseq_other[match(rownames(RNAseq_other), Northcott_RNA_pheno$Sample_ID),]

Northcott_RNAseq<-Northcott_RNAseq[!is.na(rownames(Northcott_RNAseq)),]

# Methylation data - M values 

Mval<-readRDS("~/NMB/NMB_mval.rds")

Mval<-as.data.frame(t(Mval))

Mval<-Mval[,!colnames(Mval) %in% "histo"]

NMB_meth_pheno<-readRDS("~/NMB/NMB_Final_Cohort_26.rds")

NMB_Mval<-Mval[match(NMB_meth_pheno$Sample_ID, rownames(Mval)),]

Northcott_meth_pheno<-read.csv("~/450k/Northcott/Northcott_real.csv")

Northcott_meth_pheno

keep_meth <- Northcott_meth_pheno$X. %in% rownames(Mval)

Northcott_meth_pheno <- Northcott_meth_pheno[keep_meth,]

Northcott_Mval <- Mval[match(Northcott_meth_pheno$X., rownames(Mval)),]

rownames(Northcott_Mval)<-as.factor(Northcott_meth_pheno$PID)

saveRDS(Northcott_Mval, "~/450k/Northcott/Northcott_Mval.rds")

meth_seq_Northcott <- list(RNAseq = Northcott_RNAseq, Meth = Northcott_Mval)

# Train Omic list

meth_seq_NMB<-list("RNAseq" = NMB_RNAseq, "Meth" = NMB_Mval)

NMB_pheno<-readRDS("~/NMB/NMB_Final_Cohort_26.rds")

NMB_pheno$CPR_Histology<-gsub("MBEN","DN",NMB_pheno$CPR_Histology)

NMB_pheno$CPR_Histology<-as.factor(NMB_pheno$CPR_Histology)

NMB_pheno$CPR_Histology<-droplevels(NMB_pheno$CPR_Histology)

intersect_and_scale_features <- function(omic_list, Sample_ID, zscore = FALSE) {
  
  ids_list <- list()
  
  for (omic in names(omic_list)) {
    
    rn  <- rownames(omic_list[[omic]])
    nmb <- grepl("^NMB_", rn)                     
    
    rn[nmb] <- gsub("_450k|_EPIC", "", rn[nmb])
    rn[nmb] <- gsub("_", "", rn[nmb])
    
    rownames(omic_list[[omic]]) <- rn 
    
    stopifnot("Underscore left in NMB rownames" = !any(grepl("_", rn[nmb])))
    
    stopifnot("Duplicate rownames after cleaning" = !anyDuplicated(rn))
    
    ids_list[[omic]] <- rn
  }
  
  common_ids <- Reduce(intersect, c(ids_list, list(Sample_ID)))
  stopifnot("No common samples found" = length(common_ids) > 0)
  
  processed <- list()
  
  for (omic in names(omic_list)) {
    
    x <- as.matrix(omic_list[[omic]][common_ids, , drop = FALSE])
    storage.mode(x) <- "double"
    
    if (zscore) {
      feature_sd <- apply(x, 2, sd, na.rm = TRUE)
      x <- x[, !is.na(feature_sd) & feature_sd > 0, drop = FALSE]
      x <- scale(x)
    }
    
    processed[[omic]] <- x
  }
  
  return(processed)
}

drop_ids <- c("NMB_913_EPIC", "NMB_413_450k", "NMB_41_450k_3")

meth_seq_NMB$Meth <- meth_seq_NMB$Meth[!rownames(meth_seq_NMB$Meth) %in% drop_ids, , drop = FALSE]

omic_list_NMB <- intersect_and_scale_features(meth_seq_NMB, NMB_pheno$Sample_ID2)

zero_var <- lapply(omic_list_NMB, function(x) {
  v <- apply(x, 2, var, na.rm = TRUE)
  is.na(v) | v == 0
})
sapply(zero_var, sum)     

keep_cols <- Map(function(x, z) colnames(x)[!z], omic_list_NMB, zero_var)

omic_list_NMB       <- Map(function(x, k) x[, k, drop = FALSE], omic_list_NMB,       keep_cols)

omic_list_Northcott <- intersect_and_scale_features(meth_seq_Northcott, Northcott_RNA_pheno$Sample_ID)

omic_list_Northcott <- Map(function(x, k) x[, k, drop = FALSE], omic_list_Northcott, keep_cols)

NMB_pheno <- NMB_pheno[match(rownames(omic_list_NMB[["RNAseq"]]), NMB_pheno$Sample_ID2), ]

Northcott_pheno <- Northcott_RNA_pheno[match(rownames(omic_list_Northcott[["RNAseq"]]),
                                             Northcott_RNA_pheno$Sample_ID), ]

stopifnot(all(rownames(omic_list_NMB[[1]]) == NMB_pheno$Sample_ID2))

stopifnot(all(rownames(omic_list_NMB[[1]]) == rownames(omic_list_NMB[[2]])))

stopifnot(all(rownames(omic_list_Northcott[[1]]) == rownames(omic_list_Northcott[[2]])))

# Intersecting features across train and test sets 

for (b in names(omic_list_NMB)) {
  
  shared <- intersect(colnames(omic_list_NMB[[b]]), colnames(omic_list_Northcott[[b]]))
  
  ok <- colSums(is.na(omic_list_NMB[[b]][, shared, drop = FALSE])) == 0 &
    
    colSums(is.na(omic_list_Northcott[[b]][, shared, drop = FALSE])) == 0
  
  shared <- shared[ok]
  
  cat(b, ": NMB =", ncol(omic_list_NMB[[b]]),
      "| Northcott =", ncol(omic_list_Northcott[[b]]),
      "| shared & complete =", length(shared), "\n")
  if (length(shared) == 0) stop("No shared features in NMB and Northcott: ", b)
  
  omic_list_NMB[[b]]       <- omic_list_NMB[[b]][, shared, drop = FALSE]
  
  omic_list_Northcott[[b]] <- omic_list_Northcott[[b]][, shared, drop = FALSE]
}

omic_list <- omic_list_NMB

sapply(omic_list, function(x) sum(apply(x, 2, var) == 0))


# Checking for correlation between the omic data types (pairwise comparisions)

list.keepX<-c(100,100)

list.keepY<-c(100,100) 

meth_RNAseq_pls<-spls(omic_list[["RNAseq"]], omic_list[["Meth"]],
                      keepX = list.keepX, keepY = list.keepY, scale = FALSE)

varplot<-plotVar(meth_RNAseq_pls,cutoff = 0.5,title = "NMB RNAseq vs Methylation",
        legend = c("RNAseq","Mval"),
        var.names = FALSE,
        style = "graphics",
        pch = c(16,17), cex = c(2,2),
        col = c("red3", "darkgreen"))

saveRDS(varplot, file.path(path.expand(DIABLO_dir), "DIABLO_Meth+RNAseq_varplot.rds"))

cor(meth_RNAseq_pls$variates$X, meth_RNAseq_pls$variates$Y)

#---------------- Optimising the number of components and features to be selected by DIABLO--------------------------

# Setting up train and test folds     

Y       <- factor(NMB_pheno$CPR_Histology)

mol_grp <- factor(NMB_pheno$Mol_group)

strata  <- interaction(Y, mol_grp, drop = TRUE)

table(strata)

set.seed(42)

train_idx <- createDataPartition(strata, p = 0.8, list = FALSE)

X_train <- lapply(omic_list, function(x) x[train_idx, , drop = FALSE])


X_test  <- lapply(omic_list, function(x) x[-train_idx, , drop = FALSE])

Y_train <- Y[train_idx] 

Y_test  <- Y[-train_idx]

zero_var <- lapply(X_train, function(x) {
  v <- apply(x, 2, var, na.rm = TRUE)
  is.na(v) | v == 0
})

sapply(zero_var, sum)                      

keep_cols <- Map(function(x, z) colnames(x)[!z], X_train, zero_var)


X_train             <- Map(function(x, k) x[, k, drop = FALSE], X_train,             keep_cols)

X_test              <- Map(function(x, k) x[, k, drop = FALSE], X_test,              keep_cols)

omic_list           <- Map(function(x, k) x[, k, drop = FALSE], omic_list,           keep_cols)

omic_list_NMB       <- omic_list

omic_list_Northcott <- Map(function(x, k) x[, k, drop = FALSE], omic_list_Northcott, keep_cols)


sapply(X_train, function(x) sum(apply(x, 2, var) == 0))


saveRDS(X_train, file.path(path.expand(DIABLO_dir), "Train_seq_meth_NMB.rds"))

saveRDS(X_test,  file.path(path.expand(DIABLO_dir), "Test_seq_meth_NMB.rds"))

saveRDS(Y_train, file.path(path.expand(DIABLO_dir), "Train_seq_meth_NMB_labels.rds"))

saveRDS(Y_test,  file.path(path.expand(DIABLO_dir), "Test_seq_meth_NMB_labels.rds"))



# DIABLO design matrix

design <- matrix(0.1, ncol = length(X_train), nrow = length(X_train),
                 dimnames = list(names(X_train), names(X_train)))

diag(design) <- 0

# Number of Components and distance metric 

base <- block.plsda(X_train, Y_train, ncomp = 5, design = design, near.zero.var = TRUE)

set.seed(42)

perf_base <- perf(base, validation = "Mfold", folds = 5, nrepeat = 10)

p<-plot(perf_base)

saveRDS(p, file.path(path.expand(DIABLO_dir), "dist_comp_optimise_plot.rds"))

perf_base$choice.ncomp$WeightedVote

#max.dist centroids.dist mahalanobis.dist
#Overall.ER         2              3                3
#Overall.BER        5              3                3


# ------------- Testing 2 vs 3 components ------------------------------

test.keepX <- list(RNAseq = c(10, 25, 50, 100),
                   Meth   = c(10, 25, 50, 100))

# ---- 2 components ----

set.seed(42)

tune2 <- tune.block.splsda(X_train, Y_train, ncomp = 2,
                           test.keepX = test.keepX, design = design,
                           validation = "Mfold", folds = 3, nrepeat = 1,
                           dist = "centroids.dist", near.zero.var = TRUE,
                           BPPARAM = BiocParallel::SnowParam(workers = 4))
tune2$choice.keepX

final2 <- block.splsda(X_train, Y_train, ncomp = 2,
                       keepX = tune2$choice.keepX, design = design,
                       near.zero.var = TRUE)

# ---- 3 components ----

set.seed(42)

tune3 <- tune.block.splsda(X_train, Y_train, ncomp = 3,
                           test.keepX = test.keepX, design = design,
                           validation = "Mfold", folds = 3, nrepeat = 1,
                           dist = "centroids.dist", near.zero.var = TRUE,
                           BPPARAM = BiocParallel::SnowParam(workers = 4))
tune3$choice.keepX

final3 <- block.splsda(X_train, Y_train, ncomp = 3,
                       keepX = tune3$choice.keepX, design = design,
                       near.zero.var = TRUE)

# Test

eval_test <- function(fit, k) {
  
  p  <- predict(fit, newdata = X_test)$WeightedVote$centroids.dist[, k]
  
  cm <- get.confusion_matrix(truth     = Y_test,
                             predicted = factor(p, levels = levels(Y_train)))
  
  list(cm = cm, BER = get.BER(cm))
}

res2 <- eval_test(final2, 2)

res3 <- eval_test(final3, 3)

res2$cm;  res2$BER

res3$cm;  res3$BER

# ---- Chosen model ----------------------

plot_comp_histo<-plotIndiv(final3, comp = c(1, 2), group = Y_train,
          legend = TRUE, ind.names = FALSE)

saveRDS(plot_comp_histo,file.path(path.expand(DIABLO_dir), "Comp3_plot_histo.rds"))


plot_comp_mol_grp<-plotIndiv(final3, comp = c(1, 2), group = mol_grp[train_idx],
          legend = TRUE, ind.names = FALSE)

saveRDS(plot_comp_mol_grp,file.path(path.expand(DIABLO_dir), "Comp3_plot_mol_grp.rds"))


# With Cross Validation across folds - final model with 3 components 

set.seed(42)

folds <- createMultiFolds(strata, k = 5, times = 3)   

results <- lapply(names(folds), function(f) {
  
  tr  <- folds[[f]]
  
  Xtr <- lapply(omic_list, function(x) x[tr, , drop = FALSE])
  
  Xte <- lapply(omic_list, function(x) x[-tr, , drop = FALSE])
  
  fit <- block.splsda(Xtr, Y[tr], ncomp = 3,
                      keepX = tune3$choice.keepX, design = design,near.zero.var = TRUE)
  
  saveRDS(fit, file.path(path.expand(DIABLO_dir), "Final_DIABLO_fit_3.rds"))
  
  p_test_NMB  <- predict(fit, newdata = Xte)
  
  data.frame(truth = Y[-tr],
             pred  = p_test_NMB$WeightedVote$centroids.dist[, 3],
             mol_grp  = mol_grp[-tr],
             fold  = f)
})

res <- do.call(rbind, results)

cm_NMB<- confusionMatrix(factor(res$pred, levels = levels(Y)), res$truth)

cm_df_NMB <- as.data.frame(cm_NMB$table)

COLOURS <- c("DN" = "darkgreen", "non_DN" = "purple", "non-DN" = "purple",
             "CLA" = "purple", "LCA" = "pink", "MBEN" = "green")

cm_plot_NMB<- ggplot(cm_df_NMB, aes(x = Reference, y = Prediction)) +
  geom_tile(aes(fill = Reference, alpha = Freq), color = "white") +
  geom_text(aes(label = Freq), size = 4,
            color = ifelse(cm_df_NMB$Freq > max(cm_df_NMB$Freq) * 0.5, "white", "black"), fontface = "bold") +
  scale_fill_manual(values = COLOURS, guide = "none") +
  scale_alpha_continuous(range = c(0.15, 1), guide = "none") +
  labs(title = wrap_title(paste("Confusion Matrix for Methylation + RNAseq DIABLO on Test NMB")),
       x = "True Class", y = "Predicted Class") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
        axis.title = element_text(hjust = 0.5, face = "bold"),
        plot.margin = ggplot2::margin(t = 15, r = 15, b = 15, l = 15)) +
  coord_cartesian(clip = "off")

ggsave(file.path(path.expand(DIABLO_dir),"DIABLO_NMB_test_confusion_matrix.png"), cm_plot_NMB, width = 9, height = 6, dpi = 300, bg = "white")


by(res3, res3$mol_grp, function(d) mean(d$pred == d$truth))


# --------------------Testing on Northcott--------------------------

ncomp<-3

final_full <- block.splsda(omic_list_NMB, Y, ncomp = ncomp,
                           keepX = tune3$choice.keepX, design = design)

saveRDS(final_full, file.path(path.expand(DIABLO_dir), "Final_DIABLO_fit_3.rds"))

# Setting the order as in the Train set 

Xnc <- lapply(setNames(names(omic_list_NMB), names(omic_list_NMB)), function(b) {
  omic_list_Northcott[[b]][, colnames(omic_list_NMB[[b]]), drop = FALSE]
})

stopifnot(all(sapply(names(Xnc), function(b)
  identical(colnames(Xnc[[b]]), colnames(omic_list_NMB[[b]])))))

saveRDS(Xnc, file.path(path.expand(DIABLO_dir), "Northcott_test_methseq.rds"))

pred_nc  <- predict(final_full, newdata = Xnc)

nc_class <- pred_nc$WeightedVote$centroids.dist[, ncomp]

truth_raw <- as.character(Northcott_pheno$Histology)

truth_nc <- factor(truth_raw, levels = levels(Y))

truth_nc<-truth_nc[!is.na(truth_nc)]

cm_nc <- get.confusion_matrix(truth     = truth_nc,
   
                             predicted = factor(nc_class[truth_nc], levels = levels(Y)))


get.BER(cm_nc)

cm_NC<-confusionMatrix(factor(nc_class[truth_nc], levels = levels(Y)), truth_nc)

cm_df_NC <- as.data.frame(cm_NC$table)


cm_plot_NC<- ggplot(cm_df_NC, aes(x = Reference, y = Prediction)) +
  geom_tile(aes(fill = Reference, alpha = Freq), color = "white") +
  geom_text(aes(label = Freq), size = 4,
            color = ifelse(cm_df_NC$Freq > max(cm_df_NC$Freq) * 0.5, "white", "black"), fontface = "bold") +
  scale_fill_manual(values = COLOURS, guide = "none") +
  scale_alpha_continuous(range = c(0.15, 1), guide = "none") +
  labs(title = wrap_title(paste("Confusion Matrix for Methylation + RNAseq DIABLO on Northcott")),
       x = "True Class", y = "Predicted Class") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
        axis.title = element_text(hjust = 0.5, face = "bold"),
        plot.margin = ggplot2::margin(t = 15, r = 15, b = 15, l = 15)) +
  coord_cartesian(clip = "off")

ggsave(file.path(path.expand(DIABLO_dir),"DIABLO_NMB_Northcott_confusion_matrix.png"), cm_plot_NC, width = 9, height = 6, dpi = 300, bg = "white")


nc_results <- data.frame(Sample_ID = rownames(Xnc[[1]]),
                         truth     = truth_nc,
                         pred      = factor(nc_class, levels = levels(Y)))

saveRDS(nc_results, file.path(path.expand(DIABLO_dir), "Northcott_DIABLO_predictions.rds"))

plot_NMB<-plotIndiv(final_full, comp = c(1, 2), group = Y, legend = TRUE,
          title = "Methylation + RNAseq DIABLO with NMB training samples")

saveRDS(plot_NMB, file.path(path.expand(DIABLO_dir), "NMB_DIABLO_final.rds"))



#------------Omic features 'kept' by DIABLO, applied to train RF models---------------------

X_train<-readRDS(file.path(path.expand(DIABLO_dir), "Train_seq_meth_NMB.rds"))

Y_train<-readRDS(file.path(path.expand(DIABLO_dir), "Train_seq_meth_NMB_labels.rds"))

X_test<-readRDS(file.path(path.expand(DIABLO_dir), "Test_seq_meth_NMB.rds"))

Y_test<-readRDS(file.path(path.expand(DIABLO_dir), "Test_seq_meth_NMB_labels.rds")) 

Y_test<-droplevels(Y_test)

Northcott_test<-readRDS(file.path(path.expand(DIABLO_dir), "Northcott_test_methseq.rds"))


#-----Load datasets if not already in the env.-------

sel_feats <- lapply(names(X_train), function(b) {
  unique(unlist(lapply(1:ncomp, function(k) selectVar(final, block = b, comp = k)[[b]]$name)))
})

names(sel_feats) <- names(X_train)

train_seq_meth_NMB <- do.call(cbind, Map(function(x, f) x[, f, drop = FALSE], X_train, sel_feats))

test_seq_meth_NMB  <- do.call(cbind, Map(function(x, f) x[, f, drop = FALSE], X_test,  sel_feats))

test_seq_meth_NC   <- do.call(cbind, Map(function(x, f) x[, f, drop = FALSE], Northcott_test,sel_feats))

test_seq_meth_NC   <- test_seq_meth_NC[, colnames(train_seq_meth_NMB), drop = FALSE]


# Without balancing

RF_seq_meth_NMB<-maintrain(betas.. = train_seq_meth_NMB,
                        y.. = Y_train,
                        seed = 42,
                        method = "RF",
                        ntrees = 100, 
                        feature_sel = FALSE,
                        bal_training = FALSE,
                        topfeaturenumber = NULL, 
                        subset.CpGs = NULL,
                        calibrationmethod = c("MR","FLR","LR")
)

saveRDS(RF_seq_meth_NMB, file.path(path.expand(DIABLO_dir), "RF_meth_seq_NMB.rds"))


  test_NMB_results_fused<- tryCatch(
    test_and_evaluate (
      model = RF_seq_meth_NMB,
      method = "methylClass",
      calibrated = TRUE,
      calibration_method = "MR",
      train_set_name = "Methylation + RNAseq NMB",
      test_data = test_seq_meth_NMB,
      test_data_name = "Test NMB",
      true_test_labels = as.factor(Y_test),
      model_name = "Random Forest",
      save_in = file.path(path.expand(DIABLO_dir))
    ),
    error = function(e) {
      message(sprintf("FAILED [%s / %s]: %s",
                      " Random Forest trained on Meth+Seq Train NMB", "Test NMB", conditionMessage(e)))
      NULL
    }
  )

if(rownames(test_seq_meth_NC) == Northcott_pheno$Sample_ID){
  test_Northcott_results_fused<- tryCatch(
    test_and_evaluate (
      model = RF_seq_meth_NMB,
      method = "methylClass",
      calibrated = TRUE,
      calibration_method = "MR",
      train_set_name = "Methylation + RNAseq NMB",
      test_data = test_seq_meth_NC,
      test_data_name = "Northcott",
      true_test_labels = as.factor(Northcott_pheno$Histology),
      model_name = "Random Forest",
      save_in = file.path(path.expand(DIABLO_dir))
    ),
    error = function(e) {
      message(sprintf("FAILED [%s / %s]: %s",
                      " Random Forest trained on Meth+Seq Train NMB", "Northcott", conditionMessage(e)))
      NULL
    }
  ) } else {
    
    stop("Mismatch in test set and test pheno Sample IDs")
  }
        
  # With balancing and feature sel 
  
  RF_seq_meth_NMB_bal<-maintrain(betas.. = train_seq_meth_NMB,
                             y.. = Y_train,
                             seed = 42,
                             method = "RF",
                             ntrees = 100, 
                             feature_sel = TRUE,
                             bal_feature_sel = TRUE,
                             bal_training = TRUE,
                             topfeaturenumber = NULL, 
                             subset.CpGs = NULL,
                             calibrationmethod = c("MR","FLR","LR")
  )
  
  saveRDS(RF_seq_meth_NMB_bal, file.path(path.expand(DIABLO_dir), "RF_meth_seq_NMB_bal.rds"))
  
  
  test_NMB_results_fused<- tryCatch(
    test_and_evaluate (
      model = RF_seq_meth_NMB_bal,
      method = "methylClass",
      calibrated = TRUE,
      calibration_method = "MR",
      train_set_name = "Methylation + RNAseq NMB with Bal.",
      test_data = test_seq_meth_NMB,
      test_data_name = "Test NMB",
      true_test_labels = as.factor(Y_test),
      model_name = "Random Forest",
      save_in = file.path(path.expand(DIABLO_dir))
    ),
    error = function(e) {
      message(sprintf("FAILED [%s / %s]: %s",
                      " Random Forest trained on Meth+Seq Train NMB", "Test NMB", conditionMessage(e)))
      NULL
    }
  )
  
  if(rownames(test_seq_meth_NC) == Northcott_pheno$Sample_ID){
    test_Northcott_results_fused<- tryCatch(
      test_and_evaluate (
        model = RF_seq_meth_NMB_bal,
        method = "methylClass",
        calibrated = TRUE,
        calibration_method = "MR",
        train_set_name = "Methylation + RNAseq NMB with Bal.",
        test_data = test_seq_meth_NC,
        test_data_name = "Northcott",
        true_test_labels = as.factor(Northcott_pheno$Histology),
        model_name = "Random Forest",
        save_in = file.path(path.expand(DIABLO_dir))
      ),
      error = function(e) {
        message(sprintf("FAILED [%s / %s]: %s",
                        " Random Forest trained on Meth+Seq Train NMB", "Northcott", conditionMessage(e)))
        NULL
      }
    ) } else {
      
      stop("Mismatch in test set and test pheno Sample IDs")
    }


#-------------------- MOGONET - GCN and VCDN------------------------------

MOGONET_dir<-"~/Thesis_models/MOGONET/"
  
dir.create(MOGONET_dir, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
devtools::document("~/methylClass-fork") 
devtools::load_all("~/methylClass-fork")

required_pgs <- c("dplyr", "limma","ggplot2")

missing_pgs  <- required_pgs[!sapply(required_pgs, requireNamespace, quietly = TRUE)]

if (length(missing_pgs) > 0) install.packages(missing_pgs, dependencies = TRUE)

invisible(sapply(required_pgs, library, character.only = TRUE, quietly = TRUE))

# Load data if not in the env. 
  
X_train <- readRDS(file.path(path.expand(DIABLO_dir), "Train_seq_meth_NMB.rds"))

Y_train <- readRDS(file.path(path.expand(DIABLO_dir), "Train_seq_meth_NMB_labels.rds"))

X_test  <- readRDS(file.path(path.expand(DIABLO_dir), "Test_seq_meth_NMB.rds"))

Y_test  <- readRDS(file.path(path.expand(DIABLO_dir), "Test_seq_meth_NMB_labels.rds"))

Northcott_test <- readRDS(file.path(path.expand(DIABLO_dir), "Northcott_test_methseq.rds"))

Y_test <- factor(Y_test, levels = levels(Y_train))  

# ---- Selecting Histology specific features with limma for similarity networks within MOGONET --------------

filter_limma <- function(x, histo, mol_group = NULL, n = 2000) {
  
  histo <- droplevels(histo)
  
  if (is.null(mol_group)) {
    design_f <- model.matrix(~ histo)
    
  } else {
    
    mol_group <- droplevels(mol_group)
    design_f  <- model.matrix(~ mol_group + histo)
  }
  
  fit       <- eBayes(lmFit(t(x), design_f))
  
  hist_cols <- grep("^histo", colnames(design_f))
  
  tt <- topTable(fit, coef = hist_cols, number = Inf, sort.by = "F")
  
  rownames(tt)[1:min(n, nrow(tt))]
}

sel_RNAseq <- filter_limma(X_train[["RNAseq"]], Y_train, n = 10000)   


sel_Meth   <- filter_limma(X_train[["Meth"]],   Y_train, n = 10000)

stopifnot(identical(rownames(X_test$Meth), rownames(X_test$RNAseq)))


stopifnot(identical(rownames(Northcott_test$Meth), rownames(Northcott_test$RNAseq)))


build <- function(L) cbind(L$Meth[, sel_Meth, drop = FALSE], L$RNAseq[, sel_RNAseq, drop = FALSE])

Train_meth_seq     <- build(X_train)

test_meth_seq      <- build(X_test)

Northcott_meth_seq <- build(Northcott_test)

stopifnot(is.numeric(Train_meth_seq),
          identical(colnames(Train_meth_seq), colnames(test_meth_seq)),
          identical(colnames(Train_meth_seq), colnames(Northcott_meth_seq)))

# ---- Scale to [0, 1]:  measured on the training samples only, then applied to every dataset ----

mm_fit   <- function(x) list(min = apply(x, 2, min), max = apply(x, 2, max))

mm_apply <- function(x, p) {
  rng <- p$max - p$min; rng[rng == 0] <- 1
  pmin(pmax(sweep(sweep(x, 2, p$min, "-"), 2, rng, "/"), 0), 1)
}

scalers <- mm_fit(Train_meth_seq)

Train_meth_seq     <- mm_apply(Train_meth_seq,     scalers)

Test_NMB_meth_seq  <- mm_apply(test_meth_seq,      scalers)

Northcott_meth_seq <- mm_apply(Northcott_meth_seq, scalers)

range(Train_meth_seq); range(Test_NMB_meth_seq); range(Northcott_meth_seq)   

multiomicnames <- c(rep("Methylation", length(sel_Meth)), rep("RNAseq", length(sel_RNAseq)))

#MOGONET

COLOURS <- c("DN" = "darkgreen", "non_DN" = "purple", "non-DN" = "purple",
             "CLA" = "purple", "LCA" = "pink", "MBEN" = "green")

NMB_MOGONET_test_NMB<-maintrain(betas.. =  Train_meth_seq,
                          mogonettestbetas = Test_NMB_meth_seq,
                          multiomicsnames = multiomicnames,
                          y.. = Y_train,
                          seed = 42,
                          method = "MOGONET",
                          pythonpath = "/home/sai/miniconda3/envs/mogonet/bin/python",
                          ntrees = 500, 
                          feature_sel = FALSE,
                          num_epoch_pretrain = 1000,
                          num_epoch = 500,
                          bal_training = FALSE,
                          topfeaturenumber = NULL, 
                          subset.CpGs = NULL,
                          calibrationmethod = c("MR","FLR","LR")
)

saveRDS(NMB_MOGONET_test_NMB, file.path(path.expand(DIABLO_dir), "MOGONET_test_NMB.rds"))

test_NMB_probs   <- NMB_MOGONET_test_NMB$mod$testres

test_NMB_pred <- colnames(test_NMB_probs)[apply(test_NMB_probs, 1, which.max)]    

cm_NMB <- tryCatch(
  caret::confusionMatrix(as.factor(test_NMB_pred), Y_test, mode = "everything"),
  error = function(e) stop("confusion matrix encountered error: ", conditionMessage(e)))

cm_df_NMB <- as.data.frame(cm_NMB$table)

levls <- levels(as.factor(Y_test))

cm_plot_NMB <- ggplot(cm_df_NMB, aes(x = Reference, y = Prediction)) +
  geom_tile(aes(fill = Reference, alpha = Freq), color = "white") +
  geom_text(aes(label = Freq), size = 4,
            color = ifelse(cm_df_NMB$Freq > max(cm_df_NMB$Freq) * 0.5, "white", "black"), fontface = "bold") +
  scale_fill_manual(values = COLOURS, guide = "none") +
  scale_alpha_continuous(range = c(0.15, 1), guide = "none") +
  labs(title = wrap_title(paste("Confusion Matrix for Methylation + RNAseq MOGONET on Test NMB")),
       x = "True Class", y = "Predicted Class") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
        axis.title = element_text(hjust = 0.5, face = "bold"),
        plot.margin = ggplot2::margin(t = 15, r = 15, b = 15, l = 15)) +
  coord_cartesian(clip = "off")

ggsave(file.path(path.expand(MOGONET_dir),"MOGONET_NMB_test_NMB_confusion_matrix.png"), cm_plot_NMB, width = 9, height = 6, dpi = 300, bg = "white")


# On Northcott

RNAseq_other_pheno<-colData(readRDS(file.path("~/Thesis_models/RNA_dir/Test_RNAseq_vst.rds")))

Northcott_pheno<-RNAseq_other_pheno[RNAseq_other_pheno$Cohort == "Northcott",] 

Northcott_pheno<-Northcott_pheno[match(rownames(Northcott_meth_seq), Northcott_pheno$Sample_ID),]

NMB_MOGONET_NC<-maintrain(betas.. =  Train_meth_seq,
                                   mogonettestbetas = Northcott_meth_seq,
                                  multiomicsnames = multiomicnames,
                                   y.. = Y_train,
                                   seed = 42,
                                   method = "MOGONET",
                                   pythonpath = "/home/sai/miniconda3/envs/mogonet/bin/python",
                                   ntrees = 500, 
                                   num_epoch_pretrain = 1000,
                                   num_epoch = 500,
                                   feature_sel = FALSE,
                                   bal_training = FALSE,
                                   topfeaturenumber = NULL, 
                                   subset.CpGs = NULL,
                                   calibrationmethod = c("MR","FLR","LR")
)


saveRDS(NMB_MOGONET_NC, file.path(path.expand(DIABLO_dir), "NMB_MOGONET_Northcott.rds"))

test_NC_probs   <- NMB_MOGONET_NC$mod$testres

test_NC_pred <- colnames(test_NC_probs)[apply(test_NC_probs, 1, which.max)]    

cm_NC <- tryCatch(
  caret::confusionMatrix(as.factor(test_NC_pred), Northcott_pheno$Histology, mode = "everything"),
  error = function(e) stop("confusion matrix encountered error: ", conditionMessage(e)))

cm_df_NC <- as.data.frame(cm_NC$table)

levls <- levels(as.factor(Northcott_pheno$Histology))

cm_plot_NC <- ggplot(cm_df_NC, aes(x = Reference, y = Prediction)) +
  geom_tile(aes(fill = Reference, alpha = Freq), color = "white") +
  geom_text(aes(label = Freq), size = 4,
            color = ifelse(cm_df_NC$Freq > max(cm_df_NC$Freq) * 0.5, "white", "black"), fontface = "bold") +
  scale_fill_manual(values = COLOURS, guide = "none") +
  scale_alpha_continuous(range = c(0.15, 1), guide = "none") +
  labs(title = wrap_title(paste("Confusion Matrix for Methylation + RNAseq MOGONET on Northcott")),
       x = "True Class", y = "Predicted Class") +
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
        axis.title = element_text(hjust = 0.5, face = "bold"),
        plot.margin = ggplot2::margin(t = 15, r = 15, b = 15, l = 15)) +
  coord_cartesian(clip = "off")

ggsave(file.path(path.expand(MOGONET_dir),"MOGONET_NMB_NC_confusion_matrix.png"), cm_plot_NC, width = 9, height = 6, dpi = 300, bg = "white")


