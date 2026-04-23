#load packages
library(tidyverse)
library(readr)
library(dplyr)
library(ggplot2)
library(Bolstad)
library(brms)

input_dir <- "./../data"
output_dir <- "./../output"

#load data
data.arm1 <- read.csv(file.path(input_dir, "~~"))
data.arm2 <- read.csv(file.path(input_dir, "~~"))
seg_paths <- read.table(file.path(input_dir, "~~"))
AI_segmentation_taxonomy <-read_csv(file.path(input_dir, "~~"))
seg_path_case <-read_csv(file.path(input_dir, "~~"))
gt_data <- read.csv(file.path(input_dir, "~~"))
ai_scores <- read.csv(file.path(input_dir, "~~"))
ai_thresh <- read.csv(file.path(input_dir, "~~"))
colnames(ai_thresh) <- c("classification_finding", "threshold")
gt_labeller_data <- read_csv(file.path(input_dir, "~~"))

#getting AI confusions
ai_scores_gt <-ai_scores %>%
    left_join(gt_data, by = "StudyInstanceUID", suffix = c("", ".GT"))

#confusion
create_AI_df_for_confusion <- function(confidence, ground_truth){
  AI_data <- confidence %>%
    select(StudyInstanceUID, 2:249)
  pathology_names <-colnames(ground_truth)[2:125]
  AI_confusion_counts <- as.data.frame(matrix(NA, nrow = length(AI_data$StudyInstanceUID), ncol = length(pathology_names)))
  colnames(AI_confusion_counts) <- pathology_names
  rownames(AI_confusion_counts) <- AI_data$StudyInstanceUID
  return(AI_confusion_counts)
}

calculate_AI_confusion <- function(confidence, ground_truth, AI_thresholds){
  AI_data <- confidence %>%
    select(StudyInstanceUID, 2:249)
  pathology_names <-colnames(ground_truth)[2:125]
  AI_confusion_counts <- create_AI_df_for_confusion(confidence,pathology_names)
  for (pathology in pathology_names){
    pathology_GT <- paste0(pathology, ".GT", sep="")
    pathology_threshold <- AI_thresholds %>%
      filter(pathology_names == pathology) %>%
      pull(threshold)
    confusion_results <- AI_data %>%
      mutate(AI_confusion = case_when(
        AI_data [, pathology_GT] == TRUE & get(pathology)>=pathology_threshold ~ "TP",
        AI_data [, pathology_GT] == FALSE & get(pathology)>=pathology_threshold ~ "FP",
        AI_data [, pathology_GT] == TRUE & get(pathology)< pathology_threshold ~ "FN",
        AI_data [, pathology_GT] == FALSE & get(pathology)<pathology_threshold ~ "TN",
        .default=NA
      )) %>%
      pull(AI_confusion)
    
    AI_confusion_counts[, pathology] <- confusion_results
  }
  AI_confusion_counts <- rownames_to_column(AI_confusion_counts, var = "StudyInstanceUID")
  return(AI_confusion_counts)
}

ai_confusion <- calculate_AI_confusion(confidence=ai_scores_gt, ground_truth=gt_data, AI_thresholds=ai_thresh)

ai_confusion_pivot <- ai_confusion %>% 
  pivot_longer(cols=2:125, names_to = "classification_finding", values_to = "ai_confusion")

seg_path_case_pivot <- seg_path_case %>%
  pivot_longer(cols = 2:17, names_to = "segmentation_finding", values_to="seg_raw") %>%
  left_join(AI_segmentation_taxonomy, by = "segmentation_finding", relationship = "many-to-many")

ai_seg_merge <- ai_confusion_pivot %>% left_join(seg_path_case_pivot, by=c("StudyInstanceUID", "classification_finding"))
ai_seg_merge[is.na(ai_seg_merge[, "seg_raw"]), "seg_raw"] <- FALSE

masked_ai_seg <- ai_seg_merge %>%
  mutate(seg = ifelse(ai_confusion %in% c("TN", "FN"), FALSE, seg_raw))

paths <- colnames(data.arm1)[-c(1,2)]
arm1_pivot <- data.arm1 %>% pivot_longer(
  cols=all_of(paths),
  names_to="classification_finding",
  values_to="reader_confusion"
)

arm2_pivot <- data.arm2 %>% pivot_longer(
  cols=all_of(paths),
  names_to="classification_finding",
  values_to="reader_confusion"
)

# Combine both arms on SIUID, path, and reader
both_arm_pivot <- bind_rows(arm1_pivot, arm2_pivot, .id="arm")
gt_pivot <- gt_data %>% pivot_longer(cols=2:125, names_to="classification_finding", values_to="gt")

# Merge with GT and AI on SIUID and path (but not reader)
reader_ai_seg_df <- masked_ai_seg %>%
  left_join(both_arm_pivot, by=c("StudyInstanceUID", "classification_finding")) %>%
  left_join(gt_pivot, by=c("StudyInstanceUID", "classification_finding"))


reader_ai_seg_df <- reader_ai_seg_df %>%
  mutate(segmentable = !is.na(segmentation_finding), 
         detected = ai_confusion %in% c("TP", "FP"))

categorised_segs_df <- reader_ai_seg_df %>% 
  mutate(
    seg_type = factor(case_when(
      !segmentable & !detected ~ "normal_rejected",
      !segmentable & detected ~ "normal_detected",
      segmentable & !detected ~ "no_signal",
      segmentable & detected & !seg ~ "failed_segmentation",
      segmentable & detected & seg ~ "successful_segmentation"
    ), levels=c("normal_rejected", "normal_detected", "no_signal", "failed_segmentation", "successful_segmentation"))
  )

categorised_glmer_df <- categorised_segs_df %>%
  mutate(reader_confusion = reader_confusion == "FP")

fit.seg_categ <- brm(
  reader_confusion ~ arm * seg_type + (1|reader) + (1|classification_finding), 
  data=categorised_glmer_df,
  family=bernoulli("logit"),
  chains = 4,
  iter = 3000,
  warmup = 1000,
  cores = 4,
  threads = 8,
  backend = "cmdstanr")

#storing for e means
saveRDS(fit.seg_categ, file = file.path(output_dir, "~~"))

