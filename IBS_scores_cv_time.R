# library
library(caret)
library(pammtools)
library(pec)
library(survival)
# Unique subjects

set.seed(666)

# dir = "c:/Users/tlieber/downloads/Semantic priming study/"
# dir = "/home/tlieber/tlieber"
if(!exists("working_directory")){
  working_directory = "/home/tlieber/semantic_priming_paper/final_scripts_v2"
}

dir = working_directory
setwd(dir)

# load pamm results
# load('pamm_av_short4.RData')
# load('pamm_av_long4.RData')

# load corresponding dataset
load('df_av_long.RData')
load('df_av_short.RData')

# load ped sets
load("ped_av_lw.RData")
load("ped_av_sw.RData")

create_folds_df <- function(pwe_data){
  ids <- unique(pwe_data$id)
  
  # Suppose event indicator is per subject (final interval)
  # Stratify by subject-level event status if possible
  subject_status <- tapply(pwe_data$ped_status, pwe_data$id, max)
  
  # Create stratified folds on subjects
  folds <- createFolds(factor(subject_status), k = 5, list = TRUE)
  
  return(folds)
}

# create folds df
folds_df_sw = create_folds_df(ped_av_sw)
folds_df_lw = create_folds_df(ped_av_lw)

# ped to df
ped_av_lw$prime_target = paste0(ped_av_lw$prime, "_", ped_av_lw$target)
ped_av_sw$prime_target = paste0(ped_av_sw$prime, "_", ped_av_sw$target)

df_av_long$prime_target = paste0(df_av_long$prime, "_", df_av_long$target)
df_av_short$prime_target = paste0(df_av_short$prime, "_", df_av_short$target)

df_av_long = left_join(
  df_av_long,
  ped_av_lw[,c("id", "prime_target")],
  by = "prime_target"
)

df_av_long_main = distinct(df_av_long)


df_av_short = left_join(
  df_av_short,
  ped_av_sw[,c("id", "prime_target")],
  by = "prime_target"
)
df_av_short_main = distinct(df_av_short)



fold_rows_function <- function(pwe_data){
  # Unique subjects
  ids <- unique(pwe_data$id)
  
  # Suppose event indicator is per subject (final interval)
  # Stratify by subject-level event status if possible
  subject_status <- tapply(pwe_data$ped_status, pwe_data$id, max)
  
  # Create stratified folds on subjects
  folds <- createFolds(factor(subject_status), k = 5, list = TRUE)
  
  # Map subject IDs back to rows
  fold_rows_ind <- lapply(folds, function(sub_ids) {
    which(pwe_data$id %in% ids[sub_ids])
  })
  
  return(fold_rows_ind)
}

folds_sw <- fold_rows_function(ped_av_sw)
folds_lw <- fold_rows_function(ped_av_lw)

i = 1 

fold_id <- function(ped_m, folds_m){
  unique(ped_av_sw$id[folds_m])
}


for(i in 1:5){
  print(paste0("FOLD ", i))
  # load pamm models
  load(paste0("pamm_av_long_cv_", i, "_time.RData"))
  load(paste0("pamm_av_short_cv_", i, "_time.RData"))
  
  # load corresponding dataset
  df_av_short = df_av_short_main
  df_av_long = df_av_long_main
  
  # select id folds
  id_sw = fold_id(ped_av_sw, folds_sw[[i]])
  id_lw = fold_id(ped_av_lw, folds_lw[[i]])
  
  # select right dataset
  df_av_long = df_av_long[which(df_av_long$id %in% id_sw),]
  df_av_short = df_av_short[which(df_av_long$id %in% id_lw),]
  
  # create time points for the ibs to be calculated for
  times_sw = unique(pamm_av_short_time$model$tend)
  times_sw = seq(min(times_sw), max(times_sw), 10)
  
  # times_spw = unique(pamm_short_pseudoword_final$model$tend)
  times_lw = unique(pamm_av_long_time$model$tend)
  times_lw = seq(min(times_lw), max(times_lw), 10)
  
  # times_lpw = unique(pamm_long_pseudoword_final$model$tend)
  
  df_av_long$status = 1
  df_av_short$status = 1
  
  print("pec_sw")
  pec_sw <- pec(
    list(pamm_av_short = pamm_av_short_time),
    Surv(mean_rt, status) ~ 1, # formula for IPCW
    data = df_av_short, # new data not used for model fit
    times = times_sw,
    exact = FALSE
  )
  
  # print("pec_spw")
  # pec_spw <- pec(
  #   list(
  #        pamm_short_pseudoword_final = pamm_short_pseudoword_final)
  # ,
  #   Surv(target.RT, status) ~ 1, # formula for IPCW
  #   data = df_short_pseudoword_final, # new data not used for model fit
  #   times = times_spw,
  #   exact = FALSE
  # )
  
  print("pec_lw")
  pec_lw <- pec(
    list(
      pamm_av_long = pamm_av_long_time),
    Surv(mean_rt, status) ~ 1, # formula for IPCW
    data = df_av_long, # new data not used for model fit
    times = times_lw,
    exact = FALSE
  )
# print("pec_lpw")
# pec_lpw <- pec(
#   list(
#        pamm_long_pseudoword_final = pamm_long_pseudoword_final),
#   Surv(target.RT, status) ~ 1, # formula for IPCW
#   data = df_long_pseudoword_final, # new data not used for model fit
#   times = times_lpw,
#   exact = FALSE
# )

  save.image(paste0(dir, "/ibs_scores_pec_only_time_", i, ".RData"))
  
  print("ibs_sw")
  ibs_sw_time = crps(pec_sw, times =  times_sw)
  # print("ibs_spw")
  # ibs_spw = crps(pec_spw, times =  times_spw)
  print("ibs_lw")
  ibs_lw_time = crps(pec_lw, times =  times_lw)
  # print("ibs_lpw")
  # ibs_lpw = crps(pec_lpw, times =  times_lpw)
  print("saving...")
  save.image(paste0(dir, "/ibs_scores_final_av_time_", i, ".RData"))
  print("done!")
}