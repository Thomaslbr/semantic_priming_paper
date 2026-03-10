# run AV models
library(pammtools)
library(survival)
library(caret)

# 
if(!exists("working_directory")){
  working_directory = "/home/tlieber/semantic_priming_paper/final_scripts_v2"
}

dir = working_directory
setwd(dir)

# load data
print("load data...")
load("ped_av_sw.RData")
load("ped_av_lw.RData")

set.seed(666)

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




# Stratify by event status (1=event, 0=censored)
# folds_sw <- createFolds(factor(ped_av_sw$ped_status), k = 5, list = TRUE)
# folds_lw <- createFolds(factor(ped_av_lw$ped_status), k = 5, list = TRUE)

folds_sw <- fold_rows_function(ped_av_sw)
folds_lw <- fold_rows_function(ped_av_lw)



# model function
run_model_function_av2 <- function(dat){
  
  
  
  pamm = pamm(ped_status ~ s(tend, k = 4) # +
                  
                # + s(log_freq_t, k = 4) + ti(tend, log_freq_t, k=c(4,4))
                # # + s(log_freq_p, k = 4) + ti(tend, log_freq_p, k=c(4,4))
                # + s(lev_dist_t_p, k = 4) + ti(tend, lev_dist_t_p, k = c(4,4))
                # 
                # # + s(mean_bigram_freq_p, k = 4) + ti(tend, mean_bigram_freq_p, k=c(4,4))
                # + s(mean_bigram_freq_t, k = 4) + ti(tend, mean_bigram_freq_t, k=c(4,4))
                # + s(prime_length, k = 4) + ti(tend, prime_length, k=c(4,4))
                # + s(target_length, k = 4) + ti(tend, target_length, k=c(4,4))
                # 
                # + s(log_old20_t, k = 4)  + ti(tend, log_old20_t, k=c(4,4))
                # # + s(log_old20_p, k = 4)  + ti(tend, log_old20_p, k=c(4,4))
                # 
                # + s(pt_sem_sim, k = 4) + ti(tend, pt_sem_sim, k=c(4,4)) # semantic relatedness prime-target
                # # + s(SND, k = 4)
                # + s(SND, k = 4) + ti(tend, SND, k=c(4,4))
                # #              # + s(log_OSC, k = 5)
                # + s(log_OSC, k = 4) + ti(tend, log_OSC, k=c(4,4))
                # + s(target, bs = "re", k = 1)
                # + s(Subject, bs = "re", k = 1)
                # + s(prime, bs = "re", k = 1)
                ,
                data = dat, 
                engine = "bam",
                discrete = F,
                method = "fREML")
  return(pamm)
}

for(i in 1:5){
  print(paste0("FOLD ", i))
  
  # select CV indices
  fold_i_index_sw = unlist(folds_sw)[which(!(unlist(folds_sw) %in%
    folds_sw[[i]]
  ))]
  
  fold_i_index_lw = unlist(folds_lw)[which(!(unlist(folds_lw) %in%
                                               folds_lw[[i]]
  ))]

  print("running model ped_short_word")
  pamm_av_short_time = run_model_function_av2(ped_av_sw[fold_i_index_sw,])
  save(pamm_av_short_time, file = paste0("pamm_av_short_cv_", i, "_time.RData"))
  
  print("running model ped_long_word")
  pamm_av_long_time = run_model_function_av2(ped_av_lw[fold_i_index_lw,])
  save(pamm_av_long_time, file = paste0("pamm_av_long_cv_", i, "_time.RData"))

}


