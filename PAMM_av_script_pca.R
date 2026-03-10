# run AV models
library(pammtools)
# 
# dir = "/home/tlieber/tlieber"
if(!exists("working_directory")){
  working_directory = "/home/tlieber/semantic_priming_paper/final_scripts_v2"
}

dir = working_directory
setwd(dir)

# load data
# 
# save(ped_av_sw_pca, file = "ped_av_short_pca.RData")
# save(ped_av_lw_pca, file = "ped_av_long_pca.RData")
print("load data...")
load("ped_av_short_pca.RData")
load("ped_av_long_pca.RData")

# model function

run_model_function_av2 <- function(dat){
  
  
  
  pamm = pamm(ped_status ~ s(tend, k = 4) +
                  
                + s(PCA_log_freq_t, k = 4) + ti(tend, PCA_log_freq_t, k=c(4,4))
                + s(PCA_log_freq_p, k = 4) + ti(tend, PCA_log_freq_p, k=c(4,4))
                + s(PCA_prime_length, k = 4) + ti(tend, PCA_prime_length, k=c(4,4))
                + s(PCA_target_length, k = 4) + ti(tend, PCA_target_length, k=c(4,4))
                + s(PCA_lev_dist_t_p, k = 4) + ti(tend, PCA_lev_dist_t_p, k = c(4,4))
                + s(PCA_pt_sem_sim, k = 4) + ti(tend, PCA_pt_sem_sim, k=c(4,4)) # semantic relatedness prime-target
              
                # + s(mean_bigram_freq_p, k = 4) + ti(tend, mean_bigram_freq_p, k=c(4,4))
                + s(PCA_mean_bigram_freq_t, k = 4) + ti(tend, PCA_mean_bigram_freq_t, k=c(4,4))

                
                # + s(log_old20_t, k = 4)  + ti(tend, log_old20_t, k=c(4,4))
                # + s(log_old20_p, k = 4)  + ti(tend, log_old20_p, k=c(4,4))
                
                # + s(SND, k = 4)
                # + s(SND, k = 4) + ti(tend, SND, k=c(4,4))
                #              # + s(log_OSC, k = 5)
                 #+ s(log_OSC, k = 4) + ti(tend, log_OSC, k=c(4,4))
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


print("running model ped_short_word")
pamm_av_short_pca = run_model_function_av2(ped_av_sw_pca)
save(pamm_av_short_pca, file = "pamm_av_short_final_pca.RData")
sum_sw_av_pca = summary(pamm_av_short_pca)
save(sum_sw_av_pca, file = "sum_sw_av_final_pca.RData")

# print("running model ped_short_pseudoword")
# pamm_short_pseudoword = run_model_function(ped_short_pseudoword, "pseudo")
# save(pamm_short_pseudoword, file = "pamm_short_pseudoword.RData")
# sum_spw = summary(pamm_short_pseudoword)
# save(sum_spw, file = "sum_spw.RData")

print("running model ped_long_word")
pamm_av_long_pca = run_model_function_av2(ped_av_lw_pca)
save(pamm_av_long_pca, file = "pamm_av_long_final_pca.RData")
sum_lw_av_pca = summary(pamm_av_long_pca)
save(sum_lw_av_pca, file = "sum_lw_av_final_pca.RData")



