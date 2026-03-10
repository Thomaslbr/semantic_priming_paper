# run AV models
library(pammtools)

if(!exists("working_directory")){
  working_directory = "/home/tlieber/semantic_priming_paper/final_scripts_v2"
}

dir = working_directory
setwd(dir)

# load data
print("load data...")
load("ped_av_sw.RData")
load("ped_av_lw.RData")


# model function
run_model_function_av2 <- function(dat){
  
  
  
  pamm = pamm(ped_status ~ s(tend, k = 4) +
                + s(prime_length, k = 4) + ti(tend, prime_length, k=c(4,4))
                + s(target_length, k = 4) + ti(tend, target_length, k=c(4,4))
                + s(log_freq_t, k = 4) + ti(tend, log_freq_t, k=c(4,4))
                + s(log_freq_p, k = 4) + ti(tend, log_freq_p, k=c(4,4))
                + s(lev_dist_t_p, k = 4) + ti(tend, lev_dist_t_p, k = c(4,4))
                + s(pt_sem_sim, k = 4) + ti(tend, pt_sem_sim, k=c(4,4)) # semantic relatedness prime-target
              
                + s(mean_bigram_freq_t, k = 4) + ti(tend, mean_bigram_freq_t, k=c(4,4))
                ,
                data = dat, 
                engine = "bam",
                discrete = F,
                method = "fREML")
  return(pamm)
}



print("running model ped_short_word")
pamm_av_short = run_model_function_av2(ped_av_sw)
save(pamm_av_short, file = "pamm_av_short_final.RData")
sum_sw_av = summary(pamm_av_short)
save(sum_sw_av, file = "sum_sw_av_final.RData")


print("running model ped_long_word")
pamm_av_long = run_model_function_av2(ped_av_lw)
save(pamm_av_long, file = "pamm_av_long_final.RData")
sum_lw_av = summary(pamm_av_long)
save(sum_lw_av, file = "sum_lw_av_final.RData")



