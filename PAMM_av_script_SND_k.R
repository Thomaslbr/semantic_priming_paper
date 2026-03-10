# run AV models
library(pammtools)

# dir = "/home/tlieber/tlieber"
# dir = "C:/Users/tlieber/Downloads/Semantic priming study/"
if(!exists("working_directory")){
  working_directory = "/home/tlieber/semantic_priming_paper/final_scripts_v2"
}

dir = working_directory
setwd(dir)
# load data
print("load data...")
load("ped_av_sw.RData")
load("ped_av_lw.RData")
# load("SND_matrix_k.RData")
SND_matrix_k = as.data.frame(readRDS("SND_matrix_k.RData"))
SND_matrix_k[,-1] = apply(SND_matrix_k[,-1], 2, as.numeric)
SND_matrix_k$targets = as.factor(SND_matrix_k$targets)
colnames(SND_matrix_k)[1] = "target"

# prep data
ped_av_sw = left_join(
  ped_av_sw,
  SND_matrix_k,
  by = "target"
)

ped_av_lw = left_join(
  ped_av_lw,
  SND_matrix_k,
  by = "target"
)

k_values = c(5, 10, 20, 30, 40)


# model function

run_model_function_av2 <- function(dat, k){
  dat$SND = dat[,which(colnames(dat) == paste0("SND_", k))]
  
  
  
  pamm = pamm(ped_status ~ s(tend, k = 4) +
                  
                + s(log_freq_t, k = 4) + ti(tend, log_freq_t, k=c(4,4))
                # + s(log_freq_p, k = 4) + ti(tend, log_freq_p, k=c(4,4))
                + s(lev_dist_t_p, k = 4) + ti(tend, lev_dist_t_p, k = c(4,4))
                
                # + s(mean_bigram_freq_p, k = 4) + ti(tend, mean_bigram_freq_p, k=c(4,4))
                + s(mean_bigram_freq_t, k = 4) + ti(tend, mean_bigram_freq_t, k=c(4,4))
                + s(prime_length, k = 4) + ti(tend, prime_length, k=c(4,4))
                + s(target_length, k = 4) + ti(tend, target_length, k=c(4,4))
                
                # + s(log_old20_t, k = 4)  + ti(tend, log_old20_t, k=c(4,4))
                # + s(log_old20_p, k = 4)  + ti(tend, log_old20_p, k=c(4,4))
                
                + s(pt_sem_sim, k = 4) + ti(tend, pt_sem_sim, k=c(4,4)) # semantic relatedness prime-target
                + s(SND, k = 4)
                + s(SND, k = 4) + ti(tend, SND, k=c(4,4))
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

for(i in 1:length(k_values)){
  k_value = k_values[i]
  print(paste0("running model ped_short_word ", k_value))
  pamm_av_short_SND = run_model_function_av2(ped_av_sw, k_value)
  save(pamm_av_short_SND, file = paste0("pamm_av_short_SND_", k_value, ".RData"))
  
  print(paste0("running model ped_long_word ", k_value))
  pamm_av_long_SND = run_model_function_av2(ped_av_lw, k_value)
  save(pamm_av_long_SND, file = paste0("pamm_av_long_SND_", k_value, ".RData"))
}




