# source all scripts
# working_directory = "C:/Users/tlieber/Downloads/Semantic priming study/final_scripts_v2/"
working_directory = "/home/tlieber/semantic_priming_paper/final_scripts_v2"
setwd(working_directory)

# run all pamm models
print("PAMM_av_script.R") #
source(file = "PAMM_av_script.R")

print("PAMM_av_script_SND_k.R") #
source(file = "PAMM_av_script_SND_k.R")

print("PAMM_av_script_pca.R") #
source(file = "PAMM_av_script_pca.R")

print("PAMM_av_script_cv_time_only.R") # 
source(file = "PAMM_av_script_cv_time_only.R")

print("PAMM_av_script_cv.R") # 
source(file = "PAMM_av_script_cv.R")

print("concurvity_estimates.R") # 
source(file = "concurvity_estimates.R")

print("IBS_scores_SND.R") # 
source(file = "IBS_scores_SND.R")

print("IBS_scores_cv_time.R") # 
source(file = "IBS_scores_cv_time.R")

print("IBS_scores_cv.R") # 
source(file = "IBS_scores_cv.R")

print("plotPAMM_models_out2.R") # 
source(file = "plotPAMM_models_out2.R")# 