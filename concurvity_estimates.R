print("loading library")
library(mgcv)
library(pammtools)
print("loading data")
if(!exists("working_directory")){
  working_directory = "/home/tlieber/semantic_priming_paper/final_scripts_v2"
}

dir = working_directory
setwd(dir)
load('pamm_short_words_out.RData')
load('pamm_long_words_out.RData')

# load('pamm_short_pseudoword_out.RData')
# load('pamm_long_word_c.RData')
# load('pamm_long_pseudoword_out.RData')
calculate_concurvity <- function(pamm_model, data) {
  concurvity_values = performance::check_concurvity(pamm_model)
  # Return the concurvity values
  return(concurvity_values)
}
# concurvity estimates
print("Estimating concurvity sw")
c_sw = calculate_concurvity(pamm_short_words)
save(c_sw, file = paste0(dir, "concurvity_sw.RData"))


print("Estimating concurvity lw")
c_lw = calculate_concurvity(pamm_long_word_out)
save(c_lw, file = paste0(dir, "concurvity_lw.RData"))


