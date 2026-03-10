library(pammtools)
library(mgcv)
library(RColorBrewer)
library(graphics)


# plot.gam() with se.true returns the predictions and the SE they are removed from 0.
# this is different than the residuals and has nothing to do with how well the model performs.
# it merely means how much the smooth deviates from zero. Because it is centered around 0, and if the 
# predicted values are 2*SE removed from the mean response. The distribution of this is assumed to be normal
# given that the link function is correctly chosen.

#wd = "/home/tlieber/tlieber"
if(!exists("working_directory")){
  working_directory = "/home/tlieber/semantic_priming_paper/final_scripts_v2"
}
dir = working_directory
setwd(dir)

# Define function to obtain model predictions
getPredictions = function(x, predictor, num_se = 2, res.time = 1, n.pred = 100, exclude.time = TRUE,
                          exclude.predictor = FALSE, exclude.interaction = FALSE, time_start = NULL) {
  
  # Get number of predictor values if categorical variable
  if(is.factor(x$var.summary[[predictor]])) {
    n.pred = nlevels(x$var.summary[[predictor]])
  }
  
  # Extract information about time
  r1 =  range(x$var.summary[["tend"]])
  if(!is.null(time_start)){
    r1[1] = time_start
  }
  m1 = seq(r1[1], r1[2], by = res.time)
  v1 = rep(m1, n.pred)
  
  # Extract information about predictor of interest
  if(is.factor(x$var.summary[[predictor]])) {
    r2 = NULL
    m2 = levels(x$var.summary[[predictor]])
    v2 = rep(m2, rep(length(m1), n.pred))
  } else {    
    r2 = range(x$var.summary[[predictor]])
    m2 = seq(r2[1], r2[2], length = n.pred)
    v2 = rep(m2, rep(length(m1), n.pred))
  }
  
  # Make a new dataframe for predictions
  newd = data.frame(matrix(0, length(m1) * n.pred, 0))
  for (i in 1:length(x$var.summary)) {
    ma = x$var.summary[[i]]
    if (is.numeric(ma)) {
      ma = ma[2]
    }
    newd[,i] = rep(ma, length(v1))
  }
  colnames(newd) = names(x$var.summary)
  newd$tend = v1
  newd[,predictor] = v2
  ######################

  
  ######################
  
  
  
  # Make predictions
  preds = predict.gam(x, newdata = newd, se.fit = TRUE)
  
  # Turn into matrix
  mat = matrix(preds$fit, nrow=length(m1), ncol=length(m2), dimnames = list(m1, m2))
  mat_bu = mat
  
  # Subtract main effect of time
  if(exclude.time) {
    mat = sweep(mat, 1, rowMeans(mat))
  }
  
  # Subtract main effect of predictor
  if(exclude.predictor) {
    mat = sweep(mat, 2, colMeans(mat))
  }
  
  # Subtract interaction
  if(exclude.interaction) {
    mat_int = sweep(mat_bu, 1, rowMeans(mat_bu))
    mat_int = sweep(mat_int, 2, colMeans(mat_int))
    mat = mat - mat_int
  }
  
  # Calculate upper and lower limits of confidence interval
  matse = matrix(num_se * preds$se.fit, nrow=length(m1), ncol=length(m2), dimnames = list(m1, m2))
  
  # Put predictions in newd
  newd$pred = as.vector(mat)
  newd$lower = as.vector(mat - matse)
  newd$upper = as.vector(mat + matse)
  
  # Calculate upper and lower bounds of confidence intervals
  newd$lower = newd$pred - num_se * preds$se.fit
  newd$upper = newd$pred + num_se * preds$se.fit
  
  # Create list of resulting objects
  res = list("mat" = mat, "matse" = matse, "newd" = newd, "v1" = v1, "v2" = v2, "m1" = m1, "m2" = m2, "r1" = r1, "r2" = r2)
  
  # Return results
  return(res)
  
}

# rug clipping
# legend categorical

# Define plotting function
plotPAM = function (x, predictor, data, response = "RT", num_se = 2, area = FALSE, 
                    exclude.time = TRUE, exclude.predictor = FALSE, exclude.interaction = FALSE, 
                    res.time = 1, n.pred = 100, levs = NULL, too.far = 0, rugx = TRUE, rugy = TRUE,  
                    main = NULL, xlab = NULL, ylab = NULL, xlim = NULL, ylim = NULL, zlim = NULL, 
                    cat.legend = TRUE, cat.pallet = c("#AA0000", "#0000AA", "#00AA00", "#AA00AA", "#AA6600","#AAAA00"),
                    num.pallet = colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500),
                    quantile.time.res = 0.005, quantile.pred.res = 0.005, legend.pos = "bottomright", 
                    legend.inset = 0.05, legend.lwd = NA, lwd = 1, time_start = NULL, ...) {
  
  # Warning if all relevant terms are excluded
  if (exclude.time==TRUE & exclude.predictor==TRUE & exclude.interaction==TRUE) {
    warning("You are excluding all main effects and interactions")
  }
  
  # Get model predictions
  pred = getPredictions(x, predictor, num_se, res.time, n.pred, exclude.time, exclude.predictor, 
                        exclude.interaction, time_start = time_start)
  
  # General plot parameters
  mainlab = ifelse(is.null(main), predictor, main)
  xlabel = ifelse(is.null(xlab), "time", xlab)
  
  # Categorical variable plot
  if(is.factor(x$var.summary[[predictor]])) {
    
    # Plot parameters
    xlimit = if(is.null(xlim)) pred[["r1"]] else xlim
    if(is.null(ylim)) {
      ylimit = c(min(pred[["mat"]] - pred[["matse"]], na.rm = T), max(pred[["mat"]] + pred[["matse"]], na.rm = T))
    } else {
      ylimit = ylim
    }
    ylabel = if(is.null(ylab)) "(log) hazard" else ylab
    
    # Set up plot
    plot(NULL, xlab = xlabel, ylab = ylabel, main = mainlab, cex.lab = 1.1, xlim = xlimit, ylim = ylimit,  ...)
    
    # Add line for each level
    pred.vals = unique(pred[["newd"]][,predictor])
    for(i in 1:length(pred.vals)) {
      subd = pred[["newd"]][which(pred[["newd"]][,predictor] == pred.vals[i]),]
      lines(subd$tend, subd$pred, col = cat.pallet[i], lwd = lwd, ...)
      polygon(c(subd$tend, rev(subd$tend)), c(subd$lower, rev(subd$upper)), 
              col = paste(cat.pallet[i], "33", sep = ""), border = NA)
    }
    
    # Add legend
    if(cat.legend) {
      legend(legend.pos, legend = pred.vals, col = cat.pallet, inset = legend.inset, 
             pt.bg = paste(cat.pallet, "33", sep=""), lwd = lwd, ...)
    }
    
    # Numerical variable plot
  } else {
    
    # Define matrix for plotting foreground image (significance)
    mat_top = pred[["mat"]]
    mat_top[which(pred[["mat"]] - pred[["matse"]] < 0 & pred[["mat"]] + pred[["matse"]] > 0)] = NA
    
    # Adjust matrix if we plot on the basis of time points at which the effect is significant
    if(!area) {
      mat_tmp = pred[["mat"]]
      mat_tmp[as.logical(apply(mat_top, 1, function(x) { sum(is.na(x)) == ncol(mat_top) } )),] = NA
      mat_top = mat_tmp
    }
    
    # Plot paramaters
    ylabel = if(is.null(ylab)) predictor else ylab
    xlimit = if(is.null(xlim)) range(pred[["m1"]]) else xlimit = xlim
    ylimit = if(is.null(ylim)) range(pred[["m2"]]) else ylimit = ylim
    zlimit = c(-max(abs(pred[["mat"]]), na.rm = T), max(abs(pred[["mat"]]), na.rm = T))
    
    # Extract information about grid points that are too far from data points
    if(too.far > 0) {
      ex = mgcv::exclude.too.far(pred[["v1"]], pred[["v2"]], x$model[, "tend"], x$model[, predictor], dist = too.far)
      pred[["mat"]][ex] = NA
      mat_top[ex] = NA
    }
    
    # Plot background
    image(pred[["m1"]], pred[["m2"]], pred[["mat"]], col = paste(num.pallet, "66", sep = ""),
          xlab = xlabel, ylab = ylabel, cex.lab = 1.1,  main = mainlab, xlim = xlimit, 
          ylim = ylimit, zlim = zlimit, ...)
    
    # Plot foreground
    image(pred[["m1"]], pred[["m2"]], mat_top, col = num.pallet, add = TRUE, xlim = xlimit,
          ylim = ylimit, zlim = zlimit, ...)
    
    # Add contour lines
    if (is.null(levs)) {
      contour(pred[["m1"]], pred[["m2"]], pred[["mat"]], add = TRUE, col = "black", labcex = 0.8)
    }
    else {
      contour(pred[["m1"]], pred[["m2"]], pred[["mat"]], add = TRUE, col = "black", labcex = 0.8, levels = levs)
    }
    
    # Add rug y-axis
    if (rugy) {
      pv = data[which(data[,predictor] > pred[["r2"]][1] & data[,predictor] < pred[["r2"]][2]), predictor]
      rug(quantile(pv, seq(0, 1, by = quantile.pred.res), na.rm = TRUE), side = 2, quiet = TRUE)
    }
    
  }
  
  # Add rug x-axis
  if (rugx) {
    tv = data[which(data[,response] > pred[["r1"]][1] & data[,response] < pred[["r1"]][2]), response]
    rug(quantile(tv, seq(0, 1, by = quantile.time.res), na.rm = TRUE), side = 1, quiet = TRUE)
  }
  
}


# Define timing function
getTiming = function(x,predictor,num_se=2,res.time=1,n.pred=100,
                     exclude.time=TRUE,exclude.predictor=FALSE, 
                     exclude.interaction = FALSE) {
  
  # Warning if all relevant terms are excluded
  if (exclude.time==TRUE & exclude.predictor==TRUE & exclude.interaction==TRUE) 
  {
    warning("You are excluding all main effects and interactions")
  }
  
  # Get model predictions
  pred = getPredictions(x, predictor, num_se, res.time, n.pred, exclude.time, 
                        exclude.predictor, exclude.interaction)
  
  # Categorical variables                     
  if(is.factor(x$var.summary[[predictor]])) {
    
    # Define relevant variables
    new.data = pred[["newd"]]
    pred.vals = unique(new.data[,predictor])
    pred.comb = combn(pred.vals, 2)
    time.vals = unique(new.data$tend)
    
    # Make a list of intervals
    intervals = list()
    
    # Loop over predictor value combinations
    for(i in 1:ncol(pred.comb)) {
      
      # Define contrast
      contrast = paste(pred.comb[,i], collapse = "-")
      
      # Determine times at which the difference is significant
      times = vector()
      for(t in time.vals) {
        d1 = new.data[new.data$tend == t & new.data[,predictor] == pred.comb[1,i],]
        d2 = new.data[new.data$tend == t & new.data[,predictor] == pred.comb[2,i],]
        if(d1$lower > d2$upper | d2$lower > d1$upper) {
          times = c(times, t) 
        }
      }
      
      # Get intervals
      intervals[[contrast]] = getIntervals(times, res.time)
      
    }
    
    # Numerical variables
  } else {
    # Determine significance for each combination of predictor and time
    for(i in 1:nrow(pred[["newd"]])) {
      if((pred[["newd"]]$lower[i] < 0 & pred[["newd"]]$upper[i] < 0) | 
         (pred[["newd"]]$lower[i] > 0 & pred[["newd"]]$upper[i] > 0)) {
        pred[["newd"]]$significant[i] = TRUE
      } else {
        pred[["newd"]]$significant[i] = FALSE
      }
    }
    
    # Get time points at which the effect is significant
    times = unique(sort(pred[["newd"]]$tend[pred[["newd"]]$significant]))
    
    # Get intervals
    intervals = getIntervals(times, res.time)
  }
  
  # Return intervals
  return(intervals)
  
}



plot_pamms = function(pamm, plot_var_name = NULL, plot_SoA = NULL, plot_lexicality = NULL,
 var = "pt_sem_sim", response_name = "target.RT", file_name = NULL){
  print(paste0("Creating plot ", plot_SoA, " ", plot_lexicality)) # print what plot is being created
  time = "tend"
  dat = pamm$model[which(pamm$model$ped_status == 1),] # select data where the ped_status == 1
  if(!is.null(response_name)){
    colnames(dat)[which(colnames(dat) == "tend")] = response_name # make sure the respond name is correct
    time = response_name
  }
  if(is.null(file_name)){
    png(file = paste0("pamm_", plot_SoA, "_", plot_lexicality, ".png"), height = 300, width = 300)
  } else {
    png(file = paste0(file_name, ".png"), height = 300, width = 300)
  }
  
  plotPAM(pamm,
          var,
          data = dat,
          response = time,
          area = T,
          main = paste(plot_SoA, plot_lexicality, collapse = " "),
          ylab = plot_var_name,
          xlab = tolower("Mean Response Time (ms)"),
          
          too.far = 0.1,
          cex.lab = 0.85,
          cex.axis = 0.85)
  
  dev.off()
}

var_names_colinear = c(
  #"target.RT",
  "target_length",
  "prime_length",
  "log_freq_t",
  "log_freq_p",
  #"log_old20_t",
  # "log_old20_p",
  "lev_dist_t_p",
  "pt_sem_sim", #,
  # "SND",
  "mean_bigram_freq_t"
  # "mean_bigram_freq_p",
  # "log_OSC"
)


x_labels_plot = c(
  #"target.RT",
  "target length",
  "prime length",
  "(log) target frequency",
  "(log) prime frequency",
  # "Log OLD20 Target",
  # "Log OLD20 Prime",
  "nLD prime-target",
  "prime-target semantic similarity",
  # "SND",
  "mbf target"
  # "MBF Prime",
  # "Log OSC"
)

print("short word")
load("pamm_av_short_final.RData")

for(i in 1:length(var_names_colinear)){
  #print("short word")
  #load("pamm_short_word.RData")
  print(var_names_colinear[i])
  plot_pamms(pamm_av_short,
             plot_var_name = x_labels_plot[i],
             # plot_SoA = "SoA: 200ms",
             # plot_lexicality = "and Lexicality: 'Word'",
             plot_SoA = "",
             plot_lexicality = "",
             var = var_names_colinear[i],
             response_name = "mean_rt",
             file_name = paste0(dir, "/PAMM_final_sw_av_", var_names_colinear[i]))
}


print("long word")
load('pamm_av_long_final.RData')
for(i in 1:length(var_names_colinear)){

  print(var_names_colinear[i])
  plot_pamms(pamm_av_long,
             plot_var_name = x_labels_plot[i],
             # plot_SoA = "SoA: 200ms",
             # plot_lexicality = "and Lexicality: 'Word'",
             plot_SoA = "",
             plot_lexicality = "",
             var = var_names_colinear[i],
             response_name = "mean_rt",
             file_name = paste0(dir, "/PAMM_final_lw_av_", var_names_colinear[i]))
}


print("short word PCA")
load("pamm_av_short_final_pca.RData")


for(i in 1:length(var_names_colinear)){
  #print("short word")
  #load("pamm_short_word.RData")
  print(var_names_colinear[i])
  plot_pamms(pamm_av_short_pca,
             plot_var_name = x_labels_plot[i],
             # plot_SoA = "SoA: 200ms",
             # plot_lexicality = "and Lexicality: 'Word'",
             plot_SoA = "",
             plot_lexicality = "",
             var = paste0("PCA_", var_names_colinear[i]),
             response_name = "mean_rt",
             file_name = paste0(dir, "/PAMM_final_pca_sw_av_", var_names_colinear[i]))
}


print("long word PCA")
load('pamm_av_long_final_pca.RData')
for(i in 1:length(var_names_colinear)){
  #print("short word")
  #load("pamm_short_word.RData")
  print(var_names_colinear[i])
  plot_pamms(pamm_av_long_pca,
             plot_var_name = paste0(x_labels_plot[i]),
             # plot_SoA = "SoA: 200ms",
             # plot_lexicality = "and Lexicality: 'Word'",
             plot_SoA = "",
             plot_lexicality = "",
             var = paste0("PCA_", var_names_colinear[i]),
             response_name = "mean_rt",
             file_name = paste0(dir, "/PAMM_final_pca_lw_av_", var_names_colinear[i]))
}

print("done!")
