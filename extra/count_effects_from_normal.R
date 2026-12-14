# quick conversion from normal distribution to proportion of effects below etc

source('/Users/stephanienoble/Library/CloudStorage/GoogleDrive-s.noble@northeastern.edu/My Drive/Lab/Tasks-Ongoing/-K99/Effect_Size/scripts/smn_pathsetter.R')

# params

files <- c(
  data_sd_edge = paste0(output_dir, 'pooling.none.motion.regression.mv.none/param_sigmas.csv'),
  data_sd_net = paste0(output_dir, 'pooling.net.motion.regression.mv.none/param_sigmas.csv'),
  data_sd_mv = paste0(output_dir, 'pooling.none.motion.regression.mv.none/param_mus_mv.csv'),
  data_sd_mv_thresh = paste0(output_dir, 'pooling.none.motion.threshold.mv.none/param_mus_mv.csv')
)

sd_all <- data.frame()
for (nm in names(files)) {
  sd_data <- read.csv(files[[nm]])
  sd_data$type <- nm
  # if sd_data contains field prob_negligible, then remove all fields except X, est, lwr, upr, and type
  if ("prob_negligible" %in% colnames(sd_data)) {
    sd_data <- sd_data[, c("X", "est", "lwr", "upr", "type")]
  }
  sd_all <- rbind(sd_all, sd_data)
}

d_thresh <- c(0.1, 0.2, 0.5)
d_mean <- 0


# how much below threshold for each distribution

for (nm in names(files)) {
  dat <- sd_all[sd_all$type == nm, ]
  
  cats <- unique(dat$X)
  out <- matrix(
    NA_real_,
    nrow = length(cats),
    ncol = length(d_thresh),
    dimnames = list(cats, paste0("d=", d_thresh))
  )
  
  # if type contains mv, compare directly with thresh
  if (grepl("mv", nm)) {
    for (i in seq_along(cats)) {
      this_mu <- dat$est[dat$X == cats[i]][1]
      out[i, ] <- this_mu < d_thresh
    }
  } else {
    for (i in seq_along(cats)) {
      this_sd <- dat$est[dat$X == cats[i]][1]
      out[i, ] <- 1 - 2 * pnorm(-d_thresh, mean = d_mean, sd = this_sd)
    }
  }
  
  out_df <- as.data.frame(out, check.names = FALSE)
  
  # one output per source file: param_sigmas.csv -> param_sigmas_prop_below_thresh.csv
  out_csv <- sub("\\.csv$", "__prop_below_thresholds.csv", files[[nm]])
  write.csv(out_df, out_csv, row.names = TRUE)
  message("Wrote: ", out_csv)
}

# OLD (and a few new) for reference
# old__sd_edge<- c(0.04319044, 0.10182351, 0.12011973, 0.16350695 )
# old__sd_net <- c(0.07698691, 0.13238866 , 0.1851588 , 0.2222323 )
# sd_edge <- c(0.02663239,             0.09867135, 0.13930547,  0.17287806)
# sd_net <- c(0.03235852,   0.10249641,        0.22380023,      0.20913854)
# sd_all <- data.frame(old__sd_edge, sd_edge, sd_net)

