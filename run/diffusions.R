source('src/diffusions-algo.R')

## Parameter settings
r0 = 0.01 # Initialization SNR settings
lambda = 1.5 # Global problem scale
stepsizes = c(1, 0.25, 0.01) # From full matrix updates to diffusion limit
iter = 20

## Run experiments
# Bayes-optimal Rademacher prior
for (s in stepsizes) {
  dde_overlap = dde_euler_itercount(s, r0, lambda, ov_rademacher, iter)
  ode_overlap = ode_euler_itercount(s, r0, lambda, ov_rademacher, iter)
  datatable = data.frame(iter = (0:(length(dde_overlap)-1))*s,
                         dde = dde_overlap, 
                         ode = ode_overlap)
  write.csv(datatable, file = paste0('data/se-bayes-diffeq-stepsize-',s,'.csv'),
            row.names = FALSE)
}
