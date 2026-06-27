source('src/dynamic-data-code.R')

# Parameter settings
N = 5000
lambda = 2
init = rep(1, N)
p_resample = c(0.1,0.05,0.01)
maxt = 20

# test = amp_dynamic_hypercube(init, p_resample, lambda, maxt)

tab = data.frame(iter = 0:maxt)
for (p in p_resample) {
  tab[[as.character(p)]] = amp_dynamic_hypercube(init, p, lambda, maxt)$overlap
}
write.csv(tab, 'data/dynamic-data.csv', row.names = FALSE)
