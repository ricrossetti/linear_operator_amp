source("src/amp-power-methods.R")

### NSF SMALL CASE STUDY PLOT: AMP vs POWER METHODS WITH ERASURES
# Parameter setup
set.seed(27)
n = 5000
lambda = 1.5
J = 4
maxt = 50
mc_trials = 50
signal = sample(c(-1,1), n, TRUE)
init = tanh( 0.1 * (0.1 * signal + rnorm(n)) )
r0 = crossprod(signal, init) / (sqrt(n) * norm(init, '2'))

# Run algorithms
res = array(dim = c(maxt+1, mc_trials, 4))
for (t in 1:mc_trials) {
  # Sample noise
  data = matrix(rnorm(n^2, sd = 1/sqrt(2)), n)
  data = lambda / n * tcrossprod(signal) + (data + t(data)) / sqrt(n)
  res[,t,1] = fullamp_robin(data, signal, init, 1, maxt)
  res[,t,2] = pi_naive_robin(data, signal, init, 1, maxt)
  res[,t,3] = opamp_rand(data, signal, init, J, maxt)
  res[,t,4] = pi_memory_rand(data, signal, init, J, maxt)
  print(paste(t, 'resamplings complete.'))
}

res_mean = apply(res, c(1,3), mean)
colnames(res_mean) = c("amp_full", "pm_full", "amp_erasures", "pm_erasures")

table = data.frame(iter = 0:maxt, 
                   se_full = se_rand(r0, 1, lambda, maxt),
                   se_erasures = se_rand(r0, 1/J, lambda, maxt))
table = cbind(table, data.frame(res_mean))

write.csv(table, "data/amp-powiter-comp.csv", row.names = FALSE)

### NSF SMALL CASE STUDY PLOT: ERASURES vs SCHEDULING on OpAMP POWER METHOD
# Parameter setup
set.seed(27)
n = 5000
lambda = 1.5
J = 4
maxt = 50
mc_trials = 50
signal = sample(c(-1,1), n, TRUE)
init = tanh( 0.1 * (0.1 * signal + rnorm(n)) )
r0 = crossprod(signal, init) / (sqrt(n) * norm(init, '2'))

# Run algorithms
res = array(dim = c(maxt+1, mc_trials, 3))
for (t in 1:mc_trials) {
  # Sample noise
  data = matrix(rnorm(n^2, sd = 1/sqrt(2)), n)
  data = lambda / n * tcrossprod(signal) + (data + t(data)) / sqrt(n)
  res[,t,1] = fullamp_robin(data, signal, init, 1, maxt)
  res[,t,2] = opamp_rand(data, signal, init, J, maxt)
  res[,t,3] = opamp_robin(data, signal, init, J, maxt)
  print(paste(t, 'resamplings complete.'))
}

res_mean = apply(res, c(1,3), mean)
colnames(res_mean) = c("amp_full", "amp_erasures", "amp_robin")

table = data.frame(iter = 0:maxt, 
                   iter_norm = (0:maxt)/4,
                   se_full = se_rand(r0, 1, lambda, maxt),
                   se_erasures = se_rand(r0, 1/J, lambda, maxt),
                   se_robin = se_robin(r0, 1/J, lambda, maxt))
table = cbind(table, data.frame(res_mean))

write.csv(table, "data/amp-erasure-schedule-comp.csv", row.names = FALSE)