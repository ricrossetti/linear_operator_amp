source("src/round-robin-comparison.R")

# Parameter setup
set.seed(1)
n = 5000
lambda = 1.5
J = c(1, 2, 5)
maxt = 60
mc_trials = 50
signal = sample(c(-1,1), n, TRUE)
init = tanh( 0.1 * (0.1 * signal + rnorm(n)) )
r0 = crossprod(signal, init) / (sqrt(n) * norm(init, '2'))

# Run experiments
res = array(dim = c(maxt+1, mc_trials, length(J)))
for (t in 1:mc_trials) {
  # Sample noise
  data = matrix(rnorm(n^2, sd = 1/sqrt(2)), n)
  data = lambda / n * tcrossprod(signal) + (data + t(data)) / sqrt(n)
  for (j in (1:length(J))) {
    res[,t,j] = amp_bayes(data, signal, init, 1/J[j], lambda, maxt)
  }
  print(paste(t, 'resamplings complete.'))
}
res_mean = apply(res, c(1,3), mean)

# Save data
for (j in (1:length(J))) {
  out = data.frame(iter_norm = (0:maxt)/J[j],
                   empirical = sqrt(res_mean[,j]),
                   se = sqrt(se_bayes(r0^2, 1/J[j], lambda, maxt)))
  write.csv(out, file = paste0("data/robin-J",J[j],".csv"))
}

# Compute and save diffusion limit
dde = data.frame(time = (0:500)/25,
                 dde = sqrt(se_bayes(r0^2, 1/25, lambda, 500)))
write.csv(dde, file = "data/robin-dde.csv")

