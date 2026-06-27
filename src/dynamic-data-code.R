### Scripts for dynamic data setting
amp_dynamic_hypercube = function(init,
                                 frac_resample,
                                 lambda,
                                 maxt) {
  ## Initial problem setup
  N = length(init)
  signal = sample(c(-1/sqrt(N), 1/sqrt(N)), N, replace = T, prob = c(.5,.5))
  spike = tcrossprod(signal)
  noise = matrix(rnorm(N^2, sd = sqrt(1/(2*N))), N, N)
  data = lambda * spike + noise + t(noise)
  init = init / norm(init, '2') * sqrt(N)
  est = matrix(init, N, maxt + 1) 
  
  ## Setup first iteration
  x = matrix(as.vector( data %*% init ), N, maxt+1)
  r = rep(as.numeric(crossprod(signal, x[,1])) / norm(x[,1], '2'),
          maxt + 1)
  
  ## Begin AMP routine
  for (t in 1:maxt) {
    ## Update subset of data
    # Find updated indices
    res_i = as.logical(rbinom(N, 1, frac_resample))
    which_i = which(res_i == T)
    which_i_flip = sample(which_i, rbinom(1, length(which_i), 0.5))
    # Update spike
    signal[which_i_flip] = - signal[which_i_flip]
    spike = tcrossprod(signal)
    # Resample noise
    noise[which_i,] = rnorm(N*length(which_i), sd = 1/sqrt(N))
    # Refresh data
    data = lambda * spike + noise + t(noise)
    
    ## Run iteration
    b = (N - length(which_i)) / (sqrt(N)*norm(x[-which_i,t], '2'))
    est[-which_i,t+1] = x[-which_i,t] / norm(x[-which_i,t], '2') * sqrt(N)
    est[which_i,t+1] = 0
    x[,t+1] = data %*% est[,t+1] 
    x[-which_i,t+1] = x[-which_i,t+1] - b * est[-which_i,t]
    r[t+1] = crossprod(signal, x[,t+1]) / norm(x[,t+1],'2')
  }
  
  return( list(iter = x, overlap = abs(r) ))
}
