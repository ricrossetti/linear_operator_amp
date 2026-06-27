### AMP-based SVD algorithms ###

## AMP recursions
# Full matrix linear recursion
amp_linear = function(M, init, maxT) {
  pb = txtProgressBar(0, maxT, initial = 0, width = 20, style = 3)
  N = nrow(M)
  P = ncol(M)
  a = P/N
  
  u = matrix(M %*% init, N, maxT+1)
  u_norm = rep(norm(u[,1], '2'), maxT+1)
  v = matrix((crossprod(M, u[,1]) - init) / u_norm[1], P, maxT+1)
  v_norm = rep(norm(v[,1], '2'), maxT+1)
  
  for (t in 1:maxT) {
     u[,t+1] = (M %*% v[,t] - a * u[,t] / u_norm[t]) / v_norm[t]
     u_norm[t+1] = norm(u[,t+1], '2')
     v[,t+1] = ( crossprod(M, u[,t+1]) - v[,t] / v_norm[t] ) / u_norm[t+1]
     v_norm[t+1] = norm(v[,t+1], '2')
     setTxtProgressBar(pb, t)
  }
  close(pb)
  return(list(u = apply(u, 1, function(x) x / u_norm),
              v = apply(v, 1, function(x) x / v_norm), 
              u_norm = u_norm, v_norm = v_norm))
}

opamp_linear_robin = function(M, init, maxT, J_u, J_v) {
  pb = txtProgressBar(0, maxT, initial = 0, width = 20, style = 3)
  N = nrow(M)
  P = ncol(M)
  
  size_u = N %/% J_u; rem_u = N %% J_u
  size_v = P %/% J_v; rem_v = P %% J_v
  
  u = matrix(M %*% init, N, maxT+1)
  u_norm = rep(norm(u[,1], '2'), maxT+1)
  v = cbind(init, 
            matrix((crossprod(M, u[,1]) - init) / u_norm[1], P, maxT+1))
  v_norm = c(1, rep(norm(v[,2], '2'), maxT+1))
  
  uProj = list(1:N); vProj = list(1:P)
  
  for (t in 1:maxT) {
    # left SVD
    b_u = sapply(vProj, length) / N
    P_u = seq(max(uProj[[t]]) %% N + 1, 
                       length.out = size_u + ((t-1 %% J_u) < rem_u))
    uProj = lapply(uProj, function(x) setdiff(x, intersect(x, P_u)) )
    uProj[[t+1]] = P_u
    u[uProj[[t+1]], t+1] = ( M[uProj[[t+1]],] %*% v[,t+1] 
                            - u[uProj[[t+1]],(1:t)] %*% 
                              as.matrix(b_u / u_norm[1:t]) ) / v_norm[t+1]
    u[-uProj[[t+1]], t+1] = u[-uProj[[t+1]], t]
    u_norm[t+1] = norm(u[,t+1], '2')
    # right SVD
    b_v = sapply(uProj, length) / N
    P_v = seq(max(vProj[[t]]) %% P + 1,
              length.out = size_v + ((t-1 %% J_v) < rem_v) )
    vProj = lapply(vProj, function(x) setdiff(x, intersect(x, P_v)) )
    vProj[[t+1]] = P_v
    v[vProj[[t+1]],t+2] = ( crossprod( M[,vProj[[t+1]]], u[,t+1] ) 
                            - v[vProj[[t+1]],(1:(t+1))] %*% 
                              as.matrix(b_v / v_norm[1:(t+1)]) ) / u_norm[t+1]
    v[-vProj[[t+1]], t+2] = v[-vProj[[t+1]], t+1]
    v_norm[t+2] = norm(v[,t+2], '2')
    setTxtProgressBar(pb, t)
  }
  close(pb)
  return(list(u = apply(u, 1, function(x) x / u_norm),
              v = apply(v, 1, function(x) x / v_norm)[-1,], 
              u_norm = u_norm, v_norm = v_norm))
}

opamp_linear_iid = function(M, init, maxT, gamma_u, gamma_v) {
  pb = txtProgressBar(0, maxT, initial = 0, width = 20, style = 3)
  N = nrow(M)
  P = ncol(M)
  
  size_u = N %/% J_u; rem_u = N %% J_u
  size_v = P %/% J_v; rem_v = P %% J_v
  
  u = matrix(M %*% init, N, maxT+1)
  u_norm = rep(norm(u[,1], '2'), maxT+1)
  v = cbind(init, 
            matrix((crossprod(M, u[,1]) - init) / u_norm[1], P, maxT+1))
  v_norm = c(1, rep(norm(v[,2], '2'), maxT+1))
  
  uProj = list(1:N); vProj = list(1:P)
  
  for (t in 1:maxT) {
    # left SVD
    b_u = sapply(vProj, length) / N
    P_u = sort(sample(N, rbinom(1, N, gamma_u)))
    uProj = lapply(uProj, function(x) setdiff(x, intersect(x, P_u)) )
    uProj[[t+1]] = P_u
    u[uProj[[t+1]], t+1] = ( M[uProj[[t+1]],] %*% v[,t+1] 
                             - u[uProj[[t+1]],(1:t)] %*% 
                               as.matrix(b_u / u_norm[1:t]) ) / v_norm[t+1]
    u[-uProj[[t+1]], t+1] = u[-uProj[[t+1]], t]
    u_norm[t+1] = norm(u[,t+1], '2')
    # right SVD
    b_v = sapply(uProj, length) / N
    P_v = sort(sample(P, rbinom(1, P, gamma_v)))
    vProj = lapply(vProj, function(x) setdiff(x, intersect(x, P_v)) )
    vProj[[t+1]] = P_v
    v[vProj[[t+1]],t+2] = ( crossprod( M[,vProj[[t+1]]], u[,t+1] ) 
                            - v[vProj[[t+1]],(1:(t+1))] %*% 
                              as.matrix(b_v / v_norm[1:(t+1)]) ) / u_norm[t+1]
    v[-vProj[[t+1]], t+2] = v[-vProj[[t+1]], t+1]
    v_norm[t+2] = norm(v[,t+2], '2')
    setTxtProgressBar(pb, t)
  }
  close(pb)
  return(list(u = apply(u, 1, function(x) x / u_norm),
              v = apply(v, 1, function(x) x / v_norm)[-1,], 
              u_norm = u_norm, v_norm = v_norm))
}

## State Evolution 
se_full = function(init, lambda, delta, maxT) {
  ov_u = rep((lambda * init) / sqrt(lambda^2 * init^2 + 1), maxT+1)
  ov_v = rep((lambda * ov_u[1]) / sqrt(lambda^2 * ov_u[1]^2 + delta), maxT +1)
  
  for (t in 1:maxT) {
    ov_u[t+1] = (lambda * ov_v[t]) / sqrt(lambda^2 * ov_v[t]^2 + 1)
    ov_v[t+1] = (lambda * ov_u[t+1]) / sqrt(lambda^2 * ov_u[t+1]^2 + delta)
  }
  return(list(ov_u = ov_u, ov_v = ov_v))
}

se_robin = function(init, lambda, J_u, J_v, delta, maxT) {
  ov_u = rep((lambda * init) / sqrt(lambda^2 * init^2 + 1), maxT+1)
  ov_v = c(init,
           rep((lambda * ov_u[1]) / sqrt(lambda^2 * ov_u[1]^2 + delta), maxT +1))
  # weight function
  eta = function(t, J) {
    if (t<J) {
      c( 1 - 1/J * min(t, J), rep(1/J, t) )
    } else {
      c( rep(0, t + 1 - J), rep(1/J, J) )
    }
  }
  for (t in 1:maxT) {
    w_u = eta(t, J_u)
    ov_u[t+1] = lambda * sum( w_u * ov_v[1:(t+1)]) /
      sqrt(sum( w_u * (lambda^2 * ov_v[1:(t+1)]^2 + 1) ))
    w_v = eta(t, J_v)
    ov_v[t+2] = lambda * sum( w_v * ov_u[1:(t+1)] ) /
      sqrt(sum( w_v * (lambda^2 * ov_u[1:(t+1)]^2 + delta) ))
  }
  return(list(ov_u = ov_u, ov_v = ov_v[-1]))
}

se_iid = function(init, lambda, gamma_u, gamma_v, delta, maxT) {
  ov_u = rep((lambda * init) / sqrt(lambda^2 * init^2 + 1), maxT+1)
  ov_v = c(init,
           rep((lambda * ov_u[1]) / sqrt(lambda^2 * ov_u[1]^2 + delta), maxT +1))
  # weight function
  eta = function(t, gamma) (1-gamma)^rev((0:t)) * gamma^((0:t)>0)
  for (t in 1:maxT) {
    w_u = eta(t, gamma_u)
    ov_u[t+1] = lambda * sum( w_u * ov_v[1:(t+1)]) /
      sqrt(sum( w_u * (lambda^2 * ov_v[1:(t+1)]^2 + 1) ))
    w_v = eta(t, gamma_v)
    ov_v[t+2] = lambda * sum( w_v * ov_u[1:(t+1)] ) /
      sqrt(sum( w_v * (lambda^2 * ov_u[1:(t+1)]^2 + delta) ))
  }
  return(list(ov_u = ov_u, ov_v = ov_v[-1]))
}
 
## Monte Carlo experiments functions
mc_full = function(u, v, init, lambda, maxT, MCsamples) {
  spike = lambda * tcrossprod(u,v)
  N = length(u)
  P = length(v)
  u_res = matrix(0, maxT+1, MCsamples)
  v_res = matrix(0, maxT+1, MCsamples)
  for (n in 1:MCsamples) {
    M = spike + matrix(rnorm(N*P, sd = sqrt(1/N)), N, P)
    amp = amp_linear(M, init, maxT)
    u_res[,n] = abs(amp$u %*% u)
    v_res[,n] = abs(amp$v %*% v)
    if (n%%10 == 0) print(paste(n, "MC trials complete"))
  }
  return(list(u_ov_mc = u_res, v_ov_mc = v_res))
}

mc_robin = function(u, v, init, lambda, J_u, J_v, maxT, MCsamples) {
  spike = lambda * tcrossprod(u,v)
  N = length(u)
  P = length(v)
  u_res = matrix(0, maxT+1, MCsamples)
  v_res = matrix(0, maxT+1, MCsamples)
  for (n in 1:MCsamples) {
    M = spike + matrix(rnorm(N*P, sd = sqrt(1/N)), N, P)
    amp = opamp_linear_robin(M, init, maxT, J_u, J_v)
    u_res[,n] = abs(amp$u %*% u)
    v_res[,n] = abs(amp$v %*% v)
    if (n%%10 == 0) print(paste(n, "MC trials complete"))
  }
  return(list(u_ov_mc = u_res, v_ov_mc = v_res))
}

mc_iid = function(u, v, init, lambda, gamma_u, gamma_v, maxT, MCsamples) {
  spike = lambda * tcrossprod(u,v)
  N = length(u)
  P = length(v)
  u_res = matrix(0, maxT+1, MCsamples)
  v_res = matrix(0, maxT+1, MCsamples)
  for (n in 1:MCsamples) {
    M = spike + matrix(rnorm(N*P, sd = sqrt(1/N)), N, P)
    amp = opamp_linear_iid(M, init, maxT, gamma_u, gamma_v)
    u_res[,n] = abs(amp$u %*% u)
    v_res[,n] = abs(amp$v %*% v)
    if (n%%10 == 0) print(paste(n, "MC trials complete"))
  }
  return(list(u_ov_mc = u_res, v_ov_mc = v_res))
}

