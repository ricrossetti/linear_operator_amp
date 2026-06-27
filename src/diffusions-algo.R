### Comparing and evaluating diffusion limits

## Overlap functions
ov_rademacher = function(r, lambda) {
  integrand = function(y) {
    exp(log(tanh(lambda*y)^2) + dnorm(y, 
                                mean = lambda*r, 
                                sd = sqrt(r), 
                                log = TRUE))
  }
  res = integrate(integrand, -Inf, Inf)$value
  return(res)
}

## ODE approximation
ode_euler = function(stepsize, r0, lambda, ovfun, tol = 1e-6) {
  out = r0
  improve = Inf
  while (improve > tol) {
    out[length(out)+1] = out[length(out)] + 
      stepsize * ( ovfun(out[length(out)], lambda) - out[length(out)] )
    improve = abs(out[length(out)] - out[length(out)-1])
  }
  return(list( iter = (0:length(out)) * stepsize, ov = out ))
}

ode_euler_itercount = function(stepsize, r0, lambda, ovfun, iter = 30) {
  out = r0
  improve = Inf
  for (t in 1:(floor(iter/stepsize))) {
    out[length(out)+1] = out[length(out)] + 
      stepsize * ( ovfun(out[length(out)], lambda) - out[length(out)] )
    improve = abs(out[length(out)] - out[length(out)-1])
  }
  return(out)
}

dde_euler = function(stepsize, r0, lambda, ovfun, tol = 1e-6) {
  out = r0
  improve = Inf
  while (improve > tol) {
    if (length(out) <= floor(1/stepsize)) {
      out[length(out)+1] = out[length(out)] + 
        stepsize * ( ovfun(out[length(out)], lambda) - out[1] )
      improve = abs(out[length(out)] - out[length(out)-1]) / out[length(out)-1]
    } else {
      out[length(out)+1] = out[length(out)] + 
        stepsize * ( ovfun(out[length(out)], lambda) -
                       ovfun(out[length(out)-floor(1/stepsize)], lambda) )
      improve = abs(out[length(out)] - out[length(out)-1]) / out[length(out)-1]
    }
  }
  return(list( iter = (0:length(out)) * stepsize, ov = out ))
}

dde_euler_itercount = function(stepsize, r0, lambda, ovfun, iter = 30) {
  out = r0
  improve = Inf
  for (t in 1:(floor(iter/stepsize))) {
    if (length(out) <= floor(1/stepsize)) {
      out[length(out)+1] = out[length(out)] + 
        stepsize * ( ovfun(out[length(out)], lambda) - out[1] )
      improve = abs(out[length(out)] - out[length(out)-1]) / out[length(out)-1]
    } else {
      out[length(out)+1] = out[length(out)] + 
        stepsize * ( ovfun(out[length(out)], lambda) -
                       ovfun(out[length(out)-floor(1/stepsize)], lambda) )
      improve = abs(out[length(out)] - out[length(out)-1]) / out[length(out)-1]
    }
  }
  return(out)
}
