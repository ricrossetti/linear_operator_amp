### AMP recursions for asymmetric spiked matrices
## Source functions
source('src/svd-algos.R')
set.seed(42)

### SYNTHETIC DATA ###
lambda = 2.5
N = 2000
P = 10000
u = rnorm(N); u = u / norm(u,'2')
v = rnorm(P); v = v / norm(v,'2')
J_u = 2
J_v = 5
maxT = 20
MCsamples = 50
init = 0.1 * v + rnorm(P, sd = sqrt(1/N)); init = init / norm(init, '2')
r0 = as.numeric(crossprod(v, init))

# Test
# M = lambda * tcrossprod(u, v) + matrix(rnorm(N*P, sd = sqrt(1/N)), N, P)
# res = opamp_linear_iid(M, init, maxT*5, 1/J_u, 1/J_v)
# res_emp = res$u %*% u
# res_th = se_iid(r0, lambda, 1/J_u, 1/J_v, P/N, maxT*5)
# plot(res_th$ov_u, type = 's')
# points(res_emp)

## Monte Carlo experiments
# Full matrix
empirical_full = mc_full(u, v, init, lambda, maxT, MCsamples)
theory_full = se_full(r0, lambda, P/N, maxT)
table_full = data.frame( iter = 0:maxT, 
                         se_u = theory_full$ov_u,
                         se_v = theory_full$ov_v,
                         emp_u = apply(empirical_full$u_ov_mc, 1, mean),
                         emp_v = apply(empirical_full$v_ov_mc, 1, mean),
                         emp_u_sd = apply(empirical_full$u_ov_mc, 1, sd),
                         emp_v_sd = apply(empirical_full$v_ov_mc, 1, sd) )
write.table(table_full, file = 'data/svd-simulation-full.csv', 
            row.names = FALSE, sep = ',')

# Round robin updates
empirical_robin = mc_robin(u, v, init, lambda, J_u, J_v, 
                           maxT*max(J_u, J_v), MCsamples)
theory_robin = se_robin(r0, lambda, J_u, J_v, P/N, maxT*max(J_u, J_v))
table_robin = data.frame(iter = 0:(maxT*max(J_u, J_v)), 
                         iter_norm = (0:(maxT*max(J_u, J_v))) / max(J_u, J_v),
                         se_u = theory_robin$ov_u,
                         se_v = theory_robin$ov_v,
                         emp_u = apply(empirical_robin$u_ov_mc, 1, mean),
                         emp_v = apply(empirical_robin$v_ov_mc, 1, mean),
                         emp_u_sd = apply(empirical_robin$u_ov_mc, 1, sd),
                         emp_v_sd = apply(empirical_robin$v_ov_mc, 1, sd))
write.table(table_robin, file = 'data/svd-simulation-robin.csv', 
            row.names = FALSE, sep = ',')

# IID row updates
empirical_iid = mc_iid(u, v, init, lambda, 1/J_u, 1/J_v,
                           maxT*max(J_u, J_v), MCsamples)
theory_iid = se_iid(r0, lambda, 1/J_u, 1/J_v, P/N, maxT*max(J_u, J_v))
table_iid = data.frame(iter = 0:(maxT*max(J_u, J_v)),
                         iter_norm = (0:(maxT*max(J_u, J_v))) / max(J_u, J_v),
                         se_u = theory_iid$ov_u,
                         se_v = theory_iid$ov_v,
                         emp_u = apply(empirical_iid$u_ov_mc, 1, mean),
                         emp_v = apply(empirical_iid$v_ov_mc, 1, mean),
                         emp_u_sd = apply(empirical_iid$u_ov_mc, 1, sd),
                         emp_v_sd = apply(empirical_iid$v_ov_mc, 1, sd))
write.table(table_iid, file = 'data/svd-simulation-iid.csv', 
            row.names = FALSE, sep = ',')

## Plot stuff
plot(table_full$iter, table_full$se_u, type = 's',
     xlim = c(0,20), ylim = c(0,1), xaxs='i', yaxs='i')
points(table_full$iter, table_full$emp_u)
lines(table_robin$iter_norm, table_robin$se_u, type = 's', col = 'red')
points(table_robin$iter_norm[(table_robin$iter_norm%%1==0)],
       table_robin$emp_u[(table_robin$iter_norm%%1==0)], pch = 2, col = 'red' )
lines(table_iid$iter_norm, table_iid$se_u, type = 's', col = 'blue')
points(table_iid$iter_norm[(table_iid$iter_norm%%1==0)],
       table_iid$emp_u[(table_iid$iter_norm%%1==0)], pch = 5, col = 'blue' )

plot(table_full$iter, table_full$se_v, type = 's',
     xlim = c(0,20), ylim = c(0,1), xaxs='i', yaxs='i')
points(table_full$iter, table_full$emp_v)
lines(table_robin$iter_norm, table_robin$se_v, type = 's', col = 'red')
points(table_robin$iter_norm[(table_robin$iter_norm%%1==0)],
       table_robin$emp_v[(table_robin$iter_norm%%1==0)], pch = 2, col = 'red' )
lines(table_iid$iter_norm, table_iid$se_v, type = 's', col = 'blue')
points(table_iid$iter_norm[(table_iid$iter_norm%%1==0)],
       table_iid$emp_v[(table_iid$iter_norm%%1==0)], pch = 5, col = 'blue' )
