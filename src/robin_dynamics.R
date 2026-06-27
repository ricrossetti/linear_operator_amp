### Round robin discretization errors
robin_se_sphere = function(la, J, r0, maxt) {
  r = r0
  w = function(t) {
    if (t<J) {
      c( 1 - (t-1)/J  , rep(1/J, t-1))
    } else {
      c( rep(0, t-J), rep(1/J, J) )
    }
  }
  for (t in 1:(J*(maxt-1)+1)) {
    r[t+1] = la * sum(r * w(t)) / sqrt( sum(la^2*r^2*w(t)) + 1 )
  }
  return(r[-1])
}

### Compare update schedules
la = sqrt(2)
r0 = .05
maxt = 20
Jgrid = c(1,2,4,16,64)

plot(1:maxt, robin_se_sphere(la, 1, r0, maxt), type = 's')

for (J in Jgrid) {
  g = data.frame(t = 1+seq(0,maxt-1,by=1/J), r = robin_se_sphere(la, J, r0, maxt))
  write.csv(g, file = paste0('./data/robin_se_J',J,'.csv'), row.names = FALSE)
}
