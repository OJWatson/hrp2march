# The start state: the model's own equilibrium at constant inputs with every strain
# detected and full adherence (deletions ignored, as the reference runs' burn-in), solved age group
# by age group with the model's daily equations; the deleted share is then given to strains
# independently, which is exact under neutrality. An outer iteration finds the mosquito
# equilibrium and maternal immunity. With full adherence a fever moves only D and A (to T), when treatment is sought.

# column scaling: column c of M times v[c]
cs <- function(M, v) M * rep(v, each = nrow(M))


# coefficient matrix C (rows x nc per het block) times U1 (nc x nh), block by block
ev <- function(C, U1) {
  nc <- nrow(U1)
  vapply(seq_len(ncol(U1)), function(j) drop(C[, (j - 1) * nc + seq_len(nc)] %*% U1[, j]), numeric(nrow(C)))
}

# solve each het block of the affine system R (unknowns then a constant column)
solve_blocks <- function(R) {
  n <- nrow(R); nc <- n + 1
  vapply(seq_len(ncol(R) / nc), function(j) {
    Rj <- R[, (j - 1) * nc + seq_len(nc)]

    # the block's solution, with a 1 appended for the constant column
    c(solve(Rj[, seq_len(n)], -Rj[, nc]), 1)
  }, numeric(nc))
}

# One day's transitions of six-state masses M (rows D, A, U, T, S, P); hosts in D, A, U and
# S are infected with probability h (per column), T and P are not; then fevers (pf). Linear in M.
day6 <- function(M, h, phi, ft, q, pf, phiA = phi, phiU = phi) {   # phi, phiA, phiU: infections out of S, A, U
  # the infected today by state (none in T or P), and the uninfected
  I <- cs(M, h); I[4, ] <- 0; I[6, ] <- 0
  u <- M - I

  # new infections of A, U and S hosts, and their clinical part, by source
  nI <- I[2, ] + I[3, ] + I[5, ]
  cl <- phi * I[5, ] + phiA * I[2, ] + phiU * I[3, ]

  # after the day, every strain detected: clinical cases and reinfected D are treated with ft, the rest of
  # the new infections go to A, and the uninfected progress
  Y <- matrix(c(u[1, ] * q$cDD + (1 - ft) * cl + (1 - ft) * I[1, ],
                u[2, ] * q$cAA + u[1, ] * q$cDA + nI - cl,
                u[3, ] * q$cUU + u[2, ] * q$cAU + u[1, ] * q$cDU,
                u[4, ] * q$cTT + ft * cl + ft * I[1, ],
                u[5, ] + u[3, ] * q$cUS + u[2, ] * q$cAS + u[1, ] * q$cDS + u[6, ] * q$cPS + u[4, ] * q$cTS,
                u[6, ] * q$cPP + u[4, ] * q$cTP), 6, byrow = TRUE)
  Y[4, ] <- Y[4, ] + pf * (Y[1, ] + Y[2, ]); Y[1:2, ] <- (1 - pf) * Y[1:2, ]   # fevers: D, A to T
  Y
}

# Steady state of the six states in one age group, per het node: X = re1 A X + InX, where
# A is the day's map and re1 (6 x nodes) the share of each state staying in the group;
# ZX = A X is the day's map at the solution (the next group's inflow).
solve_states <- function(InX, h, phi, re1, ft, q, pf, phs = NULL) {   # phs: phi by source (S, A, U rows)
  nh <- length(h); X <- ZX <- matrix(0, 6, nh)
  if (is.null(phs)) phs <- rbind(phi, phi, phi)
  for (j in seq_len(nh)) {
    # per node: the day's map A (the day applied to a unit mass in each state), the steady state X, and the
    # day's map at it
    A <- day6(diag(6), rep(h[j], 6), rep(phs[1, j], 6), ft, q, pf, rep(phs[2, j], 6), rep(phs[3, j], 6))
    X[, j] <- solve(diag(6) - re1[, j] * A, InX[, j])
    ZX[, j] <- A %*% X[, j]
  }
  list(X = X, ZX = ZX)
}

# One day of the strain-count totals (all strains detected) for masses m[[l]] (levels x
# columns) and tail sums nT[[l]], l = D, A, U, T; iS: today's infections out of S, which
# land at one strain. Level k holds k strains (k < K), level K the tail.
strain_day <- function(m, nT, iS, h, phi, ft, q, K, ln, g, pk, pf, phiA = phi, phiU = phi) {   # phi: S source
  nl <- K
  up <- function(x) {   # level k - 1 to k; the tail keeps its own
    y <- x; y[1, ] <- 0; y[2:nl, ] <- x[1:(nl - 1), ]; y[nl, ] <- y[nl, ] + x[nl, ]
    y
  }

  # A and U hosts infected, each a level up, and S hosts infected, at level 1
  fN <- up(cs(m[[2]] + m[[3]], h)); fN[1, ] <- fN[1, ] + iS
  fC <- up(cs(m[[2]], h * phiA) + cs(m[[3]], h * phiU)); fC[1, ] <- fC[1, ] + iS * phi   # the clinical part

  # reinfected D hosts, a level up
  fD <- up(cs(m[[1]], h))

  # a pooled state's strains after the new strain: its own plus one per host, and K for each arrival from
  # level K - 1; then those of infected A and U hosts, of reinfected D hosts, and their clinical part
  tl <- function(l) nT[[l]] + m[[l]][nl, ] + K * m[[l]][nl - 1, ]
  INN <- h * (tl(2) + tl(3)); IND <- h * tl(1); INC <- h * (phiA * tl(2) + phiU * tl(3))

  # levels and pooled strains of the hosts not infected (T is not infected)
  hl <- list(h, h, h, 0 * h)
  mu <- lapply(1:4, function(l) cs(m[[l]], 1 - hl[[l]]))
  nu <- lapply(1:4, function(l) nT[[l]] * (1 - hl[[l]]))

  # levels after the day, every strain detected, then the pooled strains
  Y <- list(mu[[1]] * q$cDD + (1 - ft) * fC + (1 - ft) * fD,
            mu[[2]] * q$cAA + mu[[1]] * q$cDA + fN - fC,
            mu[[3]] * q$cUU + mu[[2]] * q$cAU + mu[[1]] * q$cDU,
            mu[[4]] * q$cTT + ft * fC + ft * fD)
  YN <- list(nu[[1]] * q$cDD + (1 - ft) * INC + (1 - ft) * IND,
             nu[[2]] * q$cAA + nu[[1]] * q$cDA + INN - INC,
             nu[[3]] * q$cUU + nu[[2]] * q$cAU + nu[[1]] * q$cDU,
             nu[[4]] * q$cTT + ft * INC + ft * IND)
  Y[[4]] <- Y[[4]] + pf * (Y[[1]] + Y[[2]]); Y[1:2] <- lapply(Y[1:2], `*`, 1 - pf)   # fevers
  YN[[4]] <- YN[[4]] + pf * (YN[[1]] + YN[[2]]); YN[1:2] <- lapply(YN[1:2], `*`, 1 - pf)

  # strain loss: each exact level loses ln of its hosts to the level below; the pooled hosts at K (share pk)
  # lose a strain at g K and drop to K - 1; the pooled strains lose g of each, and K - 1 per host dropping
  Z <- vector("list", 8)
  for (l in 1:4) {
    y <- Y[[l]]; out <- g[[l]] * pk[[l]] * K * y[nl, ]
    z <- y * (1 - ln); z[1:(nl - 1), ] <- z[1:(nl - 1), ] + ln[-1] * y[-1, , drop = FALSE]
    z[nl - 1, ] <- z[nl - 1, ] + out; z[nl, ] <- z[nl, ] - out
    Z[[2 * l - 1]] <- z
    Z[[2 * l]] <- YN[[l]] * (1 - g[[l]]) - g[[l]] * K * (K - 1) * pk[[l]] * y[nl, ]
  }

  # the day's map (levels and pooled strains, by state), and the pooled hosts and strains before loss
  list(Z = do.call(rbind, Z), Ytail = do.call(rbind, lapply(Y, function(y) y[nl, ])), YN = do.call(rbind, YN))
}

# Steady state of the strain-count totals in one age group, all het nodes at once.
# Unknowns per node and state: levels 1..K and the tail strain sum. nbar: tail means.
# The tail-loss terms depend on nbar; they are added to the rest of the system per iteration.
solve_strains <- function(Inq, iS, h, phi, re1, ft, q, K, ln, mu_s, nbar, tol, pf, phs = NULL) {   # re1: rows x nodes
  # unknowns per node: the K levels and the pooled strain sum of each state, plus a constant column
  nl <- K; nh <- length(phi); nq <- 4 * (nl + 1); nc <- nq + 1
  const <- seq(nc, nc * nh, by = nc)

  # unit masses: the day's map is applied to each unknown and to the constant at once
  I <- diag(nc)[, rep(seq_len(nc), nh)]
  m <- lapply(1:4, function(l) I[(l - 1) * (nl + 1) + 1:nl, , drop = FALSE])
  nT <- lapply(1:4, function(l) I[l * (nl + 1), ])

  # infections out of S enter only through the constant column
  iSc <- numeric(nc * nh); iSc[const] <- iS
  zero <- rep(list(0), 4)
  if (is.null(phs)) phs <- rbind(phi, phi, phi)

  # the day's map without the tail-loss terms (g = pk = 0)
  sd <- strain_day(m, nT, iSc, rep(h, each = nc), rep(phs[1, ], each = nc), ft, q, K, ln, zero, zero, pf,
                   rep(phs[2, ], each = nc), rep(phs[3, ], each = nc))

  # rows of level K - 1, the pooled level and the pooled strain sum, by state
  rK <- (0:3) * (nl + 1) + nl - 1; rT <- rK + 1; rN <- rT + 1
  f_prev <- NULL
  for (it in 1:40) {
    g <- -expm1(-nbar * mu_s) / nbar   # 4 x nh; pk: share of the tail at n = K, by the tail's shape
    pk <- if (q$tail_nb == 0) 1 / (nbar - K + 1) else exp(-q$tail_r * log1p((nbar - K) / q$tail_r))
    gp <- g * pk * K; gn <- g * (K - 1) * pk * K
    M <- sd$Z   # the day's map, with the tail-loss terms at these tail means
    for (l in 1:4) {
      # pooled hosts at K dropping to K - 1, and the pooled strains lost
      a <- rep(gp[l, ], each = nc) * sd$Ytail[l, ]
      M[rK[l], ] <- M[rK[l], ] + a; M[rT[l], ] <- M[rT[l], ] - a
      M[rN[l], ] <- M[rN[l], ] - rep(g[l, ], each = nc) * sd$YN[l, ] - rep(gn[l, ], each = nc) * sd$Ytail[l, ]
    }

    # steady state: re1 M U - U + inflow = 0, solved block by block
    R <- re1[, rep(seq_len(nh), each = nc)] * M - I[1:nq, ]; R[, const] <- R[, const] + Inq
    U1 <- solve_blocks(R)

    # pooled hosts at the solution, and how far the tail means they give are from those assumed
    yt <- ev(sd$Ytail, U1)
    f <- pmax(ev(sd$YN, U1) / (yt + 1e-300), K) - nbar
    f[yt < 1e-14] <- 0   # no tail to speak of
    if (max(abs(f)) < tol) break
    step <- 0.5 * f   # the plain iteration oscillates; damped, then secant by component
    if (!is.null(f_prev)) {
      d <- f - f_prev; ok <- abs(d) > 1e-13
      step[ok] <- -f[ok] * (nbar[ok] - nb_prev[ok]) / d[ok]
      step <- pmax(pmin(step, 5 * abs(f)), -5 * abs(f))
    }
    nb_prev <- nbar; f_prev <- f
    nbar <- pmax(nbar + step, K)
  }

  ## the day's map at the solution (for the next age group's inflow)
  list(q = U1[1:nq, , drop = FALSE], Zq = ev(M, U1), nbar = nbar)
}

# A newborn cohort along the daily groups, started as if boosted at birth (the IBM sets a newborn's last
# bite and infection times to its birth day): allowed() is the chance a boost is allowed in the next
# group, 1 minus the cohort's boosts over the last u - 1 days; add() records that group's boosts.
cohort <- function(u1, nh) {
  # whole days and fraction of u - 1; C: cumulative boosts, by row
  m <- floor(u1); f <- u1 - m; C <- matrix(0, m + 2, nh); C[m + 2, ] <- 1   # padding, then the birth
  list(allowed = function() { k <- nrow(C); 1 - (C[k, ] - (1 - f) * C[k - m, ] - f * C[k - 1 - m, ]) },
       add = function(x) C <<- rbind(C, C[nrow(C), ] + x))
}

# Second-order ageing, as the model: per-head outflow of each state relative to the group's (6 x nodes),
# from the state shares after the day in this group (f) and the one below (f0), and the edge value of
# a mean immunity In (In0: the group below)
age_mult <- function(f, f0, th) {
  # first-order groups: every state leaves at the group's rate
  if (th == 0) return(f * 0 + 1)

  # each state's slope, one limiter per node keeping falling edge shares at least half the group's, and each
  # state's edge share over its share in the group
  sl <- f - f0
  lam <- pmin(1, apply(ifelse(sl < 0, 0.5 * f / (th * pmax(-sl, 1e-300)), 1), 2, min))
  1 + rep(lam, each = 6) * th * sl / (f + 1e-300)
}

# the group's mean plus th times the slope, falling by at most half
edge <- function(In, In0, th) { d <- th * (In - In0); In + ifelse(d < 0, pmax(d, -0.5 * In), d) }

# Equilibrium mean immunity of a group: N I = (1 - mu) N In - r N If + inflow, with In = e I + b after
# the day's decay and boosts and If its edge value (linear in I, with or without the limiter)
imm_eq <- function(e, b, N, r, mu, th, In0, inflow) {
  # the solution without the limiter, and the mean after the day's decay and boosts
  c1 <- (1 - mu - r * (1 + th)) * N
  I <- (c1 * b + r * th * N * In0 + inflow) / (N - c1 * e)
  In <- e * I + b

  # where the edge value would fall by more than half, the limiter holds it at half: solve those again
  lim <- th * (In - In0) < -0.5 * In
  if (any(lim)) {
    c2 <- (1 - mu - 0.5 * r) * N
    I[lim] <- ((c2 * b + inflow) / (N - c2 * e))[lim]; In <- e * I + b
  }
  list(I = I, In = In, If = edge(In, In0, th))
}

# phi at mean clinical immunity m plus c, or (ica_var) its mean over the model's log-normal with variance v. As the
# model's phi and phi_p.
phi_eff <- function(m, v, c, pars, i) {
  f <- function(x) pars$phi0 * (pars$phi1 + (1 - pars$phi1) / (1 + (x / pars$IC0)^pars$kC))
  if (pars$ica_var == 0) return(f(m + c))

  # the log-normal's squared coefficient of variation and the standard deviation of log ICA; ICA at the
  # nodes, rescaled to the exact mean m; then phi averaged over them
  cv <- ifelse(m > 1e-12, pmax(v, 0) / m^2, 0); ls <- sqrt(log1p(cv))
  Xr <- sapply(pars$zq, function(z) exp(ls * z - ls^2 / 2))
  Xr <- matrix(Xr, length(m))
  Xq <- m * Xr / (drop(Xr %*% pars$wq) + 1e-300)
  drop(f(Xq + c) %*% pars$wq)
}

# Fano factor of the boost renewal process of ICA (or, with ref, frc, u1, of IVA), as the model (h, pT, pf: one age group)
fano_f <- function(h, pT, pf, pars, ref = pars$refC, frc = pars$frcC, u1 = pars$uc) {
  oT <- pT; oP <- 0 * pT; hist <- list(c(oT = list(oT), oP = list(oP)))

  # shares in T and P day by day after a boost (as the model's oTk, oPk)
  for (k in 2:(ref + 2)) {
    nT <- oT * pars$cTT + (1 - oT - oP) * (h * pT + pf); nP <- oP * pars$cPP + oT * pars$cTP
    oT <- nT; oP <- nP; hist[[k]] <- list(oT = oT, oP = oP)
  }

  # at u - 1 days on, between whole days ref and ref + 1; then the mean and variance of the days left in
  # T and P
  a <- hist[[ref + 1]]; b <- hist[[ref + 2]]
  Td <- (1 - frc) * a$oT + frc * b$oT; Pd <- (1 - frc) * a$oP + frc * b$oP
  ER <- Td * (pars$mT_ + pars$mP_) + Pd * pars$mP_
  VR <- Td * (pars$vT_ + pars$vP_ + (pars$mT_ + pars$mP_)^2) + Pd * (pars$vP_ + pars$mP_^2) - ER^2

  # the variance of the gap between boosts over its mean squared; the gap is u - 1 days, the days left in T and P,
  # then a geometric wait at h
  hh <- pmax(h, 1e-8)
  (VR + (1 - hh) / hh^2) / (u1 + ER + 1 / hh)^2
}

# Immunity by state (imm_state): one day of the immunity masses M (rows D, A, U, T, S, P; columns het nodes) of hosts X,
# as the model with every strain detected and full adherence: boost b to the infected (after the decay e), clinical cases
# of source S, A, U (phs rows) carrying rhs times their source's mean
mass_day <- function(M, X, h, phs, rhs, b, e, ft, pf, q) {
  # the uninfected, decayed; then the mass of clinical cases from S and U, from A, of non-clinical
  # infections and of reinfected D hosts (the model's clS, clA, ncz, diz)
  uM <- e * M * (1 - rbind(h, h, h, 0, h, 0))
  clS <- h * (phs[1, ] * (e * rhs[1, ] * M[5, ] + b * X[5, ]) + phs[3, ] * (e * rhs[3, ] * M[3, ] + b * X[3, ]))
  clA <- h * phs[2, ] * (e * rhs[2, ] * M[2, ] + b * X[2, ])
  nc <- h * ((1 - phs[1, ]) * b * X[5, ] + e * (1 - phs[1, ] * rhs[1, ]) * M[5, ] + (1 - phs[2, ]) * b * X[2, ] +
               e * (1 - phs[2, ] * rhs[2, ]) * M[2, ] + (1 - phs[3, ]) * b * X[3, ] + e * (1 - phs[3, ] * rhs[3, ]) * M[3, ])
  di <- h * (e * M[1, ] + b * X[1, ])

  # after the day's transitions, every strain detected; then fevers move D and A to T
  Y <- rbind(uM[1, ] * q$cDD + (1 - ft) * (clS + clA + di),
             uM[2, ] * q$cAA + uM[1, ] * q$cDA + nc,
             uM[3, ] * q$cUU + uM[2, ] * q$cAU + uM[1, ] * q$cDU,
             uM[4, ] * q$cTT + ft * (clS + clA + di),
             uM[5, ] + uM[3, ] * q$cUS + uM[2, ] * q$cAS + uM[1, ] * q$cDS + uM[6, ] * q$cPS + uM[4, ] * q$cTS,
             uM[6, ] * q$cPP + uM[4, ] * q$cTP)
  Y[4, ] <- Y[4, ] + pf * (Y[1, ] + Y[2, ]); Y[1:2, ] <- (1 - pf) * Y[1:2, ]
  Y
}

# Steady masses of one age group: M = (1 - mu) W - r mq ZX mWf + inflow, W = day map of M, mWf each state's edge mean
# (from mWb, the group below's; the model's limiter); prev: the group below's ZX, mW, mWf, mq and r (NULL at the first)
mass_solve <- function(X, ZX, h, phs, rhs, b, e, ft, pf, q, mu, r, mq, th, i, pars, prev) {
  nh <- ncol(X); rp <- function(v) rep(v, 7)   # columns: the constant (M = 0), then unit masses in each state
  U <- cbind(0 * X, do.call(cbind, lapply(1:6, function(k) { Mk <- 0 * X; Mk[k, ] <- 1; Mk })))

  # the day applied to each column; B: the day's map of no mass (the boosts); A: its linear part
  Y <- mass_day(U, X[, rep(seq_len(nh), 7), drop = FALSE], rp(h), phs[, rep(seq_len(nh), 7), drop = FALSE],
                rhs[, rep(seq_len(nh), 7), drop = FALSE], rp(b), e, ft, pf, q)
  B <- Y[, seq_len(nh), drop = FALSE]
  A <- array(Y[, -seq_len(nh)] - B[, rep(seq_len(nh), 6)], c(6, nh, 6))   # A[row, node, column]

  # mass entering from the group below at its edge mean, and the group below's means
  infl <- if (is.null(prev)) 0 * X else prev$r * prev$mq * prev$ZX * prev$mWf
  mWb <- if (is.null(prev)) 0 * X else prev$mW
  lim <- matrix(FALSE, 6, nh)

  # solve with the limiter off, then on wherever an edge mean would fall by more than half, until that settles
  for (pass in 1:3) {
    # M = cc W + d: the share of the day's mass that stays after death and the edge outflow, and the rest of
    # the edge term plus the inflow
    cc <- ifelse(lim, 1 - mu - 0.5 * r * mq, 1 - mu - r * mq * (1 + th))
    d <- ifelse(lim, 0, r * mq * th * ZX * mWb) + infl
    G <- -A * c(cc); for (k in 1:6) G[k, , k] <- 1 + G[k, , k]   # I - diag(cc) A, by node
    M <- solve_batch(G, cc * B + d)

    # the day's masses and state means at the solution
    W <- B; for (k in 1:6) W <- W + A[, , k] * rep(M[k, ], each = 6)
    mW <- W / (ZX + 1e-300)
    lim_new <- th > 0 & th * (mW - mWb) < -0.5 * mW
    if (all(lim_new == lim)) break
    lim <- lim_new
  }

  # with each state's edge mean (mWf) for the next group
  dm <- if (th > 0) mW - mWb else 0 * mW
  list(M = M, W = W, ZX = ZX, mW = mW, mWf = mW + ifelse(dm < 0, pmax(th * dm, -0.5 * mW), th * dm), mq = mq, r = r)
}

# G[row, node, column] x = y[, node] for every node at once, by elimination without pivoting (I - diag(c) A is
# diagonally dominant by column: hosts are conserved and immunity decays)
solve_batch <- function(G, y) {
  n <- dim(G)[1]
  for (k in seq_len(n - 1)) for (r in (k + 1):n) {
    f <- G[r, , k] / G[k, , k]
    G[r, , ] <- G[r, , ] - f * G[k, , ]; y[r, ] <- y[r, ] - f * y[k, ]
  }
  x <- y
  for (k in n:1) { x[k, ] <- y[k, ]; if (k < n) for (j in (k + 1):n) x[k, ] <- x[k, ] - G[k, , j] * x[j, ]; x[k, ] <- x[k, ] / G[k, , k] }
  x
}

# phi by source (S, A, U) at each state's own mean ICA m (3 x nh), with the variance left within states v, and
# rhs = E[X phi] / (mean X E[phi]); as the model's phs and rhs
phi_src <- function(m, v, c, pars, i) {
  f <- function(x) pars$phi0 * (pars$phi1 + (1 - pars$phi1) / (1 + (x / pars$IC0)^pars$kC))

  # without the spread: phi at each source's mean, and no low-immunity ratio
  if (pars$ica_var == 0) return(list(phs = f(m + rep(c, each = 3)), rhs = 1 + 0 * m))
  cv <- c(pmin(rep(v, each = 3) / pmax(m^2, 1e-24), 1e6)); ls <- sqrt(log1p(cv))   # 3 x nh, then nodes on a third axis

  # log-normal ICA at the nodes for each source, rescaled to its exact mean
  z <- rep(pars$zq, each = length(m))
  Xr <- exp(ls * z - ls^2 / 2)
  Xr <- array(Xr, c(3, length(c), pars$n_q)); w <- rep(pars$wq, each = length(m))
  Xq <- c(m) * Xr / c(apply(Xr * w, c(1, 2), sum) + 1e-300)

  # phi at the nodes (weighted), its mean, and the mean of ICA times phi
  fq <- f(Xq + rep(c, each = 3)) * w
  pq <- apply(fq, c(1, 2), sum); xpq <- apply(Xq * fq, c(1, 2), sum)
  list(phs = pq, rhs = xpq / (pmax(m, 1e-12) * pq + 1e-300))
}

# All age groups, six states and immunity, for a given Iv (infectious mosquitoes) and
# maternal immunity ICM0. el0: infectable shares (S, D, A, U) from the previous pass.
equilibrium_sweep <- function(pars, prop, Iv, ICM0, el0, tol) {
  q <- pars; na <- pars$n_age; nh <- pars$n_het; mu <- pars$mu; r <- pars$r_age; th <- pars$th

  # the first value of ft, as the burn-in
  ft <- pars$ft_v[1]
  N <- outer(prop, pars$het_wt)
  births <- sum(mu * N) + r[na] * sum(N[na, ])
  inw <- rbind(births * pars$het_wt, r[-na] * N[-na, , drop = FALSE])

  # chance of at least one infectious bite at this Iv
  pbite <- 1 - exp(-pars$a_k * pars$wb * Iv)

  # results by cell
  IB <- ICA <- ID <- VC <- el <- phi <- matrix(0, na, nh)
  MI <- array(0, c(na, nh, 6, 2)); PHS <- array(0, c(na, nh, 3)); mAID <- matrix(0, na, nh); pm1 <- pm2 <- NULL
  PT <- matrix(0, na, nh); ZXa <- array(0, c(na, nh, 6)); RHS <- array(1, c(na, nh, 3))   # for severe_start()
  nb <- pars$n_nb
  rB <- 1 / (1 + pbite * pars$ub)   # P(boost allowed | bitten)

  # in the daily groups the newborn cohort sets the allowed share, group by group
  cB <- cohort(pars$ub, nh)
  for (i in seq_len(nb)) { rB[i, ] <- cB$allowed(); cB$add(pbite[i, ] * rB[i, ]) }

  # IB's daily boost; then IB group by group, each from the group below's edge value
  bst <- pbite * rB
  for (i in seq_len(na)) {
    im <- imm_eq(pars$eB, bst[i, ], N[i, ], r[i], mu, th[i], if (i > 1) ib$In else 0,
                 if (i > 1) inw[i, ] * ib$If else 0)
    IB[i, ] <- im$I; ib <- im
  }

  # infection chance, then ICA and ID's boost chances (refined below for pT and fevers)
  h <- pars$b0 * (pars$b1 + (1 - pars$b1) / (1 + ((IB + rB) / pars$IB0)^pars$kB)) * pbite
  pbc <- 1 / (1 + h * pars$uc); rD <- 1 / (1 + h * pars$ud)   # P(boost allowed | infected)
  cC <- cohort(pars$uc, nh); cD <- cohort(pars$ud, nh)

  # hosts by state, and the outflow multipliers
  X <- array(0, c(na, nh, 6)); mq <- array(1, c(na, nh, 6))
  for (i in seq_len(na)) {
    # each age group in turn, from the group below's outflow; daily groups take the cohort's boost chances
    if (i <= nb) { pbc[i, ] <- cC$allowed(); rD[i, ] <- cD$allowed() }
    if (i == 1) {
      # newborns enter S
      InX <- rbind(0, 0, 0, 0, births * pars$het_wt, 0); f0 <- NULL
    } else {
      # inflow from the group below: its day's map times its outflow
      InX <- r[i - 1] * (t(mq[i - 1, , ]) * st$ZX)
      f0 <- st$ZX / rep(N[i - 1, ], each = 6)   # shares after the day in the group below

      # the group below's results for the edge values; the if guards only ICA0 (ica exists only without
      # imm_state), and ID0 and VC0 are always kept
      if (pars$imm_state == 0) ICA0 <- ica; ID0 <- id; VC0 <- vc
    }

    # start from the last pass's infectable share, the group below's pT, and first-order outflow
    e <- el0[i, ]; pT <- if (i > 1) pT else 0; m6 <- matrix(1, 6, nh)
    for (outer in 1:40) {   # pT and the outflows; inside, infectable share <-> immunity (secant per node)
      if (i > nb) {   # boosts allowed given an infection, with the window's T share (infections, then fevers)
        pbc[i, ] <- 1 / (1 + h[i, ] * pars$uc * (1 - pT) * (1 - pars$pf[i])^((1 + pars$uc) / 2))
        rD[i, ] <- 1 / (1 + h[i, ] * pars$ud * (1 - pT) * (1 - pars$pf[i])^((1 + pars$ud) / 2))
      }

      # the infectable share e: immunity at e, then the states, until the states' infectable share is e
      res_prev <- NULL
      for (it in 1:30) {
        if (pars$imm_state == 0) {
          ica <- imm_eq(pars$eC, h[i, ] * e * pbc[i, ], N[i, ], r[i], mu, th[i], if (i > 1) ICA0$In else 0,
                        if (i > 1) inw[i, ] * ICA0$If else 0)
          ICA[i, ] <- ica$I
        }
        vc <- if (pars$ica_var == 1)
          imm_eq(pars$eC^2, h[i, ] * e * pbc[i, ] * fano_f(h[i, ], pT, pars$pf[i], pars), N[i, ], r[i], mu, th[i],
                 if (i > 1) VC0$In else 0, if (i > 1) inw[i, ] * VC0$If else 0) else list(I = 0 * e, In = 0 * e, If = 0 * e)
        VC[i, ] <- vc$I
        if (pars$imm_state == 1) {   # phi by source held at the outer iteration's value (masses below)
          # the first group starts phi by source at phi0
          if (!exists("phs_i", inherits = FALSE)) { phs_i <- matrix(pars$phi0, 3, nh); rhs_i <- 1 + 0 * phs_i }
          st <- solve_states(InX, h[i, ], phs_i[1, ], 1 - mu - r[i] * m6, ft, q, pars$pf[i], phs_i)
        } else {
          # phi at the cell's mean ICA and its spread
          phi[i, ] <- phi_eff(ICA[i, ], VC[i, ], ICM0 * pars$icm_f[i] + pbc[i, ], pars, i)
          st <- solve_states(InX, h[i, ], phi[i, ], 1 - mu - r[i] * m6, ft, q, pars$pf[i])
        }

        # the states' infectable share less e, moved by a secant step per node
        res <- colSums(st$X[c(1, 2, 3, 5), , drop = FALSE]) / N[i, ] - e
        if (max(abs(res)) < tol) break
        e_next <- e + res
        if (!is.null(res_prev)) {
          d <- res - res_prev; ok <- abs(d) > 1e-15
          e_next[ok] <- e[ok] - res[ok] * (e[ok] - e_prev[ok]) / d[ok]
        }
        e_prev <- e; res_prev <- res; e <- pmin(pmax(e_next, 0), 1)
      }
      dps <- 0
      if (pars$imm_state == 1) {   # the ICA masses at these states, and phi by source from them
        ms <- mass_solve(st$X, st$ZX, h[i, ], phs_i, rhs_i, pbc[i, ], pars$eC, ft, pars$pf[i], q, mu, r[i], m6, th[i], i, pars, pm1)

        # each state's mean ICA and the cell's; the variance left within states; phi by source and rhs from them
        m <- pmax(ms$M, 0) / (st$X + 1e-300); mc <- colSums(pmax(ms$M, 0)) / N[i, ]
        Vw <- if (pars$ica_var == 1) pmax(VC[i, ] - colSums(st$X * (m - rep(mc, each = 6))^2) / N[i, ], 0) else 0 * mc
        ps <- phi_src(rbind(m[5, ], m[2, ], m[3, ]), Vw, ICM0 * pars$icm_f[i] + pbc[i, ], pars, i)
        dps <- max(abs(ps$phs - phs_i)); phs_i <- ps$phs; rhs_i <- ps$rhs; ICA[i, ] <- mc; phi[i, ] <- phs_i[1, ]
      }

      # mean ICA of the S, A and U hosts (the model's ICAs)
      ICAs <- if (pars$imm_state == 1) (ms$M[2, ] + ms$M[3, ] + ms$M[5, ]) / (st$X[2, ] + st$X[3, ] + st$X[5, ]) else ICA[i, ]

      # share of infections ending in T, with phi at the provisional boost 1 / (1 + h (uC - 1)), as the model's phi_p
      # (all strains detected here)
      ph_p <- phi_eff(pmax(ICAs, 0), VC[i, ], ICM0 * pars$icm_f[i] + 1 / (1 + h[i, ] * pars$uc), pars, i)
      Xs <- st$X
      pT_new <- ft * (ph_p * (Xs[5, ] + Xs[2, ] + Xs[3, ]) + Xs[1, ]) / colSums(Xs[c(1, 2, 3, 5), , drop = FALSE])

      # the outflow multipliers from the shares after the day here and in the group below
      m6_new <- if (i > 1) age_mult(st$ZX / rep(N[i, ], each = 6), f0, th[i]) else m6

      # settled when pT (where it is used), the multipliers and phi by source stop moving
      dch <- max(if (i > nb || pars$ica_var == 1) abs(pT_new - pT) else 0, abs(m6_new - m6), dps)
      pT <- pT_new; m6 <- m6_new
      if (dch < tol) break
    }
    el[i, ] <- e; mq[i, , ] <- t(m6)

    # daily groups: record the cohort's boosts; then ID at the settled infectable share
    if (i <= nb) { cC$add(h[i, ] * e * pbc[i, ]); cD$add(h[i, ] * e * rD[i, ]) }
    id <- imm_eq(pars$eD, h[i, ] * e * rD[i, ], N[i, ], r[i], mu, th[i], if (i > 1) ID0$In else 0,
                 if (i > 1) inw[i, ] * ID0$If else 0)
    ID[i, ] <- id$I
    X[i, , ] <- t(st$X); PT[i, ] <- pT; ZXa[i, , ] <- t(st$ZX)
    if (pars$imm_state == 1) {   # the ICA masses at the converged states, then ID's (no selection, boost rD)
      ms <- mass_solve(st$X, st$ZX, h[i, ], phs_i, rhs_i, pbc[i, ], pars$eC, ft, pars$pf[i], q, mu, r[i], m6, th[i], i, pars, pm1)
      md <- mass_solve(st$X, st$ZX, h[i, ], phs_i, 1 + 0 * rhs_i, rD[i, ], pars$eD, ft, pars$pf[i], q, mu, r[i], m6, th[i], i, pars, pm2)
      pm1 <- ms; pm2 <- md
      MI[i, , , 1] <- t(ms$M); MI[i, , , 2] <- t(md$M); PHS[i, , ] <- t(phs_i); RHS[i, , ] <- t(rhs_i)
      ICA[i, ] <- colSums(ms$M) / N[i, ]; ID[i, ] <- colSums(md$M) / N[i, ]; mAID[i, ] <- pmax(md$M[2, ], 0) / (st$X[2, ] + 1e-300)
    }
  }

  # ICM0: PM times the mean ICA of the 20-21 year olds
  list(X = X, IB = IB, ICA = ICA, ID = ID, VC = VC, el = el, h = h, phi = phi, mq = mq, MI = MI, phs = PHS, mAID = mAID,
       ICM0 = pars$PM * sum(ICA * N * pars$mask20) / sum(N * pars$mask20), pT = PT, ZX = ZXa, rhs = RHS)
}

# Severe immunity at the start. IVA changes nothing else, so it is solved after the sweep, group by group as ICA: the cell
# mean, its variance (boost renewal with refractory uV - 1) and (imm_state) its masses by state, which carry ICA's rhs.
severe_start <- function(pars, prop, sw) {
  na <- pars$n_age; nh <- pars$n_het; mu <- pars$mu; r <- pars$r_age; th <- pars$th
  N <- outer(prop, pars$het_wt)
  births <- sum(mu * N) + r[na] * sum(N[na, ])
  inw <- rbind(births * pars$het_wt, r[-na] * N[-na, , drop = FALSE])

  # results; cV: the newborn cohort for IVA's boosts; pm: the group below's masses
  IVA <- VV <- P0 <- matrix(0, na, nh); MV <- array(0, c(na, nh, 6)); cV <- cohort(pars$uv, nh); pm <- NULL
  for (i in seq_len(na)) {
    h <- sw$h[i, ]; e <- sw$el[i, ]; pT <- sw$pT[i, ]

    # IVA's boost chance: the cohort in the daily groups, else the refractory rule with pT and fevers
    if (i <= pars$n_nb) { rV <- cV$allowed(); cV$add(h * e * rV) } else
      rV <- 1 / (1 + h * pars$uv * (1 - pT) * (1 - pars$pf[i])^((1 + pars$uv) / 2))

    # the cell's mean IVA, and its variance (boosts weighted by the Fano factor)
    iva <- imm_eq(pars$eV, h * e * rV, N[i, ], r[i], mu, th[i], if (i > 1) iva0$In else 0,
                  if (i > 1) inw[i, ] * iva0$If else 0)
    vv <- if (pars$ica_var == 1)
      imm_eq(pars$eV^2, h * e * rV * fano_f(h, pT, pars$pf[i], pars, pars$refV, pars$frcV, pars$uv), N[i, ], r[i], mu, th[i],
             if (i > 1) vv0$In else 0, if (i > 1) inw[i, ] * vv0$If else 0) else list(I = 0 * e, In = 0 * e, If = 0 * e)

    # never-boosted share: leaves at h bv0 (daily groups: at the infectable share), enters at 1 with the newborns
    p0 <- imm_eq(1 - h * pars$bv0[i] * (if (i <= pars$n_nb) e else 1), 0, N[i, ], r[i], mu, th[i], if (i > 1) p00$In else 0,
                 if (i > 1) inw[i, ] * p00$If else inw[1, ])
    IVA[i, ] <- iva$I; VV[i, ] <- vv$I; P0[i, ] <- p0$I; iva0 <- iva; vv0 <- vv; p00 <- p0
    if (pars$imm_state == 1) {
      # IVA masses by state, carrying ICA's rhs; the cell mean from them
      pm <- mass_solve(t(sw$X[i, , ]), t(sw$ZX[i, , ]), h, t(sw$phs[i, , ]), t(sw$rhs[i, , ]), rV, pars$eV, pars$ft_v[1],
                       pars$pf[i], pars, mu, r[i], t(sw$mq[i, , ]), th[i], i, pars, pm)
      MV[i, , ] <- t(pm$M); IVA[i, ] <- colSums(pm$M) / N[i, ]
    }
  }
  list(IVA = IVA, VV = VV, MV = MV, P0 = P0)
}

# infectious reservoir (every infected host carries strains)
reservoir <- function(pars, sw) {
  # A hosts' detection and infectiousness
  qdet <- pars$d1 + (1 - pars$d1) / (1 + pars$fd * ((if (pars$imm_state == 1) sw$mAID else sw$ID) / pars$ID0)^pars$kD)
  cA <- pars$cU + (pars$cD - pars$cU) * qdet^pars$g1
  pos <- sw$X[, , 1:4]

  # each state's infectiousness, weighted by biting rate and the chance of surviving the look-back
  sum(pars$wr * pars$ps_res * (pars$cD * pos[, , 1] + cA * pos[, , 2] + pars$cU * pos[, , 3] + pars$cT * pos[, , 4]))
}

# Strain-count totals in every age group for the states of a sweep.
strain_pass <- function(pars, sw, tol) {
  K <- pars$K; nl <- K; na <- pars$n_age; nh <- pars$n_het

  # levels and pooled strains by cell, and the pooled mean counts (starting at K + 1)
  Q <- array(0, c(na, nh, 4 * (nl + 1))); nbar <- array(K + 1, c(na, 4, nh))
  rows <- function(i) t(sw$mq[i, , rep(1:4, each = nl + 1)])   # outflow multipliers by row (D, A, U, T)
  for (i in seq_len(na)) {
    # inflow from the group below
    Inq <- if (i == 1) matrix(0, 4 * (nl + 1), nh) else pars$r_age[i - 1] * (rows(i - 1) * ss$Zq)
    nb0 <- if (i == 1) nbar[i, , ] else ss$nbar   # start from the previous group's tail means

    # this group's steady strain totals
    ss <- solve_strains(Inq, sw$h[i, ] * sw$X[i, , 5], sw$h[i, ], sw$phi[i, ], 1 - pars$mu - pars$r_age[i] * rows(i),
                        pars$ft_v[1], pars, K, pars$ln, pars$mu_s, nb0, tol, pars$pf[i],
                        if (pars$imm_state == 1) t(sw$phs[i, , ]) else NULL)
    nbar[i, , ] <- ss$nbar
    Q[i, , ] <- t(ss$q)
  }
  list(Q = Q, nbar = nbar)
}

# Equilibrium start state as model initial-condition parameters
equilibrium_start <- function(pars, prop, p_del) {
  na <- pars$n_age; nh <- pars$n_het; K <- pars$K; nl <- K
  pars$pf <- pars$pf * pars$ft_v[1]   # below, pf is the daily chance a fever moves a D or A host to T: treatment sought (ft)

  # infectious mosquitoes at steady state for a reservoir Rtot
  Iv_out <- function(Rtot) {
    foi <- pars$a_k * Rtot
    pars$surv0 * foi * pars$mv0 / (foi + pars$mu0)
  }

  # start with everyone infectable and no maternal immunity
  el <- matrix(1, na, nh); ICM0 <- 0
  x <- log(0.006762714 * max(pars$mv0 - 0.5143586, 0.01) / 0.4463357)   # the IBM's starting Iv

  # the secant's first slope, and the inner tolerance, which tightens as the outer error falls
  slope <- -1; x_prev <- NULL; tol <- 1e-4
  for (it in 1:60) {   # secant on log Iv, with the other unknowns updated alongside
    # a sweep at this Iv, the reservoir it gives, the error in log Iv, and how far maternal immunity moved
    sw <- equilibrium_sweep(pars, prop, exp(x), ICM0, el, tol)
    Rtot <- reservoir(pars, sw)
    Fx <- log(max(Iv_out(Rtot), 1e-300)) - x
    moved <- abs(sw$ICM0 / max(ICM0, 1) - 1)
    el <- sw$el; ICM0 <- sw$ICM0

    # done when Iv and maternal immunity have settled at the tightest inner tolerance
    if (abs(Fx) < 1e-8 && moved < 1e-8 && tol <= 1e-9) break
    if (!is.null(x_prev) && abs(x - x_prev) > 1e-5) slope <- (Fx - F_prev) / (x - x_prev)
    x_prev <- x; F_prev <- Fx
    x <- x - Fx / slope
    tol <- max(1e-9, min(tol, 1e-2 * abs(Fx), 1e-2 * moved))   # inner tolerances follow the outer error
  }
  if (it == 60) warning("equilibrium start did not converge (log Iv error ", signif(Fx, 2), ")")

  # severe immunity, from the settled sweep
  sv <- severe_start(pars, prop, sw)

  ## strain classes: each strain deleted independently with probability p_del
  Q <- strain_pass(pars, sw, 1e-10)$Q; p <- p_del
  a0 <- b0 <- bD0 <- array(0, c(na, nh, nl, 4)); An0 <- Bn0 <- array(0, c(na, nh, 4))
  for (l in 1:4) {
    # hosts at each level of state l; at n strains all are deleted with chance p^n (a), else b, whose
    # deleted strains total n (p - p^n)
    tot <- Q[, , (l - 1) * (nl + 1) + 1:nl, drop = FALSE]
    for (n in 1:(K - 1)) {
      a0[, , n, l] <- tot[, , n] * p^n
      b0[, , n, l] <- tot[, , n] * (1 - p^n)
      bD0[, , n, l] <- tot[, , n] * n * (p - p^n)
    }

    # pooled hosts and strains
    tm <- tot[, , nl]; ts <- Q[, , l * (nl + 1)]
    if (pars$tail_nb == 0) {
      # geometric pooled counts: the a hosts (p^n of those at n) and their strains, summed in closed form
      pk <- 1 / (pmax(ts / pmax(tm, 1e-300), K) - K + 1); r <- (1 - pk) * p
      aT <- tm * pk * p^K / (1 - r)
      An0[, , l] <- tm * pk * p^K * (K / (1 - r) + r / (1 - r)^2)
    } else {   # negative binomial tail of size rs: sums of p^n and n p^n over its counts
      rs <- pars$tail_r[l]; x <- pmax(ts / pmax(tm, 1e-300), K) - K
      pk <- exp(-rs * log1p(x / rs)); t <- x / (x + rs) * p
      aT <- tm * pk * p^K * (1 - t)^-rs
      An0[, , l] <- tm * pk * p^K * (K * (1 - t)^-rs + rs * t * (1 - t)^(-rs - 1))
    }

    # b: the rest; b's deleted strains: p of all the pooled strains, less a's
    a0[, , nl, l] <- aT; b0[, , nl, l] <- tm - aT
    Bn0[, , l] <- ts - An0[, , l]; bD0[, , nl, l] <- p * ts - An0[, , l]
  }

  # each cell to its exact population: with second-order ageing the cell totals hold only to the
  # solver's tolerance
  S0 <- sw$X[, , 5]; P0 <- sw$X[, , 6]
  k <- outer(prop, pars$het_wt) / (S0 + P0 + apply(a0 + b0, c(1, 2), sum))
  S0 <- S0 * k; P0 <- P0 * k; a0 <- a0 * c(k); b0 <- b0 * c(k); bD0 <- bD0 * c(k); An0 <- An0 * c(k); Bn0 <- Bn0 * c(k)

  # mosquitoes at steady state
  foi <- pars$a_k * Rtot; Sv0 <- pars$mv0 * pars$mu0 / (foi + pars$mu0); inc0 <- foi * Sv0

  # immunity by state: the sweep's masses (imm_state), else each state at its cell's mean
  cnt <- array(c(apply(a0[, , , 1:4, drop = FALSE] + b0[, , , 1:4, drop = FALSE], c(1, 2, 4), sum), S0, P0), c(na, nh, 6))
  MI_0 <- if (pars$imm_state == 1) array(c(sw$MI, sv$MV), c(na, nh, 6, 3)) * c(k) else
    array(c(cnt * c(sw$ICA), cnt * c(sw$ID), cnt * c(sv$IVA)), c(na, nh, 6, 3))

  # the start state under the model's initial-condition names; the deleted reservoir is p of the total
  list(S0 = S0, P0 = P0, IB_0 = sw$IB, ICA_0 = sw$ICA, ID_0 = sw$ID, VC_0 = sw$VC, IVA_0 = sv$IVA, VV_0 = sv$VV, p0_0 = sv$P0, MI_0 = MI_0,
       a0 = a0, b0_ = b0, bD0 = bD0, An0 = An0, Bn0 = Bn0,
       Sv0 = Sv0, Ev0 = inc0 * (1 - pars$surv0) / pars$mu0, Iv0 = inc0 * pars$surv0 / pars$mu0,
       inc0 = inc0, rt0 = Rtot, rd0 = p * Rtot)
}
