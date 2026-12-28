

# X <- rnorm(n, mean = 0, sd = sigma_x)
# Xm <- cbind(rep(1,n), X)
# Sxx <- var(X)
# e <- rnorm(n, 0, sigma_e)
# Y <- rep(beta0,n) + beta1 * X + e


freqint <- function(X,Y, beta,  alpha= 0.05, j = 2) {
    n <- nrow(X)
    Sxx <- sum((X[,2]- mean(X[,2]))^2)
    decomp <- qr(X)
    bh <- qr.coef(decomp, Y)
    SSE <- sum(qr.resid(decomp, Y)^2)
    sigma <- sqrt(SSE/(n-2))
    tcrit <- qt( (alpha/2), n-2)
    covered <- 0
    moe <- -tcrit * sigma / sqrt(Sxx)
    ci <- bh[j] + c(-1,1) * moe
    if((beta[j] >= ci[1]) && (beta[j] <= ci[2])) covered <- 1
    return(list(covered= covered, moe = moe, mean = bh[j]))
}

nbayesint <- function( X, Y, beta_true, mu0, L0, a0, b0, alpha= 0.05, j =2) {

n <- nrow(X)
# L0 <- solve(M0) # Note L0 is inverse of M0
M_n <- solve( crossprod(X,X) + L0)
mu_n <- M_n %*% (L0 %*% mu0 + crossprod(X,Y) )
a_n <- a0 + n/2
b_n <- b0 + drop(( crossprod(Y,Y)+ crossprod(mu0, L0 %*% mu0)- crossprod(mu_n, solve(M_n) %*% mu_n))/2)

tcrit <- qt(1-(alpha/2) , 2*a_n)
covered <- 0
moe <- tcrit * sqrt(b_n / a_n * M_n[j,j])
if((beta_true[j] >= mu_n[j] - moe) && (beta_true[j] <= mu_n[j] + moe)) covered <- 1
return(list(covered = covered, moe = moe, mean = mu_n[j]))
}






set.seed(5400)


freq <- list()
nip <- list()
ips <- list()
ipl <- list()
mip <- list()

alp <- 0.05

n <- 50
m <- 20000
sigma_e <- 1
sigma_x <- 2
sigma_beta_small <- 0.01
sigma_beta_large <- 5


beta <- c(3, 5)
betaprior <- c(3,5)

L0s <- diag(1/sigma_beta_small, nrow = 2, ncol = 2)
L0l <- diag(1/sigma_beta_large, nrow = 2, ncol = 2)
L0nip <- matrix(0, nrow=2, ncol=2)


for(i in 1:m) {

X <- rnorm(n, mean = 0, sd = sigma_x)
Xm <- cbind(rep(1,n), X)
e <- rnorm(n, 0, sigma_e)
Y <- Xm %*% beta + e

freq[[i]] <- freqint(Xm, Y, beta, alpha = alp, j = 2)
nip[[i]] <- nbayesint(Xm, Y, beta, c(0,0), L0nip, a0 = -1, b0 = 0, alpha = alp, j =2)
ips[[i]] <- nbayesint(Xm, Y, beta, beta, L0s, a0 = -1, b0 = 0, alpha = alp, j = 2)
ipl[[i]] <- nbayesint(Xm, Y, beta, beta , L0l, a0 = -1, b0 = 0, alpha = alp, j = 2)
mip[[i]] <- nbayesint(Xm, Y, beta,  beta +sigma_beta_large , L0l, a0 = -1, b0=0, alpha = alp, j = 2)

}

data_get <- function(li, label) {
  data.frame(
    method   = label,
    coverage = mean(sapply(li, `[[`, 1)),
    mean_moe = mean(sapply(li, `[[`, 2))
  )
}

results <- rbind(
  data_get(freq,  "Frequentist"),
  data_get(nip,  "Bayes, noninformative"),
  data_get(ips,  "Bayes, informative (small sd)"),
  data_get(ipl, "Bayes, informative (large sd)"),
  data_get(mip, "Bayes, informative (non-centered prior, large sd)")
)

results$coverage <- round(results$coverage, 3)
results$mean_moe <- round(results$mean_moe, 3)
print(results, row.names = FALSE)


set.seed(5200)
amts <- seq(-50,50,4)
biases_5 <- rep(0, length(amts))
means <- rep(0, length(amts))
moe_5 <- rep(0, length(amts))
m <- 1000
n <- 5

for (i in seq_along(amts)){
  for(j in 1:m) {
  X <- rnorm(n, mean = 0, sd = sigma_x)
  Xm <- cbind(rep(1,n), X)
  e <- rnorm(n, 0, sigma_e)
  Y <- Xm %*% beta + e
  res <- nbayesint(Xm, Y, beta,  beta +amts[i], L0l, a0 = -1, b0=0, alpha = alp, j = 2)
  means[j] <- as.numeric(res[3])
  moe[j] <- as.numeric(res[2])
  }
  biases_5[i] <- mean(means) - beta[2]
  moe_5[i] <- mean(moe)
}


set.seed(5200)
amts <- seq(-50,50,4)
biases_50 <- rep(0, length(amts))
means <- rep(0, length(amts))
moe_50 <- rep(0, length(amts))
m <- 1000
n <- 50

for (i in seq_along(amts)){
  for(j in 1:m) {
  X <- rnorm(n, mean = 0, sd = sigma_x)
  Xm <- cbind(rep(1,n), X)
  e <- rnorm(n, 0, sigma_e)
  Y <- Xm %*% beta + e
  res <- nbayesint(Xm, Y, beta,  beta +amts[i], L0l, a0 = -1, b0=0, alpha = alp, j = 2)
  means[j] <- as.numeric(res[3])
  moe[j] <- as.numeric(res[2])
  }
  biases_50[i] <- mean(means) - beta[2]
  moe_50[i] <- mean(moe)
}

library(ggplot2)

df <- data.frame(
  amts = rep(amts, 2),
  bias = c(biases_5, biases_50),
  n    = factor(rep(c(5, 50), each = length(amts)),
                levels = c(5, 50), labels = c("n = 5", "n = 50"))
)

p <- ggplot(df, aes(amts, bias, color = n, shape = n)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_line() +
  geom_point(size = 2) +
  labs(title = "Biases vs Bias in prior",
       x = "Bias in prior", y = "Bias",
       color = NULL, shape = NULL) +
  theme_minimal()
  
ggsave("biases_plot.pdf", plot = p, width = 6, height = 4)

df2 <- data.frame(
  amts = rep(amts, 2),
  moes = c(moe_5, moe_50),
  n    = factor(rep(c(5, 50), each = length(amts)),
                levels = c(5, 50), labels = c("n = 5", "n = 50"))
)

p2 <- ggplot(df2, aes(amts, moes, color = n, shape = n)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_line() +
  geom_point(size = 2) +
  labs(title = "MOE vs Bias in prior",
       x = "Bias in prior", y = "MOE",
       color = NULL, shape = NULL) +
  theme_minimal()
  
ggsave("Project/moe_plot.pdf", plot = p2, width = 6, height = 4)

