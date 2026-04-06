################################################################################
############################ ACTL3301 ASSIGNMENT ###############################
########################## By Yi Yao Wang z5478775 #############################
#### Libraries
install.packages("quantmod")
install.packages("tidyverse")
install.packages("VineCopula")
library(quantmod)
library(tidyverse)
library(VineCopula)
library(ggplot2)

#### Setup
RNGversion("4.3.0")
set.seed(2025)
n <- 10000 
alpha <- c(0.95, 0.99, 0.995)

start_date <- as.Date("2010-01-01")
end_date <- as.Date("2025-06-01")
tickers <- c("NVDA", "AMD")
getSymbols(tickers, src = "yahoo", from = start_date, to = end_date, auto.assign = TRUE)
Adj_NVDA <- Ad(NVDA)
Adj_AMD <- Ad(AMD)
X1 <- (log(Adj_NVDA) - log(lag(Adj_NVDA, 1)))[-1]
X1 <- coredata(X1)
X2 <- (log(Adj_AMD) - log(lag(Adj_AMD, 1)))[-1]
X2 <- coredata(X2)

L1 <- 1 - exp(X1)
L2 <- 1 - exp(X2)

############################# DEFINED FUNCTIONS ################################
VaR <- function(loss, prob) {
  return(quantile(loss, probs = prob, type = 1))
}

ES <- function(VaR, losses) {
  return(sapply(VaR, function(q) mean(losses[losses >= q])))
}

#################################### Q1 ########################################
VaR_L1 <- VaR(L1, alpha)
VaR_L2 <- VaR(L2, alpha)
VaR_L1
VaR_L2

ES_L1 <- ES(VaR_L1, L1)
ES_L2 <- ES(VaR_L2, L2)
ES_L1
ES_L2

#################################### Q2 ########################################
U1 <- rank(X1) / (length(X1) + 1)
U2 <- rank(X2) / (length(X2) + 1)
U1_indep <- sample(rank(X1) / (length(X1) + 1), size = n, replace = TRUE)
U2_indep <- sample(rank(X2) / (length(X2) + 1), size = n, replace = TRUE)

X1_indep <- quantile(X1, probs = U1_indep, type = 1)
X2_indep <- quantile(X2, probs = U2_indep, type = 1)

L1_indep <- 1 - exp(X1_indep)
L2_indep <- 1 - exp(X2_indep)

L_indep <- 0.5 * (L1_indep + L2_indep)

VaR_indep <- VaR(L_indep, alpha)
ES_indep <- ES(VaR_indep, L_indep)
VaR_indep
ES_indep

#################################### Q3 ########################################
n <- length(X1)
num_concordant_pairs <- 0
num_discordant_pairs <- 0

for (i in 1:(n - 1)) {
  for (j in (i + 1):n) {
    x_diff <- X1[i] - X1[j]
    y_diff <- X2[i] - X2[j]
    
    if ((x_diff * y_diff) > 0) {
      # If concordant, add 1 to concordant counter
      num_concordant_pairs <- num_concordant_pairs + 1
    } 
    
    if ((x_diff * y_diff) < 0) {
      # If discordant, add 1 discordant counter
      num_discordant_pairs <- num_discordant_pairs + 1
    }
  }
}

kendalls_tau <- (num_concordant_pairs - num_discordant_pairs) / (0.5 * n * (n - 1))
kendalls_tau

u1 <- rank(L1) / (length(L1) + 1)
u2 <- rank(L2) / (length(L2) + 1)

spearmans_rho <- cor(u1, u2)
spearmans_rho

##################################### Q4 #######################################
rho_estimate <- cor(X1, X2, method = "pearson")

# Covariance matrix
Sigma <- matrix(c(1, rho_estimate, 
                  rho_estimate, 1), nrow = 2, ncol = 2)

# Simulating standard normal variables
Z <- matrix(rnorm(2 * n), ncol = 2)
A <- chol(Sigma)
Z_gauss <- Z %*% A

U1_gauss <- pnorm(Z_gauss[, 1])
U2_gauss <- pnorm(Z_gauss[, 2])

plot(U1_gauss, U2_gauss, main = "Simulated Samples of (U1, U2) from Gaussian Copula",
     xlab = "U1", ylab = "U2", pch = 19, cex = 0.3, col = "blue")

X1_gauss <- quantile(X1, probs = U1_gauss, type = 1)
X2_gauss <- quantile(X2, probs = U2_gauss, type = 1)

L_gauss <- 0.5 * ((1 - exp(X1_gauss)) + (1 - exp(X2_gauss)))
VaR_L_gauss <- VaR(L_gauss, alpha)
ES_L_gauss <- ES(VaR_L_gauss, L_gauss) 

VaR_L_gauss
ES_L_gauss

##################################### Q5 #######################################
nu_vals <- c(3, 10, 10000)
U1_t_list <- list()
U2_t_list <- list()

i <- 1
# Loop through each nu
for (nu in nu_vals) {
  # Simulate W using reciprocal of gamma
  G <- rgamma(n, shape = nu/2, rate = nu/2)
  W <- 1 / G
  
  Z_new <- matrix(rnorm(2 * n), ncol = 2)
  Z_t <- Z_new %*% A * sqrt(W)
  
  U1_t <- pt(Z_t[, 1], df = nu)
  U2_t <- pt(Z_t[, 2], df = nu)
  
  U1_t_list[[i]] <- U1_t
  U2_t_list[[i]] <- U2_t
  
  i <- i + 1
  
  plot(U1_t, U2_t, main = paste("Simulated Samples of (U1, U2) from t-copula (nu =", nu, ")"),
       xlab = "U1", ylab = "U2", pch = 19, cex = 0.3, col = "blue")
  
  X1_t <- quantile(X1, probs = U1_t, type = 1)
  X2_t <- quantile(X2, probs = U2_t, type = 1)

  L_t <- 0.5 * ((1 - exp(X1_t)) + (1 - exp(X2_t)))
  
  VaR_t <- VaR(L_t, alpha)
  ES_t <- ES(VaR_t, L_t)
  
  print(paste("nu =", nu))
  print(VaR_t)
  print(ES_t)
}

#################################### Q6 ########################################
U <- runif(n)

# Co-monotonic copula
U1_co <- U
U2_co <- U

# Countermonotonic copula
U1_ct <- U
U2_ct <- 1 - U

X1_t_co <- quantile(X1, probs = U1_co)
X2_t_co <- quantile(X2, probs = U2_co)

X1_t_ct <- quantile(X1, probs = U1_ct)
X2_t_ct <- quantile(X2, probs = U2_ct)

L_co <- 0.5 * ((1 - exp(X1_t_co)) + (1 - exp(X2_t_co)))
L_ct <- 0.5 * ((1 - exp(X1_t_ct)) + (1 - exp(X2_t_ct)))

VaR_co <- VaR(L_co, alpha)
ES_co <- ES(VaR_co, L_co)
VaR_co
ES_co

VaR_ct <- VaR(L_ct, alpha)
ES_ct <- ES(VaR_ct, L_ct)
VaR_ct
ES_ct

################################### Q7 #########################################
L_empirical <- 0.5 * ((1 - exp(X1)) + (1 - exp(X2)))

VaR_empirical <- VaR(L_empirical, alpha)
ES_empirical <- ES(VaR_empirical, L_empirical)
VaR_empirical
ES_empirical

est_tail_dep <- function(U1, U2, alpha) {
  sapply(alpha, function(a) {
    numerator <- sum(U1 > a & U2 > a)
    denominator <- sum(U2 > a)
    return(numerator / denominator)
  })
}

tail_empirical <- est_tail_dep(U1, U2, alpha)
tail_gaussian <- est_tail_dep(U1_gauss, U2_gauss, alpha)
tail_t3 <- est_tail_dep(U1_t_list[[1]], U2_t_list[[1]], alpha)
tail_t10 <- est_tail_dep(U1_t_list[[2]], U2_t_list[[2]], alpha)
tail_t10000 <- est_tail_dep(U1_t_list[[3]], U2_t_list[[3]], alpha)
tail_co <- est_tail_dep(U1_co, U2_co, alpha)
tail_ct <- est_tail_dep(U1_ct, U2_ct, alpha)
tail_indep <- est_tail_dep(runif(n), runif(n), alpha)

table <- data.frame(
  Alpha = alpha,
  Empirical = tail_empirical,
  Gaussian = tail_gaussian,
  t_nu_3 = tail_t3,
  t_nu_10 = tail_t10,
  t_nu_10000 = tail_t10000,
  Comonotonic = tail_co,
  Countermonotonic = tail_ct,
  Independent = tail_indep
)

print(table)

################################## Q8 ##########################################
## Part A
best_cop <- BiCopSelect(U1, U2)
best_cop

## Part B
theta <- best_cop$par
delta <- best_cop$par2

lambda_L <- 2 - 2^(1/delta)
lambda_U <- 2^(-1/(delta * theta))
lambda_L
lambda_U
  
bicopsim <- BiCopSim(n, family = best_cop$family, par = best_cop$par, par2 = best_cop$par2)
U1_bicopsim <- bicopsim[,1]
U2_bicopsim <- bicopsim[,2]

plot(U1_bicopsim, U2_bicopsim,
     main = paste("Archimedean Copula Simulation (", best_cop$familyname, ")"),
     xlab = "U1", ylab = "U2",
     pch = 19, cex = 0.3, col = "blue")

## Part C
X1_bicop <- quantile(X1, probs = U1_bicopsim, type = 1)
X2_bicop <- quantile(X2, probs = U2_bicopsim, type = 1)
L1_bicop <- 1 - exp(X1_bicop)
L2_bicop <- 1 - exp(X2_bicop)

df_uncond_only <- data.frame(Loss = L1_bicop, Type = "Unconditional L1")
ggplot(df_uncond_only, aes(x = Loss, fill = Type)) +
  geom_histogram(bins = 100) +
  ggtitle("Histogram of Unconditional L1 Losses") +
  theme_minimal() +
  xlab("Loss") +
  ylab("Frequency") +
  theme(legend.position = "none")

for (level in alpha) {
  thres <- quantile(L2_bicop, probs = level, type = 1)
  cond_L1 <- L1_bicop[L2_bicop > thres]
  
  df_cond <- data.frame(Loss = cond_L1, Type = paste0("Conditional L1 | L2 > VaR", level))
  
  plot <- ggplot(df_cond, aes(x = Loss, fill = Type)) +
    geom_histogram(bins = 100) +
    ggtitle(paste("Histogram of Conditional L1 | L2 > VaR", level)) +
    theme_minimal() +
    xlab("Loss") +
    ylab("Frequency") +
    theme(legend.position = "none")
  
  print(plot)
}

##################################### Q9 #######################################
weights <- seq(0, 1, by = 0.001)

port_l <- sapply(weights, function(w) {
  w * L1_bicop + (1 - w) * L2_bicop
})

# Observe behavior at just a <- 0.99 conf level
a <- 0.99

VaR_w <- apply(port_l, 2, function(L) VaR(L, a))
ES_w <- sapply(1:length(weights), function(i) ES(VaR_w[i], port_l[, i]))

# Tail-minimising 
opt_tail <- weights[which.min(ES_w)]  
opt_tail

# Risk-minimising
std_risk <- apply(port_l, 2, sd)
opt_risk <- weights[which.min(std_risk)]  # Optimal weight for SD minimisation
opt_risk


