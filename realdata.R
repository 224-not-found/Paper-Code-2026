packages <- c("MASS", "stats", "tictoc", 
              "parallel", "Rcpp",  
              "RcppArmadillo", "nloptr")

new_packages <- packages[!(packages %in% installed.packages()[,"Package"])]

if(length(new_packages)) install.packages(new_packages)
invisible(lapply(packages, require, character.only = TRUE))
master_cache_dir <- tempdir()
sourceCpp("RcppFunction/Update_B_L.cpp")
sourceCpp("RcppFunction/Wlikehood.cpp")
sourceCpp("RcppFunction/Update_A_r.cpp")

Y<-  read.csv("Realdata/Y.csv")
Y<- as.matrix(Y)
colnames(Y)<-NULL

V<- read.csv("Realdata/V.csv")
V<- as.matrix(V)
colnames(V)<-NULL

cov_matrix <- read.csv("Realdata/Covariate.csv")
cov_matrix<- as.matrix(cov_matrix)
colnames(cov_matrix)<-NULL

cov_ncol<-ncol(cov_matrix)
cov_nrow<-nrow(cov_matrix)

K_y<-3
K_v<-3
M_y<-max(Y)+1
M_v<-max(V)+1
n<-nrow(Y)
J_y<-ncol(Y)
J_v<-ncol(V)
base_seed <- 224
#base_seed <- 438
set.seed(base_seed)


compute_unpenalized_LL_Y <- function(Y, A, B, M_y) {
  J_y <- ncol(Y)
  # 固定阈值：-Inf, 0, 1, ..., M_y-2, Inf
  thres_y <- c(-Inf, seq(0, M_y - 2, by = 1), Inf)
  A_1 <- cbind(1, A)
  
  total_ll <- 0
  for (j in 1:J_y) {
    y_j <- Y[, j]
    beta_j <- B[j, ]
    theta_ac_beta <- A_1 %*% beta_j
    
    # 计算观测到具体类别的概率
    prob <- pnorm(thres_y[y_j + 2] - theta_ac_beta) - pnorm(thres_y[y_j + 1] - theta_ac_beta)
    prob[prob < 1e-16] <- 1e-16 # 极小值保护，防止 log(0) 报错
    
    total_ll <- total_ll + sum(log(prob))
  }
  return(total_ll)
}


compute_unpenalized_LL_V <- function(V, r, L, M_v) {
  J_v <- ncol(V)
  # 固定阈值：-Inf, 0, 1, ..., M_v-2, Inf
  thres_v <- c(-Inf, seq(0, M_v - 2, by = 1), Inf)
  r_1 <- cbind(1, r)
  
  total_ll <- 0
  for (j in 1:J_v) {
    v_j <- V[, j]
    lambda_j <- L[j, ]
    theta_r_lambda <- r_1 %*% lambda_j
    
    # 计算观测到具体类别的概率
    prob <- pnorm(thres_v[v_j + 2] - theta_r_lambda) - pnorm(thres_v[v_j + 1] - theta_r_lambda)
    prob[prob < 1e-16] <- 1e-16
    
    total_ll <- total_ll + sum(log(prob))
  }
  return(total_ll)
}
compute_LL_struc <- function(A, X, phi, w, A_star) {
  n_v <- nrow(A)
  K_y <- ncol(A)
  total_ll <- 0
  # 将 A_valid 转换为 0 到 (2^K_y - 1) 的十进制数值形式，方便索引
  A_num <- A %*% (2^seq(K_y-1, 0, -1))
  for (i in 1:n_v) {
    # 计算当前被试 i 的分母项 (归一化常数) 和各类别分子
    D_diag <- exp(phi + t(w) %*% X[i, ])
    # 解方程得出各类别的概率 tau (参考你之前生成真实数据时的逻辑)
    tau <- solve(A_star + diag(as.numeric(D_diag), 2^K_y-1, 2^K_y-1), rep(1, 2^K_y-1))
    tau_full <- c(1 - sum(tau), tau) # 补全第 0 类的概率
    tau_full<-rev(tau_full)
    prob_A <- tau_full[A_num[i] + 1]
    # 极小值保护，防止 log(0)
    prob_A <- max(prob_A, 1e-16) 
    total_ll <- total_ll + log(prob_A)
  }
  
  return(total_ll)
}

update_params_nloptr <- function(params_init, A_star, A, X, K_y) {
  eval_f_nloptr <- function(p, A_star, A, X, K_y) {
    val <- log_likelihood_wAndPhi_rcpp_optimized(
      params = p, A_star = A_star, A = A, X = X, K_y = K_y
    )
    grad <- get_gradient_only(
      params = p, A_star = A_star, A = A, X = X, K_y = K_y
    )
    return(list("objective" = val, "gradient" = grad))
  }
  n_phi_num <- 2^K_y - 1
  d <- ncol(X) 
  total_params <- n_phi_num + d
  lower_bounds <- rep(-6, total_params)
  upper_bounds <- rep(6, total_params)
  
  dynamic_popsize <- max(20, total_params * 2)
  
  opts <- list(
    "algorithm" = "NLOPT_GD_MLSL_LDS",
    "popsize" = dynamic_popsize, 
    "ftol_rel" = 1.0e-7,
    "local_opts" = list(
      "algorithm" = "NLOPT_LD_LBFGS",
      "xtol_rel"  = 1.0e-6,  
      "ftol_rel"  = 1.0e-7
    ),
    "maxeval" = 5000, 
    "print_level" = 0
  )
  
  fit <- nloptr(
    x0 = params_init,
    eval_f = eval_f_nloptr,
    lb = lower_bounds,
    ub = upper_bounds,
    opts = opts,
    A_star = A_star, 
    A = as.matrix(A),
    X = as.matrix(X), 
    K_y = K_y
  )
  
  return(fit$solution)
}



A_a<-matrix(0,2^K_y,K_y)
for (c in 0:(2^K_y-1)) {
  A_a[c+1,]<-rev(as.integer(intToBits(c)[1:K_y]))
}
A_c<-cbind(1,A_a)

one_vectory2<-rep(1,2^K_y-1)

r_l<-matrix(0,2^K_v,K_v)
for (l in 0:(2^K_v-1)) {
  r_l[l+1,]<-rev(as.integer(intToBits(l)[1:K_v]))
}
r_c<-cbind(1,r_l)


A<- matrix(sample(c(0,1),n*K_y,replace = TRUE,prob = c(0.5,0.5)), nrow = n, ncol = K_y)

r<- matrix(sample(c(0,1),n*K_v,replace = TRUE,prob = c(0.5,0.5)), nrow = n, ncol = K_v)


anchor_ratio <- 0.15
B <- matrix(0, nrow = J_y, ncol = K_y + 1)
B[, 1] <- rnorm(J_y, 0, 0.5)

n_strong_y <- max(3, floor((J_y * anchor_ratio) / K_y))
total_anchor_y <- n_strong_y * K_y  # 强初值题目总数

for (k in 1:K_y) {
  
  anchor_idx <- seq(k, by = K_y, length.out = n_strong_y)
  B[anchor_idx, k+1] <- runif(n_strong_y, 1.5, 2.0)
}

if (J_y > total_anchor_y) {
  num_complex_items_y <- J_y - total_anchor_y
  B[(total_anchor_y + 1):J_y, 2:(K_y+1)] <- runif(num_complex_items_y * K_y, 0.3, 1.0)
}

L <- matrix(0, nrow = J_v, ncol = K_v + 1)
L[, 1] <- rnorm(J_v, 0, 0.5)  # 截距


n_strong_v <- max(3, floor((J_v * anchor_ratio) / K_v))
total_anchor_v <- n_strong_v * K_v

for (k in 1:K_v) {
  anchor_idx <- seq(k, by = K_v, length.out = n_strong_v)
  L[anchor_idx, k+1] <- runif(n_strong_v, 1.5, 2.0)
}

if (J_v > total_anchor_v) {
  num_complex_items_v <- J_v - total_anchor_v
  L[(total_anchor_v + 1):J_v, 2:(K_v+1)] <- runif(num_complex_items_v * K_v, 0.3, 1.0)
}

Q1 <- (B[, -1] > 0.01) * 1
Q2 <- (L[, -1] > 0.01) * 1


C<-20
iter<-100

A_ave <- matrix(0, nrow = nrow(Y), ncol = ncol(A))
r_ave <- matrix(0, nrow = nrow(V), ncol = ncol(r))
current_rho <- 2

for (h in 1:iter) {
  B_old <- B
  theta_a_B<-A_c %*% t(B)
  res_A_1 <- update_A_matrix_1_SAEM_cpp(Y, A, A_ave, h, C, M_y, theta_a_B, A_a)
  A_ave <- res_A_1$A_ave
  A     <- res_A_1$A_binary
  B <- update_matrix_fista_cpp(Y, A , B, rho = current_rho, M_y, max_iter = 10000, tol = 1e-7,n_threads = 4)
  Q1<- ifelse(B[, 2:(K_y+1)] > 0.05, 1, 0)
  B_diff_max<-max(abs(B-B_old))
  
  if(B_diff_max < 1e-3) {
    print(sprintf("--> EM 算法在第 %d 步收敛<--", h))
    break
  }
}

for (h in 1:iter) {
  L_old <- L
  theta_r_L<-r_c %*% t(L)
  res_r_1 <- update_r_matrix_1_SAEM_cpp(V, r, r_ave, h, C, M_v, theta_r_L, r_l)
  r_ave <- res_r_1$r_ave
  r     <- res_r_1$r_binary
  L <- update_matrix_fista_cpp(V, r , L, rho = current_rho, M_v, max_iter = 10000, tol = 1e-7,n_threads = 4)
  Q2<- ifelse(L[, 2:(K_v+1)] > 0.05, 1, 0)
  L_diff_max<-max(abs(L-L_old))
  
  if(L_diff_max < 1e-3) {
    
    print(sprintf("--> EM 算法在第 %d 步收敛<--", h))
    break
  }
}

phi_num <- c(
  -1.5,
  -1.5,
  1.5,
  -1.5,
  1.5,
  1.5,
  3
)

w<-c(0.2,0.4,0.3,0.5,0.2,0.1)

params<-c(phi_num,w)

S<-matrix(0,2^K_y,2^K_y)
A_a_2<-matrix(0,2^K_y,K_y)
for (i in 1:2^K_y) {
  A_a_2[i,]<-A_a[2^K_y+1-i,]
}
for (i in 1:2^K_y) {
  for (j in 1:2^K_y) {
    if (all(A_a_2[i,]-A_a_2[j,]>=0)) {
      S[i,j]<-1
    }
  }
}
i_v<-rep(1,2^K_y-1)
I_m<-diag(rep(1,2^K_y))
A_star<-i_v %*% t(i_v) - t(S-I_m)[2:2^K_y,2:2^K_y]
if (cov_ncol > 0) {
  X <- cbind(cov_matrix, r)
} else {
  X <- r
}

n_phi_num<-2^K_y-1

params <- update_params_nloptr(
  params_init = params, 
  A_star = A_star, 
  A = A, 
  X = X, 
  K_y = K_y
)

phi_num <- params[1:n_phi_num]
w <- params[(n_phi_num+1):length(params)]

iter<-200
K_fold <- 5  
folds <- sample(rep(1:K_fold, length.out = n))
base_rho_seq <- exp(seq(log(0.05), log(10), length.out = 10))
rho_seq <- base_rho_seq * (n / 500)
rho_seq <- sort(rho_seq, decreasing = TRUE)

cl <- makeCluster(K_fold)
clusterEvalQ(cl, {
  library(Rcpp)
  library(RcppArmadillo)
  library(MASS)
  library(stats)
  library(nloptr)
  local_cache_dir <- tempfile(pattern = "rcpp_cache_global_")
  dir.create(local_cache_dir, showWarnings = FALSE)
  sourceCpp("RcppFunction/Update_B_L.cpp", cacheDir = local_cache_dir)
  sourceCpp("RcppFunction/Wlikehood.cpp", cacheDir = local_cache_dir)
  sourceCpp("RcppFunction/Update_A_r.cpp", cacheDir = local_cache_dir)
}) 
tic()

global_vars <- c(
  "Y", "V", "A", "r", "B", "L", "w", "phi_num", "params", 
  "A_c", "r_c", "A_a", "r_l", "A_star", "one_vectory2", 
  "cov_ncol", "cov_matrix", "n", "K_y", "K_v", "iter", "C", "M_y", "M_v",
  "folds", "rho_seq", #"master_cache_dir", 
  "compute_unpenalized_LL_Y", "compute_unpenalized_LL_V", "compute_LL_struc","update_params_nloptr"
)
clusterSetRNGStream(cl,  base_seed * 10)

clusterExport(cl, varlist = global_vars, envir = environment())

cv_errors_list <- parLapply(cl, 1:K_fold, function(k) {
  em_stats <- data.frame(
    Fold = rep(k, length(rho_seq)),
    Rho = rho_seq,
    Converged = rep(FALSE, length(rho_seq)),
    Iterations = rep(iter, length(rho_seq)) # 默认填入最大迭代次数
  )
  fold_errors <- numeric(length(rho_seq))
  train_idx <- which(folds != k)
  valid_idx <- which(folds == k)
  n_train <- length(train_idx)
  n_valid <- length(valid_idx)
  
  Y_train <- Y[train_idx, , drop = FALSE]
  V_train <- V[train_idx, , drop = FALSE]
  Y_valid <- Y[valid_idx, , drop = FALSE]
  V_valid <- V[valid_idx, , drop = FALSE]
  if (cov_ncol > 0) {
    cov_train <- cov_matrix[train_idx, , drop = FALSE]
    cov_valid <- cov_matrix[valid_idx, , drop = FALSE]
  }
  
  A_train <- A[train_idx,,drop = FALSE]
  r_train <- r[train_idx,,drop = FALSE]
  if (cov_ncol > 0) X_train <- cbind(cov_train, r_train) else X_train <- r_train
  B_warm <- B
  L_warm <- L
  w_warm <- w
  phi_num_warm <- phi_num
  params_warm <- params
  A_warm <- A_train
  r_warm <- r_train
  n_phi_num<- 2^K_y - 1 
  for (rho_idx in 1:length(rho_seq)) {
    is_converged <- FALSE      
    final_step <- iter          
    current_rho <- rho_seq[rho_idx]
    B_train <- B_warm
    L_train <- L_warm
    w_train <- w_warm
    phi_num_train <- phi_num_warm
    params_train <- params_warm
    A_train <- A_warm
    r_train <- r_warm
    if (cov_ncol > 0) {
      X_train <- cbind(cov_train, r_train)
    } else {
      X_train <- r_train
    }
    # ---------------- 2.3 训练集：标准 EM 交替迭代 ----------------
    A_ave_train <- matrix(0, nrow = nrow(A_train), ncol = ncol(A_train))
    r_ave_train <- matrix(0, nrow = nrow(r_train), ncol = ncol(r_train))
    for (h in 1:iter) {
      B_old <- B_train
      L_old <- L_train
      w_old <- w_train
      phi_num_old <- phi_num_train
      
      theta_a_B <- A_c %*% t(B_train) 
      theta_r_L <- r_c %*% t(L_train)
      res_A <- update_A_matrix_SAEM_cpp(Y_train, A_train, A_ave_train, h, X_train, C, M_y, 
                                        theta_a_B, A_a, phi_num_train, w_train, A_star, one_vectory2)
      A_ave_train <- res_A$A_ave      # 更新连续期望
      A_train     <- res_A$A_binary   # 更新二值化硬分配
      
      # 【修改】使用 update_r_matrix_SAEM_cpp，传入 r_ave_train 和当前迭代步数 h
      res_r <- update_r_matrix_SAEM_cpp(V_train, X_train, A_train, r_train, r_ave_train, h, C, M_v, 
                                        theta_r_L, r_l, phi_num_train, w_train, A_star, one_vectory2)
      r_ave_train <- res_r$r_ave
      r_train     <- res_r$r_binary
      if (cov_ncol > 0) X_train <- cbind(cov_train, r_train) else X_train <- r_train
      
      B_train <- update_matrix_fista_cpp(Y = Y_train, A = A_train, B_init = B_train, 
                                         rho = current_rho, M = M_y, 
                                         max_iter = 10000, tol = 1e-7, n_threads = 3)
      
      
      L_train <- update_matrix_fista_cpp(Y = V_train, A = r_train, B_init = L_train, 
                                         rho = current_rho, M = M_v, 
                                         max_iter = 10000, tol = 1e-7, n_threads = 3)
      
      params_train <- update_params_nloptr(
        params_init = params_train, 
        A_star = A_star, 
        A = A_train, 
        X = X_train, 
        K_y = K_y
      )
      
      # 获取更新后的 phi_num 和 w
      phi_num_train <- params_train[1:n_phi_num]
      w_train <- params_train[(n_phi_num+1):length(params_train)]
      if (max(abs(B_train - B_old)) < 1e-4 && max(abs(L_train - L_old)) < 1e-4 &&
          max(abs(w_train - w_old)) < 1e-4 && max(abs(phi_num_train - phi_num_old)) < 1e-4) {
        is_converged <- TRUE
        final_step <- h
        break
      }
    } 
    em_stats$Converged[rho_idx] <- is_converged
    em_stats$Iterations[rho_idx] <- final_step
    B_warm <- B_train
    L_warm <- L_train
    w_warm <- w_train
    phi_num_warm <- phi_num_train
    params_warm <- params_train
    A_warm <- A_train
    r_warm <- r_train
    # ---------------- 验证阶段：锁定参数，推断 A 和 r ----------------
    A_valid <- A[valid_idx, , drop = FALSE]
    r_valid <- r[valid_idx, , drop = FALSE]
    A_ave_valid <- matrix(0, nrow = nrow(A_valid), ncol = ncol(A_valid))
    r_ave_valid <- matrix(0, nrow = nrow(r_valid), ncol = ncol(r_valid))
    if (cov_ncol > 0) X_valid <- cbind(cov_valid, r_valid) else X_valid <- r_valid
    theta_a_B <- A_c %*% t(B_train)
    theta_r_L<- r_c %*% t(L_train)
    
    for (h in 1:15) {
      res_A_val <- update_A_matrix_SAEM_cpp(Y_valid, A_valid, A_ave_valid, h, X_valid, C, M_y, 
                                            theta_a_B, A_a, phi_num_train, w_train, A_star, one_vectory2)
      A_ave_valid <- res_A_val$A_ave
      A_valid     <- res_A_val$A_binary
      
      res_r_val <- update_r_matrix_SAEM_cpp(V_valid, X_valid, A_valid, r_valid, r_ave_valid, h, C, M_v, 
                                            theta_r_L, r_l, phi_num_train, w_train, A_star, one_vectory2)
      r_ave_valid <- res_r_val$r_ave
      r_valid     <- res_r_val$r_binary
      if (cov_ncol > 0) X_valid <- cbind(cov_valid, r_valid) else X_valid <- r_valid
    }
    
    # ---------------- 2.5 计算验证集误差 (NLL) ----------------
    LL_Y_valid <- compute_unpenalized_LL_Y(Y_valid, A_valid, B_train, M_y) 
    LL_V_valid <- compute_unpenalized_LL_V(V_valid, r_valid, L_train, M_v)
    LL_Struc_valid <- compute_LL_struc(A_valid, X_valid, phi_num_train, w_train, A_star) 
    fold_errors[rho_idx] <- - (LL_Y_valid + LL_V_valid + LL_Struc_valid) / n_valid
  } 
  cat(sprintf("\n[进度汇报] -> 第 %d 折 (rho %d) 的计算已全部完成！\n", k, rho_idx))
  return(list(errors = fold_errors,stats = em_stats))
})

toc()
cv_errors <- do.call(cbind, lapply(cv_errors_list, function(x) x$errors))
convergence_log <- do.call(rbind, lapply(cv_errors_list, function(x) x$stats))

# ==========================================
# 3. 结果汇总与寻找最优 Rho
# ==========================================
# 1. 计算交叉验证的平均误差 (Mean NLL) 和 标准误 (SE)
cv_mean <- rowMeans(cv_errors)
cv_se <- apply(cv_errors, 1, sd) / sqrt(K_fold)  # 解除注释，计算标准误
min_idx <- which.min(cv_mean)
best_rho <- rho_seq[min_idx]
#rho_iter[run,1] <- best_rho

C<-20
iter<-200
A_ave <- matrix(0, nrow = nrow(Y), ncol = ncol(A))
r_ave <- matrix(0, nrow = nrow(V), ncol = ncol(r))
current_rho <-best_rho

for (h in 1:iter) {
  B_old <- B
  L_old <- L
  w_old <- w
  phi_num_old <- phi_num
  theta_a_B <- A_c %*% t(B) 
  theta_r_L <- r_c %*% t(L)
  res_A <- update_A_matrix_SAEM_cpp(Y, A, A_ave, h, X, C, M_y, 
                                    theta_a_B, A_a, phi_num, w, A_star, one_vectory2)
  A_ave <- res_A$A_ave      
  A     <- res_A$A_binary   
  
  res_r <- update_r_matrix_SAEM_cpp(V, X, A, r, r_ave, h, C, M_v, 
                                    theta_r_L, r_l, phi_num, w, A_star, one_vectory2)
  
  r_ave <- res_r$r_ave      
  r     <- res_r$r_binary   
  
  if (cov_ncol > 0) {
    X <- cbind(cov_matrix, r)
  } else {
    X <- r
  }
  B <- update_matrix_fista_cpp(Y, A , B, rho = current_rho, M_y, max_iter = 20000, tol = 1e-7,n_threads = 4)
  L <- update_matrix_fista_cpp(V, r , L, rho = current_rho, M_v, max_iter = 20000, tol = 1e-7,n_threads = 4)
  
  Q1<- ifelse(B[, 2:(K_y+1)] > 0.05, 1, 0)
  Q2<- ifelse(L[, 2:(K_v+1)] > 0.05, 1, 0)
  
  params <- update_params_nloptr(
    params_init = params, 
    A_star = A_star, 
    A = A, 
    X = X, 
    K_y = K_y
  )
  
  phi_num <- params[1:n_phi_num]
  w <- params[(n_phi_num+1):length(params)]
  # 5、迭代停止条件
  B_diff_max <- max(abs(B - B_old))
  L_diff_max <- max(abs(L - L_old))
  w_diff_max <- max(abs(w - w_old))
  phi_num_diff_max <- max(abs(phi_num - phi_num_old))
  
  if (B_diff_max < 1e-5 && L_diff_max < 1e-5 && w_diff_max < 1e-5 && phi_num_diff_max < 1e-5) {
    print(sprintf("--> EM 算法执行完毕退出 (真实收敛步数: %d, rho = %.3f) <--",
                  h, current_rho))
    break
  }
}
stopCluster(cl)


#-----------------------------------------------参数显著性的计算-------------------------------------
B_boot <- 200 
boot_seed <- 666
boot_phi_num <- matrix(0, nrow = B_boot, ncol = length(phi_num))
boot_w       <- matrix(0, nrow = B_boot, ncol = length(w))
boot_B_list  <- list()
boot_L_list  <- list()

thres_y <- c(-Inf, seq(0, M_y - 2, by = 1), Inf)
thres_v <- c(-Inf, seq(0, M_v - 2, by = 1), Inf)

r_dec <- as.numeric(r %*% (2^seq(K_v-1, 0, -1)))
r_probs <- table(factor(r_dec, levels = 0:(2^K_v-1))) / n
r_probs <- as.numeric(r_probs)
# 保存真实数据下收敛的最优参数，作为 Bootstrap 拟合的 Warm Start
B_final <- B
L_final <- L
w_final <- w
phi_num_final <- phi_num
A_final <- A
r_final <- r
for (b in 1:B_boot) {
  set.seed(boot_seed + b)
  # 2.1 生成 gamma_i^*(b) (即 r_star) 从模块 V 的拟合分布中抽样
  r_star_dec <- sample(0:(2^K_v-1), size = n, replace = TRUE, prob = r_probs)
  r_star_boot<- matrix(0, n, K_v)
  for(i in 1:n) {
    r_star_boot[i, ] <- rev(as.integer(intToBits(r_star_dec[i])[1:K_v]))
  }
  # 2.2 生成 alpha_i^*(b)
  if (cov_ncol > 0) {
    X_star<- cbind(cov_matrix, r_star_boot)
  } else {
    X_star <-  r_star_boot
  }
  
  A_star_boot_num<-numeric(n)
  
  A_star_boot <- matrix(0, nrow = n, ncol = K_y)
  
  for (i in 1:n) {
    D_diag_A <- exp(phi_num_final + t(w_final) %*% X_star[i,])
    tau<- solve(A_star + diag(D_diag_A,2^K_y-1,2^K_y-1), one_vectory2)
    tau_add<-c(1-sum(tau),tau)
    tau_add_rev<-rev(tau_add)
    choose_num<-sample(0:(2^K_y-1),1,prob=tau_add_rev)
    A_star_boot_num[i]<-choose_num
  }
  for (i in 1:n) {
    A_star_boot[i,]<-rev(as.integer(intToBits(A_star_boot_num[i])[1:K_y]))
  }
  
  thres_y_matrix=matrix(0,J_y,M_y+1)
  for(j in 1:J_y){
    thres=seq(0,1*(M_y-2),by=1)
    for(k in 1:(M_y+1)){
      if(k==1)
        thres_y_matrix[j,k]= -Inf
      else if(k==M_y+1)
        thres_y_matrix[j,k]=Inf
      else
        thres_y_matrix[j,k]=thres[k-1]
    }
  }
  
  thres_v_matrix=matrix(0,J_v,M_v+1)
  for(j in 1:J_v){
    thres=seq(0,1*(M_v-2),by=1)
    for(k in 1:(M_v+1)){
      if(k==1)
        thres_v_matrix[j,k]= -Inf
      else if(k==M_v+1)
        thres_v_matrix[j,k]=Inf
      else
        thres_v_matrix[j,k]=thres[k-1]
    }
  }
  
  Y_boot <- matrix(0, nrow = n, ncol = J_y)
  A_star_1 <- cbind(1, A_star_boot)
  # 3. 生成预测值矩阵 p0
  p0 <- A_star_1 %*% t(B_final)
  for (i in 1:n) {
    for (j in 1:J_y) {
      prob=numeric(M_y)
      for (m in 1:M_y){
        prob_m<-pnorm(thres_y_matrix[j,m]-p0[i,j])
        prob_m1<-pnorm(thres_y_matrix[j,m+1]-p0[i,j])
        prob[m]<-prob_m1-prob_m
      }
      Y_boot[i,j]<-sample(0:(M_y-1),1,prob = prob)
    }
  }
  
  V_boot <- matrix(0, nrow = n, ncol = J_v)
  r_star_1 <- cbind(1, r_star_boot)
  # 3. 生成预测值矩阵 p0
  p1 <- r_star_1 %*% t(L_final)
  for (i in 1:n) {
    for (j in 1:J_v) {
      prob=numeric(M_v)
      for (m in 1:M_v){
        prob_m<-pnorm(thres_v_matrix[j,m]-p1[i,j])
        prob_m1<-pnorm(thres_v_matrix[j,m+1]-p1[i,j])
        prob[m]<-prob_m1-prob_m
      }
      V_boot[i,j]<-sample(0:(M_v-1),1,prob = prob)
    }
  }
  
  # ---------------------------------------------------------
  # Step 3: Refit the full model to each bootstrap dataset
  # ---------------------------------------------------------
  B_est <- B_final
  L_est <- L_final
  w_est <- w_final
  phi_num_est <- phi_num_final
  A_est <- A_final
  r_est <- r_final
  
  A_ave_est <- matrix(0, nrow = n, ncol = K_y)
  r_ave_est <- matrix(0, nrow = n, ncol = K_v)
  current_rho <- best_rho 
  for (h in 1:iter) {
    B_old <- B_est
    L_old <- L_est
    w_old <- w_est
    phi_num_old <- phi_num_est
    
    if (cov_ncol > 0) {
      X_est <- cbind(cov_matrix, r_est)
    } else {
      X_est <- r_est
    }
    
    # 更新 A
    theta_a_B <- A_c %*% t(B_est) 
    res_A <- update_A_matrix_SAEM_cpp(Y_boot, A_est, A_ave_est, h, X_est, C, M_y, 
                                      theta_a_B, A_a, phi_num_est, w_est, A_star, one_vectory2)
    A_ave_est <- res_A$A_ave      
    A_est     <- res_A$A_binary   
    
    # 更新 r
    theta_r_L <- r_c %*% t(L_est)
    res_r <- update_r_matrix_SAEM_cpp(V_boot, X_est, A_est, r_est, r_ave_est, h, C, M_v, 
                                      theta_r_L, r_l, phi_num_est, w_est, A_star, one_vectory2)
    r_ave_est <- res_r$r_ave      
    r_est     <- res_r$r_binary   
    
    # 重新构造 X (因为 r_est 更新了)
    if (cov_ncol > 0) {
      X_est <- cbind(cov_matrix, r_est)
    } else {
      X_est <- r_est
    }
    
    # 更新 B 和 L (使用 FISTA)
    B_est <- update_matrix_fista_cpp(Y_boot, A_est, B_est, rho = current_rho, M = M_y, max_iter = 10000, tol = 1e-7, n_threads = 4)
    L_est <- update_matrix_fista_cpp(V_boot, r_est, L_est, rho = current_rho, M = M_v, max_iter = 10000, tol = 1e-7, n_threads = 4)
    
    # 组合当前结构方程参数
    params_est <- c(phi_num_est, w_est)
    # 更新结构方程参数 (nloptr)
    params_est <- update_params_nloptr(
      params_init = params_est, 
      A_star = A_star, 
      A = A_est, 
      X = X_est, 
      K_y = K_y
    )
    
    phi_num_est <- params_est[1:n_phi_num]
    w_est       <- params_est[(n_phi_num+1):length(params_est)]
    
    # 检查收敛
    if (max(abs(B_est - B_old)) < 5e-5 && max(abs(L_est - L_old)) < 5e-5 && 
        max(abs(w_est - w_old)) < 5e-5 && max(abs(phi_num_est - phi_num_old)) < 5e-5) {
      cat(sprintf("   - 第 %d 次Bootstrap 拟合在第 %d 步收敛\n",b, h))
      break
    }
  }
  # 记录当前 Bootstrap 的拟合参数
  boot_phi_num[b, ] <- phi_num_est
  boot_w[b, ]       <- w_est
  boot_B_list[[b]]  <- B_est
  boot_L_list[[b]]  <- L_est
}

# ---------------------------------------------------------
# Step 4: Estimate the SD of any scalar parameter
# ---------------------------------------------------------
print("=== 计算参数的 Bootstrap 标准误 (SD) ===")
sd_phi_num <- apply(boot_phi_num, 2, sd)
sd_w       <- apply(boot_w, 2, sd)

sd_phi_num <- apply(boot_phi_num, 2, sd)
sd_w       <- apply(boot_w, 2, sd)

{
  est_w <- w 
  z_values <- est_w / sd_w
  # 计算 95% 置信区间的下限和上限
  ci_lower <- est_w - 1.96 * sd_w
  ci_upper <- est_w + 1.96 * sd_w
  
  # 打印成一个漂亮的数据框方便查看
  result_df <- data.frame(
    Estimate = est_w,
    Std_Error = sd_w,
    Z_Value = z_values,
    Significant = abs(z_values) > 1.96, # TRUE 就是显著(好)，FALSE 就是不显著
    CI_Lower = ci_lower,
    CI_Upper = ci_upper
  )
  
  rownames(result_df) <- c("ζ1", "ζ2", "ζ3", "ξ1", "ξ2", "ξ3")
  
  print(round(result_df, 4))
  
  
  
  est_phi <- phi_num
  # 2. 计算 Z 值 (分子是估计值，分母是 Bootstrap 标准误)
  z_values_phi <- est_phi / sd_phi_num
  
  # 3. 计算 95% 置信区间的下限和上限
  ci_lower_phi <- est_phi - 1.96 * sd_phi_num
  ci_upper_phi <- est_phi + 1.96 * sd_phi_num
  
  # 4. 组合成数据框
  result_phi_df <- data.frame(
    Estimate = est_phi,
    Std_Error = sd_phi_num,
    Z_Value = z_values_phi,
    Significant = abs(z_values_phi) > 1.96, # TRUE 就是显著(好)，FALSE 就是不显著
    CI_Lower = ci_lower_phi,
    CI_Upper = ci_upper_phi
  )
  rownames(result_phi_df) <- c("φ1", "φ2", "φ3", "φ4", "φ5", "φ6", "φ7")
  print(round(result_phi_df, 4))
}