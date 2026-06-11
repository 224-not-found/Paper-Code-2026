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
K_y<-3
K_v<-3
n<-500
J_y<-50
J_v<-50
M_y<-4
M_v<-4
##协变量的设置
cov_ncol<-1
cov_nrow<-n
##
A_results <- list()
A_realList<-list()
r_results <- list()
r_realList<-list()
B_results <- list()
B_change_List<-list()
L_change_List<-list()
L_results <- list()
Q1_results <- list()
Q2_results <- list()
w_results<-list()
phi_num_results<-list()
Y_realList<-list()
V_realList<-list()
convergence_results<-list()
#--------------------------------------1、函数----------------------------------
#A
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

generate_true_Q <- function(J, K) {
  # (1) 单属性块 (I_K)
  I_K <- diag(K)
  
  # (2) 双属性块 (Q2_block)
  Q2_block <- diag(K)
  for (k in 1:(K - 1)) {
    Q2_block[k, k + 1] <- 1
  }
  Q2_block[K, 1] <- 1
  
  # (3) 三属性块 (Q3_block)
  Q3_block <- Q2_block
  if (K >= 3) {
    for (k in 1:(K - 2)) {
      Q3_block[k, k + 2] <- 1
    }
    Q3_block[K - 1, 1] <- 1
    Q3_block[K, 2] <- 1
  }
  
  n_base <- J %/% (4 * K)   # 最大的商
  rem_J <- J %% (4 * K)     # 余下的题目数
  Q_matrix <- NULL
 
  if (n_base > 0) {
    n_I <- n_base * 2
    n_Q2 <- n_base * 1
    n_Q3 <- n_base * 1
    base_part1 <- do.call(rbind, replicate(n_I, I_K, simplify = FALSE))
    base_part2 <- do.call(rbind, replicate(n_Q2, Q2_block, simplify = FALSE))
    base_part3 <- do.call(rbind, replicate(n_Q3, Q3_block, simplify = FALSE))
    
    Q_matrix <- rbind(base_part1, base_part2, base_part3)
  }
  
  if (rem_J > 0) {
    rem_1 <- rem_J %/% 3
    rem_2 <- rem_J %/% 3
    rem_3 <- rem_J %/% 3
    
    mod <- rem_J %% 3
    if (mod == 1) {
      rem_1 <- rem_1 + 1
    } else if (mod == 2) {
      rem_1 <- rem_1 + 1
      rem_2 <- rem_2 + 1
    }
    
    get_rem_rows <- function(block, n_rows) {
      if (n_rows == 0) return(NULL)
      repeats <- ceiling(n_rows / nrow(block))
      large_block <- do.call(rbind, replicate(repeats, block, simplify = FALSE))
      return(large_block[1:n_rows, , drop = FALSE]) # 截取前 n_rows 行
    }
    
    rem_part1 <- get_rem_rows(I_K, rem_1)
    rem_part2 <- get_rem_rows(Q2_block, rem_2)
    rem_part3 <- get_rem_rows(Q3_block, rem_3)
    
    Q_matrix <- rbind(Q_matrix, rem_part1, rem_part2, rem_part3)
  }
  return(Q_matrix)
}
generate_beta <- function(Q, fixed_seed = 999) {
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    old_seed <- NULL
  }
  
  on.exit({
    if (!is.null(old_seed)) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  })
  
  set.seed(fixed_seed) 
  
  J <- nrow(Q)
  K <- ncol(Q)
  beta <- matrix(0, nrow = J, ncol = K + 1)
  intercept_pool <- c(-1.0, -0.2, -0.5, 0.0, 0.2, 0.5, 1.0)
  
  #intercept_pool <- c(-0.5,-0.3, -0.2, 0.0, 0.2, 0.3,0.5) # 不要超过1
  
  beta[, 1] <- sample(intercept_pool, J, replace = TRUE)
  
  n_ones <- sum(Q == 1)
  beta_rest <- matrix(0, nrow = J, ncol = K)
  slope_pool <- c(0.5, 0.75, 1.0, 1.3, 1.5, 2.0)
  
  #slope_pool <- c(0.5,0.6, 0.75, 1.0, 1.2)          # 不要超过 1.5
  beta_rest[Q == 1] <- sample(slope_pool, n_ones, replace = TRUE)
  beta[, 2:(K + 1)] <- beta_rest
  return(beta)
}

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

#结构方程参数的更新函数
update_params_nloptr <- function(params_init, A_star, A, X, K_y) {
  eval_f_nloptr <- function(p, A_star, A, X, K_y) {
    val <- log_likelihood_wAndPhi_rcpp_optimized(
      params = p, A_star = A_star, A = A, X = X, K_y = K_y, lambda = 1e-7
    )
    grad <- get_gradient_only(
      params = p, A_star = A_star, A = A, X = X, K_y = K_y
    )
    return(list("objective" = val, "gradient" = grad))
  }
  
  n_phi_num <- 2^K_y - 1
  d <- ncol(X)
  total_params <- n_phi_num + d
  lower_bounds <- rep(-5, total_params)
  upper_bounds <- rep(5, total_params)
  
  opts <- list(
    "algorithm" = "NLOPT_GD_MLSL_LDS",
    "popsize" = 5,  #K_y=4时设置为50
    "ftol_rel" = 1.0e-5,
    "local_opts" = list(
      "algorithm" = "NLOPT_LD_LBFGS",
      "xtol_rel"  = 1.0e-5,
      "ftol_rel"  = 1.0e-6
    ),
    "maxeval" = 1000, #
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

n_nums = 30
base_seed <- 224

# n_nums = 30
# base_seed <- 438
# 
# n_nums = 40
# base_seed <- 666


Q1_real<- generate_true_Q(J_y, K_y)
B_real<-generate_beta(Q1_real)
Q2_real<- generate_true_Q(J_v, K_v) 
L_real<-generate_beta(Q2_real)
final_iter_record <- numeric(n_nums)   
rho_iter<-matrix(0,n_nums,1)
true_convergence_record <- numeric(n_nums) 
K_fold <- 5  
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
for (run in 1:n_nums) {
  set.seed(base_seed + run * 100)
  B_history_current_run <- list()
  L_history_current_run <- list()
  cov_matrix <- matrix(round(rnorm(cov_nrow * cov_ncol, mean = 0, sd = 1), 1), nrow = cov_nrow, ncol = cov_ncol)
  transform_c<-function(c,k){
    result<-rev(as.integer(intToBits(c)[1:k]))
    return(result)
  }
  r_num<-numeric(n)
  r_real<-matrix(0,n,K_v)
  pi_vector<-rep(1/(2^K_v),2^K_v)
  for (i in 1:n) {
    r_num[i]<-sample(0:(2^K_v-1) ,1, prob = pi_vector)
    r_real[i,]<-transform_c(r_num[i],K_v)
  }
  #K_Y=K_V=3
  phi_num_real <- c(
    -1.5,
    -1.5,
    1.5,
    -1.5,
    1.5,
    1.5,
    3
  )
  #w为(ζ,Xi)的系数
  w_real<-c(0.1,0.7,0.6,0.3)
  
  
  #K_Y=K_V=4
  # phi_num_real <- c(
  #   -1.5,
  #   -1.5,
  #   1.5,
  #   -1.5,
  #   1.5,
  #   1.5,
  #   3,
  #   -1.5,
  #   -1.5,
  #   1.5,
  #   -1.5,
  #   1.5,
  #   1.5,
  #   3,
  #   1.2
  # )
  # w_real<-c(0.1,0.4,0.7,0.6,0.3)
  
  #K_Y=K_V=2
  # phi_num_real <- c(
  #   -1.5,
  #   -1,
  #   3
  # )
  # w_real<-c(0.7,0.6,0.3)

  #A的生成
  A_real_num<-numeric(n)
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
    X_real <- cbind(cov_matrix, r_real)
  } else {
    X_real <- r_real
  }
  
  for (i in 1:n) {
    D_diag_A <- exp(phi_num_real + t(w_real) %*% X_real[i,])
    tau<- solve(A_star + diag(D_diag_A,2^K_y-1,2^K_y-1), one_vectory2)
    tau_add<-c(1-sum(tau),tau)
    tau_add_rev<-rev(tau_add)
    choose_num<-sample(0:(2^K_y-1),1,prob=tau_add_rev)
    A_real_num[i]<-choose_num
  }
  A_real<-matrix(0,n,K_y)
  for (i in 1:n) {
    A_real[i,]<-rev(as.integer(intToBits(A_real_num[i])[1:K_y]))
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
  #Y的生成
  Y<-matrix(0,n,J_y)
  a<-cbind(1,A_real)
  p0 <- a %*% t(B_real)
  for (i in 1:n) {
    for (j in 1:J_y) {
      prob=numeric(M_y)
      for (m in 1:M_y){
        prob_m<-pnorm(thres_y_matrix[j,m]-p0[i,j])
        prob_m1<-pnorm(thres_y_matrix[j,m+1]-p0[i,j])
        prob[m]<-prob_m1-prob_m
      }
      Y[i,j]<-sample(0:(M_y-1),1,prob = prob)
    }
  }
  #V的生成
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
  V<-matrix(0,n,J_v)
  r_new<-cbind(1,r_real)
  p1<-r_new%*%t(L_real)
  for (i in 1:n) {
    for (j in 1:J_v) {
      prob_v=numeric(M_v)
      for (m in 1:M_v){
        prob_m<-pnorm(thres_v_matrix[j,m]-p1[i,j])
        prob_m1<-pnorm(thres_v_matrix[j,m+1]-p1[i,j])
        prob_v[m]<-prob_m1-prob_m
      }
      V[i,j]<-sample(0:(M_v-1),1,prob = prob_v)
    }
  }
  A_realList[[run]] <- A_real
  r_realList[[run]] <- r_real
  Y_realList[[run]] <- Y
  V_realList[[run]] <- V
  #-------------------------------------------3、模拟---------------------------
  A<- matrix(sample(c(0,1),n*K_y,replace = TRUE,prob = c(0.5,0.5)), nrow = n, ncol = K_y)
  
  r<- matrix(sample(c(0,1),n*K_v,replace = TRUE,prob = c(0.5,0.5)), nrow = n, ncol = K_v)
  
  # ---------------- B 矩阵初始化修改 ----------------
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
  B_history_current_run[[length(B_history_current_run) + 1]] <- B
  L_history_current_run[[length(L_history_current_run) + 1]] <- L
  
  C<-20
  iter<-100
  
  A_ave <- matrix(0, nrow = nrow(Y), ncol = ncol(A))
  r_ave <- matrix(0, nrow = nrow(V), ncol = ncol(r))
  current_rho <- 2
  
  for (h in 1:iter) {
    B_old <- B
    Q1_old<-Q1
    theta_a_B<-A_c %*% t(B)
    res_A_1 <- update_A_matrix_1_SAEM_cpp(Y, A, A_ave, h, C, M_y, theta_a_B, A_a)
    A_ave <- res_A_1$A_ave
    A     <- res_A_1$A_binary
    B <- update_matrix_fista_cpp(Y, A , B, rho = current_rho, M_y, max_iter = 10000, tol = 1e-7,n_threads = 4)
    B_history_current_run[[length(B_history_current_run) + 1]] <- B
    Q1<- ifelse(B[, 2:(K_y+1)] > 0.05, 1, 0)
    B_diff_max<-max(abs(B-B_old))
    if(B_diff_max < 1e-3) {
      print(sprintf("--> EM 算法在第 %d 步收敛<--", h))
      break
    }
  }
  
  for (h in 1:iter) {
    L_old <- L
    Q2_old<-Q2
    theta_r_L<-r_c %*% t(L)
    res_r_1 <- update_r_matrix_1_SAEM_cpp(V, r, r_ave, h, C, M_v, theta_r_L, r_l)
    r_ave <- res_r_1$r_ave
    r     <- res_r_1$r_binary
    L <- update_matrix_fista_cpp(V, r , L, rho = current_rho, M_v, max_iter = 10000, tol = 1e-7,n_threads = 4)
    L_history_current_run[[length(L_history_current_run) + 1]] <- L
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
  w<-c(0.7,0.5,0.2,0.1)
  
  # phi_num <- c(
  #   1.5,
  #   -1.5,
  #   -1.5,
  #   -1.5,
  #   1.5,
  #   1.5,
  #   1,
  #   -1.5,
  #   -1.5,
  #   3,
  #   -1.5,
  #   1.5,
  #   1.5,
  #   3,
  #   1.2
  # )
  # w<-c(0.7,0.2,0.7,0.6,0.3)
  
  # phi_num <- c(
  #   -1.5,
  #   -1.5,
  #   1.5
  # )
  # w<-c(0.5,0.2,0.1)
  # 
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
  
  #------------------------------------------在这里面加入交叉验证---------------
  iter<-150
  K_fold <- 5  
  folds <- sample(rep(1:K_fold, length.out = n))
  base_rho_seq <- exp(seq(log(0.05), log(10), length.out = 10))
  rho_seq <- base_rho_seq * (n / 500)
  rho_seq <- sort(rho_seq, decreasing = TRUE)
  #开启集群
  tic()
  
  
  global_vars <- c(
    "Y", "V", "A", "r", "B", "L", "w", "phi_num", "params", 
    "A_c", "r_c", "A_a", "r_l", "A_star", "one_vectory2", 
    "cov_ncol", "cov_matrix", "n", "K_y", "K_v", "iter", "C", "M_y", "M_v",
    "folds", "rho_seq", #"master_cache_dir", 
    "compute_unpenalized_LL_Y", "compute_unpenalized_LL_V", "compute_LL_struc","update_params_nloptr"
  )
  clusterSetRNGStream(cl,  base_seed * 100 + run)
  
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
        A_ave_train <- res_A$A_ave      
        A_train     <- res_A$A_binary   
        
        res_r <- update_r_matrix_SAEM_cpp(V_train, X_train, A_train, r_train, r_ave_train, h, C, M_v, 
                                          theta_r_L, r_l, phi_num_train, w_train, A_star, one_vectory2)
        r_ave_train <- res_r$r_ave
        r_train     <- res_r$r_binary
        if (cov_ncol > 0) X_train <- cbind(cov_train, r_train) else X_train <- r_train
        
        B_train <- update_matrix_fista_cpp(Y = Y_train, A = A_train, B_init = B_train, 
                                           rho = current_rho, M = M_y, 
                                           max_iter = 10000, tol = 1e-7, n_threads = 4)
        
        
        L_train <- update_matrix_fista_cpp(Y = V_train, A = r_train, B_init = L_train, 
                                           rho = current_rho, M = M_v, 
                                           max_iter = 10000, tol = 1e-7, n_threads = 4)
        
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
        if (max(abs(B_train - B_old)) < 1e-3 && max(abs(L_train - L_old)) < 1e-3 &&
            max(abs(w_train - w_old)) < 1e-3 && max(abs(phi_num_train - phi_num_old)) < 1e-3) {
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
  rho_iter[run,1] <- best_rho

  #------------------------------------------交叉验证结束-----------------------
  C<-20
  iter<-100

  A_ave <- matrix(0, nrow = nrow(Y), ncol = ncol(A))
  r_ave <- matrix(0, nrow = nrow(V), ncol = ncol(r))
  current_rho <-best_rho
  for (h in 1:iter) {
    B_old <- B
    L_old <- L
    w_old <- w
    phi_num_old <- phi_num
    A_old <- A
    r_old <- r
    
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
    B <- update_matrix_fista_cpp(Y, A , B, rho = current_rho, M_y, max_iter = 10000, tol = 1e-7,n_threads = 4)
    L <- update_matrix_fista_cpp(V, r , L, rho = current_rho, M_v, max_iter = 10000, tol = 1e-7,n_threads = 4)
    
    Q1<- ifelse(B[, 2:(K_y+1)] > 0.05, 1, 0)
    Q2<- ifelse(L[, 2:(K_v+1)] > 0.05, 1, 0)
    B_history_current_run[[length(B_history_current_run) + 1]] <- B
    L_history_current_run[[length(L_history_current_run) + 1]] <- L
    
    params <- update_params_nloptr(
      params_init = params, 
      A_star = A_star, 
      A = A, 
      X = X, 
      K_y = K_y
    )
    
    phi_num <- params[1:n_phi_num]
    w <- params[(n_phi_num+1):length(params)]
    

    B_diff_max <- max(abs(B - B_old))
    L_diff_max <- max(abs(L - L_old))
    w_diff_max <- max(abs(w - w_old))
    phi_num_diff_max <- max(abs(phi_num - phi_num_old))
    #print(h)
    if (B_diff_max < 1e-4 && L_diff_max < 1e-4 && w_diff_max < 1e-4 && phi_num_diff_max < 1e-4) {
      print(sprintf("--> EM 算法执行完毕退出 (当前步数: %d, 真实收敛步数: %d, rho = %.3f) <--",
                    run, h, current_rho))
      final_iter_record[run] <- h
      break
    }
  }
  
  convergence_results[[run]]<-convergence_log
  A_results[[run]] <- A
  r_results[[run]] <- r
  B_results[[run]] <- B
  L_results[[run]] <- L
  Q1_results[[run]] <- Q1
  Q2_results[[run]] <- Q2
  w_results[[run]] <- w
  B_change_List[[run]]<-B_history_current_run
  L_change_List[[run]]<-L_history_current_run
  phi_num_results[[run]] <- phi_num
  print(run)
}
stopCluster(cl)