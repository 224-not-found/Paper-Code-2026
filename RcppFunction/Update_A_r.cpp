#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// =========================================================================
// 1. 公共辅助函数
// =========================================================================

// 生成阈值向量 (-Inf, 0, 1, ..., M-2, Inf)
std::vector<double> get_thresholds(int M) {
  std::vector<double> thres;
  thres.push_back(-std::numeric_limits<double>::infinity());
  for (int k = 0; k <= M - 2; ++k) {
    thres.push_back(static_cast<double>(k));
  }
  thres.push_back(std::numeric_limits<double>::infinity());
  return thres;
}

// 纯 C++ 轮盘赌抽样函数 (无需传入严格相加为1的概率，传入未归一化的权重即可)
int sample_discrete_cpp(const arma::vec& probs) {
  double sum_p = arma::sum(probs);
  // 防止极端情况下全是0
  if (sum_p <= 0.0) return R::runif(0.0, 1.0) * probs.n_elem; 
  
  double u = R::runif(0.0, sum_p); 
  double cumsum = 0.0;
  for (int i = 0; i < probs.n_elem; ++i) {
    cumsum += probs(i);
    if (u <= cumsum) {
      return i;
    }
  }
  return probs.n_elem - 1; 
}

// [[Rcpp::export]]
Rcpp::List update_A_matrix_1_SAEM_cpp(const arma::mat& y, const arma::mat& A_init, 
                                      const arma::mat& A_ave_old, int t, int C, int M_y,
                                      const arma::mat& theta_a_B, const arma::mat& A_a) {
  int n = y.n_rows;
  int K_y = A_init.n_cols;
  int n_configs = 1 << K_y; 
  
  // [阶段 1] 预计算：改用 log_prob_cache 存储对数概率
  arma::mat log_prob_cache(n, n_configs, arma::fill::zeros);
  std::vector<double> thres_y = get_thresholds(M_y);
  
  for (int i = 0; i < n; ++i) {
    arma::rowvec y_i = y.row(i);
    for (int l_1 = 0; l_1 < n_configs; ++l_1) {
      double log_term = 0.0; // 改为累加对数
      for (int j = 0; j < y_i.n_elem; ++j) {
        int y_val = static_cast<int>(y_i(j));
        double upper = thres_y[y_val + 1];
        double lower = thres_y[y_val];
        double theta_val = theta_a_B(l_1, j);
        
        double p_diff = R::pnorm(upper - theta_val, 0.0, 1.0, 1, 0) - 
          R::pnorm(lower - theta_val, 0.0, 1.0, 1, 0);
        
        // 防御性处理：防止 p_diff 极小导致 log(0) 报错 (-Inf)
        if (p_diff < 1e-300) p_diff = 1e-300; 
        
        log_term += std::log(p_diff); // 连乘变对数累加
      }
      log_prob_cache(i, l_1) = log_term;
    }
  }
  
  // [阶段 2] 极速抽样：结合 Log-Sum-Exp
  arma::mat A_sum(n, K_y, arma::fill::zeros);
  for (int m = 0; m < C; ++m) {
    arma::mat A_Gibbs = A_init; 
    for (int i = 0; i < n; ++i) {
      arma::vec log_probs = log_prob_cache.row(i).t();
      
      // --- Log-Sum-Exp 核心逻辑 ---
      double max_log_p = arma::max(log_probs); 
      
      arma::vec current_probs = arma::exp(log_probs - max_log_p);
      
      uword choose_num = sample_discrete_cpp(current_probs);
      A_Gibbs.row(i) = A_a.row(choose_num);
    }
    A_sum += A_Gibbs;
  }
  
  // [阶段 3] 保持不变 ...
  double step_size = 1.0 / static_cast<double>(t);
  arma::mat A_mean_current = A_sum / static_cast<double>(C);
  arma::mat A_ave_new = step_size * A_mean_current + (1.0 - step_size) * A_ave_old;
  arma::mat A_binary = arma::conv_to<arma::mat>::from(A_ave_new > 0.5);
  
  return Rcpp::List::create(Rcpp::Named("A_ave") = A_ave_new,
                            Rcpp::Named("A_binary") = A_binary);
}

// =========================================================================
// 2. r 矩阵的 SAEM Gibbs 采样 (基础版，无协变量) - 防下溢优化版
// =========================================================================
// [[Rcpp::export]]
Rcpp::List update_r_matrix_1_SAEM_cpp(const arma::mat& v, const arma::mat& r_init, 
                                      const arma::mat& r_ave_old, int t, int C, int M_v,
                                      const arma::mat& theta_r_L, const arma::mat& r_l) {
  int n = v.n_rows;
  int K_v = r_init.n_cols;
  int n_configs = 1 << K_v; 
  
  // [阶段 1] 预计算：改用 log_prob_cache 存储对数概率
  arma::mat log_prob_cache(n, n_configs, arma::fill::zeros);
  std::vector<double> thres_v = get_thresholds(M_v);
  
  for (int i = 0; i < n; ++i) {
    arma::rowvec v_i = v.row(i);
    for (int l_1 = 0; l_1 < n_configs; ++l_1) {
      double log_term = 0.0; 
      
      for (int j = 0; j < v_i.n_elem; ++j) {
        int v_val = static_cast<int>(v_i(j));
        double upper = thres_v[v_val + 1];
        double lower = thres_v[v_val];
        double theta_val = theta_r_L(l_1, j);
        
        double p_diff = R::pnorm(upper - theta_val, 0.0, 1.0, 1, 0) - 
          R::pnorm(lower - theta_val, 0.0, 1.0, 1, 0);
        
        // 防御性处理：截断极小值，防止 std::log(0) 产生 -Inf 导致计算崩溃
        if (p_diff < 1e-300) p_diff = 1e-300; 
        
        log_term += std::log(p_diff); // 连乘变对数累加
      }
      log_prob_cache(i, l_1) = log_term;
    }
  }
  
  // [阶段 2] 极速抽样：结合 Log-Sum-Exp 还原概率
  arma::mat r_sum(n, K_v, arma::fill::zeros);
  for (int m = 0; m < C; ++m) {
    arma::mat r_Gibbs = r_init; 
    for (int i = 0; i < n; ++i) {
      arma::vec log_probs = log_prob_cache.row(i).t();
      
      // --- Log-Sum-Exp 核心逻辑 ---
      double max_log_p = arma::max(log_probs); 
      
      // 减去最大值后取指数，得到安全的相对权重。最大概率对应的权重恒为 1.0
      arma::vec current_probs = arma::exp(log_probs - max_log_p);
      
      uword choose_num = sample_discrete_cpp(current_probs);
      r_Gibbs.row(i) = r_l.row(choose_num);
    }
    r_sum += r_Gibbs;
  }
  
  // [阶段 3] SAEM 更新与二值化 (保持不变)
  double step_size = 1.0 / static_cast<double>(t);
  arma::mat r_mean_current = r_sum / static_cast<double>(C);
  arma::mat r_ave_new = step_size * r_mean_current + (1.0 - step_size) * r_ave_old;
  arma::mat r_binary = arma::conv_to<arma::mat>::from(r_ave_new > 0.5);
  
  return Rcpp::List::create(Rcpp::Named("r_ave") = r_ave_new,
                            Rcpp::Named("r_binary") = r_binary);
}
// =========================================================================
// 3. A 矩阵的 SAEM Gibbs 采样 (含协变量版) - 采用 Log-Sum-Exp 防下溢
// =========================================================================
// [[Rcpp::export]]
Rcpp::List update_A_matrix_SAEM_cpp(const arma::mat& y, const arma::mat& A_init, 
                                    const arma::mat& A_ave_old, int t, const arma::mat& X, 
                                    int C, int M_y, const arma::mat& theta_a_B, const arma::mat& A_a, 
                                    const arma::vec& phi_num, const arma::vec& w, 
                                    const arma::mat& A_star, const arma::vec& one_vectory2) {
  int n = y.n_rows;
  int K_y = A_init.n_cols;
  int n_configs = 1 << K_y;
  
  // [阶段 1] 预计算
  arma::mat prob_cache(n, n_configs, arma::fill::zeros);
  std::vector<double> thres_y = get_thresholds(M_y);
  
  for (int i = 0; i < n; ++i) {
    arma::rowvec y_i = y.row(i);
    arma::rowvec X_i = X.row(i);
    double dot_val = dot(w, X_i.t()); 
    vec D_diag = exp(phi_num + dot_val);
    
    mat Mat_to_solve = A_star + diagmat(D_diag);
    vec tau_temple = solve(Mat_to_solve, one_vectory2, arma::solve_opts::fast);
    
    vec tau_temple_add(n_configs);
    tau_temple_add(0) = 1.0 - sum(tau_temple);
    for(int k=0; k < D_diag.n_elem; ++k) {
      tau_temple_add(k+1) = tau_temple(k);
    }
    
    arma::vec log_probs(n_configs, arma::fill::zeros); // 用于存储对数概率
    
    for (int c_1 = 0; c_1 < n_configs; ++c_1) {
      double log_term_y = 0.0; // 连乘改连加
      for (int j = 0; j < y_i.n_elem; ++j) {
        int y_val = static_cast<int>(y_i(j));
        double upper = thres_y[y_val + 1];
        double lower = thres_y[y_val];
        double theta_val = theta_a_B(c_1, j);
        
        double p_diff = R::pnorm(upper - theta_val, 0.0, 1.0, 1, 0) - 
          R::pnorm(lower - theta_val, 0.0, 1.0, 1, 0);
        
        // 极小值保护，防止 log(0) 报错
        if (p_diff < 1e-300) p_diff = 1e-300; 
        log_term_y += std::log(p_diff); // 累加对数
      }
      
      int tau_idx = n_configs - c_1 - 1;
      double term_p = tau_temple_add(tau_idx);
      if (term_p < 1e-300) term_p = 1e-300;
      double log_term_p = std::log(term_p);
      
      // 未归一化的联合分布对数
      log_probs(c_1) = log_term_y + log_term_p; 
    }
    
    // 【核心黑科技】：Log-Sum-Exp 防下溢处理
    double max_log = log_probs.max();
    for (int c_1 = 0; c_1 < n_configs; ++c_1) {
      prob_cache(i, c_1) = std::exp(log_probs(c_1) - max_log); 
    }
  }
  
  // [阶段 2] 极速抽样
  arma::mat A_sum(n, K_y, arma::fill::zeros);
  for (int m = 0; m < C; ++m) {
    arma::mat A_Gibbs = A_init; 
    for (int i = 0; i < n; ++i) {
      arma::vec current_probs = prob_cache.row(i).t();
      uword choose_num = sample_discrete_cpp(current_probs);
      A_Gibbs.row(i) = A_a.row(choose_num);
    }
    A_sum += A_Gibbs;
  }
  
  // [阶段 3] SAEM 更新与二值化
  double step_size = 1.0 / static_cast<double>(t);
  arma::mat A_mean_current = A_sum / static_cast<double>(C);
  arma::mat A_ave_new = step_size * A_mean_current + (1.0 - step_size) * A_ave_old;
  arma::mat A_binary = arma::conv_to<arma::mat>::from(A_ave_new > 0.5);
  
  return Rcpp::List::create(Rcpp::Named("A_ave") = A_ave_new,
                            Rcpp::Named("A_binary") = A_binary);
}

// =========================================================================
// 5. r 矩阵的 SAEM Gibbs 采样 (含协变量版) - 采用 Log-Sum-Exp 防下溢
// =========================================================================
// [[Rcpp::export]]
Rcpp::List update_r_matrix_SAEM_cpp(const arma::mat& v, const arma::mat& X_full, const arma::mat& A, 
                                    const arma::mat& r_init, const arma::mat& r_ave_old, int t, 
                                    int C, int M_v, const arma::mat& theta_r_L, const arma::mat& r_l,
                                    const arma::vec& phi_num, const arma::vec& w, 
                                    const arma::mat& A_star, const arma::vec& one_vectory2) {
  int n = v.n_rows;
  int K_v = r_init.n_cols;
  int K_m = X_full.n_cols - K_v; 
  int n_configs_v = 1 << K_v;
  int K_y = A.n_cols;
  int n_configs_y = 1 << K_y;
  
  // [阶段 1] 预计算
  arma::mat prob_cache(n, n_configs_v, arma::fill::zeros);
  std::vector<double> thres_v = get_thresholds(M_v);
  
  for (int i = 0; i < n; ++i) {
    arma::rowvec v_i = v.row(i);
    arma::rowvec X_i = X_full.row(i); 
    arma::rowvec A_i = A.row(i);
    
    int cate = 0;
    for(int k=0; k<K_y; ++k) {
      if(A_i(k) > 0.5) { 
        cate += (1 << (K_y - 1 - k));
      }
    }
    
    double m_effect = 0.0;
    if (K_m > 0) {
      arma::rowvec M_i = X_i.subvec(0, K_m - 1);
      arma::vec w_m = w.subvec(0, K_m - 1);
      m_effect = arma::dot(M_i, w_m); 
    }
    
    arma::vec w_r = w.subvec(K_m, X_full.n_cols - 1);
    vec scalars = r_l * w_r + m_effect; 
    
    arma::vec log_probs(n_configs_v, arma::fill::zeros);
    
    for (int l_1 = 0; l_1 < n_configs_v; ++l_1) {
      double log_term_v = 0.0; // 连乘改连加
      for (int j = 0; j < v_i.n_elem; ++j) {
        int v_val = static_cast<int>(v_i(j));
        double upper = thres_v[v_val + 1];
        double lower = thres_v[v_val];
        double theta_val = theta_r_L(l_1, j);
        
        double p_diff = R::pnorm(upper - theta_val, 0.0, 1.0, 1, 0) - 
          R::pnorm(lower - theta_val, 0.0, 1.0, 1, 0);
        
        if (p_diff < 1e-300) p_diff = 1e-300;
        log_term_v += std::log(p_diff); // 累加对数
      }
      
      double current_scalar = scalars(l_1);
      vec D_diag = exp(phi_num + current_scalar);
      mat Mat_to_solve = A_star + diagmat(D_diag);
      
      vec tau_temple_r = solve(Mat_to_solve, one_vectory2, arma::solve_opts::fast);
      
      double term_p = 0.0;
      int target_idx = n_configs_y - cate - 1; 
      
      if (target_idx == 0) {
        term_p = 1.0 - sum(tau_temple_r);
      } else {
        term_p = tau_temple_r(target_idx - 1);
      }
      
      if (term_p < 1e-300) term_p = 1e-300;
      double log_term_p = std::log(term_p);
      
      log_probs(l_1) = log_term_v + log_term_p;
    }
    
    // Log-Sum-Exp 处理
    double max_log = log_probs.max();
    for (int l_1 = 0; l_1 < n_configs_v; ++l_1) {
      prob_cache(i, l_1) = std::exp(log_probs(l_1) - max_log);
    }
  }
  
  // [阶段 2] 极速抽样
  arma::mat r_sum(n, K_v, arma::fill::zeros);
  for (int m = 0; m < C; ++m) {
    arma::mat r_Gibbs = r_init;
    for (int i = 0; i < n; ++i) {
      arma::vec current_probs = prob_cache.row(i).t();
      uword choose_num = sample_discrete_cpp(current_probs);
      r_Gibbs.row(i) = r_l.row(choose_num);
    }
    r_sum += r_Gibbs;
  }
  
  // [阶段 3] SAEM 更新与二值化
  double step_size = 1.0 / static_cast<double>(t);
  arma::mat r_mean_current = r_sum / static_cast<double>(C);
  arma::mat r_ave_new = step_size * r_mean_current + (1.0 - step_size) * r_ave_old;
  arma::mat r_binary = arma::conv_to<arma::mat>::from(r_ave_new > 0.5);
  
  return Rcpp::List::create(Rcpp::Named("r_ave") = r_ave_new,
                            Rcpp::Named("r_binary") = r_binary);
}