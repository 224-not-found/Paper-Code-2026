// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>
#include <algorithm> // 用于 std::max

using namespace Rcpp;
using namespace arma;

// [[Rcpp::export]]
double log_likelihood_wAndPhi_rcpp_optimized(
    const arma::vec& params,
    const arma::mat& A_star,
    const arma::mat& A,
    const arma::mat& X,
    int K_y,
    double lambda = 1e-7
) {
  
  const int n_phi_num = A_star.n_cols;
  const int n = X.n_rows;
  const int max_c = (1 << K_y) - 1;
  // --- 预处理：在 C++ 中直接计算 A_num ---
  arma::vec powers(K_y);
  for(int i = 0; i < K_y; ++i) {
    powers(i) = 1 << (K_y - 1 - i);
  }
  arma::vec A_num = A * powers;
  
  
  vec phi_num = params.subvec(0, n_phi_num-1);
  vec w = params.subvec(n_phi_num, params.n_elem-1);
  
  vec X_w = X * w;
  
  // --- 优化 1：更高效的正则化矩阵构造 ---
  mat reg_mat = A_star;
  reg_mat.diag() += lambda;
  vec reg_diag = reg_mat.diag(); // 缓存对角线
  
  vec one_vec = ones<vec>(n_phi_num);
  
  // --- 优化 2：提取指数运算 ---
  vec exp_phi = exp(phi_num);
  
  double total_loglik = 0.0;
  
  // --- 单线程极致内存复用 ---
  // 将 buffer 提到了循环外，整个 n 次循环中不再发生任何矩阵级别的内存申请
  mat A_buffer = reg_mat; 
  
  for (int i = 0; i < n; ++i) {
    
    // 标量 exp() 与向量相乘
    double exp_xw = std::exp(X_w(i));
    vec eta_i = exp_phi * exp_xw;
    
    // --- 优化 3：原地修改对角线 ---
    A_buffer.diag() = reg_diag + eta_i;
    
    // 优化：使用 solve_opts::fast 提速
    vec tau_i = solve(A_buffer, one_vec, solve_opts::fast);
    
    double tau_last_i = 1.0 - sum(tau_i);
    int c_i = static_cast<int>(A_num(i));
    if (c_i < max_c) { // 相当于原来的 is_less
      int selected_pos = max_c - c_i - 1; // 相当于原来的 selected_indices
      double val = tau_i(selected_pos);
      total_loglik += std::log(std::max(val, 1e-16)); 
    } else {
      total_loglik += std::log(std::max(tau_last_i, 1e-16));
    }
  }
  
  return -total_loglik;
  //return -total_loglik / static_cast<double>(n);
}

arma::vec compute_gradient_internal(const arma::vec& params,
                                    const arma::mat& A_star,
                                    const arma::mat& X, 
                                    const arma::vec& A_num,
                                    const arma::uvec& indices_if,
                                    const arma::uvec& indices_else,
                                    int K_y, int n_phi_num, int d,
                                    arma::mat& A_i_buffer,
                                    arma::vec& ones_vec,    // 传入预分配的全1向量
                                    arma::vec& e_pos_buffer, // 传入预分配的单位向量
                                    double lambda = 1e-7
) {
  arma::mat X_t = X.t();
  arma::vec phi_num = params.subvec(0, n_phi_num - 1);
  arma::vec w = params.subvec(n_phi_num, params.n_elem - 1);
  
  arma::vec grad_phi = zeros<vec>(n_phi_num);
  arma::vec grad_w = zeros<vec>(d);
  
  int total_configs = 1 << K_y;
  arma::vec exp_phi = exp(phi_num);
  arma::vec A_star_diag = A_star.diag() + lambda;
  
  // 处理 if 条件
  for (uword idx = 0; idx < indices_if.n_elem; ++idx) {
    uword i = indices_if[idx]; 
    double exp_X_w_i = std::exp(dot(X_t.col(i), w));
    arma::vec eta_i = exp_phi * exp_X_w_i;
    
    // 原地修改对角线
    A_i_buffer.diag() = A_star_diag + eta_i;
    
    // 恢复使用 solve
    arma::vec tau_i = solve(A_i_buffer, ones_vec, solve_opts::fast);
    
    int c_i = static_cast<int>(A_num(i));
    int pos = total_configs - 1 - c_i - 1;
    
    if (pos >= 0 && pos < n_phi_num) {
      // 复用 e_pos_buffer，避免内存分配
      e_pos_buffer.zeros();
      e_pos_buffer(pos) = 1.0;
      
      // 恢复使用 solve
      arma::vec M_i_pos = solve(A_i_buffer.t(), e_pos_buffer, solve_opts::fast);
      
      //double term1_phi = 1.0 / tau_i(pos);
      double term1_phi = 1.0 / std::max(tau_i(pos), 1e-16);
      arma::vec grad_components = (eta_i % tau_i % M_i_pos) * term1_phi;
      
      grad_phi += grad_components;
      grad_w += sum(grad_components) * X_t.col(i);
    }
  }
  
  // 处理 else 条件
  for (uword idx = 0; idx < indices_else.n_elem; ++idx) {
    uword i = indices_else[idx]; 
    double exp_X_w_i = std::exp(dot(X_t.col(i), w));
    arma::vec eta_i = exp_phi * exp_X_w_i;
    
    // 原地修改对角线
    A_i_buffer.diag() = A_star_diag + eta_i;
    
    // 恢复使用 solve
    arma::vec tau_i = solve(A_i_buffer, ones_vec, solve_opts::fast);
    arma::vec colsums_Mi = solve(A_i_buffer.t(), ones_vec, solve_opts::fast);
    
    double sum_tau = sum(tau_i);
    //double term1_phi = 1.0 / (1.0 - sum_tau);
    double term1_phi = 1.0 / std::max(1.0 - sum_tau, 1e-16);
    arma::vec grad_components = (-eta_i % tau_i % colsums_Mi) * term1_phi;
    
    grad_phi += grad_components;
    grad_w += sum(grad_components) * X_t.col(i);
  }
  
  return join_vert(grad_phi, grad_w);
}

// [[Rcpp::export]]
arma::vec get_gradient_only(arma::vec params,
                                     const arma::mat& A_star,
                                     const arma::mat& A,
                                     const arma::mat& X,
                                     int K_y
                                     ) {
  
  int n_phi_num = (1 << K_y) - 1;
  int d = X.n_cols;
  const int n = X.n_rows;
  
  // 预处理
  arma::vec powers(K_y);
  for(int i = 0; i < K_y; ++i) {
    powers(i) = 1 << (K_y - 1 - i);
  }
  arma::vec A_num = A * powers;
  
  double threshold = (1 << K_y) - 1;
  arma::uvec indices_if = find(A_num < threshold);
  arma::uvec indices_else = find(A_num >= threshold);
  
  // --- 内存预分配区 (贯穿整个优化过程) ---
  arma::mat A_i_buffer = A_star; 
  arma::vec ones_vec = ones<vec>(n_phi_num);
  arma::vec e_pos_buffer = zeros<vec>(n_phi_num);
  
  // 传入额外的 ones_vec 和 e_pos_buffer
  arma::vec grad = compute_gradient_internal(params, A_star, X, A_num, 
                                               indices_if, indices_else, 
                                               K_y, n_phi_num, d, 
                                               A_i_buffer, ones_vec, e_pos_buffer);
    
    
  return grad; 
  //return grad / static_cast<double>(n); // 梯度除以 n
}