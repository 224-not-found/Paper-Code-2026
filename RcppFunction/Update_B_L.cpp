#include <RcppArmadillo.h>
#include <cmath>
#include <omp.h> // 1. 引入 OpenMP 头文件

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]] // 2. 启用 OpenMP 插件

using namespace Rcpp;
using namespace arma;

// --- 0. 预定义数学常量与极速数学函数 ---
const double INV_SQRT_2 = 0.70710678118654752440;
const double INV_SQRT_2PI = 0.39894228040143267794;

inline double fast_pnorm(double x) {
  return 0.5 * std::erfc(-x * INV_SQRT_2);
}

inline double fast_dnorm(double x) {
  return INV_SQRT_2PI * std::exp(-0.5 * x * x);
}

// --- 1. 裸指针版：仅计算 f (处理 Inf 边界) ---
double calc_f_fast_ptr(int n, const double* u_ptr, const double* l_ptr, const double* theta_ptr) {
  double f_val = 0.0;
  for(int i = 0; i < n; ++i) {
    double p_u = (u_ptr[i] == R_PosInf) ? 1.0 : fast_pnorm(u_ptr[i] - theta_ptr[i]);
    double p_l = (l_ptr[i] == R_NegInf) ? 0.0 : fast_pnorm(l_ptr[i] - theta_ptr[i]);
    double p_diff = p_u - p_l;
    if (p_diff < 1e-16) p_diff = 1e-16;
    f_val -= std::log(p_diff);
  }
  return f_val;
//return f_val / static_cast<double>(n);
}

// --- 2. 裸指针版：计算 grad 和 weights (处理 Inf 边界) ---
void calc_grad_weights_ptr(int n, const double* u_ptr, const double* l_ptr, const double* theta_ptr, double* w_ptr) {
  for(int i = 0; i < n; ++i) {
    double p_u = 1.0; double pdf_u = 0.0;
    if (u_ptr[i] != R_PosInf) {
      double u = u_ptr[i] - theta_ptr[i];
      p_u = fast_pnorm(u); pdf_u = fast_dnorm(u);
    }
    double p_l = 0.0; double pdf_l = 0.0;
    if (l_ptr[i] != R_NegInf) {
      double l = l_ptr[i] - theta_ptr[i];
      p_l = fast_pnorm(l); pdf_l = fast_dnorm(l);
    }
    double p_diff = p_u - p_l;
    if (p_diff < 1e-16) p_diff = 1e-16;
    w_ptr[i] = (pdf_u - pdf_l) / p_diff;
  }
}

// --- 3. 主函数 FISTA 版本 ---
// [[Rcpp::export]]
arma::mat update_matrix_fista_cpp(const arma::mat& Y, const arma::mat& A, const arma::mat& B_init, 
                                  double rho, int M, int max_iter = 2000, double tol = 1e-7,
                                  int n_threads = 3) {
  
  // ================= 补全缺失的变量初始化 =================
  int n = Y.n_rows;
  int J = Y.n_cols;
  int p = A.n_cols + 1; 
  
  arma::mat A_1 = arma::join_rows(arma::ones<arma::vec>(n), A);
  
  std::vector<double> thres_y(M + 1);
  thres_y[0] = R_NegInf; 
  for (int i = 1; i < M; ++i) {
    thres_y[i] = i - 1.0;
  }
  thres_y[M] = R_PosInf; 
  
  arma::mat Upper_B_Global(n, J);
  arma::mat Lower_B_Global(n, J);
  for (int j = 0; j < J; ++j) {
    for (int i = 0; i < n; ++i) {
      int y_val = std::round(Y(i, j));
      Upper_B_Global(i, j) = thres_y[y_val + 1];
      Lower_B_Global(i, j) = thres_y[y_val];
    }
  }
  
  arma::mat B_new = B_init;
  
  // ================= FISTA 核心代码 =================
  
  arma::mat A_1_t = A_1.t(); 
  
  omp_set_num_threads(n_threads);
  
#pragma omp parallel for schedule(dynamic)
  for (int j = 0; j < J; ++j) {
    arma::vec theta_ac_y(n);
    arma::vec theta_prox(n);
    arma::vec weights(n);
    arma::vec grad(p);
    arma::vec beta_prox(p);
    arma::vec diff_beta(p);
    arma::vec beta_temp(p);
    arma::vec zeros_p_minus_1 = arma::zeros<arma::vec>(p - 1);
    
    arma::vec upper_b = Upper_B_Global.col(j);
    arma::vec lower_b = Lower_B_Global.col(j);
    
    arma::vec beta = B_init.row(j).t(); 
    // FISTA 优化点 1：引入动量变量 y 和时间步 t
    arma::vec y = beta; 
    double t_step = 1.0;
    
    const double* u_ptr = upper_b.memptr();
    const double* l_ptr = lower_b.memptr();
    double* w_ptr = weights.memptr();
    
    double alpha = 1.0;
    double gamma = 0.5;
    
    for (int iter = 0; iter < max_iter; ++iter) {
      arma::vec beta_old = beta;
      
      // FISTA 优化点 2：在动量 y 的位置计算梯度
      theta_ac_y = A_1 * y;
      double f_old = calc_f_fast_ptr(n, u_ptr, l_ptr, theta_ac_y.memptr());
      
      calc_grad_weights_ptr(n, u_ptr, l_ptr, theta_ac_y.memptr(), w_ptr);
      
      // 使用预先转置好的 A_1_t
      grad = A_1_t * weights; 
      //grad = (A_1_t * weights) / static_cast<double>(n);
      
      while (true) {
        beta_temp = y - alpha * grad; 
        
        beta_prox(0) = beta_temp(0);
        beta_prox.tail(p - 1) = arma::max(beta_temp.tail(p - 1) - alpha * rho, zeros_p_minus_1);
        
        theta_prox = A_1 * beta_prox;
        double f_new = calc_f_fast_ptr(n, u_ptr, l_ptr, theta_prox.memptr());
        
        diff_beta = beta_prox - y; // 这里的 diff 是相对于 y 的
        double surrogate = f_old + arma::dot(grad, diff_beta) + 
          (1.0 / (2.0 * alpha)) * arma::dot(diff_beta, diff_beta);
        
        double line_search_tol = 1e-8 * std::abs(surrogate) + 1e-12;
        
        //if (std::isfinite(f_new) && f_new <= surrogate + 1e-12) {
        if (std::isfinite(f_new) && f_new <= surrogate + line_search_tol) {
          break;
        }
        
        alpha *= gamma;
        if (alpha < 1e-12) break;
      }
      
      beta = beta_prox;
      
      // FISTA 优化点 3：更新动量步长 t_step 和 搜索点 y
      double t_next = (1.0 + std::sqrt(1.0 + 4.0 * t_step * t_step)) / 2.0;
      y = beta + ((t_step - 1.0) / t_next) * (beta - beta_old);
      t_step = t_next;
      
      diff_beta = beta - beta_old;
      if (arma::max(arma::abs(diff_beta)) < tol) {
        break;
      }
      
      alpha *= 1.1; 
    }
    B_new.row(j) = beta.t();
  }
  return B_new;
}