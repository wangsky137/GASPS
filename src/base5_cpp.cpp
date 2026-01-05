#include <Rcpp.h>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;


// -------------------------------------------------------------
  // Compute ES for ONE cell (already sorted by decreasing expr)
// -------------------------------------------------------------
  
  // [[Rcpp::export]]
NumericVector compute_es_cell_cpp(NumericVector exp,
                                  NumericMatrix reg) {
  
  int G = exp.size();
  int S = reg.ncol();
  
  NumericVector out(S);
  
  for (int j = 0; j < S; j++) {
    
    double fg = 0.0;
    double bg = 0.0;
    double max_es = -1e18;
    double min_es =  1e18;
    
    for (int i = 0; i < G; i++) {
      
      double e = std::abs(exp[i]);
      double r = reg(i, j);
      
      fg += std::abs(e * r);
      bg += std::abs(e * (1.0 - r));
      
      double diff = fg - bg;
      
      if (diff > max_es) max_es = diff;
      if (diff < min_es) min_es = diff;
    }
    
    // choose pos or neg score
    out[j] = (max_es > std::abs(min_es)) ? max_es : min_es;
  }
  
  return out;
}



// --------------------------------------------------------------------
  // Compute ES for ALL cells in PARALLEL using OpenMP
// data_exp_list:   list of sorted numeric vectors (per cell)
// reg_list_sorted: list of sorted reg matrices (per cell)
// --------------------------------------------------------------------
  
  // [[Rcpp::export]]
NumericMatrix compute_es_all_cpp(List data_exp_list,
                                 List reg_list_sorted,
                                 int threads = 8) {
  
  int C = data_exp_list.size();
  NumericVector exp0 = data_exp_list[0];
  NumericMatrix reg0 = reg_list_sorted[0];
  int S = reg0.ncol();
  
  NumericMatrix out(C, S);
  
  #ifdef _OPENMP
  omp_set_num_threads(threads);
  #pragma omp parallel for
  #endif
  for (int k = 0; k < C; k++) {
    NumericVector exp = data_exp_list[k];
    NumericMatrix regm = reg_list_sorted[k];
    NumericVector scores = compute_es_cell_cpp(exp, regm);
    
    for (int j = 0; j < S; j++) {
      out(k, j) = scores[j];
    }
  }
  
  return out;
}



// ------------------------------------------------------------------
  // PERMUTATION ES — signature-wise null distribution
// perm_exp_list: list of permuted expression vectors (one per perm)
// reg: full reg (not sorted)
// ------------------------------------------------------------------
  
  // [[Rcpp::export]]
NumericMatrix compute_perm_es_cpp(List perm_exp_list,
                                  NumericMatrix reg,
                                  int threads = 8) {
  
  int P = perm_exp_list.size();
  int G = reg.nrow();
  int S = reg.ncol();
  
  NumericMatrix out(S, P);
  
  #ifdef _OPENMP
  omp_set_num_threads(threads);
  #pragma omp parallel for
  #endif
  for (int p = 0; p < P; p++) {
    
    NumericVector exp = perm_exp_list[p];
    
    for (int j = 0; j < S; j++) {
      
      double fg = 0.0;
      double bg = 0.0;
      double max_es = -1e18;
      double min_es =  1e18;
      
      for (int i = 0; i < G; i++) {
        
        double e = std::abs(exp[i]);
        double r = reg(i, j);
        
        fg += std::abs(e * r);
        bg += std::abs(e * (1.0 - r));
        
        double diff = fg - bg;
        
        if (diff > max_es) max_es = diff;
        if (diff < min_es) min_es = diff;
      }
      
      out(j, p) = (max_es > std::abs(min_es)) ? max_es : min_es;
    }
  }
  
  return out;
}
