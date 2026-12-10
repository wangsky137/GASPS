library(Matrix)
library(future.apply)
library(Rcpp)

# Load the C++ backend beside this script.
local({
  source_files <- Filter(is.character, lapply(sys.frames(), function(frame) frame$ofile))
  script_path <- if (length(source_files)) {
    tail(source_files, 1L)[[1L]]
  } else {
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  }
  backend <- file.path(dirname(normalizePath(script_path, mustWork = TRUE)), "base5_cpp.cpp")
  Rcpp::sourceCpp(backend, env = parent.env(environment()))
})

base5_sc_cpp <- function(data,
                         reg,
                         perm = 500,
                         log_norm = TRUE,
                         workers = 16)
{
  plan(multisession, workers = workers)   # safer for RStudio
  
  # -------------------------
  # preprocess
  # -------------------------
  if (log_norm) {
    data <- log1p(data)
  }
  
  com <- intersect(rownames(data), rownames(reg))
  data <- data[com, , drop = FALSE]
  reg  <- reg[com, , drop = FALSE]
  
  G <- nrow(data)
  C <- ncol(data)
  S <- ncol(reg)
  
  message("Genes: ", G, " | Cells: ", C, " | Signatures: ", S)
  
  # -------------------------
  # 1. Sorting cells
  # -------------------------
  message("Sorting cells...")
  pb <- txtProgressBar(min = 0, max = C, style = 3)
  
  sorted_exp <- vector("list", C)
  sorted_reg <- vector("list", C)
  
  for (k in seq_len(C)) {
    x <- as.numeric(data[, k])
    ord <- order(x, decreasing = TRUE)
    
    sorted_exp[[k]] <- as.numeric(x[ord])
    sorted_reg[[k]] <- as.matrix(reg[ord, , drop = FALSE])
    
    setTxtProgressBar(pb, k)
  }
  close(pb)
  
  # -------------------------
  # 2. Compute ES via Rcpp
  # -------------------------
  message("Computing ES (Rcpp parallel)...")
  
  es <- compute_es_all_cpp(
    sorted_exp,
    sorted_reg,
    threads = workers
  )
  
  rownames(es) <- colnames(data)
  colnames(es) <- colnames(reg)
  
  # -------------------------
  # 3. Permutations
  # -------------------------
  message("Computing permutations...")
  
  pb <- txtProgressBar(min = 0, max = perm, style = 3)
  perm_list <- vector("list", perm)
  
  for (i in seq_len(perm)) {
    cid <- sample(C, 1)
    x <- as.numeric(data[, cid])
    perm_list[[i]] <- sample(x)
    
    setTxtProgressBar(pb, i)
  }
  close(pb)
  
  perm_es <- compute_perm_es_cpp(
    perm_list,
    as.matrix(reg),
    threads = workers
  )
  
  # -------------------------
  # 4. NES normalization
  # -------------------------
  message("Computing NES normalization...")
  
  pavg <- rowMeans(perm_es)
  navg <- abs(rowMeans(perm_es))
  
  nes <- es
  for (j in seq_len(S)) {
    nes[, j] <- ifelse(
      es[, j] > 0,
      es[, j] / pavg[j],
      es[, j] / navg[j]
    )
  }
  
  colnames(nes) <- paste0(colnames(reg), "_NES")
  
  # -------------------------
  # 5. Signature-wise P-values
  # -------------------------
  message("Computing P-values...")
  
  pval <- matrix(0, nrow = C, ncol = S)
  rownames(pval) <- colnames(data)
  colnames(pval) <- paste0(colnames(reg), "_pval")
  
  for (j in seq_len(S)) {
    posj <- perm_es[j, ]
    negj <- perm_es[j, ]
    
    x <- nes[, j]
    
    p1 <- sapply(x, function(v) sum(posj >= v))
    p2 <- sapply(x, function(v) sum(negj <= v))
    
    pval[, j] <- ifelse(x > 0, p1, p2)
  }
  
  pval <- pval / perm
  
  list(
    es   = es,
    nes  = nes,
    pval = pval
  )
}


  