pin_mbsvm_dual_solver <- function(KernelX, y, C, v, tau, class_set, class_num,
                                  eps, max.steps, method_ls) {
  coefk <- matrix(0, ncol(KernelX), class_num)
  for (i in 1:class_num) {
    class_idx <- which(y == class_set[i])
    Hk        <- KernelX[-class_idx, , drop = FALSE]
    Gk        <- KernelX[class_idx, , drop = FALSE]
    nGk       <- length(class_idx)
    if (method_ls == "qr") {
      HTH_inv_Gt <- stack_qrsolve(Hk, t(Gk), v[i])
    } else if (method_ls == "normal-chol") {
      A <- crossprod(Hk)
      diag(A) <- diag(A) + v[i]
      HTH_inv_Gt <- cholsolve(A, t(Gk))
    }
    G_HTH_inv_Gt <- Gk %*% HTH_inv_Gt
    lb <- matrix(-tau*C[i], nGk)
    ub <- matrix(C[i], nGk)
    ek <- matrix(1, nGk)
    if (tau == 0) {
      u0 <- lb
    } else {
      u0 <- (lb + ub)/2
    }
    alphak <- clip_dcd_optimizer(G_HTH_inv_Gt, ek, lb, ub, eps, max.steps, u0)$x
    coefk[, i] <- HTH_inv_Gt %*% alphak
  }
  BaseDualPinMBSVMClassifier <- list("coef" = coefk)
  return(BaseDualPinMBSVMClassifier)
}

#' Pinball Loss Multiple Birth Support Vector Machine
#'
#' \code{pin_mbsvm} is an R implementation of Pin-MBSVM
#'
#' @author Zhang Jiaqi.
#' @param X,y dataset and label.
#' @param C penalty parameters, one for each class.
#' @param v regularization parameters, one for each class.
#' @param kernel kernel function. The definitions of various kernel functions are as follows:
#' \describe{
#'     \item{linear:}{\eqn{u'v}{u'*v}}
#'     \item{poly:}{\eqn{(\gamma u'v + coef0)^{degree}}{(gamma*u'*v + coef0)^degree}}
#'     \item{rbf:}{\eqn{e^{(-\gamma |u-v|^2)}}{exp(-gamma*|u-v|^2)}}
#' }
#' @param gamma parameter for \code{'rbf'} and \code{'poly'} kernel. Default \code{gamma = 1/ncol(X)}.
#' @param degree parameter for polynomial kernel, default: \code{degree = 3}.
#' @param coef0 parameter for polynomial kernel,  default: \code{coef0 = 0}.
#' @param tau parameter for pinball loss.
#' @param eps the precision of the optimization algorithm.
#' @param max.steps the number of iterations to solve the optimization problem.
#' @param fit_intercept if set \code{fit_intercept = TRUE},
#'                      the function will evaluates intercept.
#' @param reduce_set reduce set for reduce SVM, default \code{reduce_set = NULL}.
#' @param method_ls solver for the internal linear systems: \code{"qr"} (stacked
#'                  QR decomposition, never forms Gram matrices) or
#'                  \code{"normal-chol"} (Cholesky on the normal equations).
#' @return return \code{MBSVMClassifier} object.
#' @export
pin_mbsvm <- function(X, y, C = rep(1, length(unique(y))),
                      v = rep(1e-5, length(unique(y))),
                      kernel = c("linear", "rbf", "poly"),
                      gamma = 1 / ncol(X), degree = 3, coef0 = 0,
                      tau = 1,
                      eps = .Machine$double.eps, max.steps = 1e+8,
                      fit_intercept = TRUE, reduce_set = NULL,
                      method_ls = c("qr", "normal-chol")) {
  method_ls <- match.arg(method_ls)
  X <- as.matrix(X)
  y <- as.matrix(y)
  class_set <- sort(unique(y))
  class_num <- length(class_set)
  if (length(C) == 1) {
    C <- matrix(C, class_num)
  }
  if (length(v) == 1) {
    v <- matrix(v, class_num)
  }
  kernel <- match.arg(kernel)
  KernelR <- NULL

  if (kernel != "linear") {
    kso <- kernel_select_option_(X, kernel, reduce_set, gamma, degree, coef0)
    KernelX <- kso$KernelX
    KernelR <- kso$KernelR
  } else {
    KernelX <- X
  }
  kxp <- ncol(KernelX)
  if (fit_intercept == TRUE) {
    KernelX <- cbind(KernelX, 1)
  }
  solver.res <- pin_mbsvm_dual_solver(KernelX, y, C, v, tau,
                                      class_set, class_num, eps, max.steps, method_ls)

  model_specs <- list("X" = X, "y" = y, "C" = C, "v" = v, "tau" = tau,
                      "fit_intercept" = fit_intercept,
                      "class_set" = class_set, "class_num" = class_num)
  model_coef <- list("coef" = solver.res$coef)
  kernel_config <- list("kernel" = kernel,
                        "gamma" = gamma,
                        "degree" = degree,
                        "coef0" = coef0,
                        "reduce_set" = reduce_set,
                        "KernelR" = KernelR,
                        "KernelX" = KernelX[, 1:kxp, drop = FALSE])
  kernel_config$w_norm <- get_mbsvm_coef_norm(kernel_config, model_coef)
  MBSVMClassifier <- structure(
    list("model_specs" = model_specs,
         "model_coef" = model_coef,
         "kernel_config" = kernel_config),
    "class" = "MBSVMClassifier")
  return(MBSVMClassifier)
}
