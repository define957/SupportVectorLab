hinge_mbsvm_dual_solver <- function(
  KernelX,
  y,
  C,
  v,
  class_set,
  class_num,
  eps,
  max.steps,
  method_ls
) {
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
    lb <- matrix(0, nGk)
    ub <- matrix(C[i], nGk)
    ek <- matrix(1, nGk)
    alphak <- clip_dcd_optimizer(G_HTH_inv_Gt, ek, lb, ub, eps, max.steps, lb)$x
    coefk[, i] <- HTH_inv_Gt %*% alphak
  }
  BaseDualHingeMBSVMClassifier <- list("coef" = coefk)
  return(BaseDualHingeMBSVMClassifier)
}

#' Hinge Multiple Birth  Support Vector Machine
#'
#' \code{hinge_mbsvm} is an R implementation of Hinge-MBSVM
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
hinge_mbsvm <- function(X, y, C = rep(1, length(unique(y))),
                        v = rep(1e-5, length(unique(y))),
                        kernel = c("linear", "rbf", "poly"),
                        gamma = 1 / ncol(X), degree = 3, coef0 = 0,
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
  solver.res <- hinge_mbsvm_dual_solver(KernelX, y, C, v,
                                        class_set, class_num, eps, max.steps,
                                        method_ls)

  model_specs <- list("X" = X, "y" = y, "C" = C, "v" = v,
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

#' Predict Method for Multiple Birth Support Vector Machine
#'
#' @author Zhang Jiaqi
#' @param object a fitted object of class inheriting from \code{SVMClassifier}.
#' @param X new data for predicting.
#' @param values if set \code{values = TRUE}, this function will return predict
#'               values: f = <w,x>+b.
#' @param ... unused parameter.
#' @importFrom stats predict
#' @export
predict.MBSVMClassifier <- function(object, X, values = FALSE, ...) {
  X <- as.matrix(X)
  model_specs   <- object$model_specs
  kernel_config <- object$kernel_config
  model_coef    <- object$model_coef
  if (is.null(kernel_config$reduce_set)) {
    Xmap <- model_specs$X
  } else {
    Xmap <- kernel_config$reduce_set
  }
  if (kernel_config$kernel == "linear") {
    KernelX <- X
  } else {
    KernelX <- kernel_function(X, Xmap,
                               kernel.type = kernel_config$kernel,
                               gamma = kernel_config$gamma,
                               degree = kernel_config$degree,
                               coef0 = kernel_config$coef0,
                               symmetric = FALSE)
  }
  if (model_specs$fit_intercept == TRUE) {
    KernelX <- cbind(KernelX, 1)
  }
  fx <- KernelX %*% model_coef$coef
  w_norm <- kernel_config$w_norm
  decf_values <- abs(fx) / w_norm
  if (values == FALSE) {
    class_idx <- apply(decf_values, 1, which.max)
    decf <- model_specs$class_set[class_idx]
    return(decf)
  } else if (values == TRUE) {
    return(decf_values)
  }
}

#' Plot Multiple Birth Support Vector Machine
#'
#' @author Zhang Jiaqi
#' @param x a fitted object of class inheriting from \code{SVMClassifier}.
#' @param ... unused parameter.
#' @importFrom stats coef
#' @importFrom graphics abline grid points
#' @export
plot.MBSVMClassifier <- function(x, ...) {
  model_specs   <- x$model_specs
  model_coef    <- x$model_coef
  kernel_config <- x$kernel_config
  X             <- model_specs$X
  y             <- model_specs$y
  class_set     <- model_specs$class_set
  class_num     <- model_specs$class_num
  coef          <- model_coef$coef
  if (ncol(X) == 2) {
    xlim_c     <- c(min(X[,1]), max(X[, 1]))
    ylim_c     <- c(min(X[,2]), max(X[, 2]))
    class_idx  <- which(y == class_set[1])
    slopes     <- - coef[1, ]/coef[2, ]
    intercepts <- - coef[3, ]/coef[2, ]
    plot(X[class_idx, 1], X[class_idx, 2], col = 1,
         xlim = xlim_c, ylim = ylim_c,
         xlab = "", ylab = "")
    grid(10, 10, lwd = 2,col = "grey")
    for (i in 2:class_num) {
      class_idx <- which(y == class_set[i])
      points(X[class_idx, 1], X[class_idx, 2], col = i)
    }
    if (kernel_config$kernel == "linear") {
      for (i in 1:class_num) {
        abline(intercepts[i], slopes[i], col = i)
      }
    }
  }
}

#' Coef Method for Multiple Birth Support Vector Machine
#'
#' @author Zhang Jiaqi.
#' @param object a fitted object of class inheriting from \code{MBSVMClassifier}.
#' @param ... unused parameter.
#' @importFrom stats coef
#' @export
coef.MBSVMClassifier <- function(object, ...) {
  coef_mat <- object$model_coef$coef
  colnames(coef_mat) <- paste0("coef-", seq_len(ncol(coef_mat)))
  coef_mat
}

get_mbsvm_coef_norm <- function(kernel_config, model_coef) {
  coef <- model_coef$coef
  xp <- ncol(kernel_config$KernelX)
  coef <- coef[1:xp, , drop = FALSE]
  if (kernel_config$kernel != "linear") {
    if (is.null(kernel_config$reduce_set)) {
      K <- kernel_config$KernelX
    } else {
      K <- kernel_config$KernelR
    }
    w_norm <- sqrt(diag(crossprod(coef, K %*% coef)))
  } else {
    w_norm <- sqrt(colSums(coef^2))
  }
  return(as.numeric(w_norm))
}
