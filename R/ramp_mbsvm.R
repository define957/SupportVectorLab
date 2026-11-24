ramp_mbsvm_dual_solver <- function(KernelX, y, C, v, s, class_set, class_num,
                                   eps, eps.cccp, max.steps, cccp.steps,
                                   method_ls) {
  update_deltak <- function(f, C, s) {
    deltak          <- matrix(0, length(f))
    deltak[f >= s]  <- C
    return(deltak)
  }
  # The ramp loss charges the margin residual 1 - G'w linearly while it stays
  # below s and caps it at s afterwards, so that badly misclassified samples
  # cannot pull the solution any further.
  ramp_loss <- function(f, s) {
    return(pmin(pmax(f, 0), s))
  }
  # Objective of the ramp model of one class:
  #   0.5 * C_reg * ||w||^2 + 0.5 * ||H w||^2 + C * sum(ramp_loss(1 - G'w))
  # The first term is the ridge penalty, the second one the between-class
  # least squares term and the last one the within-class ramp loss.
  compute_objective <- function(coef, f, H, C_reg, C_loss, s) {
    obj <- 0.5 * C_reg * crossprod(coef) +
      0.5 * sum((H %*% coef)^2) +
      C_loss * sum(ramp_loss(f, s))
    return(obj)
  }
  xp <- ncol(KernelX)
  coefk <- matrix(0, xp, class_num)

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
    ek <- matrix(1, nGk)
    u0 <- matrix(0, nGk)
    deltak <- matrix(0, nGk)
    lb <- matrix(0, nGk)
    ub <- matrix(C[i], nGk)
    thetak <- matrix(0, xp)
    obj <- NULL
    for (j in 1:cccp.steps) {
      u0[u0 > ub] <- ub[u0 > ub]
      u0[u0 < lb] <- lb[u0 < lb]
      q <- G_HTH_inv_Gt %*% deltak + ek
      u <- clip_dcd_optimizer(G_HTH_inv_Gt, q, lb, ub, eps, max.steps, u0)$x
      thetak <- HTH_inv_Gt %*% (u - deltak)
      f <- 1 - Gk %*% thetak
      obj_new <- compute_objective(thetak, f, Hk, v[i], C[i], s)
      if (!is.null(obj) && function_tolerance(obj_new, obj, eps.cccp)) {
        obj <- obj_new
        break
      }
      obj <- obj_new
      u0 <- u
      deltak <- update_deltak(f, C[i], s)
    }
    coefk[, i] <- thetak
  }
  BaseDualRampMBSVMClassifier <- list("coef" = coefk)
  return(BaseDualRampMBSVMClassifier)
}

#' Ramp Multiple Birth Support Vector Machine
#'
#' \code{ramp_mbsvm} is an R implementation of Ramp-MBSVM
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
#' @param s the ramp threshold: the margin residual \eqn{1 - G'w} of the
#'          within-class samples is charged linearly while it stays below
#'          \code{s} and is capped at \code{s} afterwards.
#' @param gamma parameter for \code{'rbf'} and \code{'poly'} kernel. Default \code{gamma = 1/ncol(X)}.
#' @param degree parameter for polynomial kernel, default: \code{degree = 3}.
#' @param coef0 parameter for polynomial kernel,  default: \code{coef0 = 0}.
#' @param eps the precision of the optimization algorithm.
#' @param eps.cccp the tolerance of the stopping criterion: the CCCP
#'                iterations stop when the relative change of the objective
#'                function value is below \code{eps.cccp}. The monitored
#'                objective of one class is
#'                \eqn{0.5 v \|w\|^2 + 0.5 \|H w\|^2 + C \sum_i \min(\max(0, 1 - G_i'w), s)}{0.5*v*||w||^2 + 0.5*||H*w||^2 + C*sum(min(max(0, 1 - G_i'w), s))},
#'                i.e. the ridge penalty, the between-class least squares
#'                term and the within-class ramp loss.
#' @param max.steps the number of iterations to solve the optimization problem.
#' @param cccp.steps the number of iterations of CCCP.
#' @param fit_intercept if set \code{fit_intercept = TRUE},
#'                      the function will evaluates intercept.
#' @param reduce_set reduce set for reduce SVM, default \code{reduce_set = NULL}.
#' @param method_ls solver for the internal linear systems: \code{"qr"} (stacked
#'                  QR decomposition, never forms Gram matrices) or
#'                  \code{"normal-chol"} (Cholesky on the normal equations).
#' @return return \code{MBSVMClassifier} object.
#' @export
ramp_mbsvm <- function(X, y, C = rep(1, length(unique(y))),
                       v = rep(1e-5, length(unique(y))),
                       kernel = c("linear", "rbf", "poly"),
                       s = 1,
                       gamma = 1 / ncol(X), degree = 3, coef0 = 0,
                       eps = .Machine$double.eps, eps.cccp = 1e-2,
                       max.steps = 1e+8, cccp.steps = 10,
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
  solver.res <- ramp_mbsvm_dual_solver(KernelX, y, C, v, s,
                                        class_set, class_num, eps, eps.cccp,
                                        max.steps, cccp.steps, method_ls)

  model_specs <- list("X" = X, "y" = y, "C" = C, "v" = v, "s" = s,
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
