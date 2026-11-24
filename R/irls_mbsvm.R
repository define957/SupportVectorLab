mbsvm_irls_default_obj <- function(coef, r_within, r_between,
                                   C_reg, C_between) {
  return(0.5*C_reg*crossprod(coef) +
           0.5*sum(r_within^2) +
           0.5*C_between*sum(r_between^2))
}

irls_mbsvm_dual_solver <- function(
    KernelX,
    y,
    C,
    C_reg,
    class_set,
    class_num,
    weight_func1,
    weight_params1,
    weight_func2,
    weight_params2,
    obj_func,
    obj_params,
    eps.irls,
    irls.steps,
    method_ls
  ) {

  compute_objective <- function(coef, r_within, r_between,
                                C_reg, C_between) {
    obj <- do.call(obj_func,
                   c(list(coef = coef, r_within = r_within,
                          r_between = r_between, C_reg = C_reg,
                          C_between = C_between),
                     obj_params))
    return(obj)
  }

  xp <- ncol(KernelX)
  coefk <- matrix(0, xp, class_num)

  for (k in 1:class_num) {
    class_idx <- which(y == class_set[k])
    G  <- KernelX[class_idx, , drop = FALSE]
    H  <- KernelX[-class_idx, , drop = FALSE]
    Hn <- nrow(H)
    Gn <- nrow(G)
    e  <- matrix(1, Gn)

    w1   <- rep(1, Hn)
    w2   <- rep(1, Gn)
    obj  <- NULL
    coef <- NULL
    for (i in 0:irls.steps) {
      if (method_ls == "qr") {
        HW <- sqrt(w1) * H
        GW <- sqrt(C[k]*w2) * G
        coef_new <- stack_qrsolve(rbind(GW, HW),
                                  crossprod(GW, sqrt(C[k]*w2) * e),
                                  C_reg[k])
      } else if (method_ls == "normal-chol") {
        A <- crossprod(G*(C[k]*w2), G) + crossprod(H*w1, H)
        diag(A) <- diag(A) + C_reg[k]
        coef_new <- cholsolve(A, crossprod(G*(C[k]*w2), e))
      }
      f         <- KernelX %*% coef_new
      r_within  <- f[-class_idx]
      r_between <- 1 - f[class_idx]
      w1        <- update_weight(weight_func1, r_within, weight_params1)
      w2        <- update_weight(weight_func2, r_between, weight_params2)
      obj_new   <- compute_objective(coef_new, r_within, r_between,
                                     C_reg[k], C[k])
      if (!is.null(obj) && function_tolerance(obj_new, obj, eps.irls)) {
        coef <- coef_new
        break
      }
      coef <- coef_new
      obj  <- obj_new
    }
    coefk[, k] <- coef
  }

  BaseDualIRLSMBSVMClassifier <- list("coef" = coefk)
  return(BaseDualIRLSMBSVMClassifier)
}

#' Iteratively Reweighted Least Squares Multiple Birth Support Vector Machine
#'
#' \code{irls_mbsvm} is an R implementation of IRLS-MBSVM. For each class,
#' both the within-class and the between-class least squares losses are
#' reweighted at every iteration by user-supplied
#' weight functions.
#'
#' @author Zhang Jiaqi.
#' @param X,y dataset and label.
#' @param C plenty term. A scalar is recycled for all classes; otherwise,
#'          supply one value per class.
#' @param C_reg L2 regularization parameters, one for each class. A scalar is
#'              recycled for all classes.
#' @param kernel kernel function. The definitions of various kernel functions are as follows:
#' \describe{
#'     \item{linear:}{\eqn{u'v}{u'*v}}
#'     \item{poly:}{\eqn{(\gamma u'v + coef0)^{degree}}{(gamma*u'*v + coef0)^degree}}
#'     \item{rbf:}{\eqn{e^{(-\gamma |u-v|^2)}}{exp(-gamma*|u-v|^2)}}
#' }
#' @param gamma parameter for \code{'rbf'} and \code{'poly'} kernel. Default \code{gamma = 1/ncol(X)}.
#' @param degree parameter for polynomial kernel, default: \code{degree = 3}.
#' @param coef0 parameter for polynomial kernel,  default: \code{coef0 = 0}.
#' @param weight_func1 weight function for the within-class loss.
#'                     It must accept the residual vector \code{H * coef}
#'                     as its first argument \code{r} and return a non-negative
#'                     weight vector of the same length.
#' @param weight_params1 additional parameters passed to \code{weight_func1}
#'                       together with the residual \code{r} via \code{do.call}.
#' @param weight_func2 weight function for the between-class loss.
#'                     It receives the residual vector \code{1 - G * coef} and has
#'                     the same interface as \code{weight_func1}.
#' @param weight_params2 additional parameters passed to \code{weight_func2},
#'                       see \code{weight_params1}.
#' @param obj_func objective function used to monitor the IRLS iterations.
#'                 It is called as
#'                 \code{do.call(obj_func, c(list(coef = coef, r_within = r_within, r_between = r_between, C_reg = C_reg, C_between = C_between), obj_params))}
#'                 where \code{C_between} is the penalty parameter \code{C[k]}
#'                 of the class being solved. Its return value is used verbatim
#'                 as the monitored objective. Custom weight functions should
#'                 be paired with the corresponding loss objective for a
#'                 theoretically sound stopping criterion.
#' @param obj_params additional parameters passed to \code{obj_func}.
#' @param eps.irls the tolerance of the stopping criterion: the IRLS
#'                 iterations stop when the relative change of the objective
#'                 function value is below \code{eps.irls}.
#' @param irls.steps the maximum number of IRLS iterations. The solver first
#'                   solves the unit-weight least squares system as an
#'                   initialization, then performs at most \code{irls.steps}
#'                   reweighted iterations.
#' @param fit_intercept if set \code{fit_intercept = TRUE},
#'                      the function will evaluates intercept.
#' @param reduce_set reduce set for reduce SVM, default \code{reduce_set = NULL}.
#' @param method_ls solver for the internal linear systems: \code{"qr"} (stacked
#'                  QR decomposition, never forms Gram matrices) or
#'                  \code{"normal-chol"} (Cholesky on the normal equations).
#' @return return \code{MBSVMClassifier} object.
#' @export
irls_mbsvm <- function(
    X,
    y,
    C              = rep(1, length(unique(y))),
    C_reg          = rep(1e-5, length(unique(y))),
    kernel         = c("linear", "rbf", "poly"),
    gamma          = 1 / ncol(X),
    degree         = 3,
    coef0          = 0,
    weight_func1   = function(r) { rep(1, length(r)) },
    weight_params1 = NULL,
    weight_func2   = function(r) { rep(1, length(r)) },
    weight_params2 = NULL,
    obj_func       = mbsvm_irls_default_obj,
    obj_params     = list(),
    eps.irls       = 1e-4,
    irls.steps     = 100,
    fit_intercept  = TRUE,
    reduce_set     = NULL,
    method_ls      = c("qr", "normal-chol")) {

  X <- as.matrix(X)
  y <- as.matrix(y)
  class_set <- sort(unique(y))
  class_num <- length(class_set)
  if (length(C) == 1) {
    C <- matrix(C, class_num)
  }
  if (length(C_reg) == 1) {
    C_reg <- matrix(C_reg, class_num)
  }
  kernel <- match.arg(kernel)
  method_ls <- match.arg(method_ls)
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
  solver.res <- irls_mbsvm_dual_solver(
    KernelX,
    y,
    C,
    C_reg,
    class_set,
    class_num,
    weight_func1,
    weight_params1,
    weight_func2,
    weight_params2,
    obj_func,
    obj_params,
    eps.irls,
    irls.steps,
    method_ls
  )

  model_specs <- list("X" = X, "y" = y,
                      "C" = C, "C_reg" = C_reg,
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
