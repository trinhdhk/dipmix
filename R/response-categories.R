#' Repeat predictor columns for non-reference categories
#' @param matrix Numeric predictor matrix.
#' @param categories Non-reference category labels.
#' @return A matrix with one labelled block per category.
#' @keywords internal
.category_design <- function(matrix, categories) {
  result <- do.call(cbind, rep(list(matrix), length(categories)))
  colnames(result) <- as.vector(outer(colnames(matrix), categories,
    function(term, category) sprintf_text("%s:%s", category, term, .minimum = 1L)))
  result
}

#' Evaluate inverse links with ordinary or differentiated numbers
#' @param eta Linear predictor.
#' @param link Integer link code.
#' @return Mean, location or probability on the family scale.
#' @keywords internal
.rtmb_inverse_link <- function(eta, link) {
  switch(link + 1L, eta, exp(eta), RTMB::plogis(eta), RTMB::pnorm(eta),
    -expm1(-exp(eta)), 1/eta, eta^2, .5 + atan(eta)/pi,
    RTMB::plogis(.07056*eta^3 + 1.5976*eta),
    RTMB::logspace_add(0, eta),
    # The equivalent exponential expression avoids cancellation for large
    # negative predictors when eta + sqrt(eta^2 + 4) is nearly zero.
    exp(asinh(eta/2)),
    { positive <- RTMB::logspace_add(0, eta); positive/(1+positive) })
}

#' Evaluate linked log probabilities without subtracting from one
#' @param eta Linear predictor of a probability.
#' @param link Integer probability-link code.
#' @param complement Whether to return the log of the complementary probability.
#' @return Log probabilities.
#' @keywords internal
.rtmb_log_probability <- function(eta, link, complement = FALSE) {
  if (link == 2L) return(-RTMB::logspace_add(0, if (complement) eta else -eta))
  if (link == 3L) return(RTMB::pnorm(if (complement) -eta else eta, log.p = TRUE))
  if (link == 4L) return(if (complement) -exp(eta) else log(-expm1(-exp(eta))))
  if (link == 8L) return(.rtmb_log_probability(.07056*eta^3 + 1.5976*eta, 2L, complement))
  if (link == 7L) return(log(.5 + atan(if (complement) -eta else eta)/pi))
  positive <- RTMB::logspace_add(0, eta)
  if (complement) -log1p(positive) else log(positive)-log1p(positive)
}

#' Calculate a log rising factorial with a log-scale shape
#' @param log_shape Logarithm of a positive shape, scalar or per observation.
#' @param count Non-negative integer counts.
#' @return Logarithms of rising factorials, equal to zero at zero counts.
#' @keywords internal
.rtmb_log_rising <- function(log_shape,count) {
  log_shape <- log_shape+count*0
  shape <- exp(log_shape)
  result <- log_shape*0
  positive <- count>0
  # Gamma(shape + 1) has a finite small-shape limit. Separating log(shape)
  # avoids Gamma(shape), whose pole would otherwise lose tail derivatives.
  result[positive] <- log_shape[positive]+lgamma(shape[positive]+count[positive])-
    lgamma(shape[positive]+1)
  result
}

#' Restore ordinal thresholds from fitted coordinates
#' @param coordinates Threshold coordinates.
#' @param code Integer response-family code.
#' @return Thresholds in response-category order.
#' @keywords internal
.ordinal_thresholds <- function(coordinates, code) {
  if (code != 20L || length(coordinates) == 1L) return(coordinates)
  cumsum(c(coordinates[1L], exp(coordinates[-1L])))
}

#' Evaluate ordinal category log probabilities
#' @param eta A vector of subject-specific linear predictors.
#' @param thresholds Category thresholds on their statistical scale.
#' @param code Ordinal family code, from 20 to 23.
#' @param link Probability-link code.
#' @return An observations by categories matrix of log probabilities.
#' @keywords internal
.ordinal_log_probabilities <- function(eta, thresholds, code, link) {
  k <- length(thresholds)
  logp <- .rtmb_log_probability(thresholds[1L]-eta, link)
  remaining <- .rtmb_log_probability(thresholds[1L]-eta, link, TRUE)
  if (code == 20L) {
    # The probability of an intermediate category is a difference of CDFs.
    # Compute that difference on log scales to retain small tail probabilities.
    if (k > 1L) for (j in 2:k) {
      high <- .rtmb_log_probability(thresholds[j]-eta, link)
      low <- .rtmb_log_probability(thresholds[j-1L]-eta, link)
      logp <- cbind(logp, high + log(-expm1(low-high)))
    }
    return(cbind(logp, .rtmb_log_probability(thresholds[k]-eta, link, TRUE)))
  }
  if (code %in% c(21L,22L)) {
    # Stopping and continuation ratios differ for asymmetric links. Match
    # brms's direction rather than replacing one with the other by name.
    stop_probability <- function(j) if (code == 21L)
      .rtmb_log_probability(thresholds[j]-eta, link) else
      .rtmb_log_probability(eta-thresholds[j], link, TRUE)
    continue_probability <- function(j) if (code == 21L)
      .rtmb_log_probability(thresholds[j]-eta, link, TRUE) else
      .rtmb_log_probability(eta-thresholds[j], link)
    logp <- stop_probability(1L); remaining <- continue_probability(1L)
    if (k > 1L) for (j in 2:k) {
      logp <- cbind(logp, remaining + stop_probability(j))
      remaining <- remaining + continue_probability(j)
    }
    return(cbind(logp, remaining))
  }
  # Adjacent-category odds multiply along the response order. Summing their
  # logs gives category scores, which are then normalised to sum to one.
  score <- eta*0
  logp <- score
  for (j in seq_len(k)) {
    z <- eta-thresholds[j]
    score <- score + .rtmb_log_probability(z, link) - .rtmb_log_probability(z, link, TRUE)
    logp <- cbind(logp, score)
  }
  normaliser <- logp[,1L]
  for (j in 2:(k+1L)) normaliser <- RTMB::logspace_add(normaliser, logp[,j])
  logp - normaliser
}

#' Evaluate reference-category multinomial log probabilities
#' @param eta Observations by non-reference log-odds matrix.
#' @param indices Non-reference category positions.
#' @param reference Reference category position.
#' @return Log probabilities with categories in their original level order.
#' @keywords internal
.categorical_log_probabilities <- function(eta, indices, reference) {
  zero <- eta[,1L]*0
  scores <- do.call(cbind, rep(list(zero), ncol(eta)+1L))
  scores[,indices] <- eta
  scores[,reference] <- zero
  denominator <- scores[,1L]
  for (j in 2:ncol(scores)) denominator <- RTMB::logspace_add(denominator, scores[,j])
  scores-denominator
}

#' Calculate category-specific predictors
#' @param X Expanded fixed predictor matrix.
#' @param Z Expanded subject predictor matrix.
#' @param beta Fixed coefficients in category-block order.
#' @param b Subject coefficients for each observation.
#' @param p,q Fixed and subject coefficients per category.
#' @return Observations by non-reference-category predictors.
#' @keywords internal
.category_predictor <- function(X, Z, beta, b, p, q) {
  categories <- ncol(Z)/q
  result <- lapply(seq_len(categories), function(j) {
    ix <- (j-1L)*p + seq_len(p); iz <- (j-1L)*q + seq_len(q)
    as.vector(X[,ix,drop=FALSE] %*% beta[ix]) +
      RTMB::rowSums(Z[,iz,drop=FALSE]*t(b[iz,,drop=FALSE]))
  })
  do.call(cbind, result)
}

#' Calculate category probabilities and their delta-method uncertainty
#' @param object A fitted ordinal or categorical RTMB model.
#' @param newdata Prediction observations.
#' @param matrices Fixed and subject prediction matrices.
#' @param re_formula NA for zero subject effects or NULL for fitted effects.
#' @param type Response probabilities or linear predictors.
#' @param uncertainty Whether to calculate marginal variances.
#' @return Predictions and moments suitable for normal or Rubin intervals.
#' @keywords internal
.category_prediction_moments <- function(object,newdata,matrices,re_formula,type,uncertainty) {
  d <- object$design; code <- d$family_code
  p <- ncol(matrices$X); n <- nrow(newdata)
  b <- matrix(0,ncol(matrices$Z),n)
  if (is.null(re_formula)) {
    index <- match(as.character(newdata[[object$id]]),object$weights$labels)
    if (length(index)!=n || anyNA(index)) dipmix_abort("Conditional predictions require known subjects.")
    b <- object$fit$modes[,index,drop=FALSE]
  }
  response <- function(parameters) {
    if (code == 24L) {
      eta <- .category_predictor(matrices$X,matrices$Z,parameters[seq_len(p)],b,d$category$p,d$category$q)
      if (type == "link") {
        colnames(eta) <- d$category$nonreference
        return(eta)
      }
      logp <- .categorical_log_probabilities(eta,
        match(d$category$nonreference,d$category$levels),match(d$category$reference,d$category$levels))
    } else {
      eta <- as.vector(matrices$X %*% parameters[seq_len(p)]) + rowSums(matrices$Z*t(b))
      if (type == "link") return(eta)
      thresholds <- .ordinal_thresholds(parameters[names(parameters)=="threshold"],code)
      link <- object$specification$data$link
      # brms's R predictions use the exact normal CDF for probit_approx.
      logp <- .ordinal_log_probabilities(eta,thresholds,code,if(link==8L) 3L else link)
    }
    probabilities <- exp(logp)
    dimnames(probabilities) <- list(NULL,d$category_levels)
    probabilities
  }
  parameters <- object$fit$coefficients
  mean <- response(parameters)
  if (!uncertainty) return(list(mean=mean))
  if (is.null(re_formula)) dipmix_abort("TMB confidence intervals require re_formula = NA.")
  derivative <- matrix(0,length(mean),length(parameters))
  for (j in seq_along(parameters)) {
    h <- 1e-5*max(1,abs(parameters[j])); upper <- lower <- parameters
    upper[j] <- upper[j]+h; lower[j] <- lower[j]-h
    derivative[,j] <- as.vector(response(upper)-response(lower))/(2*h)
  }
  variance <- pmax(0,rowSums((derivative %*% object$fit$vcov)*derivative))
  # Arithmetic pooling keeps category probabilities summing to one. These
  # intervals are marginal, with bounds clipped to the probability range.
  inverse <- if (type=="response") function(x) pmin(1,pmax(0,x)) else identity
  list(mean=mean,estimate=as.vector(mean),variance=variance,inverse=inverse)
}

#' Map category-specific normal draws to brms parameters
#' @param object A fitted reference-category RTMB model.
#' @param draws Complete fixed and optional subject draws.
#' @param stan_data Data of the matching empty brms model.
#' @param include_ranef Whether subject draws are present.
#' @return Draws in brms's original Stan parameter names.
#' @keywords internal
.tmb_brms_category_draws <- function(object,draws,stan_data,include_ranef) {
  d <- object$design; p <- d$category$p; q <- d$category$q
  groups <- length(d$category$nonreference)
  coordinates <- names(object$fit$coefficients)
  fixed_count <- length(coordinates)
  raw <- draws[,FALSE,drop=FALSE]
  suffixes <- sub("^X_","",grep("^X_mu",names(stan_data),value=TRUE))
  if (length(suffixes)!=groups) dipmix_abort("The brms response categories do not agree with the TMB fit.")
  sd_positions <- which(coordinates=="log_sd")
  for (g in seq_len(groups)) {
    suffix <- suffixes[g]
    ix <- (g-1L)*p+seq_len(p); iz <- (g-1L)*q+seq_len(q)
    X <- d$X[,ix,drop=FALSE]; Z <- d$Z[,iz,drop=FALSE]
    other_Z <- do.call(cbind,stan_data[sprintf_text("Z_%s_%s_%s", g, suffix, seq_len(q), .minimum = 1L)])
    if (!isTRUE(all.equal(unname(X),unname(stan_data[[sprintf("X_%s", label_text(suffix))]]),check.attributes=FALSE)) ||
        !isTRUE(all.equal(unname(Z),unname(other_Z),check.attributes=FALSE)))
      dipmix_abort("The brms and TMB category predictor matrices do not agree.")
    coefficients <- draws[,ix,drop=FALSE]
    intercept <- which(d$category$X_names=="(Intercept)")
    labels <- sprintf_text("b_%s.%s", suffix, seq_len(p-length(intercept)), .minimum = 1L)
    all_labels <- character(p)
    all_labels[setdiff(seq_len(p),intercept)] <- labels
    if (length(intercept)) all_labels[intercept] <- sprintf("b_%s_Intercept", label_text(suffix))
    colnames(coefficients) <- all_labels
    sd <- exp(draws[,sd_positions[iz],drop=FALSE]); colnames(sd) <- sprintf_text(
      "sd_%s.%s",
      g,
      seq_len(q),
      .minimum = 1L
    )
    raw <- cbind(raw,coefficients,sd)
    if (q>1L) {
      pairs <- which(upper.tri(diag(q)),arr.ind=TRUE)
      cor <- t(matrix(vapply(seq_len(nrow(draws)),function(i) {
        parameters <- stats::setNames(draws[i,seq_len(fixed_count)],coordinates)
        .tmb_varcorr_components(object,parameters)$cor[iz,iz,drop=FALSE][pairs]
      },numeric(nrow(pairs))),nrow=nrow(pairs),ncol=nrow(draws)))
      colnames(cor) <- sprintf_text("cor_%s.%s", g, seq_len(nrow(pairs)), .minimum = 1L)
      raw <- cbind(raw,cor)
    }
    if (include_ranef) {
      subjects <- match(seq_len(stan_data[[sprintf("N_%s", label_text(g))]]),stan_data[[sprintf(
        "J_%s",
        label_text(g)
      )]] )
      subjects <- match(as.character(object$data[[object$id]][subjects]),object$weights$labels)
      columns <- outer(iz,subjects,function(coefficient,i) (i-1L)*ncol(d$Z)+coefficient)
      random <- draws[,fixed_count+as.vector(t(columns)),drop=FALSE]
      colnames(random) <- as.vector(outer(seq_along(subjects),seq_len(q),function(i,j)
        sprintf_text("r_%s_%s_%s.%s", g, suffix, j, i, .minimum = 1L)))
      raw <- cbind(raw,random)
    }
  }
  if (any(!is.finite(raw))) dipmix_abort("Normal draws produced non-finite category parameters.")
  raw
}
