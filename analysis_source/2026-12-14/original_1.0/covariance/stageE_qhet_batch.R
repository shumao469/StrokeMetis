# Fixed-version official MVMR source wrapper. Never modifies the A-D results.
# Interface: Rscript stageE_qhet_batch.R jobs.json results.json
# jobs.json: {"jobs":[{"job_id":"id", "input_csv":"/mnt/.../file.csv",
#                     "rho":0.3, "ci_method":"none"}]}
# ci_method is "none" or "jackknife". No bootstrap or data-dependent tuning.
# All output is a covariance-assumption sensitivity, NOT independent causal proof.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, !file.exists(args[2]))
.libPaths(c("/mnt/d/wsl/2026-09-06/target-nature-e-cfc-stroke-you/work/Rlib_stage2", .libPaths()))
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
base <- file.path(dirname(normalizePath(script_file)), "official_MVMR_0.4.9/R")
for (p in c("format_function.R", "qhet_mvmr.R", "phenocov_mvmr.R", "strength_mvmr.R", "pleiotropy_mvmr.R")) source(file.path(base,p))
stopifnot(requireNamespace("parallelly",quietly=TRUE), requireNamespace("jsonlite",quietly=TRUE))
config <- jsonlite::fromJSON(args[1], simplifyVector=FALSE)
stopifnot(is.list(config$jobs), length(config$jobs)>0L)
ids <- vapply(config$jobs, function(z) as.character(z$job_id), character(1))
stopifnot(!anyDuplicated(ids))
rows <- vector("list",length(config$jobs))
for (i in seq_along(config$jobs)) {
  j <- config$jobs[[i]]
  tick <- proc.time()[["elapsed"]]
  warns <- character()
  rows[[i]] <- tryCatch(withCallingHandlers({
    d <- read.csv(j$input_csv, check.names=FALSE)
    bx <- grep("^bx_", names(d), value=TRUE)
    traits <- sub("^bx_", "", bx)
    sx <- paste0("sx_", traits)
    stopifnot(length(bx)>=2L, all(sx %in% names(d)), all(c("by","sy") %in% names(d)))
    x <- as.matrix(d[,bx,drop=FALSE]); s <- as.matrix(d[,sx,drop=FALSE])
    n <- nrow(x); k <- ncol(x)
    stopifnot(n>k+1L, all(is.finite(x)), all(is.finite(s)), all(s>0),
              all(is.finite(d$by)), all(is.finite(d$sy)), all(d$sy>0), qr(x)$rank==k)
    if (!is.null(j$pcor)) {
      stopifnot(is.null(j$rho), !is.null(j$pcor_traits), !is.null(j$covariance_label))
      stopifnot(identical(as.character(unlist(j$pcor_traits)), traits))
      r <- do.call(rbind,lapply(j$pcor, function(z) as.numeric(unlist(z))))
      stopifnot(identical(dim(r),c(k,k)), all(is.finite(r)),
                max(abs(r-t(r)))<1e-10, max(abs(diag(r)-1))<1e-10)
      rho <- NA_real_
      covariance_label <- as.character(j$covariance_label)
      stopifnot(length(covariance_label)==1L,nchar(covariance_label)>0)
    } else {
      rho <- as.numeric(j$rho)
      stopifnot(length(rho)==1L, is.finite(rho), rho %in% c(0,.3,.6,.9))
      r <- matrix(rho,k,k); diag(r) <- 1
      covariance_label <- "assumed_exposure_error_equicorrelation"
    }
    stopifnot(min(eigen(r, symmetric=TRUE, only.values=TRUE)$values)>1e-10)
    cm <- as.character(j$ci_method)
    stopifnot(cm %in% c("none","jackknife"))
    inp <- format_mvmr(x,d$by,s,d$sy,RSID=seq_len(n))
    covs <- phenocov_mvmr(r,s)
    # Conditional-F diagnostic per current official denominator L-K+1.
    invisible(capture.output(f <- strength_mvmr(inp, gencov=covs)))
    invisible(capture.output(q <- pleiotropy_mvmr(inp, gencov=covs, estimator="qmin")))
    fit <- qhet_mvmr(inp, pcor=r, CI=identical(cm,"jackknife"), CI_method="jackknife", ncores=1)
    ef <- as.numeric(fit[[1]])
    stopifnot(length(ef)==k, all(is.finite(ef)), all(is.finite(as.numeric(f[1,]))),
              is.finite(q$Qstat), is.finite(q$Qpval))
    se <- if(cm=="jackknife") as.numeric(fit[[2]]) else rep(NA_real_,k)
    if(cm=="jackknife") stopifnot(all(is.finite(se)),all(se>=0))
    terms <- lapply(seq_len(k),function(a) list(trait=traits[a],beta=ef[a],
        se=se[a],CI_lower=if(cm=="jackknife") ef[a]-qnorm(.975)*se[a] else NA_real_,
        CI_upper=if(cm=="jackknife") ef[a]+qnorm(.975)*se[a] else NA_real_,
        conditional_F=as.numeric(f[1,a])))
    list(job_id=j$job_id, input_csv=j$input_csv, input_md5=unname(tools::md5sum(j$input_csv)),
      status="estimated_under_assumed_exposure_error_covariance", rho=rho,
      covariance_label=covariance_label, pcor=r, pcor_traits=traits,
      pcor_min_eigenvalue=min(eigen(r,symmetric=TRUE,only.values=TRUE)$values),
      covariance_known=FALSE, exposure_outcome_error_covariance_assumed_zero=TRUE,
      independent_causal_certification=FALSE, no_retry=TRUE, n_iv=n, k=k,
      ci_method=cm, result=terms, Qmin_tau0=q$Qstat, Qmin_tau0_p=q$Qpval,
      Qmin_df=n-k, optimizer_convergence_not_exposed_by_official_api=TRUE,
      local_optimum_not_excluded=TRUE, warnings=unique(warns), elapsed_s=proc.time()[["elapsed"]]-tick)
  }, warning=function(w) {warns <<- c(warns,conditionMessage(w)); invokeRestart("muffleWarning")}),
  error=function(e) list(job_id=j$job_id,status="failed_not_retried",error=conditionMessage(e),
      warnings=unique(warns),independent_causal_certification=FALSE,no_retry=TRUE,
      elapsed_s=proc.time()[["elapsed"]]-tick))
  cat("STAGE_E_JOB",i,"/",length(config$jobs),as.character(j$job_id),rows[[i]]$status,"\n")
  flush.console()
}
out <- list(scope="exploratory covariance-assumption sensitivity; does not revise A-D",
  official_commit="f31bdf861eab2d582c19014111d4d1a05a37b185",package_version="0.4.9",
  R=R.version.string, complete=TRUE, jobs=rows,
  any_failed=any(vapply(rows,function(x)identical(x$status,"failed_not_retried"),logical(1))))
jsonlite::write_json(out,args[2],auto_unbox=TRUE,pretty=TRUE,digits=16,na="null")
if(out$any_failed) quit(status=2L)
